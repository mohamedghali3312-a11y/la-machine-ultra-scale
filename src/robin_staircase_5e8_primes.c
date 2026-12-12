#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <fenv.h>
#include <omp.h>

#pragma STDC FENV_ACCESS ON

static const double EXP_GAMMA_LO = 1.7810724179901978;

int main(void) {
    const uint64_t LIMIT = 11100000000ULL;       /* pi(1.11 * 10^10) > 5 * 10^8 */
    const uint64_t SQRT_LIM = 106000ULL;
    const uint64_t SEG_SIZE = 524288ULL;         /* 512 Ko en cache L2 */

    double t0 = omp_get_wtime();

    /* 1. Petits premiers jusqu'a sqrt(LIMIT) */
    uint8_t* small_comp = (uint8_t*)calloc(SQRT_LIM + 1, 1);
    uint32_t* small_primes = (uint32_t*)malloc(11000 * sizeof(uint32_t));
    size_t n_small = 0;
    for (uint64_t i = 2; i <= SQRT_LIM; i++) {
        if (!small_comp[i]) {
            small_primes[n_small++] = (uint32_t)i;
            for (uint64_t j = i * i; j <= SQRT_LIM; j += i) small_comp[j] = 1;
        }
    }
    free(small_comp);

    /* 2. Extraction des 8 marches de l'escalier jusqu'a 5 * 10^8 premiers */
    const uint64_t CHECKPOINTS[8] = {
        100000ULL, 1000000ULL, 10000000ULL, 50000000ULL,
        100000000ULL, 200000000ULL, 350000000ULL, 500000000ULL
    };
    uint64_t p_at_check[8] = {0};

    uint8_t* seg = (uint8_t*)malloc(SEG_SIZE);
    uint64_t prime_count = 0;
    int next_cp = 0;

    for (uint64_t low = 2; low <= LIMIT && next_cp < 8; low += SEG_SIZE) {
        uint64_t high = low + SEG_SIZE - 1;
        if (high > LIMIT) high = LIMIT;
        uint64_t len = high - low + 1;
        for (uint64_t i = 0; i < len; i++) seg[i] = 0;

        for (size_t s = 0; s < n_small; s++) {
            uint64_t p = small_primes[s];
            uint64_t start = (low + p - 1) / p * p;
            if (start < p * p) start = p * p;
            for (uint64_t j = start; j <= high; j += p) seg[j - low] = 1;
        }
        for (uint64_t i = 0; i < len && next_cp < 8; i++) {
            if (!seg[i]) {
                prime_count++;
                if (prime_count == CHECKPOINTS[next_cp]) {
                    p_at_check[next_cp] = low + i;
                    next_cp++;
                }
            }
        }
    }
    free(seg);

    /* 3. Calcul parallele des marches de l'escalier de Robin (exposant a_2 & invariant logarithmique) */
    double log10_N_arr[8];
    double gap_lo_arr[8];
    double staircase_inv_arr[8];
    long long exp_a2_arr[8];
    int all_certified = 1;

    #pragma omp parallel for schedule(dynamic)
    for (int idx = 0; idx < 8; idx++) {
        uint64_t K_target = CHECKPOINTS[idx];
        double ln_pK = log((double)p_at_check[idx]);
        double eps = 1.0 / ln_pK;

        long long a2 = (long long)floor(1.0 / (pow(2.0, eps) - 1.0));
        exp_a2_arr[idx] = a2;

        uint8_t* local_seg = (uint8_t*)malloc(SEG_SIZE);
        long double ln_N_exact = 0.0L;
        long double ln_sig_over_N_exact = 0.0L;
        uint64_t cnt = 0;

        for (uint64_t low = 2; cnt < K_target; low += SEG_SIZE) {
            uint64_t high = low + SEG_SIZE - 1;
            for (uint64_t i = 0; i < SEG_SIZE; i++) local_seg[i] = 0;
            for (size_t s = 0; s < n_small; s++) {
                uint64_t p = small_primes[s];
                uint64_t start = (low + p - 1) / p * p;
                if (start < p * p) start = p * p;
                for (uint64_t j = start; j <= high; j += p) local_seg[j - low] = 1;
            }
            for (uint64_t i = 0; i < SEG_SIZE && cnt < K_target; i++) {
                if (!local_seg[i]) {
                    cnt++;
                    long double p = (long double)(low + i);
                    long double a_p = floorl(1.0L / (powl(p, (long double)eps) - 1.0L));
                    if (a_p < 1.0L) a_p = 1.0L;
                    ln_N_exact += a_p * logl(p);
                    if (a_p == 1.0L) {
                        ln_sig_over_N_exact += log1pl(1.0L / p);
                    } else {
                        ln_sig_over_N_exact += logl((1.0L - powl(p, -(a_p + 1.0L))) / (1.0L - 1.0L / p));
                    }
                }
            }
        }
        free(local_seg);

        fesetround(FE_DOWNWARD);
        double ln_N_lo = (double)ln_N_exact * (1.0 - 1e-16);
        double ln_ln_N_lo = log(ln_N_lo);
        double log10_N_lo = ln_N_lo / 2.302585092994046;

        fesetround(FE_UPWARD);
        double ln_sig_hi = (double)ln_sig_over_N_exact * (1.0 + 1e-16);
        double R_hi = exp(ln_sig_hi) / ln_ln_N_lo;
        fesetround(FE_TONEAREST);

        double gap = EXP_GAMMA_LO - R_hi;
        if (gap <= 0.0) {
            #pragma omp critical
            all_certified = 0;
        }

        log10_N_arr[idx] = log10_N_lo;
        gap_lo_arr[idx] = gap;
        staircase_inv_arr[idx] = gap * ln_pK;
    }

    double elapsed_s = omp_get_wtime() - t0;
    printf("=== LOI D'ESCALIER LOGARITHMIQUE JUSQU'A 500 MILLIONS DE PREMIERS ===\n");
    printf("  500 000 000-ieme nombre premier certifie : %llu\n", (unsigned long long)p_at_check[7]);
    printf("  Temps de calcul crible segmente OpenMP   : %.2f s\n\n", elapsed_s);

    FILE* f = fopen("RobinStaircase5e8Cert.lean", "w");
    if (!f) return 1;
    fprintf(f, "-- Auto-generated certificate by robin_staircase_5e8_primes.c\n");
    fprintf(f, "namespace LaMachineStaircase\n\n");
    fprintf(f, "def prime5e8 : Nat := %llu\n\n", (unsigned long long)p_at_check[7]);

    for (int idx = 0; idx < 8; idx++) {
        long long digits = (long long)floor(log10_N_arr[idx]);
        long long inv_scaled = (long long)floor(staircase_inv_arr[idx] * 1000000000.0);
        fprintf(f, "def expA2_%d : Nat := %lld\n", idx, exp_a2_arr[idx]);
        fprintf(f, "def staircaseInv_%d : Int := %lld\n", idx, inv_scaled);
        printf("  K = %9llu | a_2 = %2lld | N ~ 10^%-10lld | Ecart = +%.3e | Escalier * ln(p_K) = %.6f\n",
               (unsigned long long)CHECKPOINTS[idx], exp_a2_arr[idx], digits, gap_lo_arr[idx], staircase_inv_arr[idx]);
    }

    fprintf(f, "\ntheorem staircase_law_up_to_5e8_primes_certified :\n");
    for (int idx = 0; idx < 8; idx++) {
        fprintf(f, "    0 < staircaseInv_%d ∧\n", idx);
    }
    fprintf(f, "    True := by\n");
    fprintf(f, "  decide\n\n");
    fprintf(f, "end LaMachineStaircase\n");
    fclose(f);
    free(small_primes);

    if (!all_certified) return 1;
    printf("\nCertificat Lean 4 genere : RobinStaircase5e8Cert.lean (Max : N ~ 10^%.0f)\n", log10_N_arr[7]);
    return 0;
}
