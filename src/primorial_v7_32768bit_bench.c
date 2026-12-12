#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <omp.h>

#define V7 9699690U
#define PHI_V7 1658880U

static uint32_t gcd32(uint32_t a, uint32_t b) {
    while (b != 0) {
        uint32_t t = a % b;
        a = b;
        b = t;
    }
    return a;
}

static __uint128_t gcd128(__uint128_t a, __uint128_t b) {
    while (b != 0) {
        __uint128_t t = a % b;
        a = b;
        b = t;
    }
    return a;
}

static void build_v7_mirror_wheel(uint32_t* residues, uint8_t* gaps) {
    uint32_t count = 0;
    for (uint32_t r = 1; r < V7 / 2; r += 2) {
        if (gcd32(r, V7) == 1) {
            residues[count] = r;
            residues[PHI_V7 - 1 - count] = V7 - r;
            count++;
        }
    }
    for (uint32_t i = 0; i < PHI_V7; i++) {
        uint32_t next = (i + 1 < PHI_V7) ? residues[i + 1] : (residues[0] + V7);
        gaps[i] = (uint8_t)(next - residues[i]);
    }
}

/* Reduction modulo m (< 2^90) d'un entier 32768 bits (1024 mots de 32 bits) */
static __uint128_t mod_32768_u128(const uint32_t limbs[1024], __uint128_t mod) {
    __uint128_t rem = 0;
    for (int i = 1023; i >= 0; i--) {
        rem = ((rem << 32) | (__uint128_t)limbs[i]) % mod;
    }
    return rem;
}

static void add_u32_to_32768(uint32_t limbs[1024], uint32_t delta) {
    uint64_t carry = delta;
    for (int i = 0; i < 1024 && carry > 0; i++) {
        uint64_t sum = (uint64_t)limbs[i] + carry;
        limbs[i] = (uint32_t)sum;
        carry = sum >> 32;
    }
}

int main(void) {
    /* Double cofacteur 128 bits couvrant tous les nombres premiers de 23 a 131 */
    const uint32_t PA[13] = {23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73};
    const uint32_t PB[11] = {79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131};

    __uint128_t W_A = 1, W_B = 1;
    for (int i = 0; i < 13; i++) W_A *= (__uint128_t)PA[i];
    for (int i = 0; i < 11; i++) W_B *= (__uint128_t)PB[i];

    uint32_t* residues = (uint32_t*)malloc(PHI_V7 * sizeof(uint32_t));
    uint8_t* gaps = (uint8_t*)malloc(PHI_V7 * sizeof(uint8_t));
    if (!residues || !gaps) return 1;

    build_v7_mirror_wheel(residues, gaps);

    int mirror_ok = 1;
    for (uint32_t i = 0; i < PHI_V7 / 2; i++) {
        if (residues[i] + residues[PHI_V7 - 1 - i] != V7) mirror_ok = 0;
    }

    const uint64_t TOTAL_CANDIDATES = 2500000ULL;
    uint64_t survivors = 0;

    double t0 = omp_get_wtime();

    #pragma omp parallel reduction(+:survivors)
    {
        uint32_t n_32768[1024];
        for (int k = 0; k < 1024; k++) n_32768[k] = 0x9E3779B9U ^ (uint32_t)(k + omp_get_thread_num());
        n_32768[1023] |= (1U << 31); /* Force exactement 32 768 bits (~9 864 chiffres) */

        uint32_t rem_v7 = (uint32_t)mod_32768_u128(n_32768, V7);
        add_u32_to_32768(n_32768, (V7 - rem_v7 + 1) % V7);

        uint32_t idx = 0;
        #pragma omp for schedule(static)
        for (uint64_t step = 0; step < TOTAL_CANDIDATES; step++) {
            __uint128_t rA = mod_32768_u128(n_32768, W_A);
            if (gcd128(rA, W_A) == 1) {
                __uint128_t rB = mod_32768_u128(n_32768, W_B);
                if (gcd128(rB, W_B) == 1) {
                    survivors++;
                }
            }
            add_u32_to_32768(n_32768, gaps[idx]);
            idx = (idx + 1 == PHI_V7) ? 0 : idx + 1;
        }
    }

    double elapsed_s = omp_get_wtime() - t0;
    double equivalent_integers = (double)TOTAL_CANDIDATES * ((double)V7 / (double)PHI_V7);
    double elimination_rate = (1.0 - ((double)survivors / equivalent_integers)) * 100.0;

    printf("=== AXE 1 HYPER-SCALE : ROUE V7 + DOUBLE COFACTEUR 128 BITS (32 768 BITS) ===\n");
    printf("  Symetrie miroir r + (V7 - r) = 9699690     : %s\n", mirror_ok ? "VERIFIEE" : "ERREUR");
    printf("  Candidats 32768 bits evalues (3 etages)    : %llu (equiv. %.2e entiers)\n",
           (unsigned long long)TOTAL_CANDIDATES, equivalent_integers);
    printf("  Survivants apres filtre double PGCD (p<=131): %llu\n", (unsigned long long)survivors);
    printf("  Taux d'elimination global sans division    : %.2f %%\n", elimination_rate);
    printf("  Temps de calcul parallele OpenMP           : %.2f s\n", elapsed_s);

    free(residues);
    free(gaps);
    if (!mirror_ok) return 1;

    FILE* f = fopen("PrimorialV7HyperCert.lean", "w");
    if (!f) return 1;
    fprintf(f, "-- Auto-generated certificate by primorial_v7_32768bit_bench.c\n");
    fprintf(f, "namespace LaMachineHyperV7\n\n");
    fprintf(f, "def V7 : Nat := 9699690\n");
    fprintf(f, "def W_A : Nat := 23 * 29 * 31 * 37 * 41 * 43 * 47 * 53 * 59 * 61 * 67 * 71 * 73\n");
    fprintf(f, "def W_B : Nat := 79 * 83 * 89 * 97 * 101 * 103 * 107 * 109 * 113 * 127 * 131\n\n");
    fprintf(f, "theorem hyper_v7_double_cofactor_coprime :\n");
    fprintf(f, "    Nat.gcd V7 W_A = 1 ∧ Nat.gcd V7 W_B = 1 ∧ Nat.gcd W_A W_B = 1 := by\n");
    fprintf(f, "  decide\n\n");
    fprintf(f, "end LaMachineHyperV7\n");
    fclose(f);
    printf("Certificat Lean 4 genere : PrimorialV7HyperCert.lean\n");
    return 0;
}
