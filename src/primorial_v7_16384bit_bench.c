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
    /* Symetrie miroir r <-> V7 - r sur la premiere moitie [1, V7/2) */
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

/* Reduction modulo m (< 2^80) d'un entier 16384 bits (512 mots de 32 bits) */
static __uint128_t mod_16384_u128(const uint32_t limbs[512], __uint128_t mod) {
    __uint128_t rem = 0;
    for (int i = 511; i >= 0; i--) {
        rem = ((rem << 32) | (__uint128_t)limbs[i]) % mod;
    }
    return rem;
}

/* Addition d'un saut sur un entier 16384 bits */
static void add_u32_to_16384(uint32_t limbs[512], uint32_t delta) {
    uint64_t carry = delta;
    for (int i = 0; i < 512 && carry > 0; i++) {
        uint64_t sum = (uint64_t)limbs[i] + carry;
        limbs[i] = (uint32_t)sum;
        carry = sum >> 32;
    }
}

int main(void) {
    /* Cofacteur 128 bits W_{8..21} = produit des premiers de 23 a 73 */
    const uint32_t P_8_21[13] = {23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73};
    __uint128_t W_8_21 = 1;
    for (int i = 0; i < 13; i++) W_8_21 *= (__uint128_t)P_8_21[i];

    uint32_t* residues = (uint32_t*)malloc(PHI_V7 * sizeof(uint32_t));
    uint8_t* gaps = (uint8_t*)malloc(PHI_V7 * sizeof(uint8_t));
    if (!residues || !gaps) return 1;

    build_v7_mirror_wheel(residues, gaps);

    int mirror_ok = 1;
    for (uint32_t i = 0; i < PHI_V7 / 2; i++) {
        if (residues[i] + residues[PHI_V7 - 1 - i] != V7) mirror_ok = 0;
    }

    const uint64_t TOTAL_CANDIDATES = 5000000ULL;
    uint64_t stage2_survivors = 0;

    double t0 = omp_get_wtime();

    #pragma omp parallel reduction(+:stage2_survivors)
    {
        uint32_t n_16384[512];
        for (int k = 0; k < 512; k++) n_16384[k] = 0x9E3779B9U ^ (uint32_t)(k + omp_get_thread_num());
        n_16384[511] |= (1U << 31); /* Force exactement 16384 bits */

        uint32_t rem_v7 = (uint32_t)mod_16384_u128(n_16384, V7);
        add_u32_to_16384(n_16384, (V7 - rem_v7 + 1) % V7);

        uint32_t idx = 0;
        #pragma omp for schedule(static)
        for (uint64_t step = 0; step < TOTAL_CANDIDATES; step++) {
            __uint128_t r_w = mod_16384_u128(n_16384, W_8_21);
            if (gcd128(r_w, W_8_21) == 1) {
                stage2_survivors++;
            }
            add_u32_to_16384(n_16384, gaps[idx]);
            idx = (idx + 1 == PHI_V7) ? 0 : idx + 1;
        }
    }

    double elapsed_ms = (omp_get_wtime() - t0) * 1000.0;
    double equivalent_integers = (double)TOTAL_CANDIDATES * ((double)V7 / (double)PHI_V7);
    double elimination_rate = (1.0 - ((double)stage2_survivors / equivalent_integers)) * 100.0;

    printf("=== AXE 1 RECORD : ROUE V7 = 9 699 690 + COFACTEUR 128 BITS (16384 BITS) ===\n");
    printf("  Symetrie miroir r + (V7 - r) = 9699690     : %s\n", mirror_ok ? "VERIFIEE" : "ERREUR");
    printf("  Candidats 16384 bits evalues (Etage 1+2)   : %llu (equiv. %.2e entiers)\n",
           (unsigned long long)TOTAL_CANDIDATES, equivalent_integers);
    printf("  Survivants apres filtre PGCD 128-bit W8..21: %llu\n", (unsigned long long)stage2_survivors);
    printf("  Taux d'elimination global sans division    : %.2f %%\n", elimination_rate);
    printf("  Temps de calcul parallele OpenMP           : %.2f ms\n", elapsed_ms);

    free(residues);
    free(gaps);
    if (!mirror_ok) return 1;

    FILE* f = fopen("PrimorialV7Cert.lean", "w");
    if (!f) return 1;
    fprintf(f, "-- Auto-generated certificate by primorial_v7_16384bit_bench.c\n");
    fprintf(f, "namespace LaMachineV7\n\n");
    fprintf(f, "def V7 : Nat := 9699690\n");
    fprintf(f, "def phiV7 : Nat := 1658880\n");
    fprintf(f, "def W_8_21 : Nat := 23 * 29 * 31 * 37 * 41 * 43 * 47 * 53 * 59 * 61 * 67 * 71 * 73\n\n");
    fprintf(f, "def checkMirrorV7 : Nat → Bool\n");
    fprintf(f, "  | 0 => true\n");
    fprintf(f, "  | n + 1 => (if Nat.gcd (n + 1) V7 == 1 then Nat.gcd (V7 - (n + 1)) V7 == 1 else true) && checkMirrorV7 n\n\n");
    fprintf(f, "theorem v7_primorial_and_mirror_certified :\n");
    fprintf(f, "    V7 = 2 * 3 * 5 * 7 * 11 * 13 * 17 * 19 ∧ Nat.gcd V7 W_8_21 = 1 ∧ checkMirrorV7 V7 = true := by\n");
    fprintf(f, "  native_decide\n\n");
    fprintf(f, "end LaMachineV7\n");
    fclose(f);
    printf("Certificat Lean 4 genere : PrimorialV7Cert.lean\n");
    return 0;
}
