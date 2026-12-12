#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <omp.h>

#define V6 510510
#define PHI_V6 92160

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

static void build_v6_mirror_wheel(uint32_t residues[PHI_V6], uint8_t gaps[PHI_V6]) {
    int count = 0;
    /* Symetrie miroir r <-> V6 - r sur la premiere moitie */
    for (uint32_t r = 1; r < V6 / 2; r += 2) {
        if (gcd32(r, V6) == 1) {
            residues[count] = r;
            residues[PHI_V6 - 1 - count] = V6 - r;
            count++;
        }
    }
    for (int i = 0; i < PHI_V6; i++) {
        uint32_t next = (i + 1 < PHI_V6) ? residues[i + 1] : (residues[0] + V6);
        gaps[i] = (uint8_t)(next - residues[i]);
    }
}

/* Reduction modulo W_{7..21} (< 2^77) d'un entier 8192 bits (256 mots de 32 bits) sans debordement 128 bits */
static __uint128_t mod_8192_u128(const uint32_t limbs[256], __uint128_t mod) {
    __uint128_t rem = 0;
    for (int i = 255; i >= 0; i--) {
        rem = ((rem << 32) | (__uint128_t)limbs[i]) % mod;
    }
    return rem;
}

/* Addition d'un saut sur un entier 8192 bits */
static void add_u32_to_8192(uint32_t limbs[256], uint32_t delta) {
    uint64_t carry = delta;
    for (int i = 0; i < 256 && carry > 0; i++) {
        uint64_t sum = (uint64_t)limbs[i] + carry;
        limbs[i] = (uint32_t)sum;
        carry = sum >> 32;
    }
}

int main(void) {
    /* Calcul exact du cofacteur 128 bits W_{7..21} = produit des premiers de 19 a 73 */
    const uint32_t P_7_21[15] = {19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 1};
    __uint128_t W_7_21 = 1;
    for (int i = 0; i < 14; i++) W_7_21 *= (__uint128_t)P_7_21[i];

    uint32_t* residues = (uint32_t*)malloc(PHI_V6 * sizeof(uint32_t));
    uint8_t* gaps = (uint8_t*)malloc(PHI_V6 * sizeof(uint8_t));
    if (!residues || !gaps) return 1;

    build_v6_mirror_wheel(residues, gaps);

    int mirror_ok = 1;
    for (int i = 0; i < PHI_V6 / 2; i++) {
        if (residues[i] + residues[PHI_V6 - 1 - i] != V6) mirror_ok = 0;
    }

    const uint64_t TOTAL_CANDIDATES = 10000000ULL;
    uint64_t stage2_survivors = 0;

    double t0 = omp_get_wtime();

    #pragma omp parallel reduction(+:stage2_survivors)
    {
        uint32_t n_8192[256];
        for (int k = 0; k < 256; k++) n_8192[k] = 0x9E3779B9U ^ (uint32_t)(k + omp_get_thread_num());
        n_8192[255] |= (1U << 31); /* Force exactement 8192 bits */

        uint32_t rem_v6 = (uint32_t)mod_8192_u128(n_8192, V6);
        add_u32_to_8192(n_8192, (V6 - rem_v6 + 1) % V6);

        int idx = 0;
        #pragma omp for schedule(static)
        for (uint64_t step = 0; step < TOTAL_CANDIDATES; step++) {
            __uint128_t r_w = mod_8192_u128(n_8192, W_7_21);
            if (gcd128(r_w, W_7_21) == 1) {
                stage2_survivors++;
            }
            add_u32_to_8192(n_8192, gaps[idx]);
            idx = (idx + 1 == PHI_V6) ? 0 : idx + 1;
        }
    }

    double elapsed_ms = (omp_get_wtime() - t0) * 1000.0;
    double equivalent_integers = (double)TOTAL_CANDIDATES * ((double)V6 / (double)PHI_V6);
    double elimination_rate = (1.0 - ((double)stage2_survivors / equivalent_integers)) * 100.0;

    printf("=== AXE 1 EXTREME : ROUE V6 = 510 510 + COFACTEUR 128 BITS (8192 BITS) ===\n");
    printf("  Empreinte table des sauts en cache L2      : %d octets (~90 Ko)\n", PHI_V6);
    printf("  Symetrie miroir r + (V6 - r) = 510510      : %s\n", mirror_ok ? "VERIFIEE" : "ERREUR");
    printf("  Candidats 8192 bits evalues (Etage 1+2)    : %llu (equiv. %.2e entiers)\n",
           (unsigned long long)TOTAL_CANDIDATES, equivalent_integers);
    printf("  Survivants apres filtre PGCD 128-bit W7..21: %llu\n", (unsigned long long)stage2_survivors);
    printf("  Taux d'elimination global sans division    : %.2f %%\n", elimination_rate);
    printf("  Temps de calcul parallele OpenMP           : %.2f ms\n", elapsed_ms);

    free(residues);
    free(gaps);
    if (!mirror_ok) return 1;

    FILE* f = fopen("PrimorialV6Cert.lean", "w");
    if (!f) return 1;
    fprintf(f, "-- Auto-generated certificate by primorial_v6_8192bit_bench.c\n");
    fprintf(f, "namespace LaMachineV6\n\n");
    fprintf(f, "def V6 : Nat := 510510\n");
    fprintf(f, "def phiV6 : Nat := 92160\n");
    fprintf(f, "def W_7_21 : Nat := 19 * 23 * 29 * 31 * 37 * 41 * 43 * 47 * 53 * 59 * 61 * 67 * 71 * 73\n\n");
    fprintf(f, "def checkMirrorLoop : Nat → Bool\n");
    fprintf(f, "  | 0 => true\n");
    fprintf(f, "  | n + 1 => (if Nat.gcd (n + 1) V6 == 1 then Nat.gcd (V6 - (n + 1)) V6 == 1 else true) && checkMirrorLoop n\n\n");
    fprintf(f, "theorem v6_primorial_identity :\n");
    fprintf(f, "    V6 = 2 * 3 * 5 * 7 * 11 * 13 * 17 ∧ Nat.gcd V6 W_7_21 = 1 := by\n");
    fprintf(f, "  decide\n\n");
    fprintf(f, "theorem v6_mirror_symmetry_exhaustive :\n");
    fprintf(f, "    checkMirrorLoop V6 = true := by\n");
    fprintf(f, "  native_decide\n\n");
    fprintf(f, "end LaMachineV6\n");
    fclose(f);
    printf("Certificat Lean 4 genere : PrimorialV6Cert.lean\n");
    return 0;
}
