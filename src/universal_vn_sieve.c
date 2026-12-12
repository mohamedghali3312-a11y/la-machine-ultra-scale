#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <omp.h>

static uint64_t gcd64(uint64_t a, uint64_t b) {
    while (b != 0) {
        uint64_t t = a % b;
        a = b;
        b = t;
    }
    return a;
}

/* Construit dynamiquement la roue miroir V_n pour tout ordre n >= 1 */
static void benchmark_wheel_order(int n, const uint32_t* primes) {
    uint64_t Vn = 1;
    uint64_t phi_Vn = 1;
    for (int i = 0; i < n; i++) {
        Vn *= primes[i];
        phi_Vn *= (primes[i] - 1);
    }

    uint32_t* residues = (uint32_t*)malloc(phi_Vn * sizeof(uint32_t));
    if (!residues) exit(1);

    if (n == 1) {
        residues[0] = 1;
    } else {
        uint64_t count = 0;
        for (uint64_t r = 1; r < Vn / 2; r += 2) {
            if (gcd64(r, Vn) == 1) {
                residues[count] = (uint32_t)r;
                residues[phi_Vn - 1 - count] = (uint32_t)(Vn - r);
                count++;
            }
        }
    }

    /* Verification de la symetrie miroir universelle r + (V_n - r) = V_n */
    int mirror_ok = 1;
    for (uint64_t i = 0; i < phi_Vn / 2; i++) {
        if ((uint64_t)residues[i] + (uint64_t)residues[phi_Vn - 1 - i] != Vn) {
            mirror_ok = 0;
        }
    }

    double elim_pct = (1.0 - ((double)phi_Vn / (double)Vn)) * 100.0;
    printf("  V_%d = %10llu | phi(V_%d) = %8llu | RAM sauts = %7llu o | Elim. = %6.2f%% | Miroir: %s\n",
           n, (unsigned long long)Vn, n, (unsigned long long)phi_Vn,
           (unsigned long long)phi_Vn, elim_pct, mirror_ok ? "OK" : "ERR");

    free(residues);
    if (!mirror_ok) exit(1);
}

int main(void) {
    const uint32_t PRIMES[8] = {2, 3, 5, 7, 11, 13, 17, 19};
    double t0 = omp_get_wtime();

    printf("=== TOUR PRIMORIELLE UNIVERSELLE V_n (n = 1..8) ===\n");
    for (int n = 1; n <= 8; n++) {
        benchmark_wheel_order(n, PRIMES);
    }
    printf("  Temps total de construction & verification miroir : %.2f ms\n", (omp_get_wtime() - t0) * 1000.0);
    return 0;
}
