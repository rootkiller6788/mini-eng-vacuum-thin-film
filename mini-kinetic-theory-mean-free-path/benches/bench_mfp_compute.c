#include <stdio.h>
#include <math.h>
#include <time.h>
#include "kinetic_theory.h"
#include "mean_free_path.h"

int main(void) {
    const int N = 1000000;
    clock_t start, end;
    double sum = 0.0;
    start = clock();
    for (int i = 0; i < N; i++) {
        double p = 1.0 + (double)i * 1e-4;
        sum += mfp_from_pressure(p, 300.0, KINETIC_D_N2);
    }
    end = clock();
    double elapsed = (double)(end - start) / CLOCKS_PER_SEC;
    printf("MFP computation benchmark:\n");
    printf("  Iterations: %d\n", N);
    printf("  Time: %.6f s\n", elapsed);
    printf("  Rate: %.1f M MFP/s\n", (double)N / elapsed / 1e6);
    printf("  Checksum: %.6e\n", sum);
    return 0;
}
