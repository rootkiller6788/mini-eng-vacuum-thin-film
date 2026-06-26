/**
 * @file bench_deposition.c
 * @brief Performance benchmark for sputtering/evaporation/deposition functions
 */

#include "sputtering.h"
#include "evaporation.h"
#include "deposition.h"
#include "film_profile.h"
#include "rate_monitor.h"
#include <stdio.h>
#include <time.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define BENCH_ITERS 100000

static double get_time_sec(void) {
    return (double)clock() / CLOCKS_PER_SEC;
}

int main(void)
{
    printf("=== Deposition Module Benchmarks (%d iterations each) ===

", BENCH_ITERS);

    double t0, t1;

    /* Sputtering yield */
    SputterMaterial cu = sput_material_Cu();
    SputterYield y;
    t0 = get_time_sec();
    for (int i = 0; i < BENCH_ITERS; i++) {
        sput_sigmund_yield(&cu, 500.0, 0.0, &y);
    }
    t1 = get_time_sec();
    printf("Sigmund yield:        %.3f us/call
", (t1-t0)/BENCH_ITERS*1e6);

    /* Vapor pressure */
    Evaporant al = evap_material_Al();
    double P;
    t0 = get_time_sec();
    for (int i = 0; i < BENCH_ITERS; i++) {
        evap_vapor_pressure_antoine(&al, 1500.0, &P);
    }
    t1 = get_time_sec();
    printf("Antoine vapor press:  %.3f us/call
", (t1-t0)/BENCH_ITERS*1e6);

    /* QCM Sauerbrey */
    QCMParams qcm = {6.0e6, 8.83e6, 8.83e6, 2648.0, 2.947e10, 1.0e-4, 0.0};
    double df;
    t0 = get_time_sec();
    for (int i = 0; i < BENCH_ITERS; i++) {
        dep_qcm_frequency_shift(&qcm, 1.0e-4, &df);
    }
    t1 = get_time_sec();
    printf("QCM Sauerbrey:        %.3f us/call
", (t1-t0)/BENCH_ITERS*1e6);

    /* Point source profile */
    double dr;
    t0 = get_time_sec();
    for (int i = 0; i < BENCH_ITERS; i++) {
        prof_cosine_point_source(0.05, 0.3, 0, &dr);
    }
    t1 = get_time_sec();
    printf("Cosine point source:  %.3f us/call
", (t1-t0)/BENCH_ITERS*1e6);

    /* Optical reflectance */
    OpticalConfig cfg = {500e-9, 0.0, 1.52, 0.0, 2.35, 0.0, 0};
    double R;
    t0 = get_time_sec();
    for (int i = 0; i < BENCH_ITERS/10; i++) {
        optical_reflectance(&cfg, 50e-9, &R);
    }
    t1 = get_time_sec();
    printf("Optical reflectance:  %.3f us/call
", (t1-t0)/(BENCH_ITERS/10)*1e6);

    printf("
All benchmarks completed.
");
    return 0;
}
