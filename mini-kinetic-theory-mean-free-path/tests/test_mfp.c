/**
 * @file test_mfp.c
 * @brief Unit tests for mean free path module
 */

#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "kinetic_theory.h"
#include "mean_free_path.h"

#define EPSILON 1e-6
static int passed = 0, failed = 0;

#define TEST(n) printf("  TEST: %s ... ", n)
#define CHECK(c) do { if(c){printf("PASSED\n");passed++;}else{printf("FAILED\n");failed++;} } while(0)

void test_mfp_hard_sphere(void) {
    TEST("MFP for N2 at STP ≈ 68 nm");
    double n = loschmidt_constant();
    double lam = mfp_hard_sphere(n, KINETIC_D_N2);
    CHECK(lam > 5e-8 && lam < 1e-7);
}

void test_mfp_pressure_scaling(void) {
    TEST("MFP ∝ 1/p (doubling p halves λ)");
    double lam1 = mfp_from_pressure(1.0, 300.0, KINETIC_D_N2);
    double lam2 = mfp_from_pressure(2.0, 300.0, KINETIC_D_N2);
    CHECK(fabs(lam1/lam2 - 2.0) < 0.01);
}

void test_mfp_temperature_scaling(void) {
    TEST("MFP ∝ T at constant p");
    double lam1 = mfp_from_pressure(1.0, 300.0, KINETIC_D_N2);
    double lam2 = mfp_from_pressure(1.0, 600.0, KINETIC_D_N2);
    CHECK(fabs(lam1/lam2 - 0.5) < 0.01);
}

void test_knudsen_continuum(void) {
    TEST("Kn < 0.01 is continuum");
    FlowRegime r = knudsen_regime_classify(0.005);
    CHECK(r == FLOW_CONTINUUM);
}

void test_knudsen_free_molecular(void) {
    TEST("Kn > 10 is free molecular");
    FlowRegime r = knudsen_regime_classify(50.0);
    CHECK(r == FLOW_FREE_MOLECULAR);
}

void test_knudsen_boundaries(void) {
    TEST("Kn = 0.01 → slip, Kn = 0.1 → transition");
    CHECK(knudsen_regime_classify(0.01) == FLOW_SLIP &&
          knudsen_regime_classify(0.1) == FLOW_TRANSITION);
}

void test_vacuum_levels(void) {
    TEST("101325 Pa → Low, 1e-6 Pa → UHV");
    CHECK(vacuum_level_classify(101325.0) == VACUUM_LOW &&
          vacuum_level_classify(1.0e-6) == VACUUM_ULTRA_HIGH);
}

void test_critical_pressure(void) {
    TEST("p_crit for λ=0.5m gives λ≥0.5m at that p");
    double p_crit = critical_pressure_for_mfp(0.5, 300.0, KINETIC_D_N2);
    double lam = mfp_from_pressure(p_crit, 300.0, KINETIC_D_N2);
    CHECK(fabs(lam - 0.5) / 0.5 < 0.01);
}

void test_continuum_valid(void) {
    TEST("Kn=0.001 → continuum valid, Kn=0.1 → not");
    CHECK(continuum_valid(0.001) == 1 && continuum_valid(0.1) == 0);
}

void test_mfp_analyze(void) {
    TEST("mfp_analyze fills all fields");
    MFPResult res;
    int rc = mfp_analyze(1.0, 300.0, KINETIC_D_N2, 0.1, NULL, &res);
    CHECK(rc == 0 && res.mean_free_path_m > 0.0 && res.number_density_m3 > 0.0);
}

void test_electron_mfp(void) {
    TEST("Electron MFP in Ar plasma at 1 Pa");
    double n = number_density(1.0, 300.0);
    double sigma = cross_section_e_ar(5.0);
    double lam = mfp_electron_neutral(n, sigma);
    CHECK(lam > 0.0);
}

void test_deposition_throw(void) {
    TEST("Throw distance with 95% utilization");
    double L = deposition_throw_distance(0.1, 300.0, KINETIC_D_N2, 0.95);
    double lam = mfp_from_pressure(0.1, 300.0, KINETIC_D_N2);
    double frac = exp(-L/lam);
    CHECK(fabs(frac - 0.95) < 0.01);
}

void test_mfp_binary_mixture(void) {
    TEST("Binary mixture MFP less than pure gas MFP");
    double n_i = 1e22, n_j = 1e22;
    double lam_mix = mfp_binary_mixture(n_i, n_j, KINETIC_D_N2, KINETIC_D_O2, KINETIC_M_N2, KINETIC_M_O2);
    double lam_pure = mfp_hard_sphere(n_i, KINETIC_D_N2);
    CHECK(lam_mix > 0.0 && lam_mix < lam_pure);
}

void test_mfp_porous(void) {
    TEST("Porous MFP less than bulk MFP");
    double lam_porous = mfp_porous_medium(1.0, 0.1);
    CHECK(lam_porous < 1.0 && lam_porous > 0.0);
}

void test_maxwell_slip(void) {
    TEST("Slip coefficient for TMAC=0.8");
    double Cs = maxwell_slip_coefficient(0.8);
    double expected = (2.0 - 0.8) / 0.8;
    CHECK(fabs(Cs - expected) < EPSILON);
}

int main(void) {
    printf("\n=== Mean Free Path Unit Tests ===\n\n");
    test_mfp_hard_sphere();
    test_mfp_pressure_scaling();
    test_mfp_temperature_scaling();
    test_knudsen_continuum();
    test_knudsen_free_molecular();
    test_knudsen_boundaries();
    test_vacuum_levels();
    test_critical_pressure();
    test_continuum_valid();
    test_mfp_analyze();
    test_electron_mfp();
    test_deposition_throw();
    test_mfp_binary_mixture();
    test_mfp_porous();
    test_maxwell_slip();
    printf("\n=== Results: %d passed, %d failed ===\n\n", passed, failed);
    return (failed > 0) ? 1 : 0;
}
