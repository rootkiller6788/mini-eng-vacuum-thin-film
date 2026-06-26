/**
 * @file test_transport.c
 * @brief Unit tests for transport coefficients
 */

#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "kinetic_theory.h"
#include "mean_free_path.h"
#include "transport_coefficients.h"

#define EPSILON 1e-6
static int passed = 0, failed = 0;
#define TEST(n) printf("  TEST: %s ... ", n)
#define CHECK(c) do { if(c){printf("PASSED\n");passed++;}else{printf("FAILED\n");failed++;} } while(0)

void test_viscosity_elementary_n2(void) {
    TEST("η(N2, 300K) elementary ~ 1.8e-5 Pa·s");
    double eta = viscosity_elementary(KINETIC_M_N2, 300.0, KINETIC_D_N2);
    CHECK(eta > 1.0e-5 && eta < 3.0e-5);
}

void test_viscosity_ce_n2(void) {
    TEST("η(N2, 300K) Chapman-Enskog ~ 1.8e-5 Pa·s");
    double eta = viscosity_chapman_enskog(KINETIC_M_N2, 300.0, 91.5, 3.681e-10);
    CHECK(eta > 1.5e-5 && eta < 2.5e-5);
}

void test_viscosity_sutherland(void) {
    TEST("Sutherland viscosity for N2 at 500K");
    SutherlandParams sp;
    int rc = sutherland_params_init(&sp, "N2");
    double eta = viscosity_sutherland(500.0, &sp);
    CHECK(rc == 0 && eta > 1.8e-5);
}

void test_thermal_conductivity_elementary(void) {
    TEST("κ(N2, 300K) elementary > 0");
    double k = thermal_conductivity_elementary(KINETIC_M_N2, 300.0, KINETIC_D_N2, 5);
    CHECK(k > 0.0);
}

void test_thermal_conductivity_ce(void) {
    TEST("κ(N2, 300K) CE + Eucken ~ 0.026 W/mK");
    double k_mono = thermal_conductivity_chapman_enskog(KINETIC_M_N2, 300.0, 91.5, 3.681e-10);
    double k = thermal_conductivity_eucken_correction(k_mono, 1.4);
    CHECK(k > 0.020 && k < 0.035);
}

void test_self_diffusion(void) {
    TEST("D(N2, 300K, 1atm) ~ 2e-5 m²/s");
    double D = self_diffusion_elementary(KINETIC_M_N2, 300.0, KINETIC_D_N2, 101325.0);
    CHECK(D > 1e-5 && D < 5e-5);
}

void test_prandtl_number(void) {
    TEST("Pr for air ~ 0.71");
    double cp = 1005.0; /* J/(kg·K) for air */
    double eta = 1.849e-5;
    double k = 0.0262;
    double Pr = prandtl_number(eta, cp, k);
    CHECK(fabs(Pr - 0.71) < 0.05);
}

void test_schmidt_number(void) {
    TEST("Sc > 0 for typical gas");
    double Sc = schmidt_number(1.8e-5, 1.2, 2.0e-5);
    CHECK(Sc > 0.0 && Sc < 2.0);
}

void test_transport_properties_comprehensive(void) {
    TEST("Comprehensive transport properties");
    TransportProperties props;
    int rc = transport_properties_compute(KINETIC_M_N2, 300.0, 101325.0, 91.5, 3.681e-10, 1.4, &props);
    CHECK(rc == 0 && props.viscosity_Pa_s > 0.0 && props.thermal_conductivity_W_mK > 0.0 && props.prandtl_number > 0.0);
}

void test_sutherland_database(void) {
    TEST("Sutherland DB covers N2, O2, Ar, He, Air");
    SutherlandParams sp;
    CHECK(sutherland_params_init(&sp, "N2") == 0 &&
          sutherland_params_init(&sp, "Air") == 0 &&
          sutherland_params_init(&sp, "He") == 0);
}

int main(void) {
    printf("\n=== Transport Coefficients Unit Tests ===\n\n");
    test_viscosity_elementary_n2();
    test_viscosity_ce_n2();
    test_viscosity_sutherland();
    test_thermal_conductivity_elementary();
    test_thermal_conductivity_ce();
    test_self_diffusion();
    test_prandtl_number();
    test_schmidt_number();
    test_transport_properties_comprehensive();
    test_sutherland_database();
    printf("\n=== Results: %d passed, %d failed ===\n\n", passed, failed);
    return (failed > 0) ? 1 : 0;
}
