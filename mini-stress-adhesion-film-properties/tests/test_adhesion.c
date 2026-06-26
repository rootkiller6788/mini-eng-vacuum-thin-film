/**
 * @file test_adhesion.c
 * @brief Tests for adhesion mechanics and interface fracture modules
 */

#include "adhesion_mechanics.h"
#include "interface_fracture.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>

#ifndef M_PI
#define M_PI    3.14159265358979323846
#endif
#ifndef M_PI_4
#define M_PI_4  0.78539816339744830962
#endif

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { tests_run++; printf("  TEST %s ... ", name); } while(0)
#define PASS() do { tests_passed++; printf("PASSED\n"); } while(0)
#define FAIL(msg) do { printf("FAILED: %s\n", msg); } while(0)
#define CHECK(cond, msg) do { if (!(cond)) { FAIL(msg); return; } } while(0)
#define CHECK_CLOSE(a, b, tol, msg) \
    do { if (fabs((a)-(b)) > (tol)) { \
        printf("FAILED: %s (got %.6e, expected %.6e)\n", msg, a, b); return; \
    } } while(0)

static void test_work_of_adhesion(void)
{
    TEST("work_of_adhesion_dupre");
    double W = work_of_adhesion_dupre(1.0, 2.0, 0.5);
    CHECK_CLOSE(W, 2.5, 1e-10, "W_ad = 1+2-0.5 = 2.5");
    PASS();
}

static void test_interface_energy_contact_angle(void)
{
    TEST("interface_energy_from_contact_angle");
    double gamma_fs = interface_energy_from_contact_angle(2.0, 1.0, 1.0472);
    CHECK_CLOSE(gamma_fs, 1.5, 0.1, "gamma_fs = 2.0 - 1.0*cos(60deg) = 1.5");
    PASS();
}

static void test_energy_release_rate(void)
{
    TEST("energy_release_rate_from_K");
    double E_eff = 100e9;
    double G = energy_release_rate_from_K(1e6, 0.5e6, E_eff);
    double expected = (1e12 + 0.25e12) / 100e9;
    CHECK_CLOSE(G, expected, 1e-6, "G = (K_I^2 + K_II^2)/E_eff");
    PASS();
}

static void test_mode_mixity(void)
{
    TEST("mode_mixity_phase_angle");
    double psi = mode_mixity_phase_angle(1e6, 0.0);
    CHECK_CLOSE(psi, 0.0, 1e-10, "pure mode I -> psi = 0");
    psi = mode_mixity_phase_angle(1e6, 1e6);
    CHECK_CLOSE(psi, M_PI_4, 1e-6, "equal K_I,K_II -> psi = 45 deg");
    PASS();
}

static void test_buckle_stress(void)
{
    TEST("critical_buckle_stress");
    double sig_c = critical_buckle_stress(70e9, 0.33, 1e-6, 10e-6);
    CHECK(sig_c > 0.0, "buckle stress positive");
    CHECK(sig_c < 10e9, "buckle stress < 10 GPa");
    PASS();
}

static void test_adhesion_from_peel(void)
{
    TEST("adhesion_from_peel");
    double G = adhesion_from_peel(100.0, 1.5708);
    CHECK_CLOSE(G, 100.0, 0.01, "90 deg peel: G = F");
    G = adhesion_from_peel(50.0, M_PI);
    CHECK_CLOSE(G, 100.0, 1e-6, "180 deg peel: G = 2F");
    PASS();
}

static void test_four_point_bend(void)
{
    TEST("adhesion_four_point_bend");
    FourPointBendResult result = {50.0, 0.02, 0.04, 0.005, 0.002, 0.01, 0, 0};
    CHECK(adhesion_four_point_bend(&result, 70e9, 0.25) == 0, "4PB failed");
    CHECK(result.adhesion_energy > 0.0, "G > 0");
    CHECK(result.phase_angle > 0.0, "phase angle > 0");
    PASS();
}

static void test_delamination_risk(void)
{
    TEST("delamination_risk");
    /* G = 0.5*sigma^2*t/E = 0.5*(500e6)^2*1e-6/70e9 = 1.79 J/m^2 < 10 -> safe */
    int risk = delamination_risk(500e6, 1e-6, 70e9, 0.33, 10.0);
    CHECK(risk == 0, "500 MPa safe at Gamma=10 J/m2");
    /* G = 0.5*(2e9)^2*1e-6/70e9 = 28.6 J/m^2 > 5 -> delamination */
    risk = delamination_risk(2e9, 1e-6, 70e9, 0.33, 5.0);
    CHECK(risk == 1, "2 GPa should delaminate at Gamma=5 J/m2");
    PASS();
}

static void test_adhesion_degradation(void)
{
    TEST("adhesion_degradation");
    double Gamma = adhesion_degradation(10.0, 1000.0, 500.0);
    double expected = 10.0 * exp(-1000.0/500.0);
    CHECK_CLOSE(Gamma, expected, 1e-10, "exponential decay");
    PASS();
}

static void test_driving_force(void)
{
    TEST("residual_stress_driving_force");
    double G = residual_stress_driving_force(400e6, 1e-6, 70e9, 0.33);
    double expected = 0.5 * 400e6*400e6 * 1e-6 / 70e9;
    CHECK_CLOSE(G, expected, 1e-3, "G = 0.5*sigma^2*t_f/E_f");
    CHECK(G > 0.0, "G should be positive");
    PASS();
}

static void test_mode_adjusted_toughness(void)
{
    TEST("mode_adjusted_toughness");
    double Gamma = mode_adjusted_toughness(10.0, 0.5, 0.3);
    CHECK(Gamma > 10.0, "mode-adjusted > pure mode I toughness");
    PASS();
}

static void test_dundurs(void)
{
    TEST("dundurs_parameters");
    double alpha, beta;
    CHECK(dundurs_parameters(26e9, 0.33, 50e9, 0.28, &alpha, &beta, 1) == 0, "failed");
    CHECK(alpha > -1.0 && alpha < 1.0, "alpha in [-1,1]");
    CHECK(beta > -1.0 && beta < 1.0, "beta in [-1,1]");
    PASS();
}

static void test_multi_level_risk(void)
{
    TEST("multi_level_delamination_risk");
    int level; double margin;
    CHECK(multi_level_delamination_risk(100e6, 1e-6, 70e9, 0.33, 130e9, 0.28, 20.0, &level, &margin) == 0, "failed");
    CHECK(level >= 0 && level <= 3, "valid risk level");
    PASS();
}

int main(void)
{
    printf("=== Thin Film Adhesion Tests ===\n\n");
    test_work_of_adhesion();
    test_interface_energy_contact_angle();
    test_energy_release_rate();
    test_mode_mixity();
    test_buckle_stress();
    test_adhesion_from_peel();
    test_four_point_bend();
    test_delamination_risk();
    test_adhesion_degradation();
    test_driving_force();
    test_mode_adjusted_toughness();
    test_dundurs();
    test_multi_level_risk();
    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
