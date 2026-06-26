/**
 * @file test_stress.c
 * @brief Comprehensive tests for thin film stress and thermal stress modules
 */

#include "thin_film_stress.h"
#include "thermal_stress.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <stdlib.h>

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

/* L1: Stress Data Structures */
static void test_film_stress_init(void)
{
    TEST("film_stress_init");
    FilmStress s;
    film_stress_init(&s);
    CHECK(s.sigma_xx == 0.0, "sigma_xx not zero");
    CHECK(s.sigma_yy == 0.0, "sigma_yy not zero");
    CHECK(s.sigma_eq == 0.0, "sigma_eq not zero");
    CHECK(s.sign == STRESS_ZERO, "sign not zero");
    PASS();
}

static void test_film_stress_from_biaxial(void)
{
    TEST("film_stress_from_biaxial");
    FilmStress s;
    film_stress_from_biaxial(500e6, 500e6, &s);
    CHECK(s.sign == STRESS_TENSILE, "should be tensile");
    CHECK_CLOSE(s.sigma_eq, 500e6, 1e3, "von Mises for equibiaxial = |sigma|");
    film_stress_from_biaxial(-300e6, -300e6, &s);
    CHECK(s.sign == STRESS_COMPRESSIVE, "should be compressive");
    CHECK_CLOSE(s.sigma_eq, 300e6, 1e3, "von Mises for compressive");
    film_stress_from_biaxial(100e6, -100e6, &s);
    CHECK_CLOSE(s.sigma_eq, sqrt(3.0)*100e6, 1e3, "von Mises for pure shear");
    PASS();
}

/* L2: Stoney Equation */
static void test_stoney_si_wafer(void)
{
    TEST("stoney_stress with Si wafer");
    ThinFilm film;
    film.thickness = 1.0e-6;
    film.material.youngs_modulus = 70e9;
    film.material.poisson_ratio = 0.33;
    film.material.cte = 23e-6;
    film.material.yield_strength = 150e6;
    Substrate sub;
    sub.curvature_initial = 0.0;
    sub.curvature_final = 0.01;
    sub.material.youngs_modulus = 130e9;
    sub.material.poisson_ratio = 0.28;
    sub.material.density = 525e-6;
    sub.material.cte = 2.5e-6;
    double sigma;
    CHECK(stoney_stress(&film, &sub, &sigma) == 0, "stoney failed");
    double expected = 130e9 * (525e-6)*(525e-6) / (6.0*0.72*1e-6) * 0.01;
    CHECK_CLOSE(sigma, expected, 5e6, "Stoney stress for Al/Si");
    double sigma_gen, cf;
    CHECK(stoney_generalized(&film, &sub, &sigma_gen, &cf) == 0, "generalized failed");
    CHECK_CLOSE(sigma_gen, sigma, 5e6, "generalized ~ classical for thin film");
    PASS();
}

static void test_wafer_bow_to_curvature(void)
{
    TEST("wafer_bow_to_curvature");
    double curv;
    CHECK(wafer_bow_to_curvature(50e-6, 0.2, &curv) == 0, "bow_to_curv failed");
    CHECK(curv > 0.0, "positive bow -> positive curvature");
    CHECK_CLOSE(curv, 0.01, 0.001, "curvature from bow");
    CHECK(wafer_bow_to_curvature(0.0, 0.2, &curv) == 0, "zero bow");
    CHECK_CLOSE(curv, 0.0, 1e-10, "zero bow -> zero curvature");
    PASS();
}

/* L3: Stress Components */
static void test_von_mises(void)
{
    TEST("von_mises_stress");
    double vm = von_mises_stress(100e6, 0.0, 0.0);
    CHECK_CLOSE(vm, 100e6, 1e3, "uniaxial: von Mises = |sigma|");
    vm = von_mises_stress(100e6, 100e6, 0.0);
    CHECK_CLOSE(vm, 100e6, 1e3, "equibiaxial: von Mises = |sigma|");
    vm = von_mises_stress(100e6, 100e6, 100e6);
    CHECK_CLOSE(vm, 0.0, 1e3, "hydrostatic: von Mises = 0");
    PASS();
}

static void test_biaxial_modulus_func(void)
{
    TEST("biaxial_modulus");
    double M = biaxial_modulus(70e9, 0.33);
    CHECK_CLOSE(M, 104.5e9, 1e8, "biaxial modulus Al");
    M = biaxial_modulus(130e9, 0.34);
    CHECK_CLOSE(M, 197.0e9, 1e8, "biaxial modulus Cu");
    CHECK(biaxial_modulus(70e9, 1.5) < 0.0, "nu>=1.0 invalid");
    CHECK_CLOSE(biaxial_modulus(70e9, 0.49), 137.3e9, 1e8, "biaxial near incompressible");
    PASS();
}

/* L4: Intrinsic Stress */
static void test_grain_coalescence(void)
{
    TEST("intrinsic_stress_grain_coalescence");
    double sigma = intrinsic_stress_grain_coalescence(1.0, 50e-9, 100e9, 0.3);
    double expected = 2.0*1.0/(50e-9*0.7);
    CHECK_CLOSE(sigma, expected, 5e6, "grain coalescence stress");
    CHECK(sigma > 0.0, "should be tensile");
    PASS();
}

static void test_atomic_peening(void)
{
    TEST("intrinsic_stress_atomic_peening");
    double sigma = intrinsic_stress_atomic_peening(0.01, 100.0, 25.0, 410e9, 0.28);
    CHECK(sigma < 0.0, "peening stress should be compressive");
    CHECK(fabs(sigma) < 5e9, "should be < 5 GPa");
    PASS();
}

/* L5: Failure & Yield */
static void test_yield_check(void)
{
    TEST("stress_yield_check");
    FilmMaterial al = {70e9, 0.33, 104.5e9, 26.3e9, 1.2e9, 150e6, 23e-6, 2.7, 900};
    CHECK(stress_yield_check(200e6, &al, 0) == 1, "200 MPa > 150 MPa yield");
    CHECK(stress_yield_check(100e6, &al, 0) == 0, "100 MPa < 150 MPa yield");
    CHECK(stress_yield_check(100e6, NULL, 0) == -1, "null material");
    PASS();
}

static void test_critical_thickness_misfit(void)
{
    TEST("critical_thickness_misfit");
    double h_c = critical_thickness_misfit(0.042, 0.4e-9, 0.28);
    CHECK(h_c > 0.0, "h_c should be positive");
    CHECK(h_c < 1e-6, "h_c should be < 1 um for large misfit");
    PASS();
}

/* L6-L7: Engineering Utilities */
static void test_stress_relaxation(void)
{
    TEST("stress_relaxation");
    /* Low Q and small tau_0 -> rapid relaxation at 500K */
    double sigma = stress_relaxation(500e6, 1e-3, 500.0, 10e3, 1e-9);
    CHECK(sigma < 500e6, "should relax somewhat at high T");
    /* High Q and large tau_0 -> negligible relaxation at 300K */
    sigma = stress_relaxation(500e6, 1.0, 300.0, 500e3, 1e12);
    CHECK_CLOSE(sigma, 500e6, 1e-6, "no relaxation at low T");
    PASS();
}

static void test_coherent_epitaxial(void)
{
    TEST("coherent_epitaxial_stress");
    double sigma = coherent_epitaxial_stress(5.658e-10, 5.431e-10, 130e9, 0.28);
    CHECK(sigma < 0.0, "compressive for larger film lattice");
    CHECK(fabs(sigma) < 10e9, "should be < 10 GPa");
    PASS();
}

static void test_hydrostatic_and_deviatoric(void)
{
    TEST("hydrostatic_stress / deviatoric_stress");
    FilmStress s;
    film_stress_from_biaxial(300e6, 300e6, &s);
    double sig_h = hydrostatic_stress(&s);
    CHECK_CLOSE(sig_h, 200e6, 1e3, "hydrostatic = 200 MPa for equibiaxial 300");
    FilmStress dev;
    CHECK(deviatoric_stress(&s, &dev) == 0, "deviatoric failed");
    CHECK_CLOSE(dev.sigma_hydro, 0.0, 1e-6, "deviatoric hydrostatic = 0");
    PASS();
}

/* Thermal Stress Tests */
static void test_thermal_mismatch(void)
{
    TEST("thermal_mismatch_stress");
    FilmMaterial al_mat = {70e9, 0.33, 104.5e9, 26.3e9, 1.2e9, 150e6, 23e-6, 2.7, 900};
    FilmMaterial si_mat = {130e9, 0.28, 181e9, 31.2e9, 10e9, 2000e6, 2.5e-6, 2.33, 700};
    ThinFilm film = {1e-6, 0, 0, 0, al_mat};
    Substrate sub = {130e9, 0.28, 0, 0, si_mat};
    ThermalStressResult result;
    CHECK(thermal_mismatch_stress(&film, &sub, 573.0, 298.0, &result) == 0, "failed");
    /* Al CTE > Si CTE, cooling from 300C: film wants to shrink more -> tensile */
    CHECK(result.sigma_thermal > 0.0, "Al on Si cooling -> tensile stress");
    CHECK(fabs(result.sigma_thermal) > 100e6, "should be > 100 MPa");
    CHECK_CLOSE(result.cte_mismatch, 20.5e-6, 1e-6, "CTE mismatch");
    PASS();
}

static void test_thermal_cycling(void)
{
    TEST("thermal_cycling_stress_range");
    FilmMaterial al = {70e9, 0.33, 104.5e9, 26.3e9, 1.2e9, 150e6, 23e-6, 2.7, 900};
    FilmMaterial si = {130e9, 0.28, 181e9, 31.2e9, 10e9, 2000e6, 2.5e-6, 2.33, 700};
    double stress_range, strain_range;
    CHECK(thermal_cycling_stress_range(233.0, 398.0, &al, &si, &stress_range, &strain_range) == 0, "failed");
    CHECK(stress_range > 0.0, "stress range positive");
    CHECK(strain_range > 0.0, "strain range positive");
    PASS();
}

int main(void)
{
    printf("=== Thin Film Stress Tests ===\n\n");
    test_film_stress_init();
    test_film_stress_from_biaxial();
    test_stoney_si_wafer();
    test_wafer_bow_to_curvature();
    test_von_mises();
    test_biaxial_modulus_func();
    test_grain_coalescence();
    test_atomic_peening();
    test_yield_check();
    test_critical_thickness_misfit();
    test_stress_relaxation();
    test_coherent_epitaxial();
    test_hydrostatic_and_deviatoric();
    test_thermal_mismatch();
    test_thermal_cycling();
    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
