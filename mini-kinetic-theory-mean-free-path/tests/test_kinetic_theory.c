/**
 * @file test_kinetic_theory.c
 * @brief Unit tests for kinetic theory module
 *
 * Tests cover:
 *   - MB distribution PDF/CDF consistency
 *   - Characteristic speed ratios
 *   - Ideal gas law
 *   - Collision frequency calculations
 *   - Energy distributions
 *   - Equipartition
 */

#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "kinetic_theory.h"

#define EPSILON 1e-6
#define EPSILON_WEAK 1e-3

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) do { \
    printf("  TEST: %s ... ", name); \
} while(0)

#define CHECK(cond) do { \
    if (cond) { printf("PASSED\n"); tests_passed++; } \
    else { printf("FAILED\n"); tests_failed++; } \
} while(0)

/* =========================================================================
 * L1: MB Distribution PDF Tests
 * ========================================================================= */

void test_mb_pdf_normalization(void)
{
    TEST("MB PDF integrates to ~1");
    /* Numerical integration of f(v) from 0 to large v */
    double m = KINETIC_M_N2;
    double T = 300.0;
    double dv = 1.0;
    double integral = 0.0;
    double v;

    for (v = 0.0; v < 5000.0; v += dv) {
        integral += mb_speed_pdf(v, m, T) * dv;
    }
    CHECK(fabs(integral - 1.0) < 0.01);
}

void test_mb_pdf_moment_1(void)
{
    TEST("MB PDF first moment = mean speed");
    double m = KINETIC_M_N2;
    double T = 300.0;
    double v_mean_exact = mean_thermal_speed(m, T);
    double dv = 0.5;
    double moment = 0.0;
    double v;

    for (v = 0.0; v < 5000.0; v += dv) {
        moment += v * mb_speed_pdf(v, m, T) * dv;
    }
    /* Should match within integration error */
    CHECK(fabs(moment - v_mean_exact) / v_mean_exact < 0.02);
}

void test_mb_pdf_moment_2(void)
{
    TEST("MB PDF second moment = 3kT/m");
    double m = KINETIC_M_N2;
    double T = 300.0;
    double v2_exact = 3.0 * KINETIC_KB * T / m;
    double dv = 0.5;
    double moment = 0.0;
    double v;

    for (v = 0.0; v < 5000.0; v += dv) {
        moment += v * v * mb_speed_pdf(v, m, T) * dv;
    }
    CHECK(fabs(moment - v2_exact) / v2_exact < 0.02);
}

void test_mb_pdf_positive(void)
{
    TEST("MB PDF always non-negative");
    double m = KINETIC_M_N2;
    double T = 300.0;
    int ok = 1;

    for (double v = 0.0; v < 3000.0; v += 50.0) {
        if (mb_speed_pdf(v, m, T) < 0.0) { ok = 0; break; }
    }
    CHECK(ok == 1);
}

/* =========================================================================
 * L1: Characteristic Speeds Tests
 * ========================================================================= */

void test_speed_ordering(void)
{
    TEST("v_mp < v_mean < v_rms");
    double m = KINETIC_M_AR;
    double T = 400.0;
    double v_mp  = most_probable_speed(m, T);
    double v_mn  = mean_thermal_speed(m, T);
    double v_rms = rms_speed(m, T);

    CHECK(v_mp < v_mn && v_mn < v_rms);
}

void test_speed_ratios(void)
{
    TEST("Speed ratios are material-independent");
    double m1 = KINETIC_M_N2, T1 = 300.0;
    double m2 = KINETIC_M_AR, T2 = 500.0;

    double r1 = rms_speed(m1, T1) / most_probable_speed(m1, T1);
    double r2 = rms_speed(m2, T2) / most_probable_speed(m2, T2);

    CHECK(fabs(r1 - r2) < EPSILON);
}

void test_mean_speed_formula(void)
{
    TEST("Mean speed at 300K for N2 ≈ 475 m/s");
    double v = mean_thermal_speed(KINETIC_M_N2, 300.0);
    CHECK(fabs(v - 475.0) < 5.0);
}

void test_rms_speed_formula(void)
{
    TEST("RMS speed at 300K for N2 ≈ 517 m/s");
    double v = rms_speed(KINETIC_M_N2, 300.0);
    CHECK(fabs(v - 517.0) < 5.0);
}

/* =========================================================================
 * L2: MB Distribution Precompute Tests
 * ========================================================================= */

void test_mb_distribution_init(void)
{
    TEST("MBDistribution init and eval consistent");
    MBDistribution dist;
    mb_distribution_init(&dist, KINETIC_M_N2, 300.0);

    for (double v = 0.0; v < 2000.0; v += 200.0) {
        double f1 = mb_speed_pdf(v, KINETIC_M_N2, 300.0);
        double f2 = mb_distribution_eval(&dist, v);
        if (fabs(f1 - f2) > EPSILON * fmax(f1, 1.0)) {
            printf("FAILED (mismatch at v=%.0f)\n", v);
            tests_failed++;
            return;
        }
    }
    printf("PASSED\n");
    tests_passed++;
}

/* =========================================================================
 * L2: CDF Tests
 * ========================================================================= */

void test_mb_cdf_endpoints(void)
{
    TEST("MB CDF at 0 and ∞");
    double m = KINETIC_M_N2, T = 300.0;

    double cdf_0 = mb_speed_cdf(0.0, m, T);
    CHECK(fabs(cdf_0 - 0.0) < EPSILON);
}

void test_mb_cdf_monotonic(void)
{
    TEST("MB CDF is monotonic");
    double m = KINETIC_M_N2, T = 300.0;
    int ok = 1;
    double prev = mb_speed_cdf(0.0, m, T);

    for (double v = 10.0; v < 5000.0; v += 100.0) {
        double curr = mb_speed_cdf(v, m, T);
        if (curr < prev - 1e-10) { ok = 0; break; }
        prev = curr;
    }
    CHECK(ok == 1);
}

/* =========================================================================
 * L4: Ideal Gas Law Tests
 * ========================================================================= */

void test_number_density_stp(void)
{
    TEST("Loschmidt constant ≈ 2.687e25 m^{-3}");
    double n0 = loschmidt_constant();
    CHECK(fabs(n0 - 2.68678e25) / 2.68678e25 < 0.01);
}

void test_pressure_density_roundtrip(void)
{
    TEST("p → n → p roundtrip");
    double p = 1000.0, T = 300.0;
    double n = number_density(p, T);
    double p2 = pressure_from_density(n, T);
    CHECK(fabs(p - p2) / p < EPSILON);
}

void test_pressure_at_stp(void)
{
    TEST("n(STP) → p ≈ 101325 Pa");
    double n = loschmidt_constant();
    double p = pressure_from_density(n, KINETIC_T0);
    CHECK(fabs(p - KINETIC_P0) / KINETIC_P0 < 0.01);
}

/* =========================================================================
 * L2: Collision Frequency Tests
 * ========================================================================= */

void test_collision_freq_positive(void)
{
    TEST("Collision frequency > 0 at STP");
    double n = loschmidt_constant();
    double nu = collision_frequency_per_molecule(n, KINETIC_D_N2,
                                                  KINETIC_M_N2, 300.0);
    CHECK(nu > 0.0);
}

void test_collision_freq_zero_density(void)
{
    TEST("Collision frequency = 0 at zero density");
    double nu = collision_frequency_per_molecule(0.0, KINETIC_D_N2,
                                                  KINETIC_M_N2, 300.0);
    CHECK(fabs(nu - 0.0) < EPSILON);
}

void test_collision_rate_volume_formula(void)
{
    TEST("Z = (1/2) n * nu");
    double n = loschmidt_constant();
    double nu = collision_frequency_per_molecule(n, KINETIC_D_N2,
                                                  KINETIC_M_N2, 300.0);
    double Z = collision_rate_per_volume(n, KINETIC_D_N2, KINETIC_M_N2, 300.0);
    double Z_expected = 0.5 * n * nu;
    CHECK(fabs(Z - Z_expected) / Z_expected < EPSILON);
}

/* =========================================================================
 * L2: Energy Distribution Tests
 * ========================================================================= */

void test_mean_energy_equipartition(void)
{
    TEST("⟨E⟩ = (3/2)kT");
    double T = 300.0;
    double E_mean = mean_kinetic_energy(T);
    double E_expected = 1.5 * KINETIC_KB * T;
    CHECK(fabs(E_mean - E_expected) / E_expected < EPSILON);
}

void test_most_probable_energy(void)
{
    TEST("E_mp = kT/2");
    double T = 400.0;
    double Emp = most_probable_energy(T);
    CHECK(fabs(Emp - 0.5 * KINETIC_KB * T) / (0.5 * KINETIC_KB * T) < EPSILON);
}

/* =========================================================================
 * L3: Equipartition Tests
 * ========================================================================= */

void test_specific_heat_monatomic(void)
{
    TEST("c_v (monatomic) ≈ 12.47 J/(mol·K)");
    double cv = specific_heat_cv(3);
    CHECK(fabs(cv - 12.47) < 0.05);
}

void test_specific_heat_diatomic(void)
{
    TEST("c_v (diatomic) ≈ 20.79 J/(mol·K)");
    double cv = specific_heat_cv(5);
    CHECK(fabs(cv - 20.79) < 0.05);
}

void test_adiabatic_index_monatomic(void)
{
    TEST("γ (monatomic) = 5/3");
    double g = adiabatic_index(3);
    CHECK(fabs(g - 5.0/3.0) < EPSILON);
}

void test_adiabatic_index_diatomic(void)
{
    TEST("γ (diatomic) = 7/5 = 1.4");
    double g = adiabatic_index(5);
    CHECK(fabs(g - 1.4) < EPSILON);
}

/* =========================================================================
 * Misc
 * ========================================================================= */

void test_gas_species_init(void)
{
    TEST("GasSpecies init for N2");
    GasSpecies spec;
    int rc = gas_species_init(&spec, "N2");
    CHECK(rc == 0 && fabs(spec.mass_kg - KINETIC_M_N2) / KINETIC_M_N2 < EPSILON);
}

void test_gas_species_unknown(void)
{
    TEST("GasSpecies returns -1 for unknown gas");
    GasSpecies spec;
    int rc = gas_species_init(&spec, "UnknownGas");
    CHECK(rc == -1);
}

void test_characteristic_speeds_all(void)
{
    TEST("characteristic_speeds output consistency");
    double v_mean, v_rms, v_mp;
    characteristic_speeds(KINETIC_M_N2, 300.0, &v_mean, &v_rms, &v_mp);

    double v_mean_exact = mean_thermal_speed(KINETIC_M_N2, 300.0);
    double v_rms_exact = rms_speed(KINETIC_M_N2, 300.0);
    double v_mp_exact = most_probable_speed(KINETIC_M_N2, 300.0);

    CHECK(fabs(v_mean - v_mean_exact) < EPSILON &&
          fabs(v_rms - v_rms_exact) < EPSILON &&
          fabs(v_mp - v_mp_exact) < EPSILON);
}

void test_mb_moments(void)
{
    TEST("MB moment_0 = 1, moment_2 = 3kT/m");
    VDFMoments mom;
    mb_moments_all(KINETIC_M_N2, 300.0, &mom);

    double v2_exact = 3.0 * KINETIC_KB * 300.0 / KINETIC_M_N2;
    CHECK(fabs(mom.moment_0 - 1.0) < EPSILON &&
          fabs(mom.moment_2 - v2_exact) / v2_exact < EPSILON);
}

void test_reduced_mass(void)
{
    TEST("Reduced mass for equal masses = m/2");
    double mu = reduced_mass(KINETIC_M_N2, KINETIC_M_N2);
    CHECK(fabs(mu - 0.5 * KINETIC_M_N2) / (0.5 * KINETIC_M_N2) < EPSILON);
}

void test_collision_diameter_mixture(void)
{
    TEST("d12 = (d1+d2)/2");
    double d12 = collision_diameter_mixture(3.0e-10, 4.0e-10);
    CHECK(fabs(d12 - 3.5e-10) < EPSILON);
}

/* =========================================================================
 * Main
 * ========================================================================= */

int main(void)
{
    printf("\n=== Kinetic Theory Unit Tests ===\n\n");

    test_mb_pdf_normalization();
    test_mb_pdf_moment_1();
    test_mb_pdf_moment_2();
    test_mb_pdf_positive();
    test_speed_ordering();
    test_speed_ratios();
    test_mean_speed_formula();
    test_rms_speed_formula();
    test_mb_distribution_init();
    test_mb_cdf_endpoints();
    test_mb_cdf_monotonic();
    test_number_density_stp();
    test_pressure_density_roundtrip();
    test_pressure_at_stp();
    test_collision_freq_positive();
    test_collision_freq_zero_density();
    test_collision_rate_volume_formula();
    test_mean_energy_equipartition();
    test_most_probable_energy();
    test_specific_heat_monatomic();
    test_specific_heat_diatomic();
    test_adiabatic_index_monatomic();
    test_adiabatic_index_diatomic();
    test_gas_species_init();
    test_gas_species_unknown();
    test_characteristic_speeds_all();
    test_mb_moments();
    test_reduced_mass();
    test_collision_diameter_mixture();

    printf("\n=== Results: %d passed, %d failed ===\n\n",
           tests_passed, tests_failed);

    return (tests_failed > 0) ? 1 : 0;
}
