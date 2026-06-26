#include "deposition.h"
#include "film_profile.h"
#include "rate_monitor.h"
#include "sputtering.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>

#define TOL 1e-6
static int tests_run = 0;
static int tests_passed = 0;
#define TEST(nm) do { tests_run++; printf("  TEST %s ... ", nm); } while(0)
#include "test_macros.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static void test_arrival_rate(void) {
  TEST("arrival rate");
  DepositionParams dp = {0.0, 0.0, 300.0, 0.0, 1e-7, 2700.0, 0.026982, 1.0, 1.0};
  double J;
  CHECK(dep_arrival_rate(&dp, 1.0e-10, &J) == 0, "fail");
  CHECK(J > 0.0, "flux>0");
  PASS();
}

static void test_monolayer_time(void) {
  TEST("monolayer time");
  double tml;
  CHECK(dep_monolayer_time(1.0e15, 1.0e19, &tml) == 0, "fail");
  CHECK(tml > 0.0, "t>0");
  PASS();
}

static void test_effective_rate(void) {
  TEST("effective rate");
  double Re;
  CHECK(dep_effective_rate(1.0, 0.5, &Re) == 0, "fail");
  CHECK_CLOSE(Re, 0.5, TOL, "Re=0.5");
  PASS();
}

static void test_surface_coverage(void) {
  TEST("surface coverage");
  double cov, A_atom = M_PI * 1.5e-10 * 1.5e-10;
  CHECK(dep_surface_coverage(1.0e10, A_atom, 1.0e10, &cov) == 0, "fail");
  CHECK(cov > 0.0 && cov < 1.0, "coverage in (0,1)");
  PASS();
}

static void test_qcm_inverse(void) {
  TEST("QCM inverse Sauerbrey");
  QCMParams qcm = {6.0e6, 8.83e6, 8.83e6, 2648.0, 2.947e10, 1.0e-4, 0.0};
  double ma;
  CHECK(dep_qcm_mass_from_shift(&qcm, -100.0, &ma) == 0, "fail");
  CHECK(ma > 0.0, "mass>0");
  PASS();
}

static void test_qcm_zmatch_thickness(void) {
  TEST("QCM Z-match thickness");
  QCMParams qcm = {6.0e6, 8.83e6, 8.83e6, 2648.0, 2.947e10, 1.0e-4, 0.0};
  double d;
  CHECK(dep_qcm_thickness_z_match(&qcm, -500.0, 2700.0, &d) == 0, "fail");
  CHECK(d > 0.0, "thickness>0");
  PASS();
}

int main(void) {
  printf("=== Deposition Tests ===\n\n");
  printf("-- Deposition --\n");
  test_arrival_rate();
  test_monolayer_time();
  test_effective_rate();
  test_surface_coverage();
  test_qcm_inverse();
  test_qcm_zmatch_thickness();
  printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
  return (tests_passed == tests_run) ? 0 : 1;
}
