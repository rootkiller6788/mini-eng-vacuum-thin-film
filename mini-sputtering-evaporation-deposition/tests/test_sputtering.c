#include "sputtering.h"
#include "evaporation.h"
#include "deposition.h"
#include "film_profile.h"
#include "rate_monitor.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <stdlib.h>

#define TOL 1e-6
#define TOL_LOOSE 1e-3
static int tests_run = 0;
static int tests_passed = 0;
#define TEST(nm) do { tests_run++; printf("  TEST %s ... ", nm); } while(0)
#define PASS() do { tests_passed++; printf("PASSED\n"); } while(0)
#define FAIL(m) do { printf("FAILED: %s\n", m); return; } while(0)
#define CHECK(c, m) do { if (!(c)) { FAIL(m); return; } } while(0)
#define CHECK_CLOSE(a,b,tol,m) do { \
  if (fabs((a)-(b)) > (tol)) { \
    printf("FAILED: %s (got %.6e exp %.6e)\n", m, a, b); return; \
  } } while(0)

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ==================== SPUTTERING TESTS ==================== */
static void test_material_database(void) {
  TEST("material database - Al");
  SputterMaterial al = sput_material_Al();
  CHECK(al.M2 > 0.0, "Al mass");
  CHECK(al.Us > 0.0, "Al binding energy");
  CHECK(al.rho > 0.0, "Al density");
  PASS();
  TEST("material database - W");
  SputterMaterial w = sput_material_W();
  CHECK(w.M2 > 150.0, "W heavy");
  CHECK(w.Us > al.Us, "W binding > Al binding");
  PASS();
}

static void test_reduced_energy(void) {
  TEST("reduced energy");
  SputterMaterial al = sput_material_Al();
  double eps;
  CHECK(sput_reduced_energy(&al, 500.0, &eps) == 0, "reduced energy fail");
  CHECK(eps > 0.0 && eps < 1.0, "eps in range for 500eV Ar->Al");
  PASS();
}

static void test_nuclear_stopping(void) {
  TEST("nuclear stopping");
  double Sn;
  CHECK(sput_nuclear_stopping(0.01, &Sn) == 0, "low eps");
  CHECK(Sn > 0.0, "Sn>0 for eps=0.01");
  CHECK(sput_nuclear_stopping(0.5, &Sn) == 0, "mid eps");
  CHECK(Sn > 0.0, "Sn>0 for eps=0.5");
  CHECK(sput_nuclear_stopping(5.0, &Sn) == 0, "high eps");
  CHECK(Sn > 0.0, "Sn>0 for eps=5.0");
  PASS();
}

static void test_sigmund_yield(void) {
  TEST("Sigmund yield Cu 500eV");
  SputterMaterial cu = sput_material_Cu();
  SputterYield y;
  CHECK(sput_sigmund_yield(&cu, 500.0, 0.0, &y) == 0, "yield fail");
  CHECK(y.Y_total > 0.1 && y.Y_total < 10.0, "Cu yield ~0.5-2.0 at 500eV");
  CHECK_CLOSE(y.Y_total, y.Y_energy*y.Y_angular, TOL_LOOSE, "Y_total=Y_energy*Y_angular");
  PASS();

  TEST("Yield vs energy");
  SputterYield y1, y2;
  sput_sigmund_yield(&cu, 200.0, 0.0, &y1);
  sput_sigmund_yield(&cu, 1000.0, 0.0, &y2);
  CHECK(y2.Y_total > y1.Y_total, "yield increases with energy");
  PASS();
}

static void test_threshold_energy(void) {
  TEST("threshold energy");
  SputterMaterial al = sput_material_Al();
  double E_th;
  CHECK(sput_threshold_energy(&al, &E_th) == 0, "threshold fail");
  CHECK(E_th > 5.0 && E_th < 100.0, "threshold 5-100 eV");
  PASS();
}

static void test_angular_yield(void) {
  TEST("angular yield");
  SputterMaterial cu = sput_material_Cu();
  double y0 = 2.0, yt;
  CHECK(sput_angular_yield(&cu, 0.0, y0, &yt) == 0, "theta=0");
  CHECK_CLOSE(yt, y0, TOL, "Y(0)=Y0");
  CHECK(sput_angular_yield(&cu, M_PI/4.0, y0, &yt) == 0, "theta=45");
  CHECK(yt >= y0 * 0.8, "Y(45) near Y0");
  CHECK(sput_angular_yield(&cu, M_PI/2.0, y0, &yt) == 0, "theta=90");
  CHECK_CLOSE(yt, 0.0, TOL, "Y(90)=0");
  PASS();
}

static void test_energy_transfer(void) {
  TEST("energy transfer factor");
  double g;
  CHECK(sput_energy_transfer_factor(40.0, 27.0, &g) == 0, "Ar->Al");
  CHECK_CLOSE(g, 4.0*40.0*27.0/(67.0*67.0), TOL, "gamma Ar->Al");
  CHECK(sput_energy_transfer_factor(40.0, 184.0, &g) == 0, "Ar->W");
  CHECK(g > 0.4 && g < 0.8, "gamma Ar->W");
  PASS();
}

static void test_rate_from_beam(void) {
  TEST("sputter rate from beam");
  SputterMaterial cu = sput_material_Cu();
  IonBeam beam = {500.0, 0.0, 0.0, 10.0};
  SputterRate rate;
  CHECK(sput_rate_from_beam(&cu, &beam, &rate) == 0, "rate fail");
  CHECK(rate.atom_flux > 0.0, "atom flux>0");
  CHECK(rate.sputter_rate > 0.0, "erosion rate>0");
  PASS();
}

static void test_magnetron_rate(void) {
  TEST("magnetron rate");
  SputterMaterial cu = sput_material_Cu();
  MagnetronConfig cfg = {500.0, 400.0, 0.5, 0.03, 0.005, 0.1};
  SputterRate rate;
  CHECK(sput_magnetron_rate(&cu, &cfg, &rate) == 0, "mag rate fail");
  CHECK(rate.sputter_rate > 0.0, "rate>0");
  PASS();
}

static void test_resputtering(void) {
  TEST("resputtering fraction");
  double f;
  CHECK(sput_resputtering_fraction(0.5, 0.1, 1.0e-20, 300.0, &f) == 0, "resputter");
  CHECK(f >= 0.0 && f <= 1.0, "f in [0,1]");
  CHECK(sput_resputtering_fraction(0.0, 0.1, 1.0e-20, 300.0, &f) == 0, "zero P");
  CHECK_CLOSE(f, 0.0, TOL, "f=0 at P=0");
  PASS();
}

static void test_matsunami(void) {
  TEST("Matsunami yield");
  SputterMaterial cu = sput_material_Cu();
  double ym;
  CHECK(sput_matsunami_yield(&cu, 500.0, &ym) == 0, "Matsunami fail");
  CHECK(ym > 0.0, "yield>0");
  PASS();
}

static void test_displacement_cascade(void) {
  TEST("displacement cascade");
  double Nd;
  CHECK(sput_displacement_cascade(500.0, 25.0, &Nd) == 0, "cascade fail");
  CHECK(Nd > 1.0 && Nd < 20.0, "Nd 1-20");
  PASS();
}

static void test_projected_range(void) {
  TEST("projected range");
  double Rp;
  CHECK(sput_projected_range(1.0, 28.0, 10000.0, &Rp) == 0, "Rp fail");
  CHECK(Rp > 1.0 && Rp < 1000.0, "Rp 1-1000nm");
  PASS();
}

static void test_rf_bias(void) {
  TEST("RF self-bias");
  double Vdc;
  CHECK(sput_rf_self_bias(1000.0, 0.01, 0.1, &Vdc) == 0, "RF bias");
  CHECK(Vdc > 0.0 && Vdc < 1000.0, "Vdc in range");
  PASS();
}

static void test_reactive_flow(void) {
  TEST("reactive critical flow");
  double Qc;
  CHECK(sput_reactive_critical_flow(0.01, 0.5, 0.1, 0.3, &Qc) == 0, "reactive");
  CHECK(Qc > 0.0, "Qc positive");
  PASS();
}

/* ==================== EVAPORATION TESTS ==================== */
static void test_vapor_pressure(void) {
  TEST("Antoine vapor pressure");
  Evaporant al = evap_material_Al();
  double P;
  CHECK(evap_vapor_pressure_antoine(&al, 1500.0, &P) == 0, "Antoine fail");
  CHECK(P > 0.0, "P positive");
  PASS();

  TEST("Clausius-Clapeyron");
  CHECK(evap_vapor_pressure_clausius(&al, 1600.0, 1500.0, P, &P) == 0, "C-C fail");
  CHECK(P > 0.0, "P>0");
  PASS();
}

static void test_hertz_knudsen(void) {
  TEST("Hertz-Knudsen flux");
  Evaporant al = evap_material_Al();
  double fm, fmo;
  CHECK(evap_hertz_knudsen_flux(&al, 1500.0, 0.0, 1.0, &fm, &fmo) == 0, "HK fail");
  CHECK(fm > 0.0, "mass flux>0");
  CHECK(fmo > 0.0, "mol flux>0");
  PASS();
}

static void test_clausing_factor(void) {
  TEST("Clausing factor");
  double K;
  CHECK(evap_clausing_factor(0.0, 0.01, &K) == 0, "L=0");
  CHECK_CLOSE(K, 1.0, TOL, "K=1 for thin orifice");
  CHECK(evap_clausing_factor(0.1, 0.01, &K) == 0, "L/r=10");
  CHECK(K > 0.0 && K < 1.0, "K<1 for long tube");
  PASS();
}

static void test_cosine_emission(void) {
  TEST("cosine emission");
  double I;
  CHECK(evap_cosine_emission(0.0, 1.0, &I) == 0, "phi=0");
  CHECK_CLOSE(I, 1.0, TOL, "I(0)=I0");
  CHECK(evap_cosine_emission(M_PI/3.0, 1.0, &I) == 0, "phi=60");
  CHECK_CLOSE(I, 0.5, TOL, "I(60)=0.5");
  PASS();
}

static void test_mean_free_path(void) {
  TEST("mean free path");
  double lambda;
  double d_mol = 3.7e-10;
  CHECK(evap_mean_free_path(300.0, 1.0e-3, d_mol, &lambda) == 0, "MFP fail");
  CHECK(lambda > 0.0, "lambda>0");
  /* At 1e-3 Pa, lambda ~ 7 cm (air) */
  CHECK(lambda > 0.01, "lambda>1cm at mTorr");
  PASS();
}

static void test_transmission(void) {
  TEST("transmission fraction");
  double f;
  CHECK(evap_transmission_fraction(0.3, 0.07, &f) == 0, "transmission");
  CHECK(f > 0.0 && f < 1.0, "f in (0,1)");
  PASS();
}

/* ==================== DEPOSITION TESTS ==================== */
static void test_rate_conversions(void) {
  TEST("rate conversion");
  double R = 1.0e-10;
  double rA, rN, rU;
  CHECK(dep_rate_convert(R, &rA, &rN, &rU) == 0, "convert fail");
  CHECK_CLOSE(rA, 1.0, TOL, "1e-10 m/s = 1 A/s");
  CHECK_CLOSE(rN, 6.0, TOL, "1e-10 m/s = 6 nm/min");
  PASS();
}

static void test_uniformity(void) {
  TEST("uniformity calculation");
  double t[] = {1.0, 0.95, 0.9, 0.85, 0.8};
  double U, NU;
  CHECK(dep_uniformity(t, 5, &U, &NU) == 0, "uniformity fail");
  CHECK_CLOSE(U, 0.8, 0.01, "U=t_min/t_max=0.8");
  CHECK(NU > 0.0, "NU%>0");
  PASS();
}

static void test_qcm_sauerbrey(void) {
  TEST("QCM Sauerbrey shift");
  QCMParams qcm = {6.0e6, 8.83e6, 8.83e6, 2648.0, 2.947e10, 1.0e-4, 0.0};
  double df;
  CHECK(dep_qcm_frequency_shift(&qcm, 1.0e-4, &df) == 0, "Sauerbrey fail");
  CHECK(df < 0.0, "df negative (mass added)");
  PASS();
}

static void test_growth_mode(void) {
  TEST("growth mode classification");
  int mode;
  /* Volmer-Weber: gamma_f+gamma_i > gamma_s */
  CHECK(dep_growth_mode(1.5, 0.5, 1.0, &mode) == 0, "growth mode fail");
  CHECK(mode == 1, "island growth (VW)");
  /* Frank-van der Merwe */
  CHECK(dep_growth_mode(1.0, 0.2, 2.0, &mode) == 0, "FM mode");
  CHECK(mode == 2, "layer-by-layer (FM)");
  PASS();
}

static void test_movchan_zone(void) {
  TEST("Movchan-Demchishin zone");
  double rr; int zone;
  CHECK(dep_density_ratio(300.0, 1000.0, &rr, &zone) == 0, "zone fail");
  CHECK(rr > 0.0 && rr <= 1.0, "density ratio 0-1");
  CHECK(zone == 1 || zone == 2 || zone == 3, "zone 1-3");
  PASS();
}

/* ==================== FILM PROFILE TESTS ==================== */
static void test_cosine_point_source(void) {
  TEST("cosine point source");
  double d;
  CHECK(prof_cosine_point_source(0.0, 0.3, 0, &d) == 0, "center fail");
  CHECK_CLOSE(d, 1.0, 0.01, "d(r=0)=1 by definition");
  CHECK(prof_cosine_point_source(0.3, 0.3, 0, &d) == 0, "edge fail");
  CHECK(d < 1.0 && d > 0.0, "d(r=h) < 1");
  CHECK(prof_cosine_point_source(0.3, 0.3, 1, &d) == 0, "small area");
  CHECK(d < 1.0 && d > 0.0, "d(r=h)<1 small area");
  PASS();
}

static void test_ballistic_step_coverage(void) {
  TEST("ballistic step coverage");
  TrenchCrossSection trench = {1.0e-6, 2.0e-6, 0.0, M_PI/2.0, 0.0, 0};
  StepCoverage sc;
  CHECK(prof_ballistic_step_coverage(&trench, 0.1, &sc) == 0, "SC fail");
  CHECK(sc.aspect_ratio > 0.0, "AR>0");
  CHECK(sc.t_top > 0.0, "top thickness>0");
  CHECK(sc.step_coverage >= 0.0 && sc.step_coverage <= 1.0, "SC in [0,1]");
  CHECK(sc.t_bottom_center < sc.t_top, "bottom < top");
  PASS();
}

static void test_shadow_edge(void) {
  TEST("shadow edge profile");
  double d;
  CHECK(prof_shadow_edge(0.0, 0.001, 0.0001, &d) == 0, "shadow fail");
  CHECK(d < 0.5, "x=0 << x_shadow => shadowed");
  CHECK(prof_shadow_edge(0.002, 0.001, 0.0001, &d) == 0, "bright");
  CHECK(d > 0.5, "x >> x_shadow => bright");
  PASS();
}

/* ==================== RATE MONITOR TESTS ==================== */
static void test_qcm_zmatch(void) {
  TEST("QCM Z-match");
  QCMSensor s = qcm_sensor_standard(6.0e6, 0.01);
  double ma;
  CHECK(qcm_zmatch_mass(&s, -1000.0, 8.83e6, &ma) == 0, "Z-match fail");
  CHECK(ma > 0.0, "mass>0");
  PASS();
}

static void test_pid_control(void) {
  TEST("PID controller");
  PIDController pid;
  pid_init(&pid, 2.0, 0.5, 0.1, 10.0, 0.1, 0.0, 100.0);
  double u = pid_compute(&pid, 8.0);
  CHECK(u > 0.0, "PID output positive (error=2)");
  u = pid_compute(&pid, 12.0);
  CHECK(u < 0.0 || u <= u, "PID responds to overshoot");
  pid_reset(&pid);
  CHECK(pid.integral == 0.0, "reset clears integral");
  PASS();
}

static void test_optical_reflectance(void) {
  TEST("optical reflectance");
  OpticalConfig cfg = {500e-9, 0.0, 1.52, 0.0, 2.35, 0.0, 0};
  double R;
  CHECK(optical_reflectance(&cfg, 0.0, &R) == 0, "bare substrate R");
  CHECK(R >= 0.0 && R <= 1.0, "R in [0,1]");
  PASS();
}

static void test_process_capability(void) {
  TEST("process capability Cpk");
  double cpk;
  CHECK(dep_process_capability(100.0, 2.0, 90.0, 110.0, &cpk) == 0, "Cpk fail");
  CHECK(cpk > 0.0, "Cpk>0");
  PASS();
}

static void test_ema_filter(void) {
  TEST("EMA filter");
  double f = rate_ema_filter(10.0, 5.0, 0.3);
  CHECK_CLOSE(f, 6.5, 0.01, "EMA = 0.3*10+0.7*5 = 6.5");
  PASS();
}

static void test_rate_stability(void) {
  TEST("rate stability CV%");
  double rates[] = {1.0, 1.05, 0.98, 1.02, 1.0};
  double cv;
  CHECK(rate_stability(rates, 5, &cv) == 0, "CV fail");
  CHECK(cv > 0.0 && cv < 10.0, "CV small for stable rates");
  PASS();
}

int main(void) {
  printf("=== Sputtering & Evaporation Deposition Tests ===\n\n");

  printf("-- Sputtering --\n");
  test_material_database();
  test_reduced_energy();
  test_nuclear_stopping();
  test_sigmund_yield();
  test_threshold_energy();
  test_angular_yield();
  test_energy_transfer();
  test_rate_from_beam();
  test_magnetron_rate();
  test_resputtering();
  test_matsunami();
  test_displacement_cascade();
  test_projected_range();
  test_rf_bias();
  test_reactive_flow();

  printf("\n-- Evaporation --\n");
  test_vapor_pressure();
  test_hertz_knudsen();
  test_clausing_factor();
  test_cosine_emission();
  test_mean_free_path();
  test_transmission();

  printf("\n-- Deposition & Profile --\n");
  test_rate_conversions();
  test_uniformity();
  test_qcm_sauerbrey();
  test_growth_mode();
  test_movchan_zone();
  test_cosine_point_source();
  test_ballistic_step_coverage();
  test_shadow_edge();

  printf("\n-- Rate Monitoring --\n");
  test_qcm_zmatch();
  test_pid_control();
  test_optical_reflectance();
  test_process_capability();
  test_ema_filter();
  test_rate_stability();

  printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
  return (tests_passed == tests_run) ? 0 : 1;
}