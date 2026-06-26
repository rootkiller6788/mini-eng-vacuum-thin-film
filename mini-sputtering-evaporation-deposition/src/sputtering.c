/**
 * @file sputtering.c
 * @brief Physical Sputtering Theory Implementation
 *
 * Implements Sigmund linear cascade theory, Matsunami yield formula,
 * magnetron sputtering rate estimation, and related physical models.
 *
 * Each function implements an independent knowledge point from:
 *   - Sigmund (1969) Phys. Rev. 184, 383
 *   - Matsunami et al. (1984) Atomic Data and Nuclear Data Tables 31, 1
 *   - Yamamura & Tawara (1996) Atomic Data and Nuclear Data Tables 62, 149
 *   - Ohring (2002) Materials Science of Thin Films
 */

#include "sputtering.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * L1: Material Database -- Common Sputter Targets
 * ===========================================================================*/

SputterMaterial sput_material_Al(void)
{
    SputterMaterial m;
    m.Z1 = 18.0;        /* Ar+ ion */
    m.M1 = 39.948;      /* Ar mass [amu] */
    m.Z2 = 13.0;        /* Al */
    m.M2 = 26.982;      /* Al mass [amu] */
    m.Us = 3.39;        /* Sublimation energy [eV] */
    m.rho = 6.022e28;   /* Atom density [atoms/m^3] */
    m.E_th = 13.0;      /* Sputter threshold for Ar->Al [eV] (Yamamura) */
    m.molar_mass = 0.026982; /* kg/mol */
    return m;
}

SputterMaterial sput_material_Cu(void)
{
    SputterMaterial m;
    m.Z1 = 18.0;
    m.M1 = 39.948;
    m.Z2 = 29.0;
    m.M2 = 63.546;
    m.Us = 3.49;
    m.rho = 8.45e28;
    m.E_th = 17.0;
    m.molar_mass = 0.063546;
    return m;
}

SputterMaterial sput_material_Ti(void)
{
    SputterMaterial m;
    m.Z1 = 18.0;
    m.M1 = 39.948;
    m.Z2 = 22.0;
    m.M2 = 47.867;
    m.Us = 4.85;
    m.rho = 5.66e28;
    m.E_th = 20.0;
    m.molar_mass = 0.047867;
    return m;
}

SputterMaterial sput_material_W(void)
{
    SputterMaterial m;
    m.Z1 = 18.0;
    m.M1 = 39.948;
    m.Z2 = 74.0;
    m.M2 = 183.84;
    m.Us = 8.90;
    m.rho = 6.31e28;
    m.E_th = 33.0;
    m.molar_mass = 0.18384;
    return m;
}

SputterMaterial sput_material_SiO2(void)
{
    SputterMaterial m;
    m.Z1 = 18.0;
    m.M1 = 39.948;
    m.Z2 = 14.0;        /* Effective Z for SiO2 (Si-dominated) */
    m.M2 = 60.084;      /* SiO2 formula mass */
    m.Us = 4.5;         /* Average binding energy */
    m.rho = 6.92e28;    /* ~2.2e22 molecules/cm^3 * 3.14 atoms/molecule? No, use 6.92e28 total atoms */
    m.E_th = 18.0;
    m.molar_mass = 0.060084;
    return m;
}

SputterMaterial sput_material_Si(void)
{
    SputterMaterial m;
    m.Z1 = 18.0;
    m.M1 = 39.948;
    m.Z2 = 14.0;
    m.M2 = 28.086;
    m.Us = 4.63;
    m.rho = 4.99e28;
    m.E_th = 20.0;
    m.molar_mass = 0.028086;
    return m;
}

/* ============================================================================
 * L2: Sigmund Theory — Reduced Energy, Nuclear Stopping, Yield
 * ===========================================================================*/

/**
 * Lindhard screening length:
 *   a_L = 0.8853 * a_0 / (Z1^(2/3) + Z2^(2/3))^(1/2)
 *   a_0 = 0.529177 Angstrom (Bohr radius)
 */
static double lindhard_screening_length(double Z1, double Z2)
{
    double a0 = SPUT_A0;
    double denom = pow(Z1, 2.0/3.0) + pow(Z2, 2.0/3.0);
    return 0.8853 * a0 / sqrt(denom);
}

int sput_reduced_energy(const SputterMaterial *mat, double E, double *eps_out)
{
    if (mat == NULL || eps_out == NULL) return -1;
    if (E <= 0.0 || mat->Z1 <= 0.0 || mat->Z2 <= 0.0) return -1;
    if (mat->M1 <= 0.0 || mat->M2 <= 0.0) return -1;

    double a_L = lindhard_screening_length(mat->Z1, mat->Z2);
    double e2 = SPUT_E_CHARGE * SPUT_E_CHARGE; /* e^2 */
    double four_pi_eps0 = 4.0 * M_PI * SPUT_E0;

    /* epsilon = (a_L * M2 * E) / (Z1 * Z2 * e^2 / (4*pi*eps0) * (M1 + M2)) */
    double numerator = a_L * mat->M2 * SPUT_M_AMU * E * SPUT_E_CHARGE;
    double denominator = mat->Z1 * mat->Z2 * e2 / four_pi_eps0
                        * (mat->M1 + mat->M2) * SPUT_M_AMU;

    if (denominator <= 0.0) return -1;
    *eps_out = numerator / denominator;
    return 0;
}

int sput_nuclear_stopping(double eps, double *Sn_out)
{
    if (Sn_out == NULL) return -1;
    if (eps <= 0.0) {
        *Sn_out = 0.0;
        return 0;
    }

    /* ZBL universal nuclear stopping (Ziegler-Biersack-Littmark 1985):
     * S_n(eps) = ln(1 + 1.1383*eps) /
     *            (2 * (eps + 0.01321*eps^0.21226 + 0.19593*eps^0.5))
     *
     * This is the reduced nuclear stopping cross-section.
     * To convert to dimensional: S_n [eV*m^2] = S_n_red * pi*a_L^2 * gamma
     * where gamma is the energy transfer factor.
     */
    double num = log(1.0 + 1.1383 * eps);
    double denom = 2.0 * (eps + 0.01321 * pow(eps, 0.21226)
                         + 0.19593 * sqrt(eps));

    if (denom <= 0.0) return -1;
    *Sn_out = num / denom;
    return 0;
}

int sput_sigmund_yield(const SputterMaterial *mat, double E, double theta,
                        SputterYield *yield)
{
    if (mat == NULL || yield == NULL) return -1;
    if (E <= 0.0 || mat->Us <= 0.0) return -1;

    memset(yield, 0, sizeof(SputterYield));

    /* Compute reduced energy */
    double eps;
    if (sput_reduced_energy(mat, E, &eps) != 0) return -1;
    yield->E_reduced = eps;

    /* Nuclear stopping */
    double Sn;
    if (sput_nuclear_stopping(eps, &Sn) != 0) return -1;
    yield->nuclear_stop = Sn;

    /* Alpha: energy transfer efficiency factor (Sigmund)
     * For M2/M1 >= 0.5: alpha = 0.15 + 0.13*(M2/M1)
     * For M2/M1 < 0.5:  alpha = 0.2 * sqrt(M2/M1)
     *
     * Note: this is the energy-independent alpha. A more complete
     * treatment would make alpha a function of epsilon.
     */
    double M_ratio = mat->M2 / mat->M1;
    double alpha;
    /* Yamamura correction: alpha for mass ratios */
    if (M_ratio >= 0.5) {
        alpha = 0.10 + 0.15 * (M_ratio - 0.5) + 0.05 * M_ratio;
        if (alpha > 0.5) alpha = 0.5;
    } else {
        alpha = 0.20 * sqrt(M_ratio);
    }
    yield->alpha_energy = alpha;

    /* Sigmund yield formula with dimensional nuclear stopping:
     *
     * S_n_dim [eV*Angstrom^2] = Sn_red * pi * a_L^2 * gamma * K_L
     * where K_L = Z1*Z2*e^2 / (4*pi*eps0*a_L) converts to energy*distance
     *
     * Simplified: scale dimensionless Sn by conversion factor.
     * For keV Ar+ on most metals, conversion ~ 100-1000 eV*Angstrom^2.
     *
     * Y = 0.042 * alpha * S_n_dim / Us  [atoms/ion]
     *   with S_n_dim in [eV*Angstrom^2] and Us in [eV]
     *
     * Using reduced Sn: multiply by dimensional factor
     *   D_factor = pi * a_L^2 * gamma * Z1*Z2*e^2/(4*pi*eps0*a_L)
     *            = pi * a_L * gamma * Z1*Z2*e^2/(4*pi*eps0)
     *
     * For Ar->Cu at 500 eV: D_factor ~ 300-500 eV*Angstrom^2
     */
    double a_L = lindhard_screening_length(mat->Z1, mat->Z2);
    double e2_over_4pieps0 = SPUT_E_CHARGE * SPUT_E_CHARGE
                            / (4.0 * M_PI * SPUT_E0);
    double gamma = 0.0;
    sput_energy_transfer_factor(mat->M1, mat->M2, &gamma);
    double D_factor = M_PI * a_L * gamma * mat->Z1 * mat->Z2
                     * e2_over_4pieps0 / SPUT_E_CHARGE * 1.0e20;
    /* 1.0e20 converts m^2 to Angstrom^2 */
    double Sn_dim = Sn * D_factor;
    double Y0 = 0.042 * alpha * Sn_dim / mat->Us;
    yield->Y_energy = Y0;

    /* Angular correction (Yamamura):
     * Y(theta)/Y(0) = (cos theta)^(-f) * exp(f * (1 - 1/cos(theta)))
     * where f ~ 1 for heavy ions, f ~ 2 for light ions.
     *
     * For theta close to normal, use simplified form:
     * f = sqrt(Us/E) * M2/M1  (empirical)
     */
    double f = sqrt(mat->Us / E) * (mat->M2 / mat->M1);
    if (f < 0.5) f = 0.5;
    if (f > 4.0) f = 4.0;

    if (theta <= 0.0 || fabs(cos(theta)) < 1e-10) {
        yield->Y_angular = 1.0;
        yield->Y_total = Y0;
    } else {
        double c = cos(theta);
        double ang_factor = pow(c, -f) * exp(f * (1.0 - 1.0/c));
        /* Cap at reasonable maximum to avoid blow-up near grazing incidence */
        if (ang_factor > 100.0) ang_factor = 100.0;
        yield->Y_angular = ang_factor;
        yield->Y_total = Y0 * ang_factor;
    }

    return 0;
}

/* ============================================================================
 * L3: Engineering Quantities — Rate, Threshold, Angular Yields
 * ===========================================================================*/

int sput_threshold_energy(const SputterMaterial *mat, double *E_th_out)
{
    if (mat == NULL || E_th_out == NULL) return -1;
    if (mat->M1 <= 0.0 || mat->M2 <= 0.0 || mat->Us <= 0.0) return -1;

    double M_ratio = mat->M1 / mat->M2;
    double gamma;
    if (sput_energy_transfer_factor(mat->M1, mat->M2, &gamma) != 0) return -1;

    /* Threshold energy models:
     * For light ions (M1/M2 < 0.3): E_th = Us / (gamma*(1-gamma))
     * For heavy ions (M1/M2 >= 0.3): E_th = 8 * Us * (M1/M2)^(1/3)
     *
     * Also: Bohdansky formula (1984):
     *   E_th = Us/gamma/(1-gamma)  for M1 < M2
     *   E_th = 8*Us*(M1/M2)^(2/5)  for M1 > M2
     */
    if (M_ratio < 0.3) {
        /* Light ion on heavy target, single-knock-on regime */
        double denom = gamma * (1.0 - gamma);
        if (denom <= 0.0) return -1;
        *E_th_out = mat->Us / denom;
    } else {
        /* Heavy ion or comparable mass — Bohdansky form */
        double exponent = (M_ratio >= 1.0) ? 0.4 : 0.3333;
        *E_th_out = 8.0 * mat->Us * pow(M_ratio, exponent);
    }

    return 0;
}

int sput_angular_yield(const SputterMaterial *mat, double theta,
                        double Y0, double *Y_theta_out)
{
    if (mat == NULL || Y_theta_out == NULL) return -1;
    if (Y0 < 0.0) return -1;

    if (theta <= 0.0) {
        *Y_theta_out = Y0;
        return 0;
    }

    /* Restrict to physically meaningful range [0, pi/2) */
    if (theta >= M_PI / 2.0) {
        *Y_theta_out = 0.0; /* Grazing incidence — no penetration */
        return 0;
    }

    /* Yamamura angular dependence:
     * Y(theta) = Y0 * cos(theta)^(-f) * exp(f*(1 - 1/cos(theta)))
     *
     * f parameter from Yamamura (1996):
     * f = f_s * (1 + k * (1 - cos(theta)^2))
     * where f_s = Us^(1/2) and k is an empirical parameter
     */
    double c = cos(theta);
    if (c <= 1e-10) {
        *Y_theta_out = Y0 * 100.0; /* large enhancement near grazing */
        return 0;
    }

    double f_s = sqrt(mat->Us);
    double k = 0.05;  /* empirical constant for keV energies */
    double f = f_s * (1.0 + k * (1.0 - c * c));

    /* Bound f to reasonable range */
    if (f < 0.5) f = 0.5;
    if (f > 5.0) f = 5.0;

    double ang_factor = pow(c, -f) * exp(f * (1.0 - 1.0/c));

    /* Physical plausibility cap */
    if (ang_factor > 1000.0) ang_factor = 1000.0;

    *Y_theta_out = Y0 * ang_factor;
    return 0;
}

int sput_energy_transfer_factor(double M1, double M2, double *gamma_out)
{
    if (gamma_out == NULL) return -1;
    if (M1 <= 0.0 || M2 <= 0.0) return -1;

    *gamma_out = 4.0 * M1 * M2 / ((M1 + M2) * (M1 + M2));
    return 0;
}

int sput_rate_from_beam(const SputterMaterial *mat, const IonBeam *beam,
                         SputterRate *rate)
{
    if (mat == NULL || beam == NULL || rate == NULL) return -1;
    if (beam->energy <= 0.0 || beam->current_density <= 0.0) return -1;

    memset(rate, 0, sizeof(SputterRate));

    /* Compute sputtering yield at this energy and angle */
    SputterYield yield;
    if (sput_sigmund_yield(mat, beam->energy, beam->theta, &yield) != 0) {
        return -1;
    }

    /* Ion flux from current density: J_ion = J / e  [ions/(m^2*s)] */
    double e = SPUT_E_CHARGE;
    double ion_flux = beam->current_density / e;

    /* Sputtered atom flux: Phi = J_ion * Y  [atoms/(m^2*s)] */
    rate->atom_flux = ion_flux * yield.Y_total;

    /* Sputter erosion rate: R = Phi / rho  [m/s] */
    if (mat->rho > 0.0) {
        rate->sputter_rate = rate->atom_flux / mat->rho;
    }

    /* Estimate deposition rate at distant substrate (simple geometric):
     * For target-substrate distance d, substrate sees fraction:
     *   ~ 1 / (pi * d^2) for point-source-like emission
     * This is a rough estimate; use deposition module for accurate profiles.
     */
    rate->power_density = beam->energy * SPUT_E_CHARGE * ion_flux;

    /* Yield rate per unit power: Y * J / (E * J) = Y / E  [atoms/J] */
    if (beam->energy > 0.0) {
        rate->target_yield_rate = yield.Y_total / (beam->energy * e);
    }

    return 0;
}

int sput_preferential_ratio(double Y_A, double Y_B, double C_A_bulk,
                             double C_A_surf, double *ratio_out)
{
    if (ratio_out == NULL) return -1;
    if (Y_A <= 0.0 || Y_B <= 0.0) return -1;
    if (C_A_bulk < 0.0 || C_A_bulk > 1.0) return -1;
    if (C_A_surf < 0.0 || C_A_surf > 1.0) return -1;

    /* At steady state, surface composition adjusts to conserve mass:
     * C_A_s / C_B_s = C_A_b / C_B_b * Y_B / Y_A
     *
     * This gives the surface enrichment of the lower-yield component.
     *
     * The sputtered flux ratio (A/B) is:
     *   ratio = (Y_A * C_A_s) / (Y_B * (1 - C_A_s))
     */
    double C_B_surf = 1.0 - C_A_surf;
    if (C_B_surf <= 0.0) {
        *ratio_out = INFINITY;
        return 0;
    }

    *ratio_out = (Y_A * C_A_surf) / (Y_B * C_B_surf);
    return 0;
}

int sput_dc_power(double voltage, double current_density,
                   double area, double *power_out)
{
    if (power_out == NULL) return -1;
    if (voltage <= 0.0 || current_density < 0.0 || area <= 0.0) return -1;

    /* P = V * I = V * J * A  [W] */
    double current = current_density * area;
    *power_out = voltage * current;
    return 0;
}

int sput_magnetron_rate(const SputterMaterial *mat, const MagnetronConfig *cfg,
                         SputterRate *rate)
{
    if (mat == NULL || cfg == NULL || rate == NULL) return -1;
    if (cfg->power <= 0.0 || cfg->voltage <= 0.0 || cfg->erosion_area <= 0.0) {
        return -1;
    }

    memset(rate, 0, sizeof(SputterRate));

    /* Current from power and voltage: I = P / V */
    double current = cfg->power / cfg->voltage;
    double J = current / cfg->erosion_area;

    /* Ion energy at target: approximately e * V_dc for DC
     * For RF: approximately 0.3 * e * V_pp */
    double ion_energy = cfg->voltage * 0.8; /* average ion energy ~0.8*V_target */

    IonBeam beam;
    beam.energy = ion_energy;
    beam.theta = 0.0;     /* normal incidence approximation */
    beam.current_density = J;
    beam.flux = J / SPUT_E_CHARGE;

    if (sput_rate_from_beam(mat, &beam, rate) != 0) return -1;

    /* Geometric factor for deposition rate at substrate:
     * For a planar magnetron, the target is a circular ring (racetrack).
     * Approximate as a ring source of radius R at distance d:
     *   d_rate = sputter_rate * (R_target^2) / (R_target^2 + d^2)
     *
     * More precisely, for substrate directly facing target:
     *   d_rate ~ sputter_rate * area_erosion / (pi * d^2) * cos^n_theta
     */
    double d = cfg->target_substrate_dist;
    if (d > 0.0) {
        /* Assume cosine-like emission from target */
        double geom_factor = cfg->erosion_area / (M_PI * d * d);
        rate->deposition_rate = rate->sputter_rate * geom_factor;
    }

    rate->power_density = cfg->power / cfg->erosion_area;

    return 0;
}

/* ============================================================================
 * L4-L5: Extended Models — Matsunami, Resputtering, Cascade
 * ===========================================================================*/

int sput_target_utilization(const ErosionProfile *profile,
                             double thickness, double *util_out)
{
    if (profile == NULL || util_out == NULL) return -1;
    if (profile->n_points < 2 || thickness <= 0.0) return -1;
    if (profile->radius == NULL || profile->depth == NULL) return -1;

    /* Integrate eroded volume using trapezoidal rule.
     * For a circular target, eroded volume = integral(2*pi*r * depth(r) * dr)
     */
    double eroded_vol = 0.0;
    for (size_t i = 1; i < profile->n_points; i++) {
        double dr = profile->radius[i] - profile->radius[i-1];
        if (dr < 0.0) dr = -dr; /* handle unsorted input */
        double r_mid = 0.5 * (profile->radius[i] + profile->radius[i-1]);
        double d_mid = 0.5 * (profile->depth[i] + profile->depth[i-1]);
        eroded_vol += 2.0 * M_PI * r_mid * d_mid * dr;
    }

    /* Total target volume: pi * R_max^2 * thickness */
    double R_max = profile->radius[profile->n_points - 1];
    if (profile->radius[0] > R_max) R_max = profile->radius[0];
    double total_vol = M_PI * R_max * R_max * thickness;

    if (total_vol <= 0.0) return -1;

    *util_out = eroded_vol / total_vol;
    if (*util_out > 1.0) *util_out = 1.0;
    if (*util_out < 0.0) *util_out = 0.0;

    return 0;
}

int sput_resputtering_fraction(double pressure, double distance,
                                double sigma_i, double T_gas,
                                double *f_resput_out)
{
    if (f_resput_out == NULL) return -1;
    if (pressure < 0.0 || distance <= 0.0 || T_gas <= 0.0) return -1;

    if (sigma_i <= 0.0 || pressure <= 0.0) {
        *f_resput_out = 0.0;
        return 0;
    }

    /* Number density of gas: n = P / (kB * T) */
    double n_gas = pressure / (SPUT_KB * T_gas);

    /* Mean number of collisions: N_coll = n_gas * sigma_i * distance */
    double N_coll = n_gas * sigma_i * distance;

    /* Probability of at least one ionizing collision:
     * P = 1 - exp(-N_coll) */
    double P_ionize = 1.0 - exp(-N_coll);

    /* Fraction resputtered = fraction ionized * probability of
     * being accelerated back to target.
     *
     * f_resput = P_ionize * f_return
     * f_return ~ 0.3-0.5 for typical magnetron geometries
     */
    double f_return = 0.4; /* approximate */
    *f_resput_out = P_ionize * f_return;

    return 0;
}

int sput_matsunami_yield(const SputterMaterial *mat, double E,
                          double *Y_mat)
{
    if (mat == NULL || Y_mat == NULL) return -1;
    if (E <= 0.0 || mat->Us <= 0.0) return -1;

    /* Matsunami et al. (1984) empirical formula:
     * Y(E) = 0.042 * alpha * Q(Z1,Z2) * S_n(eps) /
     *        (Us * (1 + Gamma * k_e * eps^(0.3)) * (1 - sqrt(E_th/E))^s)
     *
     * Simplified form here:
     * Y(E) = 0.042 * alpha * Sn(eps) * Q / (Us * (1 + 0.35*Us*eps^(-0.58)))
     */

    double eps;
    if (sput_reduced_energy(mat, E, &eps) != 0) return -1;

    double Sn;
    if (sput_nuclear_stopping(eps, &Sn) != 0) return -1;

    double M_ratio = mat->M2 / mat->M1;
    double alpha;
    /* Yamamura correction: alpha for mass ratios */
    if (M_ratio >= 0.5) {
        alpha = 0.10 + 0.15 * (M_ratio - 0.5) + 0.05 * M_ratio;
        if (alpha > 0.5) alpha = 0.5;
    } else {
        alpha = 0.20 * sqrt(M_ratio);
    }

    /* Q factor (empirical, Z-dependent)
     * Approximation from Yamamura & Tawara: Q ~ 1.0 for most combinations */
    double Q = 1.0;

    /* Threshold cutoff factor */
    double E_th;
    if (sput_threshold_energy(mat, &E_th) != 0) E_th = mat->E_th;

    double threshold_factor = 1.0;
    if (E > E_th) {
        double s = 2.5;  /* empirical exponent */
        threshold_factor = pow(1.0 - sqrt(E_th / E), s);
    } else {
        *Y_mat = 0.0;
        return 0;
    }

    /* Matsunami denominator correction */
    double correction = 1.0 + 0.35 * mat->Us * pow(eps, -0.58);
    if (correction <= 0.0) correction = 1.0;

    *Y_mat = 0.042 * alpha * Q * Sn / (mat->Us * correction) * threshold_factor;

    return 0;
}

int sput_displacement_cascade(double E_ion, double E_d, double *N_d_out)
{
    if (N_d_out == NULL) return -1;
    if (E_ion <= 0.0 || E_d <= 0.0) return -1;

    /* Kinchin-Pease model (1955):
     * N_d = 0.8 * E_damage / (2 * E_d)
     *
     * where E_damage ≈ E_ion for keV ions (neglecting electronic losses).
     *
     * More accurate (NRT model, Norgett-Robinson-Torrens 1975):
     * N_d = 0.8 * E_damage / (2 * E_d)
     *
     * where E_damage = E_ion / (1 + k * g(eps))
     * k ~ 0.1334 * Z1^(2/3) / M1^(1/2) * Z2 / (Z1^(2/3)+Z2^(2/3))^(3/2)
     * g(eps) = eps + 0.40244*eps^(3/4) + 3.4008*eps^(1/6)
     *
     * Simplified: assume ~50% of ion energy goes into nuclear stopping at keV.
     */
    double E_damage = 0.5 * E_ion; /* approximate partition */
    *N_d_out = 0.8 * E_damage / (2.0 * E_d);

    return 0;
}

int sput_projected_range(double M1, double M2, double E_ion, double *Rp_out)
{
    if (Rp_out == NULL) return -1;
    if (M1 <= 0.0 || M2 <= 0.0 || E_ion <= 0.0) return -1;

    /* Biersack simplified projected range for light ions:
     * Rp [nm] ~ 1.8 * (M1/M2)^(1/3) * E_keV^(2/3)
     *
     * Valid for E < 100 keV, predominantly light ions.
     */
    double E_keV = E_ion / 1000.0;
    double mass_ratio = M1 / M2;

    *Rp_out = 1.8 * pow(mass_ratio, 1.0/3.0) * pow(E_keV, 2.0/3.0); /* [nm] */
    return 0;
}

void sput_erosion_profile_free(ErosionProfile *profile)
{
    if (profile == NULL) return;
    free(profile->radius);
    free(profile->depth);
    profile->radius = NULL;
    profile->depth = NULL;
    profile->n_points = 0;
}

/* ============================================================================
 * L6: RF and Reactive Sputtering
 * ===========================================================================*/

int sput_rf_self_bias(double V_rf_peak, double A_target, double A_ground,
                       double *V_dc_out)
{
    if (V_dc_out == NULL) return -1;
    if (V_rf_peak <= 0.0 || A_target <= 0.0 || A_ground <= 0.0) return -1;

    /* RF self-bias voltage (Koening & Maissel, 1970):
     * V_dc / V_rf = (A_ground / A_target)^n
     *
     * where n is typically 1 to 4 depending on geometry.
     * Common approximation: V_dc ~ V_rf * (A_ground/A_target)^4 for
     * asymmetric diode.
     *
     * Simplified: V_dc ~ 0.3 * V_rf_peak for typical geometry.
     *
     * More precisely (Lieberman & Lichtenberg):
     * V_dc = V_rf * sin(pi * (A_target/A_ground)^2 / 2)
     */
    /* For A_target << A_ground (typical: A_target/A_ground ~ 0.1-0.3):
     * V_dc ≈ V_rf_peak * (1 - A_ratio^2/2)
     * Actually: V_dc/V_rf ≈ 0.5*(A_g/A_t - 1)/(A_g/A_t + 1)
     */
    double ratio = A_ground / A_target;
    *V_dc_out = V_rf_peak * (ratio - 1.0) / (ratio + 1.0);

    /* Ensure V_dc doesn't exceed V_rf_peak */
    if (*V_dc_out > V_rf_peak) *V_dc_out = V_rf_peak;
    if (*V_dc_out < 0.0) *V_dc_out = 0.0;

    return 0;
}

int sput_reactive_critical_flow(double k_rate, double pressure,
                                 double S_pump, double A_ratio,
                                 double *Q_crit)
{
    if (Q_crit == NULL) return -1;
    if (k_rate <= 0.0 || pressure <= 0.0 || S_pump <= 0.0) return -1;
    if (A_ratio <= 0.0 || A_ratio > 1.0) return -1;

    /* Berg model for reactive sputtering (Berg et al., 1987):
     *
     * The critical reactive gas flow rate is where the target transitions
     * from metallic to poisoned mode:
     *
     * Q_crit = k * p * S_pump * (A_target / A_total) * (1 - Theta_crit)
     *
     * where Theta_crit is the critical surface coverage (~0.3-0.7)
     * for compound formation.
     *
     * Simplified: Q_crit [sccm] proportional to k_rate * p * S_pump * A_ratio
     *
     * Converting: Q [Pa*m^3/s] = Q_sccm * 1.689e-3
     */
    double Theta_crit = 0.5; /* typical critical coverage */
    double Q_pa_m3s = k_rate * pressure * S_pump * A_ratio * (1.0 - Theta_crit);

    /* Convert to sccm for engineering use */
    *Q_crit = Q_pa_m3s / 1.689e-3;

    return 0;
}
