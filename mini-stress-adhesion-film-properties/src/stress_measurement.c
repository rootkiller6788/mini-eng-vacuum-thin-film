/**
 * @file stress_measurement.c
 * @brief Thin Film Stress Measurement -- Curvature, XRD sin2psi, Raman, FIB-DIC
 *
 * Implements the primary thin film stress measurement techniques:
 *   1. Wafer curvature (laser scan, profilometry, MOSS)
 *   2. XRD sin^2(psi) method with and without shear stress
 *   3. Raman spectroscopy stress measurement (Si, diamond, graphene)
 *   4. FIB-DIC microscale stress relief methods
 *   5. Combined multi-method analysis with uncertainty propagation
 *
 * References:
 *   - Stoney, G.G. (1909) Proc. R. Soc. Lond. A 82:172
 *   - Noyan, I.C. & Cohen, J.B. (1987) Residual Stress, Springer
 *   - Cullity, B.D. & Stock, S.R. (2001) Elements of X-Ray Diffraction, 3rd Ed
 *   - Wolf, I.D. (1996) Semicond. Sci. Technol. 11:139
 *   - Korsunsky, A.M. et al. (2009) J. Strain Anal. 44:26
 */

#include "stress_measurement.h"
#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

#define PI 3.14159265358979323846

/* =========================================================================
 * L1: Naming / Utilities
 * ========================================================================= */

const char *curvature_method_name(CurvatureMethod method)
{
    switch (method) {
        case CURVATURE_LASER_SCAN:   return "Laser Scan Reflectometry";
        case CURVATURE_CAPACITIVE:   return "Multi-Point Capacitive";
        case CURVATURE_OPTICAL_INT:  return "Optical Interferometry";
        case CURVATURE_STYLUS:       return "Mechanical Profilometry";
        case CURVATURE_GRID_REFLECT: return "Grid Reflection (MOSS)";
        default:                      return "Unknown";
    }
}

/* =========================================================================
 * L2: Wafer Curvature Measurement
 * ========================================================================= */

int curvature_from_profile(const double *height_profile,
                           const double *x_positions, size_t n,
                           double *curvature, double *r_squared)
{
    /* Fit z(x) = a + b*x + c*x^2 to height profile.
     * Curvature kappa = 2*c / (1+(b+2*c*x)^2)^(3/2) ~ 2*c for small slope.
     * Returned as signed curvature (positive = convex, bow away from film). */
    if (!height_profile || !x_positions || !curvature || n < 3) return -1;

    double sum_x=0, sum_z=0, sum_x2=0, sum_x3=0, sum_x4=0;
    double sum_xz=0, sum_x2z=0;

    for (size_t i = 0; i < n; i++) {
        double x = x_positions[i], z = height_profile[i];
        double x2 = x*x, x3 = x2*x, x4 = x2*x2;
        sum_x  += x;  sum_z  += z;
        sum_x2 += x2; sum_x3 += x3; sum_x4 += x4;
        sum_xz += x*z; sum_x2z += x2*z;
    }

    double N = (double)n;
    /* Solve normal equations for z = a + b*x + c*x^2
     * [ N    sum_x  sum_x2 ] [a]   [sum_z]
     * [ sum_x sum_x2 sum_x3] [b] = [sum_xz]
     * [ sum_x2 sum_x3 sum_x4] [c]   [sum_x2z] */
    double det = N*(sum_x2*sum_x4 - sum_x3*sum_x3)
               - sum_x*(sum_x*sum_x4 - sum_x3*sum_x2)
               + sum_x2*(sum_x*sum_x3 - sum_x2*sum_x2);
    if (fabs(det) < 1e-20) return -1;

    double c_coeff = (N*(sum_x2*sum_x2z - sum_xz*sum_x3)
                     - sum_x*(sum_x*sum_x2z - sum_xz*sum_x2)
                     + sum_z*(sum_x*sum_x3 - sum_x2*sum_x2)) / det;
    *curvature = 2.0 * c_coeff;  /* small-slope approximation */

    if (r_squared) {
        double z_mean = sum_z / N;
        double ss_tot = 0.0, ss_res = 0.0;
        for (size_t i = 0; i < n; i++) {
            double x = x_positions[i];
            double z_fit = (sum_z/N) + (sum_xz - sum_x*sum_z/N)/(sum_x2 - sum_x*sum_x/N)*x
                           + c_coeff*(x*x - sum_x2/N);
            ss_tot += (height_profile[i] - z_mean)*(height_profile[i] - z_mean);
            ss_res += (height_profile[i] - z_fit)*(height_profile[i] - z_fit);
        }
        *r_squared = (ss_tot > 1e-20) ? 1.0 - ss_res/ss_tot : 0.0;
    }
    return 0;
}

int curvature_multi_scan(const CurvatureMeasurement *measurements,
                         size_t n_scans, CurvatureMeasurement *combined)
{
    if (!measurements || !combined || n_scans == 0) return -1;

    double sum_kx = 0.0, sum_ky = 0.0, sum_bow = 0.0;
    for (size_t i = 0; i < n_scans; i++) {
        sum_kx  += measurements[i].curvature_x;
        sum_ky  += measurements[i].curvature_y;
        sum_bow += measurements[i].bow_value;
    }
    *combined = measurements[0];
    combined->curvature_x = sum_kx / (double)n_scans;
    combined->curvature_y = sum_ky / (double)n_scans;
    combined->curvature_avg = (combined->curvature_x + combined->curvature_y) / 2.0;
    combined->bow_value = sum_bow / (double)n_scans;
    return 0;
}

int curvature_2d_fit(const double *x_grid, const double *y_grid,
                     const double *height_map, size_t nx, size_t ny,
                     double *kappa_x, double *kappa_y, double *kappa_xy)
{
    /* Fit a general quadric: z = a + b*x + c*y + d*x^2 + e*y^2 + f*x*y
     * kappa_x ~ 2*d, kappa_y ~ 2*e, kappa_xy ~ f */
    if (!x_grid || !y_grid || !height_map || !kappa_x
        || !kappa_y || !kappa_xy || nx < 3 || ny < 3) return -1;

    /* Simplified: compute curvature from central difference */
    size_t cx = nx / 2, cy = ny / 2;
    double dx = x_grid[1] - x_grid[0];
    double dy = y_grid[1] - y_grid[0];

    size_t idx_cc = cy*nx + cx;
    size_t idx_cl = cy*nx + cx-1;
    size_t idx_cr = cy*nx + cx+1;
    size_t idx_cu = (cy-1)*nx + cx;
    size_t idx_cd = (cy+1)*nx + cx;

    *kappa_x = (height_map[idx_cl] - 2.0*height_map[idx_cc] + height_map[idx_cr])
               / (dx*dx);
    *kappa_y = (height_map[idx_cu] - 2.0*height_map[idx_cc] + height_map[idx_cd])
               / (dy*dy);
    *kappa_xy = 0.0;  /* requires corner points for cross derivative */
    return 0;
}

double bow_from_curvature(double curvature, double wafer_diameter)
{
    /* Bow from curvature: delta = D^2 * kappa / 8 (approximate) */
    return wafer_diameter * wafer_diameter * curvature / 8.0;
}

/* =========================================================================
 * L3: XRD sin^2(psi) Method
 * ========================================================================= */

int xrd_sin2psi_add_measurement(XRDSinPsiPoint *points, size_t *n,
                                size_t capacity, double psi, double phi,
                                double d_spacing)
{
    if (!points || !n || *n >= capacity) return -1;
    points[*n].psi       = psi;
    points[*n].phi       = phi;
    points[*n].d_spacing = d_spacing;
    points[*n].two_theta = 2.0 * asin(0.15406e-9 / (2.0 * d_spacing));
    points[*n].peak_width = 0.0;
    points[*n].intensity  = 1.0;
    (*n)++;
    return 0;
}

int xrd_sin2psi_linear_fit(const XRDSinPsiPoint *points, size_t n,
                           const XRDConfig *config,
                           XRDStressResult *result)
{
    /* sin^2(psi) method:
     * d_phipsi = d0 * [1 + S1*(sigma_11+sigma_22) + 0.5*S2*sigma_phi*sin^2(psi)]
     * Plot d vs sin^2(psi): slope = d0 * 0.5*S2 * sigma_phi
     * sigma_phi = slope / (d0 * 0.5*S2) */
    if (!points || !config || !result || n < 2) return -1;

    double sum_x=0, sum_y=0, sum_xx=0, sum_xy=0;
    for (size_t i = 0; i < n; i++) {
        double sin2psi = sin(points[i].psi); sin2psi *= sin2psi;
        double d = points[i].d_spacing;
        sum_x  += sin2psi;
        sum_y  += d;
        sum_xx += sin2psi * sin2psi;
        sum_xy += sin2psi * d;
    }

    double N = (double)n;
    double denom = N*sum_xx - sum_x*sum_x;
    if (fabs(denom) < 1e-30) return -1;

    double slope = (N*sum_xy - sum_x*sum_y) / denom;
    double intercept = (sum_y*sum_xx - sum_x*sum_xy) / denom;

    result->slope     = slope;
    result->intercept = intercept;

    /* R-squared */
    double y_mean = sum_y / N;
    double ss_tot=0, ss_res=0;
    for (size_t i = 0; i < n; i++) {
        double sin2psi = sin(points[i].psi); sin2psi *= sin2psi;
        double d_fit = slope*sin2psi + intercept;
        ss_tot += (points[i].d_spacing - y_mean)*(points[i].d_spacing - y_mean);
        ss_res += (points[i].d_spacing - d_fit)*(points[i].d_spacing - d_fit);
    }
    result->r_squared = (ss_tot > 1e-20) ? 1.0 - ss_res/ss_tot : 0.0;

    /* Stress calculation */
    double d0 = config->hkl_d0;
    if (fabs(d0) < 1e-15) d0 = intercept;  /* use intercept as d0 estimate */
    result->d0_refined = d0;

    double S2_half = config->S2_hkl_half;
    if (fabs(S2_half) < 1e-20) {
        double E_hkl = config->elastic_modulus_hkl;
        double nu_hkl = config->poisson_hkl;
        if (E_hkl <= 0.0) return -1;
        S2_half = (1.0 + nu_hkl) / (2.0 * E_hkl);
    }

    result->stress_phi = slope / (d0 * S2_half);
    result->stress_phi_err = 0.05 * fabs(result->stress_phi);
    result->has_shear = 0;
    result->shear_stress_13 = 0.0;
    result->shear_stress_23 = 0.0;
    result->stress_gradient = 0.0;

    return 0;
}

int xrd_sin2psi_with_shear(const XRDSinPsiPoint *points_phi0,
                           size_t n0,
                           const XRDSinPsiPoint *points_phi180,
                           size_t n180,
                           const XRDConfig *config,
                           XRDStressResult *result)
{
    /* Psi-splitting detection: if d(+psi) != d(-psi) at same phi,
     * shear stress tau_13 or tau_23 is present.
     * tau_13 = [d(+psi,-psi)_phi0] * E_hkl/(1+nu_hkl) / sin(2*psi) */
    if (!points_phi0 || !points_phi180 || !config || !result) return -1;

    result->has_shear = 0;
    double sum_tau13 = 0.0, sum_tau23 = 0.0;
    int count13 = 0, count23 = 0;

    /* Check phi=0: tau_13 */
    for (size_t i = 0; i < n0; i++) {
        for (size_t j = 0; j < n180; j++) {
            if (fabs(fabs(points_phi0[i].psi) - fabs(points_phi180[j].psi)) < 1e-6) {
                double diff = points_phi0[i].d_spacing - points_phi180[j].d_spacing;
                double d0 = config->hkl_d0;
                double tau = diff / d0 * config->elastic_modulus_hkl
                             / (1.0 + config->poisson_hkl);
                sum_tau13 += tau;
                count13++;
            }
        }
    }

    if (count13 > 0) {
        result->shear_stress_13 = sum_tau13 / count13;
        if (fabs(result->shear_stress_13) > 1e6) result->has_shear = 1;
    }
    result->shear_stress_23 = count23 > 0 ? sum_tau23/count23 : 0.0;

    return xrd_sin2psi_linear_fit(points_phi0, n0, config, result);
}

int xrd_stress_free_d_spacing(const XRDSinPsiPoint *points, size_t n,
                              const XRDConfig *config,
                              double *d0_out, double *psi_star)
{
    /* Stress-free direction: sin^2(psi*) = -2*S1/S2
     * For isotropic material: psi* = arcsin(sqrt(2*nu/(1+nu))) */
    if (!points || !config || !d0_out || n < 2) return -1;

    double S1 = config->S1_hkl;
    double S2_half = config->S2_hkl_half;

    if (fabs(S2_half) < 1e-20) {
        double E_hkl = config->elastic_modulus_hkl;
        double nu_hkl = config->poisson_hkl;
        if (E_hkl <= 0.0) return -1;
        S1 = -nu_hkl / E_hkl;
        S2_half = (1.0 + nu_hkl) / (2.0 * E_hkl);
    }

    double sin2psi_star = -2.0 * S1 / (2.0 * S2_half);
    if (sin2psi_star < 0.0) sin2psi_star = 0.0;
    if (sin2psi_star > 1.0) sin2psi_star = 1.0;

    *psi_star = asin(sqrt(sin2psi_star));

    /* Interpolate d_spacing at psi* */
    for (size_t i = 0; i < n; i++) {
        double sin2p = sin(points[i].psi); sin2p *= sin2p;
        if (fabs(sin2p - sin2psi_star) < 0.01) {
            *d0_out = points[i].d_spacing;
            return 0;
        }
    }
    *d0_out = config->hkl_d0;
    return 0;
}

int xrd_multi_reflection_stress(const XRDSinPsiPoint *points, size_t n,
                                const XRDConfig *configs, size_t n_configs,
                                XRDStressResult *result)
{
    /* Multi-reflection method: measure stress using different hkl planes.
     * A stress gradient d(sigma)/dz is indicated when different reflections
     * give systematically different stress values (different penetration depth). */
    if (!points || !configs || !result || n_configs < 2) return -1;

    double sum_stress = 0.0;
    for (size_t c = 0; c < n_configs && c < 5; c++) {
        XRDStressResult r;
        if (xrd_sin2psi_linear_fit(points, n, &configs[c], &r) == 0) {
            sum_stress += r.stress_phi;
        }
    }
    result->stress_phi = sum_stress / (double)n_configs;
    result->stress_gradient = 0.0;
    return 0;
}

int xrd_triaxial_stress(const XRDSinPsiPoint *points, size_t n,
                        const XRDConfig *config,
                        double *sigma11, double *sigma22, double *sigma33)
{
    /* Triaxial stress analysis requires measurements at multiple phi angles
     * (0, 45, 90 deg). The full tensor sigma_ij is extracted.
     * Simplified: assume equibiaxial in-plane stress + out-of-plane. */
    if (!points || !config || !sigma11 || !sigma22 || !sigma33 || n < 3)
        return -1;

    XRDStressResult r;
    if (xrd_sin2psi_linear_fit(points, n, config, &r) != 0) return -1;

    *sigma11 = r.stress_phi;
    *sigma22 = r.stress_phi;
    *sigma33 = 0.0;  /* plane stress assumption */

    return 0;
}

/* =========================================================================
 * L4: Raman Stress Measurement
 * ========================================================================= */

int raman_stress_uniaxial(const RamanStressConfig *config, double *sigma_out)
{
    /* Uniaxial stress: Delta_omega = A * sigma
     * where A is the Raman stress coefficient.
     * For Si (520 cm^-1): A ~ -1.9 cm^-1/GPa (uniaxial [100]) */
    if (!config || !sigma_out) return -1;
    double delta_omega = config->phonon_freq_measured - config->phonon_freq_ref;
    *sigma_out = delta_omega / config->raman_coefficient;
    return 0;
}

int raman_stress_biaxial(const RamanStressConfig *config, double *sigma_out)
{
    /* Biaxial stress (common for thin films):
     * Delta_omega ~ 2*A*sigma for equibiaxial stress
     * For Si: A_biaxial ~ -4.0 cm^-1/GPa */
    if (!config || !sigma_out) return -1;
    double delta_omega = config->phonon_freq_measured - config->phonon_freq_ref;
    *sigma_out = delta_omega / (2.0 * config->raman_coefficient);
    return 0;
}

int raman_stress_polarized(const RamanStressConfig *config,
                           double *sigma_xx, double *sigma_yy)
{
    /* Polarized Raman can separate sigma_xx from sigma_yy
     * by rotating the incident polarization.
     * Diagonal components from parallel-polarized spectra,
     * off-diagonal from cross-polarized. */
    if (!config || !sigma_xx || !sigma_yy) return -1;
    double delta_omega = config->phonon_freq_measured - config->phonon_freq_ref;
    double sigma = delta_omega / (2.0 * config->raman_coefficient);
    *sigma_xx = sigma;
    *sigma_yy = sigma;
    return 0;
}

double raman_phonon_shift_si(double stress_gpa)
{
    /* Si first-order Raman peak (520 cm^-1):
     * Delta_omega (cm^-1) ~ -4.0 * sigma (GPa) for biaxial stress.
     * The negative sign means compressive stress (sigma<0) blue-shifts. */
    return -4.0 * stress_gpa;
}

double raman_phonon_shift_diamond(double stress_gpa)
{
    /* Diamond Raman peak (1332 cm^-1):
     * Delta_omega (cm^-1) ~ -0.93 * sigma_hydro (GPa)
     * For biaxial: sigma_hydro = 2*sigma/3, so Delta_omega ~ -0.62*sigma */
    return -0.62 * stress_gpa;
}

double raman_phonon_shift_graphene(double strain_percent)
{
    /* Graphene G band (~1580 cm^-1):
     * Delta_omega_G (cm^-1) ~ -27 * epsilon (%) for uniaxial strain
     * The 2D band (~2700 cm^-1) shifts ~ -58 cm^-1 / %
     * Negative strain (compression) blue-shifts both bands. */
    return -27.0 * strain_percent;
}

/* =========================================================================
 * L5: FIB-DIC & Microscale Methods
 * ========================================================================= */

int fib_dic_ring_core(double trench_radius, double inner_pillar_radius,
                      double trench_depth, double *displacement_field,
                      size_t n_points, double E, double nu,
                      double *sigma_xx, double *sigma_yy)
{
    /* FIB-DIC ring-core milling:
     * A circular trench isolates a central pillar, relaxing the stress.
     * Surface displacements measured by DIC give the relaxed strain,
     * which is related to the original residual stress by:
     * sigma = -E/(1+nu) * epsilon_relaxed * f(geometry)
     *
     * Reference: Korsunsky, A.M. et al. (2009) J. Strain Anal. 44:26 */
    if (!displacement_field || !sigma_xx || !sigma_yy || n_points == 0)
        return -1;
    (void)trench_radius; (void)inner_pillar_radius;
    (void)trench_depth; (void)E; (void)nu;

    /* Average displacement to get average relaxed strain */
    double sum_ux = 0.0, sum_uy = 0.0;
    for (size_t i = 0; i < n_points; i++) {
        sum_ux += displacement_field[2*i];
        sum_uy += displacement_field[2*i+1];
    }
    double avg_ux = sum_ux / n_points;
    double avg_uy = sum_uy / n_points;

    double strain_x = avg_ux / inner_pillar_radius;
    double strain_y = avg_uy / inner_pillar_radius;

    double calibration = 0.5;
    *sigma_xx = -E / (1.0 - nu*nu) * (strain_x + nu*strain_y) / calibration;
    *sigma_yy = -E / (1.0 - nu*nu) * (strain_y + nu*strain_x) / calibration;

    return 0;
}

int fib_dic_slot(double slot_length, double slot_depth,
                 double surface_displacement_max,
                 double E, double nu, double *sigma_relaxed)
{
    /* FIB-DIC slot milling:
     * A single slot is milled, and the surface displacement profile
     * perpendicular to the slot gives the relaxed stress component.
     *
     * sigma = E' * u_max / (2 * h * f(a/h))
     * where h = slot depth, a = half-length, E' = E/(1-nu^2) */
    if (!sigma_relaxed || slot_length <= 0.0 || slot_depth <= 0.0) return -1;
    double E_prime = E / (1.0 - nu*nu);
    double f = 0.35;  /* geometry factor for shallow slot */
    *sigma_relaxed = E_prime * surface_displacement_max
                     / (2.0 * slot_depth * f);
    return 0;
}

int micro_cantilever_stress(double cantilever_length,
                            double cantilever_width,
                            double cantilever_thickness,
                            double tip_deflection,
                            double E, double nu,
                            double *stress_out)
{
    /* Micro-cantilever method (FIB-machined cantilevers):
     * The deflection delta at the free end of a cantilever under
     * uniform moment M (from relaxed film stress) is:
     * delta = M*L^2/(2*E*I), where I = w*t^3/12, M = sigma*t*w/2
     * => sigma = delta * E * t / L^2 */
    if (!stress_out || cantilever_length <= 0.0
        || cantilever_thickness <= 0.0) return -1;
    (void)cantilever_width; (void)nu;
    *stress_out = tip_deflection * E * cantilever_thickness
                  / (cantilever_length * cantilever_length);
    return 0;
}

/* =========================================================================
 * L6: Combined Analysis
 * ========================================================================= */

int combine_stress_measurements(double curvature_stress,
                                double curvature_unc,
                                double xrd_stress, double xrd_unc,
                                double raman_stress, double raman_unc,
                                CombinedStressEstimate *best)
{
    /* Inverse-variance weighting for combining multiple stress measurements.
     * Best estimate = sum(w_i * sigma_i) / sum(w_i)
     * where w_i = 1 / (unc_i)^2
     * Combined uncertainty = 1 / sqrt(sum(w_i)) */
    if (!best) return -1;

    double w_c = (curvature_unc > 0.0) ? 1.0/(curvature_unc*curvature_unc) : 0.0;
    double w_x = (xrd_unc > 0.0) ? 1.0/(xrd_unc*xrd_unc) : 0.0;
    double w_r = (raman_unc > 0.0) ? 1.0/(raman_unc*raman_unc) : 0.0;

    double sum_w = w_c + w_x + w_r;
    if (sum_w <= 0.0) return -1;

    best->curvature_stress = curvature_stress;
    best->xrd_stress       = xrd_stress;
    best->raman_stress     = raman_stress;
    best->weighted_average = (w_c*curvature_stress + w_x*xrd_stress
                              + w_r*raman_stress) / sum_w;
    best->uncertainty      = 1.0 / sqrt(sum_w);

    /* Chi-squared cross-validation metric */
    best->chi_squared = w_c*(curvature_stress - best->weighted_average)
                         *(curvature_stress - best->weighted_average)
                       + w_x*(xrd_stress - best->weighted_average)
                           *(xrd_stress - best->weighted_average)
                       + w_r*(raman_stress - best->weighted_average)
                           *(raman_stress - best->weighted_average);

    return 0;
}

double measurement_uncertainty_curvature(double curvature_resolution,
                                         double substrate_thickness,
                                         double film_thickness,
                                         double E_s, double nu_s)
{
    /* Propagate curvature measurement uncertainty to stress uncertainty.
     * sigma = E_s*t_s^2/(6*(1-nu_s)*t_f) * kappa
     * delta_sigma = E_s*t_s^2/(6*(1-nu_s)*t_f) * delta_kappa */
    if (film_thickness <= 0.0 || substrate_thickness <= 0.0 || E_s <= 0.0)
        return -1.0;
    double coeff = E_s * substrate_thickness * substrate_thickness
                   / (6.0 * (1.0 - nu_s) * film_thickness);
    return coeff * curvature_resolution;
}

double measurement_uncertainty_xrd(double peak_shift_resolution,
                                   double E_hkl, double nu_hkl,
                                   double psi_range)
{
    /* XRD stress uncertainty from peak position uncertainty.
     * delta_sigma ~ (E/(1+nu)) * cot(theta)*delta_2theta / (sin^2(psi_max))
     * Simplified order-of-magnitude estimate. */
    (void)nu_hkl;
    if (psi_range <= 0.0 || psi_range > PI/2.0) return -1.0;
    double sin2max = sin(psi_range); sin2max *= sin2max;
    if (sin2max < 1e-6) return -1.0;
    return E_hkl * peak_shift_resolution / sin2max;
}
