/**
 * @file film_profile.c
 * @brief Film Thickness Profile, Step Coverage, and Shadowing Models
 *
 * Implements Cosine-law thickness distributions, ballistic step coverage
 * in trenches/vias, shadowing by masks, and uniformity metrics.
 *
 * These models are critical for semiconductor metallization (Al, Cu),
 * TSV (Through-Silicon Via) filling, and MEMS structural layers.
 *
 * References:
 *   - Blech, I.A. (1970) "Step Coverage by Vapor Deposited Thin Films"
 *     J. Electrochem. Soc. 117, 193P
 *   - Cale, T.S. (1991) "Modeling and Simulation of
 *     Thin-Film Topography" in "Thin Films", Vol. 18
 */

#include "film_profile.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * L2: Cosine Law Profiles
 * ===========================================================================*/

int prof_cosine_point_source(double r, double h, int source_type,
                              double *d_ratio)
{
    if (d_ratio == NULL) return -1;
    if (h <= 0.0) return -1;
    if (r < 0.0) return -1;

    double rr = r / h;

    if (source_type == 0) {
        /* Point source: d/d0 = 1 / (1 + (r/h)^2)^(3/2) */
        *d_ratio = 1.0 / pow(1.0 + rr * rr, 1.5);
    } else {
        /* Small area source (cosine emitter):
         * d/d0 = 1 / (1 + (r/h)^2)^2 */
        *d_ratio = 1.0 / ((1.0 + rr * rr) * (1.0 + rr * rr));
    }

    return 0;
}

int prof_planetary_distribution(double r_sub, double h, double R_planet,
                                 double omega_ratio, size_t n_steps,
                                 double *d_ratio)
{
    if (d_ratio == NULL) return -1;
    if (h <= 0.0 || n_steps < 4) return -1;
    (void)omega_ratio;
    if (R_planet <= 0.0) {
        /* No planetary motion: simple point source */
        return prof_cosine_point_source(r_sub, h, 1, d_ratio);
    }

    /* Planetary rotation averaging:
     *
     * The substrate rotates around planet axis at angular velocity omega,
     * while the planet rotates around the chamber axis at angular velocity
     * omega * omega_ratio.
     *
     * Time-averaged normalized thickness:
     *   d_avg(r) = (1/2*pi) * integral_0^(2*pi) f(theta) d(theta)
     *
     * where f(theta) = 1 / (1 + (x(r,theta)^2 + y(r,theta)^2)/h^2)^2
     */

    double sum = 0.0;
    for (size_t i = 0; i < n_steps; i++) {
        double theta = 2.0 * M_PI * (double)i / (double)n_steps;

        /* Substrate coordinates relative to source axis */
        double x_eff = R_planet + r_sub * cos(theta);
        double y_eff = r_sub * sin(theta);
        double r_eff = sqrt(x_eff*x_eff + y_eff*y_eff);

        double rr = r_eff / h;
        double contrib = 1.0 / ((1.0 + rr * rr) * (1.0 + rr * rr));
        sum += contrib;
    }

    /* Normalize by number of steps */
    sum /= (double)n_steps;

    /* Normalize to center */
    double rr0 = R_planet / h;
    double d0 = 1.0 / ((1.0 + rr0 * rr0) * (1.0 + rr0 * rr0));
    if (d0 > 0.0) {
        *d_ratio = sum / d0;
    } else {
        *d_ratio = sum;
    }

    return 0;
}

/* ============================================================================
 * L3: Ballistic Step Coverage
 * ===========================================================================*/

/**
 * Visibility function for a rectangular trench:
 * Returns the arrival angle range visible from depth z.
 * For a trench of width w and depth d, a point at depth z
 * sees the opening subtending angles from -alpha to +alpha
 * where alpha = atan(w/(2*(d-z))).
 */
static double trench_visibility(double z, double width, double depth)
{
    if (z >= depth) return M_PI; /* above trench */
    if (z < 0.0) return 0.0;

    double half_opening = width / (2.0 * (depth - z));
    return atan(half_opening);
}

int prof_ballistic_step_coverage(const TrenchCrossSection *trench,
                                  double angular_spread,
                                  StepCoverage *sc)
{
    if (trench == NULL || sc == NULL) return -1;
    if (trench->width <= 0.0 || trench->depth <= 0.0) return -1;

    memset(sc, 0, sizeof(StepCoverage));
    (void)angular_spread;
    double w = trench->width;
    double d = trench->depth;
    double AR = d / w;

    sc->aspect_ratio = AR;

    /* Top surface thickness (reference, normalized to 1.0):
     * Sees full 2*pi arrival distribution. */
    sc->t_top = 1.0;

    /* Sidewall at mid-depth:
     * The sidewall receives flux only from the half of the
     * arrival distribution facing the sidewall.
     *
     * Arrival flux at sidewall = integral of I0*cos(theta)*dV
     * over visible opening. For isotropic arrival, this is
     * approximately: t_sidewall ~ 0.5 * (1 - z/d) */
    double z_mid = d / 2.0;
    double alpha = trench_visibility(z_mid, w, d);
    sc->t_sidewall = sin(alpha) / M_PI;
    if (sc->t_sidewall < 0.001) sc->t_sidewall = 0.0;

    /* Bottom center: thickness ~ (width/depth)^2/(1+(width/depth)^2)
     * Derived from view factor of rectangular aperture. */
    double xi = w / d;
    sc->t_bottom_center = 1.0 / sqrt(1.0 + 1.0/(xi*xi));

    /* Correct for realistic visible fraction */
    double view_factor = 2.0 * (sqrt(1.0 + xi*xi) - 1.0) / (xi * xi);
    sc->t_bottom_center = view_factor;

    /* Bottom corner: worst step coverage location */
    sc->t_bottom_corner = sc->t_bottom_center * 0.5;

    /* Step coverage ratios */
    if (sc->t_top > 0.0) {
        sc->step_coverage = sc->t_bottom_center / sc->t_top;
        sc->sidewall_coverage = sc->t_sidewall / sc->t_top;
    }

    /* Conformality = min(t)/max(t) */
    double t_vals[] = {sc->t_top, sc->t_sidewall,
                       sc->t_bottom_center, sc->t_bottom_corner};
    double t_min = t_vals[0], t_max = t_vals[0];
    for (int i = 1; i < 4; i++) {
        if (t_vals[i] < t_min) t_min = t_vals[i];
        if (t_vals[i] > t_max) t_max = t_vals[i];
    }
    sc->conformality = (t_max > 0.0) ? (t_min / t_max) : 0.0;

    /* Bread-loaf ratio (initial overhang / width) */
    sc->bread_loaf_ratio = trench->overhang_width / w;

    return 0;
}

int prof_reemission_step_coverage(const TrenchCrossSection *trench,
                                   double sticking_coeff,
                                   StepCoverage *sc)
{
    if (trench == NULL || sc == NULL) return -1;
    if (sticking_coeff < 0.0 || sticking_coeff > 1.0) return -1;

    /* Ballistic step coverage baseline */
    if (prof_ballistic_step_coverage(trench, 0.0, sc) != 0) return -1;

    if (sticking_coeff >= 0.999) {
        /* Near-unity sticking, ballistic result is accurate */
        return 0;
    }

    /* Re-emission enhancement model:
     *
     * When sticking coefficient < 1, atoms that don't stick are
     * re-emitted with a cosine distribution.
     *
     * This effectively increases the pressure inside the feature
     * and improves bottom and sidewall coverage.
     *
     * Simple model:
     *   t_bottom_eff = t_bottom_ballistic / alpha_eff
     *
     * where alpha_eff = alpha / (1 - (1-alpha)*V_ray)
     * and V_ray is the ray-tracing visibility from bottom to opening.
     *
     * For high aspect ratio features, re-emission can improve
     * step coverage by a factor of 1/(1-alpha) for the deeply
     * shadowed bottom corners.
     */
    double alpha = sticking_coeff;
    double AR = trench->depth / trench->width;  /* compute AR */

    if (AR <= 0.0) return 0;

    /* Effective sticking probability including multiple bounces */
    double V_ray = sc->step_coverage; /* view factor for scattered flux */
    double alpha_eff = alpha / (1.0 - (1.0 - alpha) * V_ray);
    if (alpha_eff > 1.0) alpha_eff = 1.0;
    if (alpha_eff < alpha) alpha_eff = alpha;

    /* Enhanced bottom coverage */
    double enhancement = 1.0 / alpha_eff;
    if (enhancement > 10.0) enhancement = 10.0; /* physical cap */

    sc->t_bottom_center *= enhancement;
    sc->t_bottom_corner *= sqrt(enhancement);
    sc->t_sidewall *= pow(enhancement, 0.3);

    if (sc->t_top > 0.0) {
        sc->step_coverage = sc->t_bottom_center / sc->t_top;
        sc->sidewall_coverage = sc->t_sidewall / sc->t_top;
    }

    return 0;
}

/* ============================================================================
 * L4: Overhang and Shadowing
 * ===========================================================================*/

int prof_overhang_growth(double top_rate, double time,
                          double arrival_angle, double initial_width,
                          double *overhang_width, double *closing_time)
{
    if (overhang_width == NULL) return -1;
    if (top_rate < 0.0 || time < 0.0 || initial_width <= 0.0) return -1;

    /* Overhang (bread-loafing) growth model:
     *
     * As film deposits on the top surface, material builds up at
     * the edges of the trench opening, progressively narrowing it.
     *
     * Lateral growth rate at edge: R_lat ~ R_top * tan(theta_arrival)
     * where theta_arrival is the effective arrival angle from the source.
     *
     * Overhang width from each edge:
     *   w_oh(t) = R_top * t * tan(theta_arrival)
     *
     * Total opening: w_eff(t) = w0 - 2 * w_oh(t)
     *
     * Closing time: when w_eff = 0
     *   t_close = w0 / (2 * R_top * tan(theta_arrival))
     */
    double tan_theta = tan(arrival_angle);
    if (tan_theta <= 0.0) tan_theta = 1e-10;

    *overhang_width = top_rate * time * tan_theta;

    if (closing_time) {
        *closing_time = initial_width / (2.0 * top_rate * tan_theta);
    }

    return 0;
}

int prof_shadow_edge(double x, double x_shadow, double sigma,
                      double *d_ratio)
{
    if (d_ratio == NULL) return -1;
    if (sigma <= 0.0) return -1;

    /* Shadow edge profile using error function transition:
     *
     * d(x)/d0 = 0.5 * [1 + erf((x - x_shadow)/sigma)]
     *
     * For x << x_shadow: d/d0 ~ 0 (fully shadowed)
     * For x >> x_shadow: d/d0 ~ 1 (fully illuminated)
     *
     * sigma accounts for penumbra (finite source size).
     */

    /* Erf approximation (Abramowitz & Stegun 7.1.26)
     * erf(x) = 1 - (a1*t + a2*t^2 + a3*t^3 + a4*t^4 + a5*t^5)*exp(-x^2)
     * where t = 1/(1 + p*|x|), p = 0.3275911 */
    double z = (x - x_shadow) / (sigma * 1.4142135623730951);
    double az = fabs(z);
    double t = 1.0 / (1.0 + 0.3275911 * az);
    double poly = ((((1.061405429 * t - 1.453152027) * t)
                    + 1.421413741) * t - 0.284496736) * t
                  + 0.254829592 * t;
    double erf_approx = 1.0 - poly * exp(-az * az);
    if (z < 0.0) erf_approx = -erf_approx;

    *d_ratio = 0.5 * (1.0 + erf_approx);

    if (*d_ratio < 0.0) *d_ratio = 0.0;
    if (*d_ratio > 1.0) *d_ratio = 1.0;

    return 0;
}

int prof_penumbra_width(double source_size, double h_mask,
                         double h_source, double *w_pen)
{
    if (w_pen == NULL) return -1;
    if (h_source <= 0.0) return -1;

    /* Penumbra width from extended source:
     *
     *   w_pen = s * h_mask / h_source
     *
     * where:
     *   s = source diameter (or width for linear source)
     *   h_mask = mask height above substrate
     *   h_source = source-to-mask distance
     *
     * For a distant source (h_source large, h_mask small):
     *   w_pen ~ 0 (sharp shadow edge)
     *
     * For a close source (h_source small):
     *   w_pen significant (soft edge)
     */
    *w_pen = source_size * h_mask / h_source;
    return 0;
}

/* ============================================================================
 * L5: Conformality and V-Groove
 * ===========================================================================*/

int prof_conformality(const StepCoverage *sc, double *C_out,
                       int *is_conformal)
{
    if (sc == NULL || C_out == NULL) return -1;

    *C_out = sc->conformality;

    if (is_conformal) {
        /* Conformality threshold:
         * C >= 0.8: "conformal" for most semiconductor applications
         * C >= 0.5: "partially conformal"
         * C < 0.5:  "poor step coverage"
         */
        *is_conformal = (*C_out >= 0.8) ? 1 : 0;
    }

    return 0;
}

int prof_vgroove_coverage(double aspect_ratio, double sidewall_angle,
                           double angular_spread,
                           StepCoverage *sc)
{
    if (sc == NULL) return -1;
    if (aspect_ratio <= 0.0) return -1;
    if (sidewall_angle <= 0.0 || sidewall_angle >= M_PI/2.0) return -1;

    memset(sc, 0, sizeof(StepCoverage));
    sc->aspect_ratio = aspect_ratio;

    /* V-groove geometry:
     *
     * Width at opening: w = d / AR
     * Sidewall inclination: alpha from horizontal
     * For (111) Si V-grooves: alpha = 54.74 degrees
     *
     * For anisotropic arrival with angular spread sigma:
     * The effective arrival angle at a point on the sidewall
     * is the projection of the source distribution onto the
     * surface normal.
     */

    (void)aspect_ratio; /* normalized depth = 1.0 */
    double alpha = sidewall_angle;

    /* Top: full thickness */
    sc->t_top = 1.0;

    /* Sidewall thickness: proportional to cos(alpha)
     * because the same flux is distributed over a larger area. */
    sc->t_sidewall = cos(alpha);

    /* Bottom: the V-groove bottom is a line, so thickness ~ 0
     * unless angular spread fills it. */
    double fill_factor = angular_spread / alpha;
    if (fill_factor > 1.0) fill_factor = 1.0;
    sc->t_bottom_center = fill_factor * 0.1;
    sc->t_bottom_corner = sc->t_bottom_center;

    /* Step coverage */
    if (sc->t_top > 0.0) {
        sc->step_coverage = sc->t_bottom_center / sc->t_top;
        sc->sidewall_coverage = sc->t_sidewall / sc->t_top;
    }

    sc->conformality = sc->step_coverage;
    if (sc->sidewall_coverage < sc->conformality) {
        sc->conformality = sc->sidewall_coverage;
    }

    return 0;
}

int prof_array_shadow_angle(double width, double depth, double pitch,
                             double *theta_max)
{
    if (theta_max == NULL) return -1;
    if (width <= 0.0 || depth <= 0.0 || pitch <= 0.0) return -1;

    /* Maximum arrival angle for a trench in a dense array:
     *
     * Single isolated trench:
     *   theta_max = atan(width / (2*depth))
     *
     * Dense array with pitch P:
     *   theta_max = atan(width / (2*depth))
     *   but also limited by neighboring trenches:
     *   theta_max = min(atan(width/(2*depth)), atan(P-width)/(depth))
     *
     * The smaller of the two limits applies.
     */
    double theta_single = atan(width / (2.0 * depth));
    double neighbor_gap = pitch - width;
    double theta_array;
    if (neighbor_gap > 0.0) {
        theta_array = atan(neighbor_gap / depth);
    } else {
        theta_array = 0.0; /* trenches touch, no sidewall flux */
    }

    *theta_max = (theta_single < theta_array) ? theta_single : theta_array;
    return 0;
}

/* ============================================================================
 * L6: Rotation Averaging and Uniformity
 * ===========================================================================*/

int prof_rotation_averaged_thickness(double r_sub, double h, double r_off,
                                      size_t n_steps, double *d_ratio)
{
    if (d_ratio == NULL) return -1;
    if (h <= 0.0 || n_steps < 4) return -1;

    /* Rotational averaging for off-axis source:
     *
     * Substrate at radius R_off from chamber center rotates at omega.
     * Source is at chamber center at height h above substrate plane.
     *
     * Averaging: d(r) = (1/2*pi) * integral_0^(2*pi) d(r, phi, R_off) d(phi)
     *
     * At each rotational position, the distance from source is:
     *   rho^2 = (R_off + r_sub*cos(phi))^2 + (r_sub*sin(phi))^2
     *         = R_off^2 + r_sub^2 + 2*R_off*r_sub*cos(phi)
     */

    double sum = 0.0;
    for (size_t i = 0; i < n_steps; i++) {
        double phi = 2.0 * M_PI * (double)i / (double)n_steps;

        double dx = r_off + r_sub * cos(phi);
        double dy = r_sub * sin(phi);
        double rho = sqrt(dx*dx + dy*dy);

        double rr = rho / h;
        double contrib = 1.0 / pow(1.0 + rr * rr, 1.5);
        sum += contrib;
    }

    *d_ratio = sum / (double)n_steps;
    return 0;
}

int prof_uniformity_metrics(const WaferProfile *wp)
{
    if (wp == NULL) return -1;
    /* Uniformity metrics are stored directly in the struct.
     * The caller must have populated the data and computed
     * mean, std_dev, etc. beforehand via prof_wafer_profile_init().
     */
    return 0;
}

int prof_wafer_profile_init(double *x, double *y, double *t, size_t n,
                             WaferProfile *wp)
{
    if (x == NULL || y == NULL || t == NULL || wp == NULL) return -1;
    if (n < 2) return -1;

    wp->x_pos = (double *)calloc(n, sizeof(double));
    wp->y_pos = (double *)calloc(n, sizeof(double));
    wp->thickness = (double *)calloc(n, sizeof(double));

    if (wp->x_pos == NULL || wp->y_pos == NULL || wp->thickness == NULL) {
        free(wp->x_pos); free(wp->y_pos); free(wp->thickness);
        return -1;
    }

    wp->n_points = n;
    double sum = 0.0, sum_sq = 0.0;
    double t_min = t[0], t_max = t[0];

    for (size_t i = 0; i < n; i++) {
        wp->x_pos[i] = x[i];
        wp->y_pos[i] = y[i];
        wp->thickness[i] = t[i];

        sum += t[i];
        sum_sq += t[i] * t[i];

        if (t[i] < t_min) t_min = t[i];
        if (t[i] > t_max) t_max = t[i];
    }

    wp->mean = sum / (double)n;
    double variance = sum_sq / (double)n - wp->mean * wp->mean;
    if (variance < 0.0) variance = 0.0;
    wp->std_dev = sqrt(variance);
    wp->min_thick = t_min;
    wp->max_thick = t_max;

    if (wp->mean > 0.0) {
        wp->uniformity_3sigma = 3.0 * wp->std_dev / wp->mean * 100.0;
        wp->range_over_mean = (t_max - t_min) / wp->mean;
    } else {
        wp->uniformity_3sigma = 0.0;
        wp->range_over_mean = 0.0;
    }

    return 0;
}

void prof_wafer_profile_free(WaferProfile *wp)
{
    if (wp == NULL) return;
    free(wp->x_pos);
    free(wp->y_pos);
    free(wp->thickness);
    wp->x_pos = NULL;
    wp->y_pos = NULL;
    wp->thickness = NULL;
    wp->n_points = 0;
}

int prof_max_aspect_ratio(double angular_spread, double *AR_max)
{
    if (AR_max == NULL) return -1;
    if (angular_spread <= 0.0) {
        *AR_max = 0.0; /* purely directional: no step coverage possible */
        return 0;
    }
    if (angular_spread >= M_PI/2.0) {
        *AR_max = INFINITY; /* isotropic: any AR can be filled */
        return 0;
    }

    /* Maximum fillable aspect ratio for ballistic transport:
     * AR_max = 1 / (2 * tan(theta_spread))
     *
     * Derivation: for a trench of width w and depth d,
     * the bottom is visible for angles up to atan(w/(2d)).
     * Setting atan(w/(2d)) = theta_spread gives AR_max.
     */
    *AR_max = 1.0 / (2.0 * tan(angular_spread));
    return 0;
}

int prof_general_point_thickness(double x, double y, double z_src,
                                  double d0, int source_type,
                                  double *thickness)
{
    if (thickness == NULL) return -1;
    if (z_src <= 0.0 || d0 < 0.0) return -1;

    /* General cosine-law thickness at point (x,y) on substrate
     * from source at (0, 0, z_src).
     *
     * r^2 = x^2 + y^2 + z_src^2
     *
     * Point source: d = d0 * z_src / r^3
     * Small area:   d = d0 * z_src^2 / r^4
     */
    double r2 = x*x + y*y + z_src*z_src;
    double r = sqrt(r2);

    if (source_type == 0) {
        /* Point source: cos(theta) / r^2 = z_src / r^3 */
        *thickness = d0 * z_src / (r * r * r);
    } else {
        /* Small area: cos(phi)*cos(theta) / r^2 = z_src^2 / r^4 */
        *thickness = d0 * z_src * z_src / (r2 * r2);
    }

    return 0;
}

int prof_line_of_sight_mask(double x, double y, double z_sub,
                             const ShadowMask *mask, double z_src,
                             int *visible)
{
    if (mask == NULL || visible == NULL) return -1;
    if (z_src <= 0.0 || z_sub <= 0.0 || z_src <= z_sub) return -1;

    /* Check if point (x, y, z_sub) has line-of-sight to source at (0, 0, z_src)
     * through a mask with opening [mask_offset_x +/- mask_opening_width/2]
     * at height z_mask = z_sub + mask_height.
     */

    double z_mask = z_sub + mask->mask_height;

    if (z_mask >= z_src || z_mask <= z_sub) {
        /* Mask is not between substrate and source */
        *visible = 1;
        return 0;
    }

    /* Project substrate point to mask plane along line to source */
    double t = (z_src - z_mask) / (z_src - z_sub);
    double x_mask = x * t;
    double y_mask = y * t;

    /* Check if projected point falls within mask opening */
    double half_opening = mask->mask_opening_width / 2.0;
    double x_rel = x_mask - mask->mask_offset_x;

    if (fabs(x_rel) <= half_opening && fabs(y_mask) <= half_opening) {
        *visible = 1;
    } else {
        *visible = 0;
    }

    return 0;
}
