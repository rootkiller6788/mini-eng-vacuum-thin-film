/**
 * @file film_profile.h
 * @brief Thin Film Thickness Profile, Step Coverage, and Shadowing
 *
 * Models the geometric distribution of film thickness across substrates
 * and inside surface features (trenches, vias). Critical for semiconductor
 * interconnect metallization and MEMS fabrication.
 *
 * References:
 *   - Ohring, M. (2002) "Materials Science of Thin Films", 2nd Ed, Ch. 5, 8
 *   - Blech, I.A. (1970) "Step Coverage by Vapor Deposited Thin Films"
 *   - McConica, C.M. (1990) "Step Coverage in CVD"
 */

#ifndef FILM_PROFILE_H
#define FILM_PROFILE_H

#include <stddef.h>

/* ============================================================================
 * L1: Data Structures
 * ===========================================================================*/

/**
 * @brief Point source deposition geometry
 */
typedef struct {
    double h;               /* Source-to-substrate vertical distance [m] */
    double r_sub;           /* Radial position on substrate [m] */
    double cos_theta;       /* cos of incidence angle */
    double cos_phi;         /* cos of emission angle */
    double line_of_sight;   /* Direct line-of-sight distance [m] */
} SourceGeometry;

/**
 * @brief Trench cross-section for step coverage
 */
typedef struct {
    double width;           /* Trench opening width [m] */
    double depth;           /* Trench depth [m] */
    double bottom_radius;   /* Bottom corner radius [m] */
    double sidewall_angle;  /* Sidewall angle from horizontal [rad] */
    double overhang_width;  /* Overhang width at top [m] */
    int    symmetry;        /* 0=single trench, 1=symmetric half, 2=dense array */
} TrenchCrossSection;

/**
 * @brief Step coverage result at key positions
 */
typedef struct {
    double t_top;           /* Thickness at top surface [m] */
    double t_sidewall;      /* Thickness at mid-sidewall [m] */
    double t_bottom_center; /* Thickness at bottom center [m] */
    double t_bottom_corner; /* Thickness at bottom corner [m] */
    double step_coverage;   /* Bottom coverage = t_bottom/t_top */
    double sidewall_coverage; /* t_sidewall/t_top */
    double conformality;    /* min(thickness)/max(thickness) in feature */
    double aspect_ratio;    /* depth/width */
    double bread_loaf_ratio; /* overhang_width/width */
} StepCoverage;

/**
 * @brief Thickness distribution across a wafer
 */
typedef struct {
    double *x_pos;          /* X positions [m] */
    double *y_pos;          /* Y positions [m] */
    double *thickness;      /* Thickness at each (x,y) [m] */
    size_t  n_points;       /* Number of measurement points */
    double mean;            /* Mean thickness [m] */
    double std_dev;         /* Standard deviation [m] */
    double min_thick;       /* Minimum thickness [m] */
    double max_thick;       /* Maximum thickness [m] */
    double uniformity_3sigma; /* 3*sigma/mean * 100% */
    double range_over_mean;   /* (max-min)/mean */
} WaferProfile;

/**
 * @brief Shadowing mask configuration
 */
typedef struct {
    double mask_height;          /* Mask height above substrate [m] */
    double mask_opening_width;   /* Opening width [m] */
    double mask_thickness;       /* Mask thickness [m] */
    double mask_offset_x;        /* Lateral offset [m] */
} ShadowMask;

/* ============================================================================
 * L2-L5: Profile Functions
 * ===========================================================================*/

/**
 * Cosine law thickness ratio at a point on flat substrate
 * from a point source:
 *   d/d0 = 1 / (1 + (r/h)^2)^(3/2)    [point source]
 *   d/d0 = cos(phi)*cos(theta) / (1 + (r/h)^2)  [small area source]
 */
int prof_cosine_point_source(double r, double h, int source_type,
                              double *d_ratio);

/**
 * Thickness distribution for a planetary rotation system.
 * Computes time-averaged thickness across substrate radius.
 */
int prof_planetary_distribution(double r_sub, double h, double R_planet,
                                 double omega_ratio, size_t n_steps,
                                 double *d_ratio);

/**
 * Step coverage in a rectangular trench with purely ballistic transport
 * (no gas phase scattering, no surface diffusion).
 *
 * Based on line-of-sight visibility from the source.
 * Assumes isotropic (cosine) arrival distribution at trench opening.
 */
int prof_ballistic_step_coverage(const TrenchCrossSection *trench,
                                  double angular_spread,
                                  StepCoverage *sc);

/**
 * Step coverage with re-emission (sticking coefficient < 1).
 * Atoms that don't stick on first impact can re-emit and deposit
 * deeper in the feature, improving bottom coverage.
 *
 * Uses mean free path approach: effective sticking prob at
 * bottom = alpha * exp(-d/lambda_surface)
 */
int prof_reemission_step_coverage(const TrenchCrossSection *trench,
                                   double sticking_coeff,
                                   StepCoverage *sc);

/**
 * Overhang (bread-loafing) model:
 * As film grows on top surface, the trench opening narrows.
 * Overhang width grows as: w_oh(t) = R_top * t * tan(theta_arrival)
 */
int prof_overhang_growth(double top_rate, double time,
                          double arrival_angle, double initial_width,
                          double *overhang_width, double *closing_time);

/**
 * Shadow effect from mask edge on substrate:
 *   d(x)/d0 = 0.5 * [1 + erf((x - x_shadow)/sigma)]
 *
 * where x_shadow is the geometric shadow edge and sigma
 * accounts for finite source size and penumbra.
 */
int prof_shadow_edge(double x, double x_shadow, double sigma,
                      double *d_ratio);

/**
 * Penumbra width from extended source:
 *   w_pen = s * h_mask / h_source
 *
 * where s is source size, h_mask is mask height above substrate,
 * h_source is source-to-mask distance.
 */
int prof_penumbra_width(double source_size, double h_mask,
                         double h_source, double *w_pen);

/**
 * Conformality metric for a feature:
 *   C = t_bottom / t_top   (step coverage ratio)
 *   C >= 0.8 is considered "conformal" for most applications
 */
int prof_conformality(const StepCoverage *sc, double *C_out,
                       int *is_conformal);

/**
 * V-groove / V-shaped trench deposition model:
 * For anisotropic arrival (small angular spread), the sidewall
 * thickness varies as d(phi) = d0 * cos(phi - alpha)
 * where alpha is the sidewall inclination.
 */
int prof_vgroove_coverage(double aspect_ratio, double sidewall_angle,
                           double angular_spread,
                           StepCoverage *sc);

/**
 * Array shadowing effect: dense trenches exhibit mutual shadowing.
 * The effective arrival angle at the bottom of a trench is limited
 * by the neighboring trench walls.
 *
 * theta_max = atan(width / depth) for single trench
 * theta_max = atan(width / (2*depth)) for dense symmetric array
 */
int prof_array_shadow_angle(double width, double depth, double pitch,
                             double *theta_max);

/**
 * Rotational averaging: thickness distribution for a rotating
 * substrate with off-axis source.
 *
 * d(r) = (1/(2*pi)) * integral_0^(2*pi) d(r, theta) d(theta)
 */
int prof_rotation_averaged_thickness(double r_sub, double h, double r_off,
                                      size_t n_steps, double *d_ratio);

/**
 * Compute thickness uniformity metrics from wafer profile.
 */
int prof_uniformity_metrics(const WaferProfile *wp);

/**
 * Fill a WaferProfile from xy-thickness data.
 */
int prof_wafer_profile_init(double *x, double *y, double *t, size_t n,
                             WaferProfile *wp);

/**
 * Free wafer profile memory.
 */
void prof_wafer_profile_free(WaferProfile *wp);

/**
 * Aspect ratio limitation for PVD:
 * Maximum fillable aspect ratio given arrival angular distribution:
 *   AR_max = 1 / (2 * tan(theta_spread))
 */
int prof_max_aspect_ratio(double angular_spread, double *AR_max);

/**
 * Film thickness from cosine law at any point (x,y) on substrate
 * from a source at (0,0,z_src). General formula.
 */
int prof_general_point_thickness(double x, double y, double z_src,
                                  double d0, int source_type,
                                  double *thickness);

/**
 * Geometric shadowing by a line-of-sight mask:
 * Returns 0 if point (x,y) is in shadow, 1 if visible from source.
 */
int prof_line_of_sight_mask(double x, double y, double z_sub,
                             const ShadowMask *mask, double z_src,
                             int *visible);

#endif /* FILM_PROFILE_H */
