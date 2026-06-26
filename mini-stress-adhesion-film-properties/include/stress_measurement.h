/**
 * @file stress_measurement.h
 * @brief Thin Film Stress Measurement — XRD, Curvature, Raman, FIB-DIC
 *
 * Accurate measurement of thin film stress is essential for process control,
 * reliability prediction, and failure analysis. The primary techniques are:
 *
 *   1. Wafer curvature (Stoney) — the most common, non-destructive
 *   2. X-ray diffraction (sin²ψ method) — phase-specific, requires crystalline
 *   3. Raman spectroscopy — stress shifts phonon frequency (Si, diamond, graphene)
 *   4. FIB-DIC (focused ion beam + digital image correlation) — local, destructive
 *   5. Micro-cantilever deflection — MEMS-scale
 *
 * The XRD sin²ψ method determines stress from lattice strain:
 *   d_φψ - d_0
 *   ---------- = (1+ν)/E · σ_φ · sin²ψ - ν/E · (σ_11 + σ_22)
 *       d_0
 *
 * where d_φψ is the d-spacing measured at tilt angles φ, ψ.
 *
 * References:
 *   - Noyan, I.C. & Cohen, J.B. (1987) Residual Stress, Springer
 *   - Cullity, B.D. & Stock, S.R. (2001) Elements of X-Ray Diffraction, 3rd Ed
 *   - Wolf, I.D. (1996) Semicond. Sci. Technol. 11:139 (micro-Raman)
 *   - Korsunsky, A.M. et al. (2009) J. Strain Anal. 44:26 (FIB-DIC)
 */

#ifndef STRESS_MEASUREMENT_H
#define STRESS_MEASUREMENT_H

#include "thin_film_stress.h"
#include <stddef.h>

/* =========================================================================
 * L1: Measurement Data Structures
 * ========================================================================= */

/** Curvature measurement methods */
typedef enum {
    CURVATURE_LASER_SCAN  = 0,  /* scanning laser reflectometry */
    CURVATURE_CAPACITIVE  = 1,  /* multi-point capacitive sensor */
    CURVATURE_OPTICAL_INT = 2,  /* optical interferometry */
    CURVATURE_STYLUS      = 3,  /* mechanical profilometry */
    CURVATURE_GRID_REFLECT = 4 /* grid reflection (MOSS) */
} CurvatureMethod;

/** Wafer curvature measurement result */
typedef struct {
    double curvature_x;         /* κ_x [m^-1] */
    double curvature_y;         /* κ_y [m^-1] */
    double curvature_avg;       /* average curvature [m^-1] */
    double curvature_asymmetry; /* asymmetry metric */
    double bow_value;           /* bow [m] */
    double wafer_thickness;     /* t_s [m] */
    double wafer_diameter;      /* D [m] */
    int    n_scan_lines;        /* number of scan lines measured */
    CurvatureMethod method;
} CurvatureMeasurement;

/** XRD sin²ψ measurement point */
typedef struct {
    double psi;                 /* tilt angle ψ [radians] */
    double phi;                 /* rotation angle φ [radians] */
    double d_spacing;           /* measured d-spacing [m] */
    double two_theta;           /* diffraction angle 2θ [radians] */
    double peak_width;          /* FWHM [radians] */
    double intensity;           /* normalized intensity */
} XRDSinPsiPoint;

/** XRD stress measurement configuration */
typedef struct {
    double wavelength;           /* λ: X-ray wavelength [m] */
    double hkl_d0;              /* unstressed d-spacing [m] */
    double h;                    /* Miller index h */
    double k;                    /* Miller index k */
    double l;                    /* Miller index l */
    double elastic_modulus_hkl;  /* E_hkl [Pa], diffraction elastic constant */
    double poisson_hkl;          /* ν_hkl */
    double S1_hkl;              /* -ν/E for this reflection */
    double S2_hkl_half;          /* (1+ν)/(2E) for this reflection */
} XRDConfig;

/** XRD sin²ψ analysis result */
typedef struct {
    double stress_phi;          /* σ_φ: in-plane stress [Pa] */
    double stress_phi_err;      /* uncertainty [Pa] */
    double d0_refined;          /* refined stress-free d-spacing [m] */
    double slope;               /* d vs sin²ψ slope */
    double intercept;
    double r_squared;           /* goodness of linear fit */
    double shear_stress_13;     /* τ_13: out-of-plane shear */
    double shear_stress_23;     /* τ_23: out-of-plane shear */
    int    has_shear;           /* ψ-splitting detected */
    double stress_gradient;     /* d(σ)/dz [Pa/m], from multi-reflection */
} XRDStressResult;

/** Raman stress measurement parameters */
typedef struct {
    double laser_wavelength;    /* λ [m] */
    double phonon_freq_ref;     /* ω_0: unstressed phonon frequency [cm^-1] */
    double phonon_freq_measured; /* ω: measured phonon frequency [cm^-1] */
    double raman_coefficient;   /* A: stress coefficient [cm^-1/GPa] */
    double polarization_angle;  /* incident polarization [radians] */
    double analyser_angle;      /* analyser angle [radians] */
    int    is_biaxial;          /* 1 for equibiaxial, 0 for uniaxial */
} RamanStressConfig;

/** FIB-DIC stress measurement result */
typedef struct {
    double trench_depth;        /* FIB trench depth [m] */
    double trench_width;        /* trench width [m] */
    double stress_relaxed_x;    /* in-plane stress x [Pa] */
    double stress_relaxed_y;    /* in-plane stress y [Pa] */
    size_t n_dic_points;
    double displacement_field[]; /* DIC displacement vectors (variable) */
} FIBDICResult;

/** Combined measurement approach with cross-validation */
typedef struct {
    double curvature_stress;    /* from wafer bow [Pa] */
    double xrd_stress;          /* from sin²ψ [Pa] */
    double raman_stress;        /* from Raman shift [Pa] */
    double weighted_average;    /* best estimate [Pa] */
    double uncertainty;         /* combined uncertainty [Pa] */
    double chi_squared;         /* cross-validation metric */
} CombinedStressEstimate;

/* =========================================================================
 * L2: Wafer Curvature Measurement
 * ========================================================================= */

int curvature_from_profile(const double *height_profile,
                           const double *x_positions, size_t n,
                           double *curvature, double *r_squared);

int curvature_multi_scan(const CurvatureMeasurement *measurements,
                         size_t n_scans, CurvatureMeasurement *combined);

int curvature_2d_fit(const double *x_grid, const double *y_grid,
                     const double *height_map, size_t nx, size_t ny,
                     double *kappa_x, double *kappa_y, double *kappa_xy);

double bow_from_curvature(double curvature, double wafer_diameter);

/* =========================================================================
 * L3: XRD sin²ψ Method
 * ========================================================================= */

int xrd_sin2psi_add_measurement(XRDSinPsiPoint *points, size_t *n,
                                size_t capacity, double psi, double phi,
                                double d_spacing);

int xrd_sin2psi_linear_fit(const XRDSinPsiPoint *points, size_t n,
                           const XRDConfig *config,
                           XRDStressResult *result);

int xrd_sin2psi_with_shear(const XRDSinPsiPoint *points_phi0,
                           size_t n0,
                           const XRDSinPsiPoint *points_phi180,
                           size_t n180,
                           const XRDConfig *config,
                           XRDStressResult *result);

int xrd_stress_free_d_spacing(const XRDSinPsiPoint *points, size_t n,
                              const XRDConfig *config,
                              double *d0_out, double *psi_star);

int xrd_multi_reflection_stress(const XRDSinPsiPoint *points, size_t n,
                                const XRDConfig *configs, size_t n_configs,
                                XRDStressResult *result);

int xrd_triaxial_stress(const XRDSinPsiPoint *points, size_t n,
                        const XRDConfig *config,
                        double *sigma11, double *sigma22, double *sigma33);

/* =========================================================================
 * L4: Raman Stress Measurement
 * ========================================================================= */

int raman_stress_uniaxial(const RamanStressConfig *config, double *sigma_out);

int raman_stress_biaxial(const RamanStressConfig *config, double *sigma_out);

int raman_stress_polarized(const RamanStressConfig *config,
                           double *sigma_xx, double *sigma_yy);

double raman_phonon_shift_si(double stress_gpa);

double raman_phonon_shift_diamond(double stress_gpa);

double raman_phonon_shift_graphene(double strain_percent);

/* =========================================================================
 * L5: FIB-DIC & Microscale Methods
 * ========================================================================= */

int fib_dic_ring_core(double trench_radius, double inner_pillar_radius,
                      double trench_depth, double *displacement_field,
                      size_t n_points, double E, double nu,
                      double *sigma_xx, double *sigma_yy);

int fib_dic_slot(double slot_length, double slot_depth,
                 double surface_displacement_max,
                 double E, double nu,
                 double *sigma_relaxed);

int micro_cantilever_stress(double cantilever_length, double cantilever_width,
                            double cantilever_thickness,
                            double tip_deflection,
                            double E, double nu,
                            double *stress_out);

/* =========================================================================
 * L6: Combined Analysis
 * ========================================================================= */

int combine_stress_measurements(double curvature_stress, double curvature_unc,
                                double xrd_stress, double xrd_unc,
                                double raman_stress, double raman_unc,
                                CombinedStressEstimate *best);

double measurement_uncertainty_curvature(double curvature_resolution,
                                         double substrate_thickness,
                                         double film_thickness,
                                         double E_s, double nu_s);

double measurement_uncertainty_xrd(double peak_shift_resolution,
                                   double E_hkl, double nu_hkl,
                                   double psi_range);

const char *curvature_method_name(CurvatureMethod method);

#endif /* STRESS_MEASUREMENT_H */
