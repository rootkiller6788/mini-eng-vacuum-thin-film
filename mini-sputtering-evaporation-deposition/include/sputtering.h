/**
 * @file sputtering.h
 * @brief Physical Sputtering Theory - Sigmund Linear Cascade Model
 *
 * Sputtering is the ejection of atoms from a solid target surface by
 * energetic ion bombardment. This is the primary mechanism for physical
 * vapor deposition (PVD) in semiconductor and optical coating industries.
 *
 * Key references:
 *   - Sigmund, P. (1969) Phys. Rev. 184, 383. "Theory of Sputtering I."
 *   - Ohring, M. (2002) "Materials Science of Thin Films", 2nd Ed.
 *   - Lieberman & Lichtenberg (2005) "Principles of Plasma Discharges"
 */

#ifndef SPUTTERING_H
#define SPUTTERING_H

#include <stddef.h>

/* Physical constants */
#define SPUT_M_AMU      1.66053906660e-27   /* kg per amu */
#define SPUT_E_CHARGE   1.602176634e-19     /* elementary charge [C] */
#define SPUT_NA         6.02214076e23       /* Avogadro number */
#define SPUT_KB         1.380649e-23        /* Boltzmann constant [J/K] */
#define SPUT_A0         5.29177210903e-11   /* Bohr radius [m] */
#define SPUT_E0         8.8541878128e-12    /* vacuum permittivity [F/m] */

/* ============================================================================
 * L1: Core Data Structures - Sputtering Definitions
 * ===========================================================================*/

/**
 * @brief Target material properties for sputtering calculations
 */
typedef struct {
    double Z1;            /* Atomic number of incident ion */
    double M1;            /* Mass of incident ion [amu] */
    double Z2;            /* Atomic number of target atom */
    double M2;            /* Mass of target atom [amu] */
    double Us;            /* Surface binding energy [eV] */
    double rho;           /* Target atom density [atoms/m^3] */
    double E_th;          /* Sputter threshold energy [eV] */
    double molar_mass;    /* Molar mass [kg/mol] */
} SputterMaterial;

/**
 * @brief Sputtering yield result structure
 */
typedef struct {
    double Y_total;       /* Total sputtering yield [atoms/ion] */
    double Y_energy;      /* Energy-dependent component */
    double Y_angular;     /* Angular enhancement factor */
    double E_reduced;     /* Reduced energy epsilon (Lindhard) */
    double alpha_energy;  /* Sigmund alpha(E) efficiency factor */
    double nuclear_stop;  /* Nuclear stopping cross-section Sn(eps) [eV*m^2] */
} SputterYield;

/**
 * @brief Ion beam parameters
 */
typedef struct {
    double energy;        /* Incident ion energy [eV] */
    double theta;         /* Angle of incidence [rad] from surface normal */
    double flux;          /* Ion flux [ions/(m^2*s)] */
    double current_density; /* Ion current density [A/m^2] */
} IonBeam;

/**
 * @brief Sputter rate and deposition rate estimate
 */
typedef struct {
    double sputter_rate;      /* Target erosion rate [m/s] */
    double atom_flux;         /* Sputtered atom flux [atoms/(m^2*s)] */
    double deposition_rate;   /* Deposition rate on substrate [m/s] */
    double power_density;     /* Applied power density [W/m^2] */
    double target_yield_rate; /* Atoms per unit power [atoms/J] */
} SputterRate;

/**
 * @brief Magnetron sputtering configuration
 */
typedef struct {
    double power;         /* Applied power [W] */
    double voltage;       /* Target voltage [V] */
    double pressure;      /* Working gas pressure [Pa] */
    double B_field;       /* Magnetic field strength at target [T] */
    double erosion_area;  /* Erosion track area [m^2] */
    double target_substrate_dist; /* Target-to-substrate distance [m] */
} MagnetronConfig;

/**
 * @brief Target erosion profile (racetrack)
 */
typedef struct {
    double *radius;       /* Radial positions [m] */
    double *depth;        /* Erosion depth at each radius [m] */
    size_t  n_points;     /* Number of profile points */
    double max_depth;     /* Maximum erosion depth [m] */
    double half_width;    /* Half-width of erosion track [m] */
    double center_radius; /* Center radius of erosion track [m] */
} ErosionProfile;

/* L2: Core Sputtering Functions */

int sput_reduced_energy(const SputterMaterial *mat, double E, double *eps_out);
int sput_nuclear_stopping(double eps, double *Sn_out);
int sput_sigmund_yield(const SputterMaterial *mat, double E, double theta, SputterYield *yield);
int sput_threshold_energy(const SputterMaterial *mat, double *E_th_out);
int sput_angular_yield(const SputterMaterial *mat, double theta, double Y0, double *Y_theta_out);
int sput_energy_transfer_factor(double M1, double M2, double *gamma_out);
int sput_rate_from_beam(const SputterMaterial *mat, const IonBeam *beam, SputterRate *rate);
int sput_preferential_ratio(double Y_A, double Y_B, double C_A_bulk, double C_A_surf, double *ratio_out);
int sput_dc_power(double voltage, double current_density, double area, double *power_out);
int sput_magnetron_rate(const SputterMaterial *mat, const MagnetronConfig *cfg, SputterRate *rate);
int sput_target_utilization(const ErosionProfile *profile, double thickness, double *util_out);
int sput_resputtering_fraction(double pressure, double distance, double sigma_i, double T_gas, double *f_resput_out);
int sput_matsunami_yield(const SputterMaterial *mat, double E, double *Y_mat);
int sput_displacement_cascade(double E_ion, double E_d, double *N_d_out);
int sput_projected_range(double M1, double M2, double E_ion, double *Rp_out);
void sput_erosion_profile_free(ErosionProfile *profile);
SputterMaterial sput_material_Al(void);
SputterMaterial sput_material_Cu(void);
SputterMaterial sput_material_Ti(void);
SputterMaterial sput_material_W(void);
SputterMaterial sput_material_SiO2(void);
SputterMaterial sput_material_Si(void);
int sput_rf_self_bias(double V_rf_peak, double A_target, double A_ground, double *V_dc_out);
int sput_reactive_critical_flow(double k_rate, double pressure, double S_pump, double A_ratio, double *Q_crit);

#endif /* SPUTTERING_H */
