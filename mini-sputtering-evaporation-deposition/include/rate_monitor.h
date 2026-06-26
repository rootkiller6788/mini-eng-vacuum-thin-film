/**
 * @file rate_monitor.h
 * @brief Deposition Rate Monitoring and Control -- QCM and Optical Methods
 *
 * Real-time monitoring of deposition rate and film thickness is critical
 * for process control in thin film manufacturing. This module implements
 * the physics models for the two most common monitoring techniques.
 *
 * References:
 *   - Lu, C. & Czanderna, A.W. (1984) "Applications of Piezoelectric
 *     Quartz Crystal Microbalances", Elsevier
 *   - Macleod, H.A. (2010) "Thin-Film Optical Filters", 4th Ed, CRC Press
 *   - Ohannlon, J.F. (2003) "A User Guide to Vacuum Technology", 3rd Ed
 */

#ifndef RATE_MONITOR_H
#define RATE_MONITOR_H

#include <stddef.h>

/* ============================================================================
 * L1: Data Structures
 * ===========================================================================*/

/**
 * @brief Quartz Crystal Microbalance (QCM) sensor properties
 */
typedef struct {
    double f0;                /* Fundamental resonant frequency [Hz] */
    double rho_q;             /* Quartz density [kg/m^3] (2650) */
    double mu_q;              /* Quartz shear modulus [Pa] (2.947e10) */
    double Z_q;               /* Acoustic impedance [kg/(m^2*s)] */
    double N_q;               /* Frequency constant [Hz*m] (f0*t_q/2) */
    double electrode_area;    /* Active electrode area [m^2] */
    double temp_coefficient;  /* Temperature coefficient [Hz/K] */
    double stress_coefficient; /* Stress sensitivity [Hz/Pa] */
} QCMSensor;

/**
 * @brief QCM measurement with error estimates
 */
typedef struct {
    double frequency;         /* Current frequency [Hz] */
    double frequency_shift;   /* df = f - f0 [Hz] */
    double mass_per_area;     /* Deposited mass per area [kg/m^2] */
    double thickness_sauerbrey; /* Thickness via Sauerbrey [m] */
    double thickness_zmatch;  /* Thickness via Z-match [m] */
    double rate;              /* Instantaneous rate [Hz/s] or [m/s] */
    double accumulated_mass;  /* Total mass deposited [kg] */
    int    z_match_valid;     /* 1 if Z-match is within valid range */
} QCMReading;

/**
 * @brief PID rate controller for deposition
 */
typedef struct {
    double Kp;                /* Proportional gain */
    double Ki;                /* Integral gain */
    double Kd;                /* Derivative gain */
    double setpoint;          /* Target rate [Angstrom/s] */
    double integral;          /* Accumulated integral error */
    double prev_error;        /* Previous error for derivative */
    double output_min;        /* Minimum output (0%) */
    double output_max;        /* Maximum output (100%) */
    double dt;                /* Time step [s] */
    int    anti_windup;       /* Anti-windup enabled flag */
} PIDController;

/**
 * @brief Optical monitoring configuration
 */
typedef struct {
    double wavelength;        /* Monitoring wavelength [m] */
    double angle;             /* Incidence angle [rad] */
    double n_sub;             /* Substrate refractive index */
    double k_sub;             /* Substrate extinction coefficient */
    double n_film;            /* Film refractive index */
    double k_film;            /* Film extinction coefficient */
    int    polarization;      /* 0=s-polarized, 1=p-polarized */
} OpticalConfig;

/**
 * @brief Optical monitoring result (reflectance/transmittance)
 */
typedef struct {
    double reflectance;       /* Reflectance at current thickness */
    double transmittance;     /* Transmittance at current thickness */
    double turning_point;     /* Next turning point thickness [m] */
    int    is_extremum;       /* 1 if at reflectance extremum */
    int    half_wave_count;   /* Number of half-wave periods */
    double phase_thickness;   /* Optical phase thickness = 2*pi*n*d/lambda */
} OpticalReading;

/* ============================================================================
 * L2-L5: Rate Monitor Functions
 * ===========================================================================*/

/**
 * Compute QCM frequency constant:
 *   N_q = f0 * t_q / 2 = f0 * sqrt(rho_q/mu_q) / 2
 */
int qcm_frequency_constant(const QCMSensor *sensor, double *N_q_out);

/**
 * Sauerbrey equation for small mass loading (df/f0 < 2%):
 *   df = -2 * f0^2 * dm_A / (Z_q)  where Z_q = sqrt(rho_q * mu_q)
 */
int qcm_sauerbrey_shift(const QCMSensor *sensor, double mass_per_area,
                         double *df_out);

/**
 * Inverse Sauerbrey: mass from frequency shift
 */
int qcm_sauerbrey_mass(const QCMSensor *sensor, double df,
                        double *mass_per_area_out);

/**
 * Z-match equation for thick films (Miller & Bolef, 1968):
 *   dm_A = (rho_q * Z_q / (2*pi * f * Z_film)) *
 *          atan(Z_film * tan(pi * (f_q - f) / f_q))
 *
 * where Z_film = sqrt(rho_film * mu_film) is acoustic impedance of film.
 *
 * This corrects the Sauerbrey equation for viscoelastic effects
 * and acoustic impedance mismatch.
 */
int qcm_zmatch_mass(const QCMSensor *sensor, double df,
                     double Z_film, double *mass_per_area_out);

/**
 * Compute thickness from QCM mass using density:
 *   d = dm_A / rho_film
 */
int qcm_thickness(double mass_per_area, double rho_film,
                   double *thickness_out);

/**
 * Compute instantaneous deposition rate from successive QCM readings:
 *   R = (df2 - df1) / (t2 - t1) * sensitivity_factor
 */
int qcm_rate_from_readings(double df1, double df2, double dt,
                            const QCMSensor *sensor, double *rate_out);

/**
 * Temperature compensation for QCM:
 *   df_corrected = df_measured - TC * (T - T_ref)
 *
 * AT-cut quartz has a cubic T-f curve optimized near room temperature.
 */
int qcm_temp_compensation(const QCMSensor *sensor, double df_measured,
                           double T, double T_ref, double *df_corrected);

/**
 * Initialize a QCM sensor with standard AT-cut quartz parameters.
 */
QCMSensor qcm_sensor_standard(double f0, double electrode_diameter);

/**
 * Initialize PID controller with gains and limits.
 */
void pid_init(PIDController *pid, double Kp, double Ki, double Kd,
              double setpoint, double dt, double out_min, double out_max);

/**
 * Compute PID output for rate control:
 *   u = Kp*e + Ki*integral(e)*dt + Kd*(e - e_prev)/dt
 */
double pid_compute(PIDController *pid, double measured_rate);

/**
 * Reset PID controller state.
 */
void pid_reset(PIDController *pid);

/**
 * Optical admittance of a single layer:
 * The optical behavior of a thin film is determined by interference
 * of multiply reflected beams within the film.
 *
 * Characteristic matrix method for single layer:
 *   [B; C] = [cos(delta), i*sin(delta)/y1; i*y1*sin(delta), cos(delta)] * [1; y_sub]
 */
int optical_admittance(const OpticalConfig *cfg, double thickness,
                        double *Y_real, double *Y_imag);

/**
 * Reflectance of a single-layer thin film:
 *   R = |(y0 - Y)/(y0 + Y)|^2
 *
 * where y0 is the admittance of the incident medium,
 * Y = C/B is the admittance of the film-substrate combination.
 */
int optical_reflectance(const OpticalConfig *cfg, double thickness,
                         double *R_out);

/**
 * Transmittance of a single-layer thin film:
 *   T = (4*y0*Re(y_sub)) / |(y0*B + C)|^2
 */
int optical_transmittance(const OpticalConfig *cfg, double thickness,
                           double *T_out);

/**
 * Find the optical thickness for the next reflectance turning point
 * (quarter-wave or half-wave thickness).
 *
 * Quarter-wave: n*d = lambda/4  => d = lambda/(4*n)
 * Half-wave:    n*d = lambda/2  => d = lambda/(2*n)
 */
int optical_turning_point(const OpticalConfig *cfg, int which,
                           double *d_next);

/**
 * Complete optical monitoring reading at current thickness.
 */
int optical_monitor_read(const OpticalConfig *cfg, double thickness,
                          OpticalReading *reading);

/**
 * Determine the optical constants (n, k) from reflectance and
 * transmittance measurements at a single wavelength.
 *
 * For k << n (weakly absorbing film):
 *   n^2 = N_s + sqrt(N_s^2 - n_s^2)
 *   where N_s = 2*n_s*(T_min - T_max)/(T_min*T_max) + (n_s^2+1)/2
 */
int optical_determine_n(double R, double T, double n_sub,
                         double *n_film_out);

/**
 * Optical admittance of incident medium:
 *   y0_s = n0 * cos(theta0)  for s-polarization
 *   y0_p = n0 / cos(theta0)  for p-polarization
 */
int optical_incident_admittance(double n0, double theta,
                                 int polarization, double *y0_out);

/**
 * Optical admittance of substrate:
 *   y_sub_s = (n_sub - i*k_sub) * cos(theta_sub)
 *   y_sub_p = (n_sub - i*k_sub) / cos(theta_sub)
 */
int optical_substrate_admittance(const OpticalConfig *cfg, double *y_real,
                                  double *y_imag);

/**
 * Compute the process capability index Cpk for deposition uniformity.
 *
 * Cpk = min((USL - mu)/(3*sigma), (mu - LSL)/(3*sigma))
 *
 * Used for semiconductor manufacturing quality control.
 */
int dep_process_capability(double mu, double sigma, double LSL, double USL,
                            double *cpk_out);

/**
 * Compute the moving average rate for noise reduction:
 *   R_avg[n] = alpha * R_raw[n] + (1-alpha) * R_avg[n-1]
 */
double rate_ema_filter(double R_raw, double R_prev, double alpha);

/**
 * Rate stability assessment:
 * Returns the coefficient of variation (sigma/mu) over the
 * measurement window, as a percentage.
 */
int rate_stability(const double *rate_history, size_t n,
                    double *cv_pct_out);

/**
 * Deposition endpoint detection via rate drop:
 * When rate drops below threshold fraction of peak rate,
 * deposition is considered complete.
 */
int rate_endpoint_detect(const double *rate_history, size_t n,
                          double threshold_fraction, int *endpoint_index);

#endif /* RATE_MONITOR_H */
