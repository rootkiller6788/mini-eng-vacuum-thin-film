/**
 * @file rate_monitor.c
 * @brief Deposition Rate Monitoring and Control — QCM and Optical Methods
 *
 * Implements Quartz Crystal Microbalance (QCM) models (Sauerbrey and
 * Z-match), optical thin-film monitoring (characteristic matrix method),
 * PID rate control, and process capability analysis.
 *
 * These are the primary in-situ metrology tools for thin film
 * deposition in research and semiconductor manufacturing.
 *
 * References:
 *   - Sauerbrey, G. (1959) Z. Phys. 155, 206
 *   - Lu & Lewis (1972) J. Appl. Phys. 43, 4385
 *   - Macleod, H.A. (2010) "Thin-Film Optical Filters", 4th Ed, CRC Press
 */

#include "rate_monitor.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * L1: QCM Sensor Initialization
 * ===========================================================================*/

QCMSensor qcm_sensor_standard(double f0, double electrode_diameter)
{
    QCMSensor s;
    s.f0 = f0;
    s.rho_q = 2648.0;         /* AT-cut quartz density [kg/m^3] */
    s.mu_q = 2.947e10;        /* AT-cut shear modulus [Pa] */
    s.Z_q = sqrt(s.rho_q * s.mu_q); /* ~8.83e6 kg/(m^2*s) */
    s.N_q = 1.668e5 * 100.0;  /* Frequency constant [Hz*m], 1.668e5 Hz*cm */
    s.electrode_area = M_PI * electrode_diameter * electrode_diameter / 4.0;
    s.temp_coefficient = 0.5; /* ~0.5 Hz/K for AT-cut near room temp */
    s.stress_coefficient = 1.0e-11; /* approximate [Hz/Pa] */
    return s;
}

int qcm_frequency_constant(const QCMSensor *sensor, double *N_q_out)
{
    if (sensor == NULL || N_q_out == NULL) return -1;
    if (sensor->f0 <= 0.0) return -1;

    /* Frequency constant for AT-cut quartz:
     * N_q = f0 * t_q / 2 = f0 * sqrt(rho_q / mu_q) / 2
     *
     * where t_q is the crystal thickness.
     * N_q is the product of frequency and half-wavelength thickness.
     */
    *N_q_out = sensor->f0 * sqrt(sensor->rho_q / sensor->mu_q) / 2.0;
    return 0;
}

/* ============================================================================
 * L2: Sauerbrey Equation — Small Mass Loading
 * ===========================================================================*/

int qcm_sauerbrey_shift(const QCMSensor *sensor, double mass_per_area,
                         double *df_out)
{
    if (sensor == NULL || df_out == NULL) return -1;
    if (sensor->f0 <= 0.0) return -1;

    /* Sauerbrey equation (1959):
     *
     * df = - (2 * f0^2) * dm_A / (sqrt(rho_q * mu_q))
     *
     * where:
     *   df = frequency shift [Hz] (negative for added mass)
     *   f0 = fundamental frequency [Hz]
     *   dm_A = mass per unit area [kg/m^2]
     *   rho_q = quartz density (2648 kg/m^3)
     *   mu_q = shear modulus of quartz (2.947e10 Pa)
     *
     * Valid only for df/f0 < 2% (elastic, thin film limit).
     * Beyond this, Z-match correction is required.
     */
    double Z_q = sensor->Z_q;
    if (Z_q <= 0.0) Z_q = sqrt(sensor->rho_q * sensor->mu_q);

    *df_out = -2.0 * sensor->f0 * sensor->f0 * mass_per_area / Z_q;

    return 0;
}

int qcm_sauerbrey_mass(const QCMSensor *sensor, double df,
                        double *mass_per_area_out)
{
    if (sensor == NULL || mass_per_area_out == NULL) return -1;
    if (sensor->f0 <= 0.0) return -1;

    /* Inverse Sauerbrey:
     * dm_A = -df * sqrt(rho_q * mu_q) / (2 * f0^2)
     */
    double Z_q = sensor->Z_q;
    if (Z_q <= 0.0) Z_q = sqrt(sensor->rho_q * sensor->mu_q);

    *mass_per_area_out = -df * Z_q / (2.0 * sensor->f0 * sensor->f0);

    return 0;
}

/* ============================================================================
 * L3: Z-Match — Thick Film Correction
 * ===========================================================================*/

int qcm_zmatch_mass(const QCMSensor *sensor, double df,
                     double Z_film, double *mass_per_area_out)
{
    if (sensor == NULL || mass_per_area_out == NULL) return -1;
    if (sensor->f0 <= 0.0 || Z_film <= 0.0) return -1;

    /* Z-match equation (Lu & Lewis, 1972):
     *
     * dm_A = (rho_q * Z_q) / (2*pi * f_c * Z_film) *
     *        atan( Z_film/Z_q * tan(pi * (f_q - f_c) / f_q) )
     *
     * where:
     *   f_c = f_0 + df (loaded frequency)
     *   Z_q = sqrt(rho_q * mu_q) (quartz acoustic impedance)
     *
     * This equation accounts for the acoustic impedance mismatch
     * between quartz and the deposited film, and is accurate
     * for df/f0 up to ~40%.
     *
     * Reference: Miller & Bolef (1968) J. Appl. Phys. 39, 5815
     */
    double Z_q = sensor->Z_q;
    if (Z_q <= 0.0) Z_q = sqrt(sensor->rho_q * sensor->mu_q);

    double f_c = sensor->f0 + df;
    if (f_c <= 0.0) return -1;

    double Z_ratio = Z_film / Z_q;

    /* Argument for tan and atan */
    double arg = Z_ratio * tan(M_PI * (sensor->f0 - f_c) / sensor->f0);

    /* Guard against overflow in tan() near pi/2 */
    if (fabs(arg) > 1e15) {
        /* Near the singularity, dm_A -> infinity.
         * This corresponds to the crystal being unable to oscillate
         * due to excessive mass loading. */
        *mass_per_area_out = INFINITY;
        return 0;
    }

    double factor = sensor->rho_q * Z_q
                   / (2.0 * M_PI * f_c * Z_ratio * Z_q);
    /* Simplified:
     * factor = sensor->rho_q / (2.0 * M_PI * f_c * Z_ratio)
     */

    *mass_per_area_out = factor * atan(arg);

    return 0;
}

int qcm_thickness(double mass_per_area, double rho_film,
                   double *thickness_out)
{
    if (thickness_out == NULL) return -1;
    if (rho_film <= 0.0) return -1;

    /* d = dm_A / rho_film   [m] */
    *thickness_out = mass_per_area / rho_film;
    return 0;
}

/* ============================================================================
 * L4: Rate Estimation and Temperature Compensation
 * ===========================================================================*/

int qcm_rate_from_readings(double df1, double df2, double dt,
                            const QCMSensor *sensor, double *rate_out)
{
    if (sensor == NULL || rate_out == NULL) return -1;
    if (dt <= 0.0) return -1;

    /* Instantaneous deposition rate from two QCM readings:
     *
     * R = (df2 * S - df1 * S) / dt
     *
     * where S = sqrt(rho_q * mu_q) / (2 * f0^2) is the Sauerbrey
     * sensitivity factor [kg/(m^2*Hz)].
     *
     * In practice: R_Angstrom_per_sec = (df/dt) * 100 / f0^2
     * for 6 MHz crystal with density ~2.65 g/cm^3 film.
     */
    double Z_q = sensor->Z_q;
    if (Z_q <= 0.0) Z_q = sqrt(sensor->rho_q * sensor->mu_q);

    double S = Z_q / (2.0 * sensor->f0 * sensor->f0);

    /* Rate in Hz/s */
    double rate_Hz_per_s = (df2 - df1) / dt;

    /* Convert to m/s via mass sensitivity */
    *rate_out = -rate_Hz_per_s * S / 1000.0; /* [m/s], approximate */

    return 0;
}

int qcm_temp_compensation(const QCMSensor *sensor, double df_measured,
                           double T, double T_ref, double *df_corrected)
{
    if (sensor == NULL || df_corrected == NULL) return -1;

    /* AT-cut quartz temperature characteristic:
     *
     * The AT-cut has a cubic frequency-temperature curve optimized
     * to have zero first-order coefficient near room temperature.
     *
     * df/f0 = a0*(T-T0) + b0*(T-T0)^2 + c0*(T-T0)^3
     *
     * Near 25 degC: a0 ~ 0, b0 ~ -0.5e-9/K^2, c0 ~ 1e-11/K^3
     *
     * For small temperature changes (dT < 10K):
     *   df_corrected = df_measured - TC * (T - T_ref)
     */
    double dT = T - T_ref;

    /* AT-cut cubic model coefficients */
    double a0 = 0.0;        /* zero for AT-cut at 25C */
    double b0 = -5.0e-10;   /* parabolic term [1/K^2] */
    double c0 = 1.1e-11;    /* cubic term [1/K^3] */

    double df_temp = sensor->f0 * (a0 * dT + b0 * dT * dT
                                   + c0 * dT * dT * dT);

    *df_corrected = df_measured - df_temp;
    return 0;
}

/* ============================================================================
 * L5: PID Rate Control
 * ===========================================================================*/

void pid_init(PIDController *pid, double Kp, double Ki, double Kd,
              double setpoint, double dt, double out_min, double out_max)
{
    if (pid == NULL) return;
    pid->Kp = Kp;
    pid->Ki = Ki;
    pid->Kd = Kd;
    pid->setpoint = setpoint;
    pid->integral = 0.0;
    pid->prev_error = 0.0;
    pid->output_min = out_min;
    pid->output_max = out_max;
    pid->dt = dt;
    pid->anti_windup = 1;
}

double pid_compute(PIDController *pid, double measured_rate)
{
    if (pid == NULL) return 0.0;

    /* Error */
    double error = pid->setpoint - measured_rate;

    /* Proportional term */
    double P = pid->Kp * error;

    /* Integral term with anti-windup */
    pid->integral += error * pid->dt;
    double I = pid->Ki * pid->integral;

    /* Derivative term */
    double D = 0.0;
    if (pid->dt > 0.0) {
        D = pid->Kd * (error - pid->prev_error) / pid->dt;
    }
    pid->prev_error = error;

    /* Sum */
    double output = P + I + D;

    /* Output limiting with anti-windup */
    if (output > pid->output_max) {
        output = pid->output_max;
        if (pid->anti_windup) {
            /* Back-calculation anti-windup:
             * Prevent integral from growing when output is saturated */
            pid->integral -= error * pid->dt;
        }
    } else if (output < pid->output_min) {
        output = pid->output_min;
        if (pid->anti_windup) {
            pid->integral -= error * pid->dt;
        }
    }

    return output;
}

void pid_reset(PIDController *pid)
{
    if (pid == NULL) return;
    pid->integral = 0.0;
    pid->prev_error = 0.0;
}

/* ============================================================================
 * L6: Optical Thin-Film Monitoring
 * ===========================================================================*/

int optical_incident_admittance(double n0, double theta,
                                 int polarization, double *y0_out)
{
    if (y0_out == NULL) return -1;
    if (n0 <= 0.0 || theta < 0.0 || theta >= M_PI/2.0) return -1;

    /* Admittance of incident medium:
     *
     * S-polarization: y0 = n0 * cos(theta)
     * P-polarization: y0 = n0 / cos(theta)
     *
     * The admittance is the ratio of magnetic to electric field
     * tangential components at the interface.
     */
    double c = cos(theta);
    if (c <= 0.0) return -1;

    if (polarization == 0) {
        *y0_out = n0 * c;
    } else {
        *y0_out = n0 / c;
    }

    return 0;
}

int optical_substrate_admittance(const OpticalConfig *cfg, double *y_real,
                                  double *y_imag)
{
    if (cfg == NULL || y_real == NULL || y_imag == NULL) return -1;

    double n_sub = cfg->n_sub;
    double k_sub = cfg->k_sub;
    double theta = cfg->angle;

    /* Refracted angle in substrate (Snell law):
     * n0 * sin(theta0) = (n_sub + i*k_sub) * sin(theta_sub)
     *
     * For weakly absorbing substrate (k_sub << n_sub):
     * cos(theta_sub) ≈ sqrt(1 - (n0*sin(theta0)/n_sub)^2)
     */
    double sin_theta_sub = sin(theta) / n_sub;
    double cos_theta_sub_real = sqrt(1.0 - sin_theta_sub * sin_theta_sub);
    if (cos_theta_sub_real <= 0.0) cos_theta_sub_real = 1e-10;

    if (cfg->polarization == 0) {
        /* S-polarization */
        *y_real = n_sub * cos_theta_sub_real;
        *y_imag = -k_sub * cos_theta_sub_real;
    } else {
        /* P-polarization */
        *y_real = n_sub / cos_theta_sub_real;
        *y_imag = -k_sub / cos_theta_sub_real;
    }

    return 0;
}

int optical_admittance(const OpticalConfig *cfg, double thickness,
                        double *Y_real, double *Y_imag)
{
    if (cfg == NULL || Y_real == NULL || Y_imag == NULL) return -1;
    if (cfg->n_film <= 0.0) return -1;
    if (thickness < 0.0) thickness = 0.0;

    /* Characteristic (Herpin) matrix method for a single layer:
     *
     * The optical behavior of a thin film is determined by the
     * interference of multiply-reflected beams within the film.
     *
     * Phase thickness: delta = 2*pi*n*d*cos(theta)/lambda
     *
     * Characteristic matrix:
     *   M = [ cos(delta),   i*sin(delta)/y1 ]
     *       [ i*y1*sin(delta), cos(delta)   ]
     *
     * where y1 is the characteristic admittance of the film:
     *   y1_s = n1 * cos(theta1) (s-polarization)
     *   y1_p = n1 / cos(theta1) (p-polarization)
     *
     * [B; C] = M * [1; y_sub]
     *
     * Input admittance: Y = C/B
     */

    double n = cfg->n_film;
    (void)cfg->k_film;
    double lambda = cfg->wavelength;
    double theta = cfg->angle;

    if (lambda <= 0.0) return -1;

    /* Snell refracted angle in film */
    double sin_theta_f = sin(theta) / n;
    double cos_theta_f = sqrt(1.0 - sin_theta_f * sin_theta_f);
    if (cos_theta_f <= 0.0) cos_theta_f = 1e-10;

    /* Admittance of film */
    double y1;
    if (cfg->polarization == 0) {
        y1 = n * cos_theta_f;
    } else {
        y1 = n / cos_theta_f;
    }

    /* Phase thickness */
    double delta = 2.0 * M_PI * n * thickness * cos_theta_f / lambda;

    /* Substrate admittance */
    double y_sub_real, y_sub_imag;
    if (optical_substrate_admittance(cfg, &y_sub_real, &y_sub_imag) != 0) {
        return -1;
    }

    /* Characteristic matrix multiplication:
     * B = cos(delta) + i*sin(delta)*y_sub/y1
     * C = i*y1*sin(delta) + cos(delta)*y_sub
     */
    double cos_d = cos(delta);
    double sin_d = sin(delta);

    double B_real = cos_d - sin_d * y_sub_imag / y1;
    double B_imag = sin_d * y_sub_real / y1;

    double C_real = cos_d * y_sub_real - sin_d * y1 * y_sub_imag;
    double C_imag = sin_d * y1 + cos_d * y_sub_imag;

    /* Y = C/B */
    double B_mag_sq = B_real * B_real + B_imag * B_imag;
    if (B_mag_sq <= 0.0) return -1;

    *Y_real = (C_real * B_real + C_imag * B_imag) / B_mag_sq;
    *Y_imag = (C_imag * B_real - C_real * B_imag) / B_mag_sq;

    return 0;
}

int optical_reflectance(const OpticalConfig *cfg, double thickness,
                         double *R_out)
{
    if (cfg == NULL || R_out == NULL) return -1;
    if (thickness < 0.0) thickness = 0.0;

    /* Reflectance of a single-layer coating:
     *
     * R = |(y0 - Y)/(y0 + Y)|^2
     *
     * where y0 is the admittance of the incident medium,
     * Y is the admittance of the film+substrate combination.
     */

    double y0;
    if (optical_incident_admittance(1.0, cfg->angle, cfg->polarization, &y0)
        != 0) return -1;

    double Y_real, Y_imag;
    if (optical_admittance(cfg, thickness, &Y_real, &Y_imag) != 0) return -1;

    /* R = |(y0 - Y)/(y0 + Y)|^2 = ((y0-Y_real)^2 + Y_imag^2) /
     *                                ((y0+Y_real)^2 + Y_imag^2) */
    double num = (y0 - Y_real)*(y0 - Y_real) + Y_imag*Y_imag;
    double denom = (y0 + Y_real)*(y0 + Y_real) + Y_imag*Y_imag;

    if (denom <= 0.0) return -1;
    *R_out = num / denom;

    return 0;
}

int optical_transmittance(const OpticalConfig *cfg, double thickness,
                           double *T_out)
{
    if (cfg == NULL || T_out == NULL) return -1;
    if (thickness < 0.0) thickness = 0.0;

    /* Transmittance of a single-layer coating:
     *
     * T = (4 * y0 * Re(y_sub)) / |(y0*B + C)|^2
     *
     * Must account for absorption in both film and substrate.
     */

    double n = cfg->n_film;
    (void)cfg->k_film;
    double lambda = cfg->wavelength;
    double theta = cfg->angle;

    if (lambda <= 0.0 || n <= 0.0) return -1;

    /* Incident admittance */
    double y0;
    if (optical_incident_admittance(1.0, theta, cfg->polarization, &y0)
        != 0) return -1;

    /* Phase thickness */
    double sin_theta_f = sin(theta) / n;
    double cos_theta_f = sqrt(1.0 - sin_theta_f * sin_theta_f);
    double y1;
    if (cfg->polarization == 0) {
        y1 = n * cos_theta_f;
    } else {
        y1 = n / cos_theta_f;
    }

    double delta = 2.0 * M_PI * n * thickness * cos_theta_f / lambda;

    /* Substrate admittance */
    double y_sub_real, y_sub_imag;
    if (optical_substrate_admittance(cfg, &y_sub_real, &y_sub_imag) != 0) {
        return -1;
    }

    /* B = cos(delta) + i*sin(delta)*y_sub/y1 */
    double cos_d = cos(delta);
    double sin_d = sin(delta);

    double B_real = cos_d - sin_d * y_sub_imag / y1;
    double B_imag = sin_d * y_sub_real / y1;

    /* Denominator: |y0*B + C|^2
     * C = i*y1*sin_delta + cos_delta*y_sub */
    double C_real = cos_d * y_sub_real;
    double C_imag = sin_d * y1 + cos_d * y_sub_imag;

    double denom_real = y0 * B_real + C_real;
    double denom_imag = y0 * B_imag + C_imag;
    double denom_sq = denom_real*denom_real + denom_imag*denom_imag;

    if (denom_sq <= 0.0) return -1;

    *T_out = (4.0 * y0 * y_sub_real) / denom_sq;

    return 0;
}

int optical_turning_point(const OpticalConfig *cfg, int which,
                           double *d_next)
{
    if (cfg == NULL || d_next == NULL) return -1;
    if (cfg->n_film <= 0.0 || cfg->wavelength <= 0.0) return -1;

    /* Optical turning points occur when the film thickness
     * is a multiple of quarter-wavelengths:
     *
     * Quarter-wave (QW): n*d = (2*m+1)*lambda/4  => delta = (2*m+1)*pi/2
     * Half-wave (HW):    n*d = m*lambda/2        => delta = m*pi
     *
     * At QW: reflectance extremum (max if n_f > n_sub, min if n_f < n_sub)
     * At HW: reflectance returns to bare substrate value (absent layer)
     *
     * which = 0: quarter-wave thickness
     * which = 1: half-wave thickness
     */

    if (which == 0) {
        *d_next = cfg->wavelength / (4.0 * cfg->n_film); /* QWOT */
    } else {
        *d_next = cfg->wavelength / (2.0 * cfg->n_film); /* HWOT */
    }

    return 0;
}

int optical_monitor_read(const OpticalConfig *cfg, double thickness,
                          OpticalReading *reading)
{
    if (cfg == NULL || reading == NULL) return -1;
    if (thickness < 0.0) thickness = 0.0;

    memset(reading, 0, sizeof(OpticalReading));

    /* Reflectance */
    if (optical_reflectance(cfg, thickness, &reading->reflectance) != 0) {
        return -1;
    }

    /* Transmittance */
    if (optical_transmittance(cfg, thickness, &reading->transmittance) != 0) {
        return -1;
    }

    /* Phase thickness */
    reading->phase_thickness = 2.0 * M_PI * cfg->n_film * thickness
                              / cfg->wavelength;

    /* Half-wave counter */
    reading->half_wave_count = (int)(reading->phase_thickness / M_PI);

    /* Turning point detection:
     * Is thickness near quarter-wave or half-wave? */
    double phase_mod_pi = fmod(reading->phase_thickness, M_PI);
    double qw_dist = fabs(phase_mod_pi - M_PI/2.0);
    double hw_dist = (phase_mod_pi < M_PI/2.0)
                     ? phase_mod_pi : fabs(phase_mod_pi - M_PI);

    reading->is_extremum = (qw_dist < 0.05 * M_PI || hw_dist < 0.05 * M_PI);

    /* Next turning point */
    double d_qw, d_hw;
    if (optical_turning_point(cfg, 0, &d_qw) == 0 &&
        optical_turning_point(cfg, 1, &d_hw) == 0) {
        /* Next quarter-wave multiple above current thickness */
        int m_qw = (int)(thickness / d_qw) + 1;
        reading->turning_point = m_qw * d_qw;
    }

    return 0;
}

int optical_determine_n(double R, double T, double n_sub,
                         double *n_film_out)
{
    if (n_film_out == NULL) return -1;
    if (n_sub <= 0.0) return -1;
    if (R < 0.0 || R > 1.0 || T < 0.0 || T > 1.0) return -1;
    if (R + T >= 1.0) return -1;

    /* Swanepoel envelope method for determining n from R and T:
     *
     * For a weakly absorbing film on a transparent substrate:
     *
     * n = sqrt( N + sqrt(N^2 - n_sub^2) )
     *
     * where N = 2*n_sub*(T_max - T_min)/(T_max*T_min) + (n_sub^2+1)/2
     *
     * Simplified single-wavelength method:
     * n = (1 + sqrt(R)) / (1 - sqrt(R)) * n_sub_approx
     *
     * With transmittance information:
     * According to the envelope method (Manifacier et al., 1976):
     */
    double sqrt_R = sqrt(R);
    if (sqrt_R >= 1.0) return -1;

    /* Estimate from reflectance alone */
    double n_R = (1.0 + sqrt_R) / (1.0 - sqrt_R);

    /* Corrected with transmittance */
    double A = 1.0 - R - T; /* absorptance */
    if (A < 0.0) A = 0.0;

    double n_est = n_R;
    if (A < 0.01) {
        /* Weakly absorbing, use reflectance-only estimate */
        n_est = n_R;
    } else {
        /* Use transmittance to improve estimate */
        n_est = n_R * sqrt(T / (1.0 - R));
    }

    *n_film_out = n_est;
    if (*n_film_out < 0.5) *n_film_out = 0.5;

    return 0;
}

/* ============================================================================
 * L7: Process Control Metrics
 * ===========================================================================*/

int dep_process_capability(double mu, double sigma, double LSL, double USL,
                            double *cpk_out)
{
    if (cpk_out == NULL) return -1;
    if (sigma <= 0.0 || USL <= LSL) return -1;

    /* Process Capability Index Cpk:
     *
     * Cpk = min( (USL - mu)/(3*sigma), (mu - LSL)/(3*sigma) )
     *
     * Interpretation (semiconductor industry standards):
     *   Cpk < 1.00: Process not capable (yield < 99.73%)
     *   Cpk = 1.00: 3-sigma process (0.27% defective, 2700 ppm)
     *   Cpk = 1.33: 4-sigma process (63 ppm defective)
     *   Cpk = 1.67: 5-sigma process (0.57 ppm defective)
     *   Cpk >= 2.00: 6-sigma process (0.002 ppm defective)
     *
     * For deposition uniformity:
     *   USL, LSL are typically +/- 5% or +/- 10% of target thickness.
     */
    double Cpu = (USL - mu) / (3.0 * sigma);
    double Cpl = (mu - LSL) / (3.0 * sigma);

    *cpk_out = (Cpu < Cpl) ? Cpu : Cpl;
    return 0;
}

double rate_ema_filter(double R_raw, double R_prev, double alpha)
{
    /* Exponential Moving Average (EMA) filter:
     *
     * R_avg[n] = alpha * R_raw + (1 - alpha) * R_avg[n-1]
     *
     * alpha is the smoothing factor (0 < alpha <= 1):
     *   alpha = 1: no filtering (follows raw signal)
     *   alpha -> 0: heavy filtering (slow response)
     *
     * Time constant: tau = dt / alpha
     * Equivalent to: alpha = 2/(N+1) for N-point moving average
     */
    if (alpha <= 0.0) return R_prev;
    if (alpha >= 1.0) return R_raw;

    return alpha * R_raw + (1.0 - alpha) * R_prev;
}

int rate_stability(const double *rate_history, size_t n,
                    double *cv_pct_out)
{
    if (rate_history == NULL || cv_pct_out == NULL) return -1;
    if (n < 2) return -1;

    /* Coefficient of Variation = sigma / mu * 100%
     *
     * Measures rate stability over time.
     *
     * CV < 1%: Excellent (stable e-beam or well-tuned magnetron)
     * CV 1-3%: Good (typical for thermal evaporation)
     * CV > 5%: Poor (arcing, unstable power supply, gas fluctuations)
     */
    double sum = 0.0, sum_sq = 0.0;

    for (size_t i = 0; i < n; i++) {
        sum += rate_history[i];
        sum_sq += rate_history[i] * rate_history[i];
    }

    double mu = sum / (double)n;
    double variance = sum_sq / (double)n - mu * mu;

    if (variance < 0.0) variance = 0.0;
    double sigma = sqrt(variance);

    if (mu > 0.0) {
        *cv_pct_out = sigma / mu * 100.0;
    } else {
        *cv_pct_out = INFINITY;
    }

    return 0;
}

int rate_endpoint_detect(const double *rate_history, size_t n,
                          double threshold_fraction, int *endpoint_index)
{
    if (rate_history == NULL || endpoint_index == NULL) return -1;
    if (n < 3 || threshold_fraction <= 0.0 || threshold_fraction >= 1.0) {
        return -1;
    }

    /* Endpoint detection by rate monitoring:
     *
     * During source depletion or when the deposition is complete,
     * the deposition rate drops. We detect the endpoint when the
     * rate falls below a threshold fraction of the peak rate.
     *
     * For QCM-based endpoint:
     *   1. Track rate over time
     *   2. Find peak rate
     *   3. Mark endpoint when rate < threshold * peak_rate
     *
     * Returns the index where endpoint is first detected, or -1
     * if never reached.
     */

    /* Find peak rate */
    double peak = rate_history[0];
    for (size_t i = 1; i < n; i++) {
        if (rate_history[i] > peak) peak = rate_history[i];
    }

    if (peak <= 0.0) {
        *endpoint_index = -1;
        return 0;
    }

    double threshold = peak * threshold_fraction;

    /* Find where rate consistently drops below threshold */
    int below_count = 0;
    for (size_t i = 0; i < n; i++) {
        if (rate_history[i] < threshold) {
            below_count++;
            if (below_count >= 3) {
                *endpoint_index = (int)i - 2;
                return 0;
            }
        } else {
            below_count = 0;
        }
    }

    *endpoint_index = -1;
    return 0;
}
