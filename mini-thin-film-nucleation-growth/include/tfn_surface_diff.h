/**
 * tfn_surface_diff.h — Surface Diffusion on Crystalline Surfaces
 *
 * Knowledge coverage:
 *   L1: Adatom hopping, terrace diffusion, step-edge diffusion
 *   L2: Ehrlich-Schwoebel barrier, diffusion anisotropy
 *   L3: Diffusion coefficient D (cm²/s), migration barrier (eV), hop rate
 *   L4: 2D diffusion equation, random walk statistics
 *   L5: Arrhenius D(T), tracer diffusion, diffusion length
 *   L8: Correlated hops, long jumps, exchange mechanism
 *
 * References:
 *   - Gomer, Rep. Prog. Phys. 53:917 (1990)
 *   - Antczak & Ehrlich, "Surface Diffusion" (2010)
 *   - Kellogg, Surf. Sci. Rep. 21:1 (1994)
 *   - Ala-Nissila, Ferrando, Ying, Adv. Phys. 51:949 (2002)
 */

#ifndef TFN_SURFACE_DIFF_H
#define TFN_SURFACE_DIFF_H

#include "tfn_core.h"

/* ── L1: Diffusion Mechanism Enumeration ─────────────────────────── */

/**
 * tfn_diffusion_mechanism_t — Atomic diffusion mechanisms on surfaces
 *
 * Hopping: discrete jumps between adjacent adsorption sites
 * Exchange: adatom replaces substrate atom (e.g., Pt/Pt(001))
 * Long-jump: double or triple jumps without intermediate equilibration
 * Tunneling: quantum diffusion at very low T (H on metals)
 */
typedef enum {
    TFN_DIFF_HOPPING    = 0,
    TFN_DIFF_EXCHANGE   = 1,
    TFN_DIFF_LONG_JUMP  = 2,
    TFN_DIFF_TUNNELING  = 3
} tfn_diffusion_mechanism_t;

/* ── L2: Surface Diffusion Tensor ────────────────────────────────── */

/**
 * tfn_diffusion_tensor_2d — Anisotropic diffusion tensor
 *
 * L2: On anisotropic surfaces (e.g., Si(001)-2×1, fcc(110)),
 * diffusion is faster along one direction than the other.
 *
 * D_xx, D_xy, D_yx, D_yy define the 2D diffusion tensor.
 */
typedef struct {
    double   D_xx_cm2ps;
    double   D_xy_cm2ps;
    double   D_yx_cm2ps;
    double   D_yy_cm2ps;
    double   anisotropy_ratio;
    double   fast_direction_angle_rad;
} tfn_diffusion_tensor_2d;

/* ── L3: Diffusion Coefficients ──────────────────────────────────── */

/**
 * tfn_arrhenius_diffusion_coeff — Arrhenius diffusion coefficient
 *
 * L4: D(T) = D₀·exp(-E_diff/kT)
 *
 * where D₀ = (ν₀·a²)/2d, d = dimensionality (2 for surface)
 * ν₀ = attempt frequency (~10¹²-10¹³ s⁻¹), a = hop distance.
 *
 * L3: Activation energies for self-diffusion on metals:
 *     fcc(111): 0.03-0.1 eV (very low), fcc(100): 0.3-0.6 eV
 *     fcc(110): 0.2-0.4 eV (channeled diffusion)
 */
double tfn_arrhenius_D(double prefactor_cm2ps,
                        double diffusion_barrier_eV,
                        double temperature_K);

/**
 * tfn_diffusion_prefactor — Theoretical prefactor D₀
 *
 * L5: D₀ = ν₀·a²/(2d) for d-dimensional random walk
 */
double tfn_diffusion_prefactor(double attempt_frequency_s1,
                                double hop_distance_cm,
                                int dimensionality);

/**
 * tfn_hop_rate — Thermally activated hop rate
 *
 * L4: Γ = ν₀·exp(-E_diff/kT) [hops/s]
 *
 * A single adatom hops at this rate between adjacent sites.
 */
double tfn_hop_rate(double attempt_frequency_s1,
                     double diffusion_barrier_eV,
                     double temperature_K);

/* ── L4: Random Walk Statistics ──────────────────────────────────── */

/**
 * tfn_mean_square_displacement — ⟨Δr²⟩ = 2d·D·t
 *
 * L4: For 2D random walk after N hops: ⟨Δr²⟩ = N·a² = 2d·D·t
 *
 * This is the Einstein relation connecting microscopic hopping
 * to macroscopic diffusion.
 */
double tfn_mean_square_displacement_2d(double diffusion_coeff_cm2ps,
                                        double time_s);

/**
 * tfn_mean_number_of_hops — Expected number of hops in time t
 *
 * N_hops = Γ·t = ν₀·t·exp(-E_diff/kT)
 */
double tfn_mean_number_of_hops(double hop_rate_s1, double time_s);

/**
 * tfn_number_of_sites_visited — Average distinct sites visited
 *
 * For 2D random walk on a lattice after N steps (Montroll-Weiss):
 * S_N ≈ π·N / ln(γ·N) for N >> 1 on a square lattice.
 *
 * This determines the encounter probability with other adatoms
 * and is fundamental to nucleation kinetics.
 */
double tfn_sites_visited_2d(int n_hops, double gamma_euler);

/* ── L5: Diffusion Length ────────────────────────────────────────── */

/**
 * tfn_diffusion_length_from_time — λ_diff = √(D·τ)
 *
 * Characteristic distance an adatom travels before an event
 * (desorption, capture, or nucleation).
 */
double tfn_diffusion_length_from_time(double diffusion_coeff_cm2ps,
                                       double lifetime_s);

/**
 * tfn_diffusion_length_before_desorption — λ_des = a·√(ν₀/ν_des)·exp((E_des-E_diff)/(2kT))
 *
 * L5: The balance of diffusion and desorption energies determines
 * how far an adatom can travel before desorbing.
 */
double tfn_diffusion_length_before_desorption(double diffusion_barrier_eV,
                                               double desorption_barrier_eV,
                                               double hop_distance_cm);

/* ── L5: Tracer Diffusion ───────────────────────────────────────── */

/**
 * tfn_tracer_diffusion_coeff — Tracer diffusion coefficient
 *
 * L5: D* = f_t·D  where f_t is the tracer correlation factor.
 *
 * For 2D: f_t < 1 due to correlated hops (the adatom has "memory").
 */
double tfn_tracer_correlation_factor_2d(double coverage);

/* ── L8: Correlated Diffusion ───────────────────────────────────── */

/**
 * tfn_correlated_hop_probability — Probability of forward hop given
 *                                   previous hop direction
 *
 * L8: P(forward) ≠ 0.25 for correlated diffusion.
 *
 * On fcc(100) the 4-fold symmetry gives uncorrelated hops.
 * On fcc(110) the 2-fold channeled symmetry gives strong correlation.
 */
double tfn_hop_correlation_forward(double barrier_on_track_eV,
                                    double barrier_off_track_eV,
                                    double temperature_K);

/**
 * tfn_diffusion_barrier_effective — Effective barrier from T-dependent
 *                                     diffusion coefficient fit
 *
 * L8: Apparent E_diff from Arrhenius fit of D(T).
 */
double tfn_effective_diffusion_barrier(const double *T_K,
                                        const double *D_cm2ps,
                                        int n,
                                        double *D0_out);

void tfn_diffusion_tensor_init(tfn_diffusion_tensor_2d *tensor,
                                double D_fast_cm2ps,
                                double D_slow_cm2ps,
                                double fast_direction_angle_rad);

double tfn_diffusion_along_direction(const tfn_diffusion_tensor_2d *tensor,
                                      double direction_angle_rad);

double tfn_exchange_prefactor(double attempt_frequency_s1,
                               double hop_distance_cm,
                               double entropy_change_JpmolK);

double tfn_diffusion_from_correlation_time(double probe_size_cm,
                                            double correlation_time_s);

double tfn_diffusion_from_profile_width(double width_nm,
                                         double initial_width_nm,
                                         double time_s);

#endif /* TFN_SURFACE_DIFF_H */
