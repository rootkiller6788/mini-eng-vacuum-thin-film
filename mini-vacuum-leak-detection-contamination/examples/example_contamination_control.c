#include "vacuum_leak_types.h"
#include <stdio.h>
#include <math.h>

int main(void) {
  printf("=== Contamination Control Example ===\n\n");
  printf("--- ISO 14644 Cleanroom Classification ---\n");
  for (int cls = 1; cls <= 9; cls++) {
    CleanroomClass cr;
    cleanroom_class_init(&cr, cls);
    printf("ISO Class %d: max 0.5um particles = %.0f per m3, ACH = %.0f\n",
      cls, cr.max_particles_0_5um, cr.air_changes_per_hour);
  }
  printf("\n--- Particle Analysis ---\n");
  double d = 1.0e-6;
  double rho_p = 2000.0;
  double mu = 1.8e-5;
  double g = 9.81;
  double vs = particle_settling_velocity(d, rho_p, mu, g);
  printf("Particle diameter: %.1e m\n", d);
  printf("Settling velocity: %.2e m/s\n", vs);
  double D = brownian_diffusion_coefficient(d, 293.0, mu);
  printf("Brownian diffusion coefficient: %.2e m2/s\n", D);
  printf("\n--- Molecular Contamination ---\n");
  double E_des = 1.2;
  double tau = 1e-13 * exp(E_des / (8.617e-5 * 400.0));
  printf("Desorption energy: %.1f eV\n", E_des);
  printf("Residence time at 400K: %.2e s\n", tau);
  return 0;
}