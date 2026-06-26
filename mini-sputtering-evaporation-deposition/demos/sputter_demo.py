#!/usr/bin/env python3
"""
Sputtering Yield Visualization Demo

Generates a text-based plot of Sigmund sputtering yield vs ion energy
for common target materials bombarded by Ar+ ions.
"""

import math

def sigmund_yield_approx(material, E_eV):
    """Approximate Sigmund sputtering yield using simplified formula."""
    M1 = 39.948  # Ar+
    M2, Us = material

    gamma = 4.0 * M1 * M2 / ((M1 + M2) ** 2)

    # Approximate threshold
    if M1/M2 < 0.3:
        Eth = Us / (gamma * (1.0 - gamma))
    else:
        Eth = 8.0 * Us * (M1/M2) ** (1.0/3.0)

    if E_eV < Eth:
        return 0.0

    # Simplified yield (order-of-magnitude)
    # Y ~ 0.042 * alpha * Sn / Us
    alpha = 0.15 + 0.13 * (M2/M1) if M2/M1 >= 0.5 else 0.2 * math.sqrt(M2/M1)
    Sn = 0.5 * math.log(1.0 + 1.1383 * 0.01) / 0.01  # approximate at low eps
    Y = 0.042 * alpha * Sn / Us * math.sqrt(E_eV / 500.0)  # energy scaling

    return Y

materials = {
    "Al":  (26.982, 3.39),
    "Cu":  (63.546, 3.49),
    "Ti":  (47.867, 4.85),
    "W":   (183.84, 8.90),
    "SiO2": (60.084, 4.5),
    "Si":  (28.086, 4.63),
}

print("=" * 70)
print("  Sputtering Yield vs Ion Energy (Ar+ ions)")
print("=" * 70)
print()
print(f"{'Energy(eV)':>10}", end="")
for name in materials:
    print(f"  {name:>8}", end="")
print()
print("-" * 70)

energies = [100, 200, 300, 500, 700, 1000, 1500, 2000]
for E in energies:
    print(f"{E:>10}", end="")
    for name, mat in materials.items():
        Y = sigmund_yield_approx(mat, E)
        print(f"  {Y:>8.3f}", end="")
    print()

print()
print("Engineering Notes:")
print("  - W has lowest yield (high Us = 8.9 eV), requires higher power")
print("  - Al and Cu have similar yields, efficient for metallization")
print("  - Yields peak near 1-10 keV, decrease at higher energies")
print("  - SiO2 yields are approximate (compound sputtering is complex)")
