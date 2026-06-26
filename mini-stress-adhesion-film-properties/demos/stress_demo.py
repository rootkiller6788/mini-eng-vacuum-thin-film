#!/usr/bin/env python3
"""Thin film stress visualization demo"""
import math

def stoney(E_s, nu_s, t_s, t_f, k):
    return E_s*t_s*t_s/(6*(1-nu_s)*t_f)*k

def thermal(E_f, nu_f, a_f, a_s, dT):
    return E_f/(1-nu_f)*(a_f-a_s)*dT

print("Thin Film Stress Demo")
print("="*50)
print(f"{'Thk(nm)':>10s} {'Curv(1/m)':>12s} {'Stress(MPa)':>12s}")
print("-"*40)
for tnm in [10,50,100,200,500,1000,2000,5000,10000]:
    tf = tnm*1e-9; k = 0.0002
    s = stoney(130e9,0.28,525e-6,tf,k)
    print(f"{tnm:10d} {k:12.6f} {s/1e6:+12.1f}")

print("\nThermal: Al on Si, 300C->25C")
st = thermal(70e9,0.33,23e-6,2.5e-6,-275)
print(f"sigma_th = {st/1e6:.1f} MPa")

print("\nCritical thickness for delam at 500 MPa")
for G in [0.5,1.0,2.0,5.0,10.0]:
    tc = 2*G*70e9/(500e6**2*(1-0.33))
    print(f"  G={G:.1f} J/m2: t_crit={tc*1e9:.1f} nm")
