#!/usr/bin/env python3
# Lines A-C: a linear (harmonic) circuit check that the SQUID-loop and common-mode couplings to ONE line add as
# amplitudes, and of what the junction capacitances change (the "irrotational gauge" question).
#   island node V; shunt capacitor C_s (its path is the reference: no emf); arm k = junction (L_k parallel C_k) in
#   series with the emf j w M_k I_p of the line current I_p; the line is a resistor Z0 closed through the short.
#   M_1 = M_cm - M/2, M_2 = M_cm + M/2 (M_cm referred to the mean path, as the code forms it).
# The complex eigenfrequency is found exactly (Newton on the determinant); T1 = 1 / (2 Im w).
import math, cmath
h = 6.62607015e-34; Phi0 = 2.067833848e-15; Z0 = 50.0; e = 1.602176634e-19
def solve(EJ_GHz, EC_GHz, M_cm_pH, M_pH, d, CJ_fF=0.0, dC=0.0):
    Csum = e * e / (2 * h * EC_GHz * 1e9)
    LJs = (Phi0 / (2 * math.pi)) ** 2 / (h * EJ_GHz * 1e9)          # of E_JSigma
    L = [LJs * 2 / (1 + d), LJs * 2 / (1 - d)]                        # junction 1 the larger (d > 0)
    C = [CJ_fF * 1e-15 * (1 + dC) / 2, CJ_fF * 1e-15 * (1 - dC) / 2]
    Cs = Csum - sum(C)
    Mk = [(M_cm_pH - M_pH / 2) * 1e-12, (M_cm_pH + M_pH / 2) * 1e-12]
    def det(w):
        Y = [1 / (1j * w * L[k]) + 1j * w * C[k] for k in range(2)]
        a = sum(Y) + 1j * w * Cs
        b = Z0 - w * w * sum(Mk[k] ** 2 * Y[k] for k in range(2))
        c = w * w * sum(Mk[k] * Y[k] for k in range(2)) ** 2
        return a * b - c
    w = 1 / math.sqrt(LJs * Csum) * (1 + 0j)
    for _ in range(60):
        dw = w * 1e-9
        f0 = det(w); f1 = det(w + dw)
        step = f0 * dw / (f1 - f0)
        w -= step
        if abs(step) < 1e-15 * abs(w): break
    T1 = 1 / (2 * w.imag)
    w0 = w.real
    def formula(Meff_pH): return Z0 * LJs / (w0 * Meff_pH * 1e-12) ** 2
    return T1, w0, formula, Csum
EJ, EC, Mcm, M, d = 22.86182, 0.202083, 0.55, 1.25, 0.1
print("no junction capacitance (the code's model): exact circuit T1 against Z0 L_J / (w M_eff)^2")
for dd in (0.0, +d, -d):
    T1, w0, F, Csum = solve(EJ, EC, Mcm, M, dd)
    print(f"  d = {dd:+.2f}: exact {T1 * 1e6:9.3f} us; M_eff = M_cm - d M / 2 = {Mcm - dd * M / 2:.4f} pH -> {F(Mcm - dd * M / 2) * 1e6:9.3f} us;"
          f" rates added instead -> {1 / (1 / F(Mcm) + (1 / F(abs(dd) * M / 2) if dd else 0)) * 1e6:9.3f} us")
print("with the loop referred to ONE junction's path (what the rule would be if M_cm held the loop's flux): M_cm' = M_cm + M/2")
T1, w0, F, Csum = solve(EJ, EC, Mcm, M, d)
print(f"  same circuit, d = +0.1, exact {T1 * 1e6:.3f} us = formula with M_1 + (1 - d)/2 M = {Mcm - M / 2 + (1 - d) / 2 * M:.4f} pH: {F(Mcm - M / 2 + (1 - d) / 2 * M) * 1e6:.3f} us (identical by algebra)")
print(f"total capacitance {Csum * 1e15:.2f} fF")
print("junction capacitances (You-Sauls-Koch): M_eff = (C_s / C_sum) M_cm - (M / 2)(d - d_C C_J / C_sum)")
for CJ, dC in ((4.0, 0.0), (4.0, 0.1), (4.0, -0.1), (8.0, 0.1), (Csum * 1e15 * 0.999999, 0.1)):
    for dd in (+d,):
        T1, w0, F, Csum = solve(EJ, EC, Mcm, M, dd, CJ, dC)
        Cs = Csum - CJ * 1e-15
        Meff = Cs / Csum * Mcm - M / 2 * (dd - dC * CJ * 1e-15 / Csum)
        print(f"  C_J(sum) {CJ:7.3f} fF, d_C {dC:+.2f}, d {dd:+.2f}: exact {T1 * 1e6:12.3f} us; formula M_eff {Meff:+.5f} pH -> {F(abs(Meff)) * 1e6 if abs(Meff) > 1e-9 else float('inf'):12.3f} us;"
              f" naive M_cm - d M / 2 -> {F(Mcm - dd * M / 2) * 1e6:9.3f} us")
