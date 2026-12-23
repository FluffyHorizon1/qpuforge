#!/usr/bin/env python3
# The rule at a flux bias f: exact 0-1 matrix element of dH/dI for an asymmetric SQUID transmon whose two junction
# paths link M_1 = M_cm - M/2 and M_2 = M_cm + M/2, against E_J(f) <1|sin phi|0>_{E_J(f)} (M_cm - d M / (2 r^2)).
import math, numpy as np
def run(EJs, EC, d, f, Mcm, M, ncut=40):
    n = np.arange(-ncut, ncut + 1); N = len(n)
    up = np.zeros((N, N), complex)                      # e^{i phi}: |n> -> |n+1>
    for i in range(N - 1): up[i + 1, i] = 1
    E1, E2 = EJs * (1 + d) / 2, EJs * (1 - d) / 2
    def cos_shift(a): return (up * np.exp(1j * a) + up.conj().T * np.exp(-1j * a)) / 2
    def sin_shift(a): return (up * np.exp(1j * a) - up.conj().T * np.exp(-1j * a)) / (2j)
    H = np.diag(4 * EC * n.astype(float) ** 2).astype(complex) - E1 * cos_shift(math.pi * f) - E2 * cos_shift(-math.pi * f)
    E, V = np.linalg.eigh(H)
    O = E1 * sin_shift(math.pi * f) * (Mcm - M / 2) + E2 * sin_shift(-math.pi * f) * (Mcm + M / 2)     # dH/dI in units of 2 pi / Phi0
    m = abs(V[:, 1].conj() @ O @ V[:, 0])
    r = math.sqrt(math.cos(math.pi * f) ** 2 + d * d * math.sin(math.pi * f) ** 2)
    # reference transmon with E_J(f)
    H0 = np.diag(4 * EC * n.astype(float) ** 2).astype(complex) - EJs * r * cos_shift(0)
    E0, V0 = np.linalg.eigh(H0)
    s01 = abs(V0[:, 1].conj() @ sin_shift(0) @ V0[:, 0])
    return m, EJs * r * s01 * abs(Mcm - d * M / (2 * r * r)), EJs * r * s01 * abs(Mcm - d * M / 2), E[1] - E[0]
print("  d      f     exact |<1|dH/dI|0>|   E_J(f) s01 |M_cm - d M/(2 r^2)|   same with d M/2 (the f = 0 rule)   f01 GHz")
for d in (0.1, -0.1):
    for f in (0.0, 0.1, 0.2, 0.25, 0.3):
        m, a, b, f01 = run(22.86182, 0.202083, d, f, 0.55, 1.25)
        print(f"  {d:+.1f}  {f:.2f}   {m:.6f}              {a:.6f}                          {b:.6f}                        {f01:.4f}")
