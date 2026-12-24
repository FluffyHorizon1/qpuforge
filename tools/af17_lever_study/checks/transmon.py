#!/usr/bin/env python3
"""t1-derive: exact transmon matrix elements against the harmonic forms used in layout.hpp (formulas only, no solve)."""
import math, numpy as np
h = 6.62607015e-34; hbar = h / (2 * math.pi); e = 1.602176634e-19; Phi0 = h / (2 * e); Z0 = 50.0

def levels(EJ, EC, ncut=40, ng=0.0):
    n = np.arange(-ncut, ncut + 1, dtype=float)
    H = np.diag(4 * EC * (n - ng) ** 2) - EJ / 2 * (np.eye(2 * ncut + 1, k=1) + np.eye(2 * ncut + 1, k=-1))
    E, V = np.linalg.eigh(H)
    # sin(phi) = (e^{i phi} - e^{-i phi}) / 2i ; e^{i phi}|n> = |n+1>
    up = np.eye(2 * ncut + 1, k=-1)          # |n+1><n|
    sinphi = (up - up.T) / 2j
    cosphi = (up + up.T) / 2
    nop = np.diag(n)
    return E - E[0], V, nop, sinphi, cosphi

def me(V, A, i, j): return V[:, i].conj() @ A @ V[:, j]

def code_loop_T1_us(M_pH, EJsum, EC, d, f):          # flux = 0: r = 1
    m01 = math.pi * h * EJsum * 1e9 * d * (2 * EC / EJsum) ** 0.25 / Phi0
    w = 2 * math.pi * f * 1e9
    return 1e6 / ((m01 * M_pH * 1e-12) ** 2 * 2 * w / (hbar * Z0))
def code_cm_T1_us(M_pH, EJ, f):
    LJ = (Phi0 / (2 * math.pi)) ** 2 / (h * EJ * 1e9); w = 2 * math.pi * f * 1e9
    return Z0 * LJ / (w * M_pH * 1e-12) ** 2 * 1e6
def exact_T1_us(M_pH, EJ, s01, f):                    # golden rule, H' = E_J sin(phi) (2 pi / Phi0) M I, S_I = 2 hbar w / Z0
    w = 2 * math.pi * f * 1e9
    a = h * EJ * 1e9 * s01 * 2 * math.pi / Phi0 * M_pH * 1e-12
    return 1e6 / (a * a * 2 * w / (hbar * Z0))

if __name__ == '__main__':
    import sys
    rows = [l.split() for l in open(sys.argv[1]) if l.strip() and not l.startswith('#')]
    print("# id   EJ       EC      f01(tool) f01(here)  fp=sqrt(8EJEC)  phi_zpf   |<1|sin phi|0>|  hf01*n01/EJ   s01/phi_zpf  f01/fp   T1cm_exact/T1cm_code  T1loop_code/T1cm_code(dM/2)  T1loop_exact/T1loop_code")
    for t in rows:
        i = int(t[0]); EJ = float(t[3]); EC = float(t[4]); f = float(t[5])
        E, V, nop, sp, cp = levels(EJ, EC)
        f01 = E[1]; n01 = abs(me(V, nop, 1, 0)); s01 = abs(me(V, sp, 1, 0)); phi = (2 * EC / EJ) ** 0.25; fp = math.sqrt(8 * EJ * EC)
        M = 1.25; d = 0.1
        r_cm = exact_T1_us(1.0, EJ, s01, f) / code_cm_T1_us(1.0, EJ, f)
        r_loop = code_loop_T1_us(M, EJ, EC, d, f) / code_cm_T1_us(d * M / 2, EJ, f)
        r_le = exact_T1_us(d * M / 2, EJ, s01, f) / code_loop_T1_us(M, EJ, EC, d, f)
        print(f"{i:3d} {EJ:9.5f} {EC:8.6f} {f:8.5f} {f01:9.6f} {fp:9.5f} {phi:9.6f} {s01:10.6f} {f01 * n01 / EJ:10.6f} {s01 / phi:9.5f} {f01 / fp:8.5f} {r_cm:10.5f} {r_loop:10.5f} {r_le:10.5f}")
