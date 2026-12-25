#!/usr/bin/env python3
# Line D: flux_loop_T1_us(M, d) against flux_cm_T1_us(d M / 2), and both against the exact transmon matrix element.
import math, numpy as np
h = 6.62607015e-34; hbar = h / (2 * math.pi); Phi0 = 2.067833848e-15; Z0 = 50.0
def t1_cm_us(M_pH, EJ, f):
    LJ = (Phi0 / (2 * math.pi)) ** 2 / (h * EJ * 1e9); w = 2 * math.pi * f * 1e9
    return Z0 * LJ / (w * M_pH * 1e-12) ** 2 * 1e6
def t1_loop_us(M_pH, EJsum, EC, d, flux, f):
    r = math.sqrt(math.cos(math.pi * flux) ** 2 + d * d * math.sin(math.pi * flux) ** 2)
    EJ = EJsum * r
    m01 = math.pi * h * EJsum * 1e9 * d * (2 * EC / EJ) ** 0.25 / (Phi0 * r)
    w = 2 * math.pi * f * 1e9; rate = (m01 * M_pH * 1e-12) ** 2 * 2 * w / (hbar * Z0)
    return 1e6 / rate
def transmon(EJ, EC, ng=0.0, ncut=40):
    n = np.arange(-ncut, ncut + 1)
    H = np.diag(4 * EC * (n - ng) ** 2).astype(float)
    for i in range(len(n) - 1): H[i, i + 1] = H[i + 1, i] = -EJ / 2
    E, V = np.linalg.eigh(H)
    # sin(phi) = (e^{i phi} - e^{-i phi}) / 2i ; e^{i phi}|n> = |n+1>
    S = np.zeros((len(n), len(n)), complex)
    for i in range(len(n) - 1): S[i + 1, i] = 1 / (2j); S[i, i + 1] = -1 / (2j)
    N = np.diag(n - ng)
    s01 = abs(V[:, 1].conj() @ S @ V[:, 0]); n01 = abs(V[:, 1] @ N @ V[:, 0])
    return E[1] - E[0], (E[2] - E[1]) - (E[1] - E[0]), s01, n01
d = 0.1
for name, EJ, EC, f01, M in (("example measure qubit (Q10/Q12)", 22.861820, 0.202083, 5.87, 1.25), ("data qubit (Q7)", 18.486317, 0.199968, 5.23, 1.2724)):
    tl = t1_loop_us(M, EJ, EC, d, 0.0, f01); tc = t1_cm_us(d * M / 2, EJ, f01)
    fp = math.sqrt(8 * EJ * EC)
    f_ex, alpha, s01, n01 = transmon(EJ, EC)
    phi_h = (2 * EC / EJ) ** 0.25
    # exact golden rule: rate = (2 pi / Phi0)^2 (EJ h)^2 s01^2 Meff^2 2 w / (hbar Z0)
    Meff = d * M / 2 * 1e-12; w = 2 * math.pi * f01 * 1e9
    rate_ex = (2 * math.pi / Phi0) ** 2 * (h * EJ * 1e9 * s01) ** 2 * Meff ** 2 * 2 * w / (hbar * Z0)
    t_ex = 1e6 / rate_ex
    print(f"{name}: EJ {EJ} EC {EC} f01 {f01} GHz, M {M} pH, d {d}")
    print(f"  flux_loop_T1_us(M, d)        = {tl:.3f} us")
    print(f"  flux_cm_T1_us(d M / 2)       = {tc:.3f} us   ratio cm/loop = {tc / tl:.5f}")
    print(f"  sqrt(8 EJ EC) / f01          = {fp / f01:.5f}  (plasma frequency {fp:.4f} GHz; its square root {math.sqrt(fp / f01):.5f})")
    print(f"  exact diagonalisation: f01 {f_ex:.5f} GHz (qinfo {f01}), alpha {alpha * 1e3:.1f} MHz, <1|sin phi|0> {s01:.6f}, harmonic phi_01 {phi_h:.6f}, ratio {s01 / phi_h:.5f}")
    print(f"     identity EJ s01 = h f01 n01: {EJ * s01:.6f} vs {f_ex * n01:.6f}")
    print(f"  exact golden rule T1(d M / 2) = {t_ex:.3f} us;  loop formula / exact = {tl / t_ex:.5f}, cm formula / exact = {tc / t_ex:.5f}")
    print(f"     2 EJ s01^2 / f01 = {2 * EJ * s01 ** 2 / f01:.5f} (1: cm formula exact; {fp / f01:.5f}: loop formula exact)")
    print(f"  as amplitudes (equivalent common-mode mutual / (d M / 2)): loop formula {math.sqrt(tc / tl):.5f}, exact {math.sqrt(tc / t_ex):.5f}")
