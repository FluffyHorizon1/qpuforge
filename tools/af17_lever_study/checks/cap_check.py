#!/usr/bin/env python3
# Own line of attack (H): does the CAPACITIVE channel of the same shorted line also add as an amplitude?
# Linear circuit, solved exactly for its complex eigenfrequency:
#   island V: C_s to ground, junction inductor L_J to ground with the emf s j w M I_s of the current at the short in
#   series, and C_c to a point P of the line at distance z from the short; the line is matched (Z0) beyond P.
import math, numpy as np
h = 6.62607015e-34; Phi0 = 2.067833848e-15; Z0 = 50.0; e = 1.602176634e-19
EJ, EC = 22.86182, 0.202083
Csum = e * e / (2 * h * EC * 1e9); LJ = (Phi0 / (2 * math.pi)) ** 2 / (h * EJ * 1e9)
v = 299792458.0 / math.sqrt(6.2)
def solve(M_pH, Cc_fF, z_um, s):
    M = M_pH * 1e-12; Cc = Cc_fF * 1e-15; z = z_um * 1e-6; Cs = Csum - Cc
    def det(w):
        th = w * z / v; c, sn = np.cos(th), np.sin(th)
        # unknowns x = (V, iL, VP, Is)
        A = np.zeros((4, 4), complex)
        A[0] = [1, -1j * w * LJ, 0, -s * 1j * w * M]                         # V = jwLJ iL + s jwM Is
        A[1] = [1j * w * (Cs + Cc), 1, -1j * w * Cc, 0]                      # island KCL
        A[2] = [0, -s * 1j * w * M * c, 1, -1j * Z0 * sn]                    # VP = Vend cos + j Z0 Is sin, Vend = s jwM iL
        A[3] = [1j * w * Cc, -1j * (s * 1j * w * M) * sn / Z0, -1j * w * Cc - 1 / Z0, -c]   # jwCc (V - VP) = VP / Z0 + IP
        # scale rows to comparable magnitude for a well-conditioned determinant
        return np.linalg.det(A / np.abs(A).max(axis=1)[:, None])
    w = 1 / math.sqrt(LJ * Csum) * (1 + 0j)
    for _ in range(100):
        dw = w * 1e-8
        f0 = det(w); f1 = det(w + dw)
        step = f0 * dw / (f1 - f0); w -= step
        if abs(step) < 1e-14 * abs(w): break
    return 1 / (2 * w.imag), w.real
w0 = 1 / math.sqrt(LJ * Csum)
def TL(M_pH): return Z0 * LJ / (w0 * M_pH * 1e-12) ** 2 if M_pH else float('inf')
def TC(Cc_fF, z_um): 
    ce = Cc_fF * 1e-15 * math.sin(w0 * z_um * 1e-6 / v)
    return Csum / (w0 * w0 * ce * ce * Z0) if ce else float('inf')
print(f"C_sum {Csum * 1e15:.2f} fF, L_J {LJ * 1e9:.3f} nH, f {w0 / 2 / math.pi / 1e9:.4f} GHz")
for M, Cc, z in ((0.55, 0.0, 300), (0.0, 0.1436, 300), (0.55, 0.1436, 300), (0.55, 0.0164, 300), (0.6125, 0.0164, 300)):
    tl, tc = TL(M), TC(Cc, z)
    row = f"M {M:.4f} pH, C_c {Cc:.4f} fF at z {z} um: formulas T_L {tl * 1e6:10.2f} us, T_C {tc * 1e6:12.2f} us;"
    for s in (+1, -1):
        T1, w = solve(M, Cc, z, s)
        row += f" exact (sign {s:+d}) {T1 * 1e6:10.3f} us"
    amp_p = 1 / (tl ** -0.5 + tc ** -0.5) ** 2; amp_m = 1 / (tl ** -0.5 - tc ** -0.5) ** 2 if tl != tc else float('inf'); rates = 1 / (1 / tl + 1 / tc)
    print(row + f"; amplitudes added {amp_p * 1e6:.3f} / subtracted {amp_m * 1e6:.3f} us; rates added {rates * 1e6:.3f} us")
