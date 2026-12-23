#!/usr/bin/env python3
# Lines E, F, G, H and the flux-bias form: numbers only (formulas of layout.hpp written out; no solves).
import math
h = 6.62607015e-34; hbar = h / (2 * math.pi); Phi0 = 2.067833848e-15; Z0 = 50.0; e = 1.602176634e-19
def t1_cm_us(M_pH, EJ, f):
    LJ = (Phi0 / (2 * math.pi)) ** 2 / (h * EJ * 1e9); w = 2 * math.pi * f * 1e9
    return Z0 * LJ / (w * M_pH * 1e-12) ** 2 * 1e6
print("== E: what |d| <= 0.1 means")
d = 0.1
print(f"  d = 0.1: (I1 - I2) / mean = {2 * d:.2f}, I1 / I2 = {(1 + d) / (1 - d):.4f}")
for sig in (0.01, 0.02, 0.03, 0.04, 0.05):
    sd = sig / math.sqrt(2)
    z = d / sd
    p = math.erfc(z / math.sqrt(2))          # two-sided P(|d| > 0.1)
    print(f"  junction spread {100 * sig:.0f} % -> sigma_d {100 * sd:.2f} %; d = 0.1 is {z:.2f} sigma (P(|d| > 0.1) = {p:.2e} per qubit); 3 sigma_d = {3 * sd:.4f}")
print("  design value: Rn_spread_pct = 2 (designs/alpha1-v11/alpha1_v11.json); fab_monte_carlo draws squid_d with sigma = spread / sqrt 2")
print("== E: the T1 limit against d (amplitude rule), Q12 of t_1150_base.log and the quoted 12.4x -> 9.9x case")
# Q12: M 1.24634, M_cm 0.55488, Lb/N 0.00143, common mode 12.7176x, loop as a common-mode mutual 0.06342 pH at d = 0.1
for name, t0, mcm, le01 in (("Q12 at 1150 um (log)", 12.7176, 0.55488 + 0.75 * 0.00143, 0.06342), ("quoted case 12.4x -> 9.9x", 12.4, 1.0, math.sqrt(12.4 / 9.9) - 1)):
    row = f"  {name}:"
    for dd in (0.0, 0.02, 0.0424, 0.05, 0.07, 0.1):
        row += f" d {dd:.4f}: {t0 / (1 + le01 * dd / 0.1 / mcm) ** 2:.2f}x;"
    dcrit = (math.sqrt(t0 / 10) - 1) * mcm / le01 * 0.1
    print(row + f" 10x reached at d = {dcrit:.4f}")
print("== F: the drive coupling with the asymmetry term, own M_cm 0.52 pH, M 1.26 pH, d 0.1")
mcm, M = 0.52, 1.26
lo, hi = mcm - d * M / 2, mcm + d * M / 2
print(f"  d M / 2 = {d * M / 2:.4f} pH; own coupling {lo:.4f} .. {hi:.4f} pH")
print(f"  crosstalk ratio normalised by the own-line coupling: x {mcm / lo:.4f} (worst), x {mcm / hi:.4f} (other sign); a nominal ratio above {10 / (mcm / lo):.2f} % can exceed 10 %")
print(f"  drive power for the Rabi rate: {20 * math.log10(mcm / lo):+.2f} dB (worst)")
print(f"  T1 limit: x {(mcm / hi) ** 2:.4f} (worst, the sign that makes crosstalk x {mcm / hi:.4f}); x {(mcm / lo) ** 2:.4f} with the sign that makes crosstalk x {mcm / lo:.4f}")
print(f"  with the code's loop formula (1.0177 d M / 2) and the bump term 0.75 x 0.00851 pH: x {(mcm - 0.75 * 0.00851) / (mcm - 0.75 * 0.00851 - 1.0177 * d * M / 2):.4f}")
print("  Q10 of the log (M_cm 0.51785, M 1.2564, Lb/N 0.00851; FQ7 -> Q10 num 0.04225 + 0.25 x 0.00847):")
selfj = 0.51785 - 0.75 * 0.00851; num = 0.04225 + 0.25 * 0.00847; le = 0.06393; t0 = 14.3827; tot = 0.51785 + 0.75 * 0.00851
for s, lab in ((+1, "d adds"), (-1, "d subtracts")):
    print(f"    {lab}: T1 {t0 * (tot / (tot + s * le)) ** 2:.2f}x, own-line crosstalk {100 * (num + 0.1 * 0.0012 / 2) / (selfj + s * le):.3f} %   (nominal {t0:.2f}x, {100 * num / selfj:.3f} %)")
print("  design window of the own coupling for Q10/FQ7 numbers: T1 >= 10x needs M_cm + bump <= "
      f"{tot * math.sqrt(t0 / 10):.4f} pH; crosstalk <= 10 % needs M_cm - bump >= {num / 0.10:.4f} pH; width {tot * math.sqrt(t0 / 10) - 0.75 * 0.00851 - (num / 0.10 + 0.75 * 0.00851):.4f} pH of M_cm, of which d = 0.1 takes {2 * le:.4f} pH")
print("== G: bump terms in the log: 0.75 Lb/N =", ", ".join(f"{0.75 * v:.4f}" for v in (0.00143, 0.00851, 0.00847)), "pH (T1 up to", f"{100 * ((1 + 0.75 * 0.00851 / 0.51785) ** 2 - 1):.1f} %)")
print("== H: the capacitive channel of the same line as an amplitude")
for tcap in (8917.0, 9133.0, 9700.0):
    for ttot in (9.9, 10.25, 12.4):
        a = math.sqrt(ttot / tcap)
        print(f"  capacitive {tcap:.0f}x, inductive total {ttot}x: amplitude ratio {a:.4f}; T1 {ttot / (1 + a) ** 2:.2f}x (adds) .. {ttot / (1 - a) ** 2:.2f}x (subtracts); rates added {1 / (1 / ttot + 1 / tcap):.3f}x")
# equivalent mutual of the capacitive channel: M_eq = w Z0 C_eff L_J ; from T1_cap / T1_cm = (M_cm / M_eq)^2
print(f"  equivalent mutual of a 9000x capacitive limit beside 12.4x at 0.534 pH: {0.534 * math.sqrt(12.4 / 9000):.4f} pH")
print("== flux bias: M_eff = M_cm +- d M / (2 r^2), r^2 = cos^2(pi f) + d^2 sin^2(pi f) (with L_J and omega at the bias)")
for f in (0.0, 0.1, 0.2, 0.25, 0.3):
    r2 = math.cos(math.pi * f) ** 2 + d * d * math.sin(math.pi * f) ** 2
    print(f"  f = {f:.2f} Phi0: r^2 = {r2:.4f}, d M / (2 r^2) = {0.1 * 1.25 / 2 / r2:.4f} pH (M 1.25 pH)")
print("== coupler C5-1 own line (chk3_p1150.log: M 1.8689 pH, M_cm 0.0076 pH, 6844.82x): with the rule at d = 0.1, sweet spot")
print(f"  M_eff = {0.0076 + 0.1 * 1.8689 / 2:.4f} pH -> {6844.82 * (0.0076 / (0.0076 + 0.1 * 1.8689 / 2)) ** 2:.1f}x (bump term not separated in the log line)")
print("== D applied: exact transmon matrix element in the rule, quoted case")
for name, k_cm, k_amp in (("measure 5.87 GHz", 1.07284, 1.01769), ("data 5.23 GHz", 1.08142, 1.01970)):
    x = math.sqrt(12.4 / 9.9) - 1
    print(f"  {name}: tool 9.90x -> M_cm + d M / 2 with the cm formula {12.4 / (1 + x / k_amp) ** 2:.2f}x -> with the exact <1|sin phi|0> {12.4 * k_cm / (1 + x / k_amp) ** 2:.2f}x")
