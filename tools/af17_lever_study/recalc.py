#!/usr/bin/env python3
"""AF-17 lever study: recompute the line T1 limits and the drive crosstalk of a probe log from its mutuals.

Reads the per-qubit device values (qinfo.txt, written by qinfo.cpp) and one or more probe logs (chk3 / chk4 / lv
format: one line per qubit with M, M_cm and Lb/N, one line per pick-up with M_cm and M) and recomputes, with the
formulas of layout.hpp written out again here:

  T1, common mode   Z0 L_J / (omega M)^2, M = |M_cm| + 0.75 Lb/N, L_J = (Phi0 / 2 pi)^2 / E_J
  T1, SQUID loop    1 / rate, rate = (m01 M_loop)^2 2 omega / (hbar Z0), m01 = pi E_Jsum d (2 E_C / E_J)^(1/4) / Phi0
  T1, both          the two channels are one port and one operator: amplitudes add, 1/sqrt(T1) = 1/sqrt(T1_cm) + 1/sqrt(T1_loop)
  crosstalk         line i on neighbour j: num = |M_cm(i on j)| + 0.25 Lb/N(i)
     own-line       num / self(j), self = M_cm - 0.75 Lb/N (the neighbour's own line: the gate's definition)
     target-Rabi    num k(j) / (self(i) k(i)), k = E_J (2 E_C / E_J)^(1/4): line i driven for the target Rabi rate on i
     with the asymmetry term: the drive coupling of a qubit is M_cm +- d M / 2 as its T1 coupling is; worst sign for
     crosstalk is minus, on the neighbour (own-line) or on the driven qubit (target-Rabi)

usage: recalc.py qinfo.txt log [log ...] [--d 0.1] [--pairs]
"""
import math, re, sys
h = 6.62607015e-34; hbar = h / (2 * math.pi); Phi0 = 2.067833848e-15; Z0 = 50.0
def qinfo(path):
    Q = {}; pairs = []
    for line in open(path):
        if line.startswith('# couplings'):
            pairs = [tuple(int(v) for v in t.split('-')) for t in line.split(':', 1)[1].split()]
        if line.startswith('#') or not line.strip(): continue
        t = line.split()
        Q[int(t[0])] = dict(role=t[1], cls=t[2], EJ=float(t[3]), EC=float(t[4]), f=float(t[5]), T1=float(t[6]), EJsum=float(t[9]))
    return Q, pairs
def t1_cm(M_pH, q):
    if M_pH <= 0: return 1e300
    LJ = (Phi0 / (2 * math.pi)) ** 2 / (h * q['EJ'] * 1e9); w = 2 * math.pi * q['f'] * 1e9
    return Z0 * LJ / (w * M_pH * 1e-12) ** 2 * 1e6 / q['T1']
def t1_loop(M_pH, q, d):
    if d <= 0: return 1e300
    m01 = math.pi * h * q['EJsum'] * 1e9 * d * (2 * q['EC'] / q['EJsum']) ** 0.25 / Phi0
    w = 2 * math.pi * q['f'] * 1e9; rate = (m01 * M_pH * 1e-12) ** 2 * 2 * w / (hbar * Z0)
    return 1e6 / rate / q['T1']
def loop_as_cm(M_pH, q, d):        # the common-mode mutual that has the loop channel's T1
    return 0.0 if d <= 0 else math.sqrt(t1_cm(1.0, q) / t1_loop(M_pH, q, d))
def parse(path):
    txt = open(path).read(); own = {}; X = []
    if re.search(r'M_cm [+-]?nan', txt): sys.exit(f'{path}: a line without an M_cm (nan), which this check needs for every line')
    for m in re.finditer(r'^(?:own )?Q(\d+)\s+\S+\s+([AB]): M ([\d.]+) pH, M_cm ([+-][\d.]+) pH.*?Lb/N ([\d.]+) pH.*?T1 common mode ([\d.]+)x, loop ([\d.]+)x', txt, re.M):
        own[int(m.group(1))] = dict(M=float(m.group(3)), Mcm=abs(float(m.group(4))), mb=float(m.group(5)), tcm_log=float(m.group(6)), tl_log=float(m.group(7)))
    for m in re.finditer(r'^pick-up FQ(\d+) -> Q(\d+)\s*(?:coupled|NOT coupled)?:? ?M_cm ([+-][\d.]+) pH \(M ([\d.]+)\)', txt, re.M):
        X.append((int(m.group(1)), int(m.group(2)), abs(float(m.group(3))), float(m.group(4))))
    return txt.splitlines()[0][:150], own, X
def analyse(Q, own, X, d):
    T = {}
    for i, o in own.items():
        q = Q[i]; tcm = t1_cm(o['Mcm'] + 0.75 * o['mb'], q); tl = t1_loop(o['M'], q, d)
        T[i] = dict(tcm=tcm, tl=tl, s=1 / (tcm ** -0.5 + tl ** -0.5) ** 2, self=o['Mcm'] - 0.75 * o['mb'], le=loop_as_cm(o['M'], q, d),
                    k=q['EJ'] * (2 * q['EC'] / q['EJ']) ** 0.25)
    R = []
    for i, j, xcm, xm in X:
        if i not in T or j not in T: continue
        num = xcm + 0.25 * own[i]['mb']; numd = num + d * xm / 2
        R.append(dict(name=f'FQ{i}->Q{j}', own=num / T[j]['self'], rabi=num * T[j]['k'] / (T[i]['self'] * T[i]['k']),
                      own_d=numd / (T[j]['self'] - T[j]['le']), rabi_d=numd * T[j]['k'] / ((T[i]['self'] - T[i]['le']) * T[i]['k'])))
    return T, R
def worst(R, key): r = max(R, key=lambda x: x[key]); return r[key], r['name']
def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]; d = 0.1
    if '--d' in sys.argv: d = float(sys.argv[sys.argv.index('--d') + 1]); args.remove(sys.argv[sys.argv.index('--d') + 1])
    Q, coupled = qinfo(args[0]); cset = {(a, b) for a, b in coupled} | {(b, a) for a, b in coupled}
    for path in args[1:]:
        head, own, X = parse(path); Xc = [x for x in X if (x[0], x[1]) in cset]
        T, R = analyse(Q, own, Xc, d)
        print(f"== {path.split('/')[-1]}: {head}")
        print(f"   {len(own)} qubits, {len(Xc)} coupled pick-ups ({len(X) - len(Xc)} not coupled)")
        # the formulas written here against the values the probe printed
        dev = max(abs(T[i]['tcm'] / own[i]['tcm_log'] - 1) for i in own); devl = max(abs(T[i]['tl'] / own[i]['tl_log'] - 1) for i in own) if abs(d - 0.1) < 1e-12 else float('nan')
        print(f"   recomputed against printed: T1 common mode within {100 * dev:.2f} %, loop within {100 * devl:.2f} % (the log rounds)")
        ws = min(T.items(), key=lambda kv: kv[1]['s']); wc = min(T.items(), key=lambda kv: kv[1]['tcm'])
        print(f"   T1 at d = {d}: amplitude sum worst {ws[1]['s']:.3f}x (Q{ws[0]} {Q[ws[0]]['cls']}); common mode alone worst {wc[1]['tcm']:.3f}x (Q{wc[0]}); below 10x: "
              + (', '.join(f"Q{i} {t['s']:.2f}" for i, t in sorted(T.items(), key=lambda kv: kv[1]['s']) if t['s'] < 10) or 'none'))
        if R:
            for key, label in (('own', 'own-line (the gate)'), ('rabi', 'target-Rabi'), ('own_d', f'own-line, asymmetry term d = {d}'), ('rabi_d', f'target-Rabi, asymmetry term d = {d}')):
                v, n = worst(R, key); print(f"   crosstalk {label}: worst {100 * v:.3f} % ({n}); above 10 %: {sum(1 for r in R if r[key] > 0.10)} of {len(R)}")
            # the largest |d| at which both gates hold with the asymmetry term applied to T1 (+) and to the drive (-)
            def ok(dd, key):
                T2, R2 = analyse(Q, own, Xc, dd)
                return min(t['s'] for t in T2.values()) >= 10 and max(r[key] for r in R2) <= 0.10
            for key, label in (('own_d', 'own-line'), ('rabi_d', 'target-Rabi')):
                lo, hi = 0.0, 0.5
                if not ok(1e-9, key): print(f"   largest |d| with both gates met ({label}): none (fails at d = 0)"); continue
                for _ in range(40):
                    mid = (lo + hi) / 2
                    if ok(mid, key): lo = mid
                    else: hi = mid
                T2, R2 = analyse(Q, own, Xc, lo)
                print(f"   largest |d| with both gates met ({label}, asymmetry term in T1 and drive): {lo:.4f} (junction pair within {200 * lo:.1f} %)")
        if '--pairs' in sys.argv:
            for r in sorted(R, key=lambda x: -x['own']): print(f"      {r['name']:<10s} own-line {100 * r['own']:6.3f} %  target-Rabi {100 * r['rabi']:6.3f} %  with asymmetry: {100 * r['own_d']:6.3f} %  {100 * r['rabi_d']:6.3f} %")
main()
