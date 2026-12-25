#!/usr/bin/env python3
"""t1-derive: line T1 limits and crosstalk from the mutuals of a probe log, with the code's harmonic formulas and with the
exact transmon matrix element. Formulas only (no field solve)."""
import math, re, sys, numpy as np
sys.path.insert(0, '.')
from transmon import levels, me, code_loop_T1_us, code_cm_T1_us, exact_T1_us, h, hbar, Phi0, Z0

def qinfo(path):
    Q = {}; pairs = []
    for line in open(path):
        if line.startswith('# couplings'): pairs = [tuple(int(v) for v in t.split('-')) for t in line.split(':', 1)[1].split()]
        if line.startswith('#') or not line.strip(): continue
        t = line.split(); i = int(t[0])
        Q[i] = dict(role=t[1], cls=t[2], EJ=float(t[3]), EC=float(t[4]), f=float(t[5]), T1=float(t[6]))
        E, V, nop, sp, cp = levels(Q[i]['EJ'], Q[i]['EC'])
        Q[i]['s01'] = abs(me(V, sp, 1, 0)); Q[i]['n01'] = abs(me(V, nop, 1, 0)); Q[i]['phi'] = (2 * Q[i]['EC'] / Q[i]['EJ']) ** 0.25
    return Q, pairs
def parse(path):
    txt = open(path).read(); own = {}; X = []
    if re.search(r'M_cm [+-]?nan', txt): sys.exit(f'{path}: a line without an M_cm (nan), which this check needs for every line')
    for m in re.finditer(r'^(?:own )?Q(\d+)\s+\S+\s+([AB]): M ([\d.]+) pH, M_cm ([+-][\d.]+) pH.*?Lb/N ([\d.]+) pH', txt, re.M):
        own[int(m.group(1))] = dict(M=float(m.group(3)), Mcm=float(m.group(4)), mb=float(m.group(5)))
    for m in re.finditer(r'^pick-up FQ(\d+) -> Q(\d+)\s*(?:coupled|NOT coupled)?:? ?M_cm ([+-][\d.]+) pH \(M ([\d.]+)\)', txt, re.M):
        X.append((int(m.group(1)), int(m.group(2)), float(m.group(3)), float(m.group(4))))
    return own, X

if __name__ == '__main__':
    Q, pairs = qinfo(sys.argv[1]); own, X = parse(sys.argv[2])
    cset = {(a, b) for a, b in pairs} | {(b, a) for a, b in pairs}
    MC = 0.020   # pH, the capacitive channel as a mutual (from the tool's own capacitive limit, see report)
    print(f"== {sys.argv[2].split('/')[-1]}")
    print("  Q   cls  M_cm+0.75Lb   dM/2   | code cm | reviewer sum | coherent (code prefactor) | exact m.e., d=0.1 | exact, d=0 | exact, d=0.03 | exact d=0.05 | exact d=0.1 -MC | exact d=0.1 +MC")
    rows = []
    for i, o in sorted(own.items()):
        q = Q[i]; m0 = abs(o['Mcm']) + 0.75 * o['mb']; d = 0.1; dm = d * o['M'] / 2
        tcm = code_cm_T1_us(m0, q['EJ'], q['f']) / q['T1']
        tl = code_loop_T1_us(o['M'], q['EJ'], q['EC'], d, q['f']) / q['T1']
        s = 1 / (tcm ** -0.5 + tl ** -0.5) ** 2
        coh = code_cm_T1_us(m0 + dm, q['EJ'], q['f']) / q['T1']
        ex = lambda m: exact_T1_us(m, q['EJ'], q['s01'], q['f']) / q['T1']
        rows.append((i, tcm, s, coh, ex(m0 + dm), ex(m0), ex(m0 + 0.03 * o['M'] / 2), ex(m0 + 0.05 * o['M'] / 2), ex(m0 + dm - MC), ex(m0 + dm + MC)))
        print(f"  Q{i:<3d} {q['cls']}   {m0:8.4f}   {dm:6.4f}  | {tcm:6.2f}x | {s:6.2f}x      | {coh:6.2f}x                    | {ex(m0 + dm):6.2f}x           | {ex(m0):6.2f}x    | {ex(m0 + 0.03 * o['M'] / 2):6.2f}x      | {ex(m0 + 0.05 * o['M'] / 2):6.2f}x     | {ex(m0 + dm - MC):6.2f}x        | {ex(m0 + dm + MC):6.2f}x")
    for k, name in ((1, 'code common mode'), (2, 'reviewer amplitude sum'), (3, 'coherent, code prefactor'), (4, 'exact matrix element, d = 0.1'), (5, 'exact, d = 0'), (6, 'exact, d = 0.03'), (7, 'exact, d = 0.05'), (8, 'exact, d = 0.1, capacitive term subtracting'), (9, 'exact, d = 0.1, capacitive term adding')):
        w = min(rows, key=lambda r: r[k]); print(f"   worst {name}: {w[k]:.3f}x (Q{w[0]})")
    # largest |d| that keeps the worst qubit at 10x
    def worst_at(d, exact, mc=0.0):
        v = []
        for i, o in own.items():
            q = Q[i]; m = abs(o['Mcm']) + 0.75 * o['mb'] + d * o['M'] / 2 + mc
            v.append((exact_T1_us(m, q['EJ'], q['s01'], q['f']) if exact else code_cm_T1_us(m, q['EJ'], q['f'])) / q['T1'])
        return min(v)
    for exact in (False, True):
        for mc in (0.0, -MC, +MC):
            lo, hi = 0.0, 1.0
            if worst_at(0, exact, mc) < 10: print(f"   largest |d| for 10x ({'exact' if exact else 'code prefactor'}, capacitive {mc:+.3f} pH): none"); continue
            for _ in range(50):
                mid = (lo + hi) / 2
                if worst_at(mid, exact, mc) >= 10: lo = mid
                else: hi = mid
            print(f"   largest |d| for 10x ({'exact' if exact else 'code prefactor'}, capacitive {mc:+.3f} pH): {lo:.4f}")
    if X:
        # crosstalk. signed mutuals: effective coupling of qubit j to line i is Mcm_signed(i,j) + delta_j M(i,j)/2 (same delta_j for every line)
        def ratios(d, mc=0.0, exact=True):
            out = []
            for i, j, a, b2 in X:
                if (i, j) not in cset or i not in own or j not in own: continue
                oj, oi = own[j], own[i]
                kj = Q[j]['EJ'] * (Q[j]['s01'] if exact else Q[j]['phi']); ki = Q[i]['EJ'] * (Q[i]['s01'] if exact else Q[i]['phi'])
                best_own = 0; best_rabi = 0
                for dj in (-d, d):
                    num = abs(a + dj * b2 / 2) + 0.25 * oi['mb']
                    selfj = abs(oj['Mcm'] + dj * oj['M'] / 2 + mc) - 0.75 * oj['mb']
                    best_own = max(best_own, num / selfj)
                    for di in (-d, d):
                        selfi = abs(oi['Mcm'] + di * oi['M'] / 2 + mc) - 0.75 * oi['mb']
                        best_rabi = max(best_rabi, num * kj / (selfi * ki))
                out.append((f"FQ{i}->Q{j}", best_own, best_rabi))
            return out
        for d in (0.0, 0.03, 0.05, 0.1):
            for mc in (0.0, -MC):
                R = ratios(d, mc)
                wo = max(R, key=lambda r: r[1]); wr = max(R, key=lambda r: r[2])
                print(f"   crosstalk d = {d:4.2f}, capacitive {mc:+.3f} pH: own-line worst {100 * wo[1]:6.3f} % ({wo[0]}), above 10 %: {sum(1 for r in R if r[1] > 0.1)}/{len(R)};  target-Rabi worst {100 * wr[2]:6.3f} % ({wr[0]}), above 10 %: {sum(1 for r in R if r[2] > 0.1)}/{len(R)}")
        # extra decay of each qubit into its neighbours' lines (independent baths: rates add)
        ext = {}
        for i, j, a, b2 in X:
            if j in own: ext.setdefault(j, []).append(((abs(a) + 0.25 * own[i]['mb'] if i in own else abs(a)) / (abs(own[j]['Mcm']) + 0.75 * own[j]['mb'])) ** 2)
        if ext:
            w = max(ext.items(), key=lambda kv: sum(kv[1]))
            print(f"   decay into the other lines solved (rates add): largest sum of (pick-up / own)^2 = {100 * sum(w[1]):.2f} % of the own-line rate (Q{w[0]}, {len(w[1])} lines)")
