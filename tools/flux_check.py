#!/usr/bin/env python3
"""Independent check of flux_coupling (include/qpuforge/layout.hpp): the same thin superconducting film, solved by a
second implementation.

Usage: flux_check.py <window.json> [--h UM] [--lk-ph PH] [--margin F] [--tol T] [--maxit N] [--floating] [--max-diff PH]

<window.json> comes from `layout_gates flux <chip> <cells.json> <owner> <line> --dump <window.json>`: the apertures of
the solve (the etch with straps and pad cuts taken out), their kinds (bounded holes and the line's two gaps; dumps of
the earlier model also hold apertures at the window edge), the SQUID loop, the etch, the owner's metal, the ground
straps, the SQUIDs of other conductors in the owner's etch, and flux_coupling's result (by its grid solver, or by its
method of moments with --moments).

The sheet current is K = curl(g z) for a stream function g on a uniform grid of square cells of side h (aligned to the
SQUID loop's corner, so that the launcher's edges, at whole and half micrometres from the loop, fall on cell edges). g
is constant in each aperture: one unknown in each bounded hole (zero net flux), zero in any held one, and 1 A apart in
the line's two gaps (with one unknown offset when both float). The film fills the window and a margin around it
(--margin, a fraction of the window's larger side, default 0.1 as flux_coupling's grid), on a periodic grid. The energy
is the magnetic energy of a sheet in free space, (mu0/4) sum |k| |g(k)|^2, evaluated with FFTs, plus with --lk-ph the
kinetic energy (L_k/2) sum |grad g|^2 of a sheet inductance L_k per square (default 0: a perfect thin film, as
flux_coupling assumes). Conjugate gradients with a Jacobi preconditioner minimise it (flux_coupling's grid solver uses
1/|k|; the two share no code). The normal field B_z = (mu0/2) |k| g vanishes in the film (L_k = 0) and threads the
apertures: the flux in the loop gives M.

M_cm is the voltage across the owner's open junction per j omega I, averaged over the two arms of its SQUID, from the
line's flux in the owner's etch. flux_coupling gets it as a weighted sum of that flux. This tool uses no weight: on a
perfect conductor the voltage between two points is j omega times the line integral of the vector potential A between
them, along the metal, and the island carries no net charge, so with q the charge per cell for the island at 1 V and
all other metal at 0 V, divided by the island's total,
    M_cm = sum over the metal's cells of q x (integral of A along the metal, from the ground to the cell).
The owner is reached through its SQUID (the mean of the two arms, junctions on the loop's end lines), another conductor
with a SQUID in the owner's etch through that one, all other metal from the ground. q comes from the same solver with
the two roles exchanged (the potential held on the metal, free in the etch). A is taken from the flux in the owner's
etch alone, as flux_coupling counts it; the flux in the other apertures is left out by both. When the dump holds the
charge of the method of moments (mode_charge, from the control window), M_cm is also given with that charge, each
panel's spread over the metal it covers (as flux_cm_by_charge does). The tool also prints the line's net flux through
the owner's etch (zero for a bounded hole). With --lk-ph the film lets flux through, the line integrals depend on the
path, and there is no M_cm: M only.

Needs numpy only. Prints both results for M and M_cm and their difference. Exit status 0; 1 with --max-diff when M or
M_cm differs from flux_coupling's by more than PH, or when either has no M_cm (a test: the dump must come from a grid
solve at the same cell); 2 on a usage error, or a dump without a solved window (an open line).
"""
import argparse
import json
import math
import sys
import time

import numpy as np

MU0 = 4e-7 * math.pi


def good_size(n):
    """smallest m >= n whose only prime factors are 2, 3 and 5 (fast FFT sizes)"""
    m = max(2, n)
    while True:
        k = m
        for p in (2, 3, 5):
            while k % p == 0:
                k //= p
        if k == 1:
            return m
        m += 1


def cell_range(lo, hi, origin, h, n):
    """indices of the cells (of side h from `origin`) whose centres lie in [lo, hi)"""
    i0 = int(math.ceil((lo - origin) / h - 0.5 - 1e-9))
    i1 = int(math.ceil((hi - origin) / h - 0.5 - 1e-9))
    return max(0, i0), min(n, i1)


def walk(mask, start, ax, ay):
    """The line integral of A from the cell `start` to every cell of the mask, step by step through the mask's cells (a
    breadth-first walk). ax[j, i], ay[j, i]: the integral from cell (j, i) to its neighbour at i + 1, at j + 1. Returns the
    integral (nan where the walk does not get) and its largest mismatch between neighbours, which is rounding when no
    flux threads a closed path in the mask."""
    ny, nx = mask.shape
    m = mask.ravel()
    fx, fy = ax.ravel(), ay.ravel()
    psi = np.full(ny * nx, np.nan)
    psi[start] = 0.0
    front = np.array([start], dtype=np.int64)
    while len(front):
        found = []
        for step in (1, -1, nx, -nx):
            to = front + step
            ok = (to >= 0) & (to < ny * nx)
            if abs(step) == 1:
                ok &= (to // nx) == (front // nx)
            src, to = front[ok], to[ok]
            new = m[to] & np.isnan(psi[to])
            src, to = src[new], to[new]
            if len(to):
                da = fx[src] if step == 1 else -fx[to] if step == -1 else fy[src] if step == nx else -fy[to]
                psi[to] = psi[src] + da
                found.append(to)
        front = np.unique(np.concatenate(found)) if found else np.empty(0, dtype=np.int64)
    p = psi.reshape(ny, nx)
    with np.errstate(invalid='ignore'):
        mis = [np.nanmax(np.abs(p[:, 1:] - p[:, :-1] - ax[:, :-1])[mask[:, 1:] & mask[:, :-1]], initial=0.0),
               np.nanmax(np.abs(p[1:, :] - p[:-1, :] - ay[:-1, :])[mask[1:, :] & mask[:-1, :]], initial=0.0)]
    return p, float(max(mis))


def squid_arms(metal, loop, who):
    """The two arms of a SQUID: it bridges its loop (cells i0, i1, j0, j1) between the conductor `who` (as in `metal`) and
    other metal, along x or along y, the shorter way. Per arm: along x or not, its row (or column), the metal cells lo and
    hi on either side, whether the conductor is at hi, and the side of the loop's other rows (0: one row). None when the
    loop does not lie between the two."""
    i0, i1, j0, j1 = loop
    im, jm = (i0 + i1) // 2, (j0 + j1) // 2

    def bridge(j, i, along_x):                               # from the etch in the loop to the metal on either side
        line = metal[j, :] if along_x else metal[:, i]
        k = i if along_x else j
        solid = np.nonzero(line >= 0)[0]
        below, above = solid[solid <= k], solid[solid >= k]
        if not len(below) or not len(above) or below[-1] == above[0]:
            return None
        lo, hi = int(below[-1]), int(above[0])
        return (lo, hi, line[hi] == who) if (line[lo] == who) != (line[hi] == who) else None

    x, y = bridge(jm, im, True), bridge(jm, im, False)
    if x is None and y is None:
        return None
    along_x = x is not None and (y is None or x[1] - x[0] <= y[1] - y[0])
    first, last = (j0, j1 - 1) if along_x else (i0, i1 - 1)
    arms = []
    for at, inside in ((first, 1), (last, -1)):
        e = bridge(at, im, True) if along_x else bridge(jm, at, False)
        if e is None:
            return None
        arms.append((along_x, at, e[0], e[1], bool(e[2]), inside if last > first else 0))
    return arms


def open_junction(flux, own, metal, loops, q, strap):
    """M_cm in the units of `flux` (the line's flux per cell): the line integrals of A along the metal, weighted with the
    charge q per cell. flux is used in the owner's etch `own` only. metal: -1 etch, 0 the owner, 1 other metal, k + 1 the
    conductor of the SQUID k > 0 in the owner's etch; loops[k]: that SQUID's cells (i0, i1, j0, j1), loops[0] the owner's;
    strap: the cells below a ground strap, which joins the ground on either side also where a strip runs under it.
    Returns M_cm, the mismatch of the integrals, and the share of the charge not reached. M_cm is nan when it does not exist: a
    SQUID without arms, charge on metal that no path from the ground reaches, or integrals that depend on the path (a net
    flux in the owner's etch)."""
    ny, nx = own.shape
    # the periodic grid is cut opposite the owner: with the owner in the middle no walk crosses the array's edge
    oj, oi = np.nonzero(metal == 0)
    sj, si = ny // 2 - int(oj.sum() / len(oj)), nx // 2 - int(oi.sum() / len(oi))
    flux, own, metal, q, strap = (np.roll(a, (sj, si), (0, 1)) for a in (flux, own, metal, q, strap))
    f = np.where(own, flux, 0.0)
    fc = 0.25 * (f + np.roll(f, 1, 1) + np.roll(f, 1, 0) + np.roll(np.roll(f, 1, 0), 1, 1))        # at the cells' lower left corners
    lap = (4 - 2 * np.cos(2 * math.pi * np.arange(nx // 2 + 1) / nx)[None, :] - 2 * np.cos(2 * math.pi * np.arange(ny) / ny)[:, None])
    lap[0, 0] = 1.0
    F = np.fft.rfft2(fc) / lap
    F[0, 0] = 0.0
    z = np.fft.irfft2(F, s=f.shape)                          # A = curl(z), -laplacian z = flux
    zx, zy = np.roll(z, -1, 1), np.roll(z, -1, 0)
    zxy = np.roll(zx, -1, 0)
    ax, ay = zxy - zx, -(zxy - zy)
    ends = []                                                # per SQUID and arm: ground cell, conductor cell, integral of A from one to the other
    for k, (i0, i1, j0, j1) in enumerate(loops):
        arms = squid_arms(metal, (i0 + si, i1 + si, j0 + sj, j1 + sj), 0 if k == 0 else k + 1)
        if arms is None:
            return float('nan'), 0.0, 1.0
        e = []
        for along_x, at, lo, hi, up, inside in arms:
            # along the loop's end line: the row's centre line and half of the row's flux
            v = float(ax[at, lo:hi].sum() + 0.5 * inside * f[at, lo + 1:hi].sum()) if along_x else float(ay[lo:hi, at].sum() - 0.5 * inside * f[lo + 1:hi, at].sum())
            c_lo, c_hi = (at * nx + lo, at * nx + hi) if along_x else (lo * nx + at, hi * nx + at)
            e.append((c_lo, c_hi, v) if up else (c_hi, c_lo, -v))
        ends.append(e)
    ground = ~own & ((metal == 1) | (metal < 0) | strap)     # A has no flux there: the ground's path may cross other etch
    psg, worst = walk(ground, ends[0][0][0], ax, ay)
    cm = float(np.nansum(np.where(metal == 1, q * psg, 0.0)))
    lost = float(np.abs(q[(metal == 1) & np.isnan(psg)]).sum())
    for k, e in enumerate(ends):
        mine = metal == (0 if k == 0 else k + 1)
        psi, mis = walk(mine, e[0][1], ax, ay)
        worst = max(worst, mis)
        v = sum(0.5 * (float(psg.ravel()[g]) + a - float(psi.ravel()[c])) for g, c, a in e)
        cm += v * float(q[mine].sum()) + float(np.nansum(np.where(mine, q * psi, 0.0)))
        lost += float(np.abs(q[mine & np.isnan(psi)]).sum())
    return cm if lost < 1e-6 and worst < 1e-3 else float('nan'), worst, lost


def film_solve(lab, kind, ga, gb, h, lk_ph, tol, maxit, log):
    """The stream function on the labels lab (-1: film, a: aperture a) with 1 A between the apertures ga and gb; kind[a]:
    0 bounded hole, 1 held at zero, 2 gap. Returns g, B_z (tesla per ampere) and the solve's numbers. With the roles
    exchanged (-1: etch, a: conductor a) it is the electrostatic problem of a conductor pattern: g the potential, B_z
    proportional to the charge."""
    ny, nx = lab.shape
    fa, fb = kind[ga] == 2, kind[gb] == 2
    # fixed part g0 (amperes) and the unknowns: every film cell, each floating aperture, the gap pair's offset
    g0 = np.zeros((ny, nx))
    dof_of_ap = {}
    nap = len(kind)
    nd = 0
    present = set(np.unique(lab[lab >= 0]).tolist())         # an aperture with no cell (a sliver the window cuts off) has no unknown
    for a in range(nap):
        if a in (ga, gb):
            continue
        if kind[a] == 0 and a in present:
            dof_of_ap[a] = nd
            nd += 1
    if fa and fb:
        g0[lab == ga] = 0.5
        g0[lab == gb] = -0.5
        dof_of_ap[ga] = dof_of_ap[gb] = nd
        nd += 1
    else:
        g0[lab == ga] = 1.0 if fa else 0.0
        g0[lab == gb] = -1.0 if fb else 0.0
    film = (lab < 0).ravel()
    film_idx = np.nonzero(film)[0]
    nf = len(film_idx)
    labf = lab.ravel()
    ap_cell = np.nonzero(np.isin(labf, list(dof_of_ap.keys())))[0]
    ap_dof = np.array([dof_of_ap[int(a)] for a in labf[ap_cell]], dtype=np.int64)
    hm = h * 1e-6
    kx = 2 * math.pi * np.fft.rfftfreq(nx, d=h)
    ky = 2 * math.pi * np.fft.fftfreq(ny, d=h)
    K = np.sqrt(kx[None, :] ** 2 + ky[:, None] ** 2)         # 1/um
    cmag = hm * hm * (MU0 / 2) * 1e6                         # (J / A^2 per cell pair): h^2 B_z per unit g
    lk = lk_ph * 1e-12

    def bz(g):                                              # normal field in tesla for g in amperes
        return (MU0 / 2) * 1e6 * np.fft.irfft2(K * np.fft.rfft2(g), s=g.shape)

    def op(g):                                              # gradient of the energy: h^2 B_z + L_k (-laplacian g)
        out = cmag * np.fft.irfft2(K * np.fft.rfft2(g), s=g.shape)
        if lk > 0:
            out += lk * (4 * g - np.roll(g, 1, 0) - np.roll(g, -1, 0) - np.roll(g, 1, 1) - np.roll(g, -1, 1))
        return out

    def expand(u):
        g = np.zeros(ny * nx)
        g[film_idx] = u[:nf]
        g[ap_cell] = u[nf + ap_dof]
        return g.reshape(ny, nx)

    def gather(v):
        v = v.ravel()
        out = np.empty(nf + nd)
        out[:nf] = v[film_idx]
        out[nf:] = np.bincount(ap_dof, weights=v[ap_cell], minlength=nd)
        return out

    # Jacobi preconditioner: the operator's diagonal (film cells: its mean over the spectrum; apertures: chi^T A chi)
    kfx = 2 * math.pi * np.fft.fftfreq(nx, d=h)
    kfull_mean = float(np.mean(np.sqrt(kfx[None, :] ** 2 + ky[:, None] ** 2)))
    diag = np.empty(nf + nd)
    diag[:nf] = cmag * kfull_mean + 4 * lk
    for j in range(nd):
        chi = np.zeros(ny * nx)
        chi[ap_cell[ap_dof == j]] = 1.0
        chi = chi.reshape(ny, nx)
        diag[nf + j] = float(np.sum(chi * op(chi)))
    b = -gather(op(g0))
    u = np.zeros(nf + nd)
    r = b.copy()
    z = r / diag
    p = z.copy()
    rz = float(r @ z)
    bnorm = float(np.linalg.norm(b))
    t0 = time.time()
    it = 0
    res = 1.0
    for it in range(1, maxit + 1):
        Ap = gather(op(expand(p)))
        alpha = rz / float(p @ Ap)
        u += alpha * p
        r -= alpha * Ap
        res = float(np.linalg.norm(r)) / bnorm
        if res < tol:
            break
        z = r / diag
        rz_new = float(r @ z)
        p = z + (rz_new / rz) * p
        rz = rz_new
        if log and it % 200 == 0:
            print(f"    iteration {it}: relative residual {res:.2e} ({time.time() - t0:.0f} s)", flush=True)
    g = expand(u) + g0
    return g, bz(g), dict(unknowns=nf + nd, iterations=it, residual=res, film_idx=film_idx)


def solve(d, h, lk_ph, margin, tol, maxit, log, floating=False):
    t0 = time.time()
    x0, y0, x1, y1 = d['window']
    m = margin * max(x1 - x0, y1 - y0)
    lp = d['loop']                                           # grid aligned to the loop's corner: the launcher's edges (at whole and half
    gx0 = lp[0] - h * math.ceil((lp[0] - (x0 - m)) / h)      # micrometres from the SQUID's axis) fall on cell edges
    gy0 = lp[1] - h * math.ceil((lp[1] - (y0 - m)) / h)
    nx = good_size(int(math.ceil((x1 + m - gx0) / h)))
    ny = good_size(int(math.ceil((y1 + m - gy0) / h)))
    lab = np.full((ny, nx), -1, dtype=np.int64)              # -1: film; else the aperture of the cell
    for r, k in zip(d['pieces'], d['aperture']):
        i0, i1 = cell_range(r[0], r[2], gx0, h, nx)
        j0, j1 = cell_range(r[1], r[3], gy0, h, ny)
        if i1 > i0 and j1 > j0:
            lab[j0:j1, i0:i1] = int(k)
    kind = [int(k) for k in d['kind']]
    if floating:                                             # every aperture a bounded hole: no aperture held at the window edge
        kind = [0 if k == 1 else k for k in kind]
    hm = h * 1e-6
    g, B, info = film_solve(lab, kind, int(d['gap_a']), int(d['gap_b']), h, lk_ph, tol, maxit, log)
    li0, li1 = cell_range(lp[0], lp[2], gx0, h, nx)
    lj0, lj1 = cell_range(lp[1], lp[3], gy0, h, ny)
    phi_loop = float(B[lj0:lj1, li0:li1].sum()) * hm * hm    # Wb for 1 A
    sgn = -1 if phi_loop < 0 else 1
    flux = B * hm * hm * 1e12                                # pH per cell
    own = (lab == int(d['own_moat'])) & (int(d['own_moat']) >= 0)       # -1: the loop is not in an etch
    # the plane's metal: 0 the island, 1 other metal, k + 1 the conductor of another SQUID in the owner's etch, -1 etch. A
    # strap is above the plane, so its span is etch here
    others = d.get('other_squids', [])
    metal = np.ones((ny, nx), dtype=np.int64)
    for rects, v in [(o['metal'], k + 2) for k, o in enumerate(others)] + [(d['island'], 0), (d['etch'], -1)]:
        for r in rects:
            i0, i1 = cell_range(r[0], r[2], gx0, h, nx)
            j0, j1 = cell_range(r[1], r[3], gy0, h, ny)
            if i1 > i0 and j1 > j0:
                metal[j0:j1, i0:i1] = v
    island = metal == 0
    loops = [(li0, li1, lj0, lj1)] + [cell_range(o['loop'][0], o['loop'][2], gx0, h, nx) + cell_range(o['loop'][1], o['loop'][3], gy0, h, ny) for o in others]
    _, q, qinfo = film_solve(np.minimum(metal, 1), [2, 2], 0, 1, h, 0.0, tol, maxit, log)      # the mode's charge: the dual problem
    q[metal < 0] = 0.0
    q[island] /= q[island].sum()
    q[metal > 0] /= -q[metal > 0].sum()
    strap = np.zeros((ny, nx), dtype=bool)
    for r in d.get('straps', []):
        i0, i1 = cell_range(r[0], r[2], gx0, h, nx)
        j0, j1 = cell_range(r[1], r[3], gy0, h, ny)
        strap[j0:max(j0, j1), i0:max(i0, i1)] = True
    cm, mismatch, lost = open_junction(flux, own, metal, loops, q, strap) if own.any() else (float('nan'), 0.0, 1.0)
    out = dict(nx=nx, ny=ny, h=h, unknowns=info['unknowns'], iterations=info['iterations'], residual=info['residual'], q_iterations=qinfo['iterations'],
               M=abs(phi_loop) * 1e12, M_cm=abs(cm), M_cm_signed=cm * sgn, mismatch=mismatch, lost=lost, max_bz=float(np.max(np.abs(B))),
               film_bz=float(np.max(np.abs(B.ravel()[info['film_idx']]))) if lk_ph == 0 else float('nan'), net=float(flux[own].sum()) * sgn, recip=None)
    if 'mode_charge' in d:                                   # the same integrals with the method of moments' charge, spread over the cells of each panel
        c = d['mode_charge']
        qm = np.zeros((ny, nx))
        off = 0.0                                             # charge of panels that cover no metal cell
        for px0, py0, px1, py1, v in c['panels']:
            fi = np.arange(max(0, int((px0 - gx0) // h)), min(nx, int((px1 - gx0) // h) + 1))
            fj = np.arange(max(0, int((py0 - gy0) // h)), min(ny, int((py1 - gy0) // h) + 1))
            if len(fi) and len(fj):
                ox = np.clip(np.minimum(px1, gx0 + (fi + 1) * h) - np.maximum(px0, gx0 + fi * h), 0, None)
                oy = np.clip(np.minimum(py1, gy0 + (fj + 1) * h) - np.maximum(py0, gy0 + fj * h), 0, None)
                part = (slice(fj[0], fj[-1] + 1), slice(fi[0], fi[-1] + 1))
                share = np.outer(oy, ox) * (metal[part] >= 0)
                if share.sum() > 0:
                    qm[part] += v / c['owner_fF'] * share / share.sum()
                else:
                    off += abs(v) / c['owner_fF']
        qm[island] /= qm[island].sum()
        qm[metal > 0] /= -qm[metal > 0].sum()
        cmr, _, _ = open_junction(flux, own, metal, loops, qm, strap) if own.any() else (float('nan'), 0.0, 1.0)
        out['recip'] = dict(M_cm_signed=cmr * sgn, ground=c['ground_fF'], other=c['other_conductors_fF'], owner=c['owner_fF'], off_metal=off)
    out['seconds'] = time.time() - t0
    return out


def main():
    ap = argparse.ArgumentParser(description="independent check of flux_coupling: the thin film solved for its stream function on a grid")
    ap.add_argument('window', help="window dump from layout_gates flux ... --dump")
    ap.add_argument('--h', type=float, default=1.0, help="cell size in um (default 1)")
    ap.add_argument('--lk-ph', type=float, default=0.0, help="kinetic sheet inductance in pH per square (default 0)")
    ap.add_argument('--margin', type=float, default=0.1, help="film margin around the window, a fraction of its larger side (default 0.1, as flux_coupling)")
    ap.add_argument('--tol', type=float, default=1e-7, help="relative residual of the conjugate gradients (default 1e-7)")
    ap.add_argument('--maxit', type=int, default=6000)
    ap.add_argument('--floating', action='store_true', help="treat every aperture as a bounded hole (zero net flux), none held at the window edge (for dumps "
                    "of the earlier model, which held the apertures the window clips)")
    ap.add_argument('--max-diff', type=float, default=None, help="exit 1 when M or M_cm differs from the dump's result by more than this (pH)")
    a = ap.parse_args()
    if not (0.05 <= a.h <= 5) or a.lk_ph < 0 or not (0 <= a.margin <= 2):
        print("flux_check.py: --h must be in [0.05, 5] um, --lk-ph >= 0, --margin in [0, 2]", file=sys.stderr)
        return 2
    try:
        d = json.load(open(a.window))
    except (OSError, ValueError) as e:
        print(f"flux_check.py: {a.window}: {e}", file=sys.stderr)
        return 2
    mom = d['method_of_moments']
    if not d.get('pieces') or d.get('gap_a', -1) < 0 or d.get('gap_b', -1) < 0:      # no solve: an open line, no such line
        print(f"flux_check.py: {a.window}: no solved window in the dump ({mom.get('note') or 'no note'})", file=sys.stderr)
        return 2
    print(f"{d['chip']}: {d['owner']} <- {d['line']} ({d['cells']}); window {d['window'][2] - d['window'][0]:.0f} x {d['window'][3] - d['window'][1]:.0f} um, "
          f"{len(d['kind'])} apertures")
    method = mom.get('method', 'method of moments')           # the dump's own solve: flux_coupling's grid or its method of moments
    unit = 'cells' if method == 'grid' else 'edge panels'
    there = mom['M_cm_signed_pH']                            # null in the dump when flux_coupling gives no M_cm (mom['note'] says why)
    if there is None:
        there = float('nan')
    print(f"  flux_coupling, {method} ({unit} {mom['mesh_um']:.2f} um, {mom['panels']} {'cells' if method == 'grid' else 'panels'}): M {mom['M_pH']:.4f} pH, "
          f"M_cm {abs(there):.4f} pH (signed {there:+.4f}){'; ' + mom['note'] if mom.get('note') else ''}")
    s = solve(d, a.h, a.lk_ph, a.margin, a.tol, a.maxit, True, a.floating)
    print(f"  stream function on a {s['nx']} x {s['ny']} grid of {s['h']:g} um cells ({s['unknowns']} unknowns, L_k {a.lk_ph:g} pH/sq): "
          f"M {s['M']:.4f} pH, M_cm {s['M_cm']:.4f} pH (signed {s['M_cm_signed']:+.4f}); {s['iterations']} iterations, residual {s['residual']:.1e}, {s['seconds']:.0f} s")
    if a.lk_ph == 0:
        print(f"    largest |B_z| in the film {s['film_bz']:.3g} T against {s['max_bz']:.3g} T in the apertures (per A)")
    dm, dcm = s['M'] - mom['M_pH'], s['M_cm_signed'] - there
    rel = f" ({100 * (s['M'] / mom['M_pH'] - 1):+.1f}%)" if mom['M_pH'] > 1e-6 else ""
    print(f"  difference (this tool - flux_coupling): M {dm:+.4f} pH{rel}, M_cm {dcm:+.4f} pH")
    kind = 0 if a.floating else int(d['kind'][int(d['own_moat'])])
    print(f"  M_cm by line integrals along the metal, without a weight (the mode's charge in {s['q_iterations']} iterations): neighbouring cells agree within {s['mismatch']:.1e} pH, "
          f"share of the charge not reached {s['lost']:.1e}{'; no M_cm with --lk-ph: the integrals depend on the path' if a.lk_ph > 0 else ''}")
    print(f"  the owner's etch is {'held (it reaches the window edge)' if kind == 1 else 'a bounded hole'}; the line's net flux through it {s['net']:+.4f} pH")
    r = s['recip']
    if r:
        print(f"  with the charge of the method of moments (control window, 1.5 um panels: {r['owner']:.1f} fF on the island, {r['ground']:.1f} fF on ground, {r['other']:.1f} fF on other "
              f"conductors, {r['off_metal']:.1e} of the charge on no metal cell): M_cm {r['M_cm_signed']:+.4f} pH ({100 * (r['M_cm_signed'] / s['M_cm_signed'] - 1):+.1f}%)")
    if a.max_diff is not None and not (abs(dm) <= a.max_diff and abs(dcm) <= a.max_diff):      # nan: one of the two has no M_cm
        print(f"flux_check.py: the two solves differ by {abs(dm):.2g} pH in M and {abs(dcm):.2g} pH in M_cm (allowed {a.max_diff:g})", file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
