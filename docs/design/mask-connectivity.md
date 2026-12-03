# Design note: mask connectivity (SQUID landing, flux launcher, ground bumps and straps, control-line coupling)

Status: **redesign in progress; not ready to merge. Neither control-line mode is shown to pass on AF-17. With the
corrected flux model ("Flux model" below), the combined line fails the drive on a neighbouring qubit (15.6 % against
10 %) and the common-mode T1 limit (8.6× against 10×; the uncertainty band reaches 10× only at its upper end). The
separate XY line fails its drive gates (T1 limit 0.7×, coupler 1.2×). The method-of-moments results of the previous
revision of this note are superseded ("What changed", under Results).** The connectivity, ground and bump gates pass on
AF-17 with re-synthesised development cells (`tests/data/layout/`). The committed cell files, masks, previews, reviews
and specs are still those of the previous geometry (on `main` since PR #45), which fails these checks, and BF-49 and
GF-97 have not been taken through the gates.

## Problem

Release 0.4 added a metal-connectivity check (`ConnectivityReport`, LVS-lite on the merged etch layer) and reported it
without gating. On the three committed masks it found:

| (0.4 masks, from the committed reviews) | AF-17 | BF-49 | GF-97 |
|---|---|---|---|
| floating ground fragments | 143 | 405 | 821 |
| shorted lines reaching the ground plane | 16 of 58 | 33 of 178 | 49 of 362 |
| qubit flux lines reaching the ground plane | 0 of 17 | 0 of 49 | 0 of 97 |
| junctions landing on metal at both ends | 24 of 41 | 80 of 129 | 168 of 265 |
| DRC space violations (ground necks kept by the connectivity guard) | 4 | 0 | 0 |

Three causes:

1. **Qubit SQUIDs landed in etch.** The SQUID stub sits in the (−x, −y) inner corner of the cross, inside the arm
   cut-outs. The junction region ran from the stub across 30 µm of etch and ended in the −x arm's cut-out: no ground
   within reach.
2. **Enclosed ground.** With T = 120 µm T-bars and 30 µm gaps, the T-bar cut-outs of neighbouring arms overlap at their
   tips (T/2 + gap = 90 µm > L − t_w − gap ≈ 85 µm), so the three free inner corners of every qubit are sealed pockets.
   The coupler and bus run in parallel bands from qubit to qubit; the strip of ground between a coupler body and its
   bus, and the interior of every plaquette, are sealed by those bands. Resonators shorted into a sealed plaquette, and
   flux lines shorted into a sealed pocket, had no DC return, which is why the flux lines had been drawn open.
3. **Control lines too close.** Extracting the XY and flux lines with the qubit (new: `line_coupling`) showed that the
   XY line, which ran diagonally into the (+x, −y) pocket, coupled 3.0 fF to the qubit, and the flux line 2.1 fF if
   open. For a line matched at its far end, 1/T1 = ω² C_c² Z0 / C_Σ: at 5.5 GHz that is a T1 limit of 0.2 µs (XY) and
   0.4 µs (flux), far below the design T1 (75–157 µs).


### What the first fix got wrong (review of the previous revision)

The previous revision landed the SQUID on a tongue of ground inside the (−x, −y) pocket, shorted the flux line into the
same pocket and tied the pockets to the plane with a spanning tree of single ground straps. Checked with the gates of
this note, on the masks of that revision:

| (previous revision) | AF-17 | BF-49 | GF-97 |
|---|---|---|---|
| qubit SQUID grounds on plane metal without a strap | 0 of 17 | 0 of 49 | 0 of 97 |
| deepest chain of straps to plane metal | 12 | 22 | 34 |
| flux-line mutual to the SQUID loop, thin-film model | ≈ 0 | ≈ 0 | ≈ 0 |
| C(XY, coupler) against C(XY, qubit) ≈ 0.03 fF | 1.61 fF | 1.42 fF | 1.42 fF |
| XY drive on a neighbouring qubit, of its own | 109 % | 123 % | 123 % |

So the qubit's mode current and the flux line's return shared one airbridge, the flux line could not tune the qubit,
and the XY line drove the couplers. The connectivity check called this clean because it treated any strapped net as
ground and any non-plane net as an island.

## Design

All dimensions are in the cell files (`layout_cells.json`) or are named constants in `layout.hpp`.

- **SQUID on the end of a T-bar.** The qubit's SQUID sits on a finger at the −x end of the −y arm's T-bar and lands on a
  4 µm collar of ground (`kCollarW`) on the edge of the (−x, −y) plaquette. The collar is plaquette metal: no strap is in
  the SQUID's ground path. The other inner corners of the cross keep a relief (`corner_relief_gap_um`) so that their
  pockets join the ground outside through necks instead of being sealed.
- **Flux launcher.** The flux line comes from a bump pad about 200 µm away in the same plaquette as a staircase CPW. Ten
  squares before the SQUID the gap on the qubit's side stops and the centre conductor joins the ground there; only one
  slot, on the side away from the qubit, runs on to a 5 µm collar slot behind the collar (`flux_slot_up_um`,
  `flux_slot_down_um`, `flux_slot_feed_um`). The line current returns along the collar past the loop: this is the
  tuning mutual M. The unequal slot arms set how much of the line's current also flows in the qubit's own return path
  (the common-mode mutual M_cm, below).
- **Coupler SQUID and launcher.** Each coupler SQUID sits on the edge of its pad nearest its flux pad, with the same
  kind of launcher (`flux_slot_short_side_um`, `flux_slot_other_side_um`).
- **Ground bumps (GDS layer 6).** The couplers and buses cut the ground into plaquettes that are sealed in 2D. A sealed
  plaquette takes its reference from flip-chip ground bumps to the top chip: two beside every signal bump (flux,
  readout), and a lattice of ground bumps at 50 µm pitch on free ground metal, kept 40 µm from qubits, couplers and
  buses and 20 µm from lines. On metal joined to the chip border every third lattice point is used.
- **Ground straps (GDS layers 4, 5).** Modelled airbridges remain only where 2D metal cannot do the job: stitching
  straps in pairs across each coupler body and bus (nine per coupling), and whatever else is needed for small ground
  fragments. A strap's feet have 2 µm of ground metal around them, a strap keeps 10 µm from qubit metal, and every pair
  of fragments is tied by two straps at least 25 µm apart. No SQUID ground and no flux-line short has a strap in its
  path.
- **Control lines: two modes** (`control_lines` in the cell file). `combined` (default): one line per qubit carries
  the flux bias and the microwave drive; the drive couples through M_cm. `separate`: an XY line per qubit as well,
  ending open in front of a corner pocket. Both are drawn and checked by the same code. Which one the chips use is an
  open decision; the wiring sections of the specs still describe separate XY lines.

## Checks and gates

Connectivity (`analyze_connectivity`, gated by the `gds` command, the tests and the reviews):

- nets: no two islands share metal, every shorted line reaches the ground net, no floating ground, every junction region
  has an owner island and lands owner-to-ground with nothing else on its boundary, exactly one junction per qubit and
  coupler;
- ground quality: every SQUID ground and every qubit flux-line short is on plane metal (the border component or a
  component under a ground bump) with no strap in the path, and the flux line's return is continuous to its bump pad;
  no fragment hangs on a single strap; no chain of straps deeper than 2;
- ground bumps: the report separates SQUID grounds on metal joined to the chip border in 2D from those on plaquette
  metal grounded by bumps alone; a bump-grounded plaquette has at least 4 ground bumps; every SQUID ground on one has
  a bump within 400 µm; every signal bump has a ground bump within 75 µm; bumps are 30 µm squares at least 50 µm apart,
  a ground bump has 3 µm of ground metal around it and keeps 10 µm from every island and strap.

Flux coupling (`flux_coupling`, "Flux model" below): M is the flux through the SQUID loop per ampere in the line, and
I(Φ0/2) = Φ0 / 2M; M_cm is the line's flux linked by the qubit's own island-to-ground current path, through which a
line that carries the drive drives the qubit and a matched line damps it.

Line budget (`line_budget`, `line_budget_crosstalk`), evaluated for a measure qubit, a data qubit and a coupler of each
chip, at every qubit's idle frequency:

| gate | limit |
|---|---|
| I(Φ0/2), qubits and couplers | ≤ 2 mA |
| T1 limit of each qubit channel (flux line capacitive, through the loop at asymmetry ≥ 0.1, common mode; XY line) | ≥ 10 × design T1 |
| T1 limit of the coupler: through its own flux line (common mode, either mode); through an XY line (separate mode) | ≥ 10 × longest qubit design T1 |
| drive power for a 25 MHz Rabi rate, at the chip | ≤ −55 dBm |
| drive on a neighbouring qubit, as a fraction of its own drive (the two coupled neighbours nearest the line's pad) | ≤ 10 % |
| each flux solve against the same solve on cells twice the size | M_cm within 0.05 pH, M within 5 % |

Until this revision the coupler's own flux line was gated with combined lines only; the line is there with XY lines
too.

A galvanic path shared by the qubit and a line through a strap is excluded by the connectivity gate, not budgeted.

## Flux model

`flux_coupling` takes the ground plane as a thin superconducting film without kinetic inductance. Its sheet current is
the curl of a stream function g; g is constant in each aperture of the etch, and the flux line's two gaps differ by the
line current. The film's magnetic energy, (μ0/4) Σ |k| |g(k)|², is minimised over g on a uniform grid of square cells
aligned to the SQUID loop (FFTs on a periodic grid; conjugate gradients with the free film's inverse 1/|k| as
preconditioner), and the normal field B_z = (μ0/2) |k| g threads the apertures. M is the flux through the SQUID loop.
M_cm is the flux through the owner's etch, each cell weighted by θ/2π − ½, θ being the polar angle about the island's
centre, from the SQUID, of the nearest ground metal: the EMF the line puts between island and ground if the island's
displacement current leaves it evenly in angle.

Three rules fix what the film is:

1. **Every aperture is a bounded hole**: its net flux is zero (no trapped flux). No aperture on the chip is open to
   infinity: the outline is 1100 µm beyond every element. The gates' windows do not reach it; a window that does is
   flagged, and there the film is taken to go on beyond the chip's edge (of the solves below, only FQ5 on the distant
   Q12).
2. **The window holds the owner's whole etch**: the aperture that holds the SQUID loop, found on the whole chip with
   the straps' spans taken out. It is the qubit's cut-out together with the gaps of its readout resonator, which join
   it at the claw: about 1000 × 670 µm on AF-17, ending with the resonator (it does not reach the feedline). Clipped by
   the window, its zero-net-flux condition would hold on the part inside only and M_cm would move with the window. On
   the two-qubit chip of the tests M_cm is −0.139 / −0.108 / −0.078 pH for window margins of 150 / 300 / 500 µm with
   the etch clipped, and −0.002 / −0.001 / +0.000 pH with it whole.
3. **Branch rule**: more than 40 µm (`kFluxZone_um`) outside the island's bounding box, along the resonator's gaps, no
   current of the qubit crosses the etch; flux there is weighted as where the branch leaves that zone. With the zone at
   20 or 60 µm M_cm moves by at most 0.012 pH on the two-qubit chip; without the rule (the polar angle everywhere), by
   0.21 pH.

Settings, and what they move:

- **Window**: a margin of 300 µm (`kFluxMargin_um`) around the line and its pad, the loop, the owner and the owner's
  whole etch; the periodic grid adds film of 0.1 of the window's larger side. The other apertures in the window are
  bounded holes clipped by it. From a 300 to a 500 µm margin, on 1 µm cells: Q8 0.609 → 0.601 pH, Q5 0.621 →
  0.615 pH, C5-1 0.2006 → 0.2006 pH, FQ5 on Q2 0.077 → 0.082 pH. Film of 0.25 instead of 0.1 moves Q8 by 0.0003 pH.
- **Cells**: 0.5 µm for the own lines (`kFluxGrid`), with the same solves on 1 µm cells as the gate on convergence
  above. On AF-17 M_cm moves by up to 0.025 pH (Q8, upwards from 1 to 0.5 µm), M by up to 2.8 %, the coupler's M_cm by
  0.010 pH. A finer cell would likely move M_cm by a similar amount again; ±0.03 pH is taken as the mesh uncertainty.
- **Crosstalk solves** (a line on a neighbour's SQUID and island): 1 µm cells (`kFluxCrossGrid`), the same window rule
  with the neighbour's whole etch. FQ8 on Q6 on 2 / 1 / 0.5 µm cells: 0.0785 / 0.0830 / 0.0839 pH; the pick-up's
  mesh term is ±0.005 pH.

Checks of the method:

- Against the method of moments (Babinet duality, 0.5 µm edge panels) on the three synthetic cases of the tests, in
  the same window: M within 4.3 %, M_cm within 2.0 %.
- Against `tools/flux_check.py`, an independent numpy implementation of the same discretisation, on the dumped window
  of Q8 and FQ8 (1 µm cells): M 1.9440 pH and M_cm 0.6094 pH from both (they differ by less than 0.0001 pH), and the
  same M_cm by reciprocity (0.5826 pH). The smoke test `flux_against_numpy` repeats this comparison (limit 0.001 pH)
  where python3 has numpy.
- The same result with 1 and 4 threads, bit for bit; the FFT against the direct transform to 1e-11.
- Reciprocity (`layout_gates` prints it; not a gate): M_cm with the island's own charge distribution (from the control
  window's extraction, 1.5 µm panels) in place of the even spread: Q5 −5.5 %, Q8 −4.4 %, FQ8 on Q6 +3.3 %, FQ5 on Q2
  +4.2 %. ±8 % is taken as the uncertainty from the charge distribution. For small pick-ups the difference is larger
  in proportion (FQ8 on the diagonal Q2: 0.0025 pH evenly spread, 0.0184 pH on the island's charge).

## Assumptions

These are assumptions of the model, not things it verifies.

- **Top chip.** The top chip carries a continuous ground plane on which all ground bumps land. Above every qubit,
  coupler, bus and resonator, and for 40 µm around them (the lattice keep-out), the top chip is assumed free of metal.
  The capacitance extraction has no top chip at all. `tools/topchip_estimate.py`, a 2D cross-section of one qubit arm
  (1 µm cells), puts the rise of the arm's capacitance with the top chip's face 5 / 10 / 20 µm above at +17.6 / +9.0 /
  +3.8 % for bare silicon, +19.2 / +10.0 / +4.2 % with a ground plane 40 µm from the arm's edges, and +33.1 / +14.4 /
  +5.4 % with a continuous plane: at a bump height of 10 µm, E_C about 10 % below the extracted value. This is an
  estimate for one cross-section, not an extraction with the top chip.
- **Bump inductance.** 2 pH per bump (`kBumpInductance_pH`): the partial self-inductance of a post 30 µm across and
  10 µm tall is about 1.1 pH; the rest allows for current spreading into the bump. The plaquette metal is taken as one
  node on its N bumps in parallel. A line's return current then moves that node by jω(L_b/N)·I against the top ground;
  a qubit grounded on it has three of its four quadrants on metal that does not move, so 0.75·L_b/N is added to its
  M_cm (worst sign), and a neighbour with one quadrant on it sees 0.25·L_b/N. The quadrant fractions are taken as
  equal, the straps between plaquettes are ignored, and the sheet inductance of the plaquette (which makes distant
  bumps less effective than the nearest ones) is ignored.
- **Thin film.** The film model has no thickness and no kinetic inductance. For aluminium or niobium films of
  100–200 nm the Pearl length 2λ²/t is of the order of 0.1 µm against features of 4–10 µm, so the current
  distribution changes at the level of 1–3 %: of that order in M, and 0.02–0.05 pH in M_cm. For
  high-kinetic-inductance films (NbTiN, TiN, granular aluminium) the model does not apply.
- **Combined line.** Driving through the flux line needs the bias and the 4–6 GHz drive combined off the chip
  (a diplexer or bias tee at the mixing chamber). The flux line then cannot carry the usual low-pass filter below the
  qubit frequency: the drive arm must be attenuated like an XY line, and the T1 limits here assume a matched 50 Ω line
  with no excess noise at the qubit frequency. Coupler flux lines keep a pure flux role and can be filtered as usual.
- **Separate XY line.** The model is a single metal plane. In a flip-chip assembly the top chip's ground would cut the
  long-range coplanar coupling between an XY line and distant couplers; the crosstalk and coupler-T1 numbers of the
  separate mode are what this model can verify, not a statement about the assembled device.
- **Junctions.** Josephson asymmetry is taken as at least 0.1 where the design gives less.

## Results

AF-17 from `tests/data/layout/af17_dev_cells_combined.json` and `_separate.json`, as
`layout_gates gates alpha1-v11 <cells> --bump-sensitivity` gives it on this branch (own lines on 0.5 µm cells, crosstalk on
1 µm cells). Previews of these cells: [a plaquette](img/mask-connectivity-plaquette.png),
[the launcher of Q8](img/mask-connectivity-launcher.png) (gold: metal, navy: etch, red: junction regions, teal: signal
bumps, white: ground bumps, violet: straps).

| AF-17 | combined line (default) | separate XY line (tip at 100 µm) |
|---|---|---|
| mask DRC, width + space violations | 0 + 0 | 0 + 0 |
| qubit SQUID grounds and flux-line shorts on plane metal, no strap | 17 of 17, 17 of 17 | 17 of 17, 17 of 17 |
| … of the SQUID grounds: on border-joined metal / on bump-grounded plaquettes | 9 / 8 | 9 / 8 |
| coupler SQUID grounds on plane metal (border / bumps) | 24 of 24 (8 / 16) | 24 of 24 (8 / 16) |
| ground bumps; fewest on a sealed plaquette (rule 4) | 1431; 48 | 1419; 47 |
| ground straps; fragments on a single strap; deepest chain | 216; 0; 1 | 216; 0; 1 |
| tuning mutual M, measure / data / coupler (pH) | 1.989 / 1.998 / 1.654 | 1.928 / 1.936 / 1.654 |
| I(Φ0/2), measure / data / coupler (mA; limit 2) | 0.52 / 0.52 / 0.63: pass | 0.54 / 0.53 / 0.63: pass |
| flux in a neighbouring SQUID loop, of the own | ≤ 0.8 % | ≤ 0.9 % |
| M_cm, measure / data / coupler (pH) | 0.626 / 0.634 / 0.191 | 0.076 / 0.022 / 0.191 |
| bump-return term added to M_cm of a qubit (pH) | 0.031 | 0.032 |
| change from 1 to 0.5 µm cells: M_cm / M (limit 0.05 pH / 5 %) | 0.025 pH / 2.8 %: converged | 0.022 pH / 2.7 %: converged |
| T1 limit, flux line capacitive / through the loop (× design T1) | 9133 / 363: pass | ≥ 9999 / 386: pass |
| T1 limit, common mode (× design T1; limit 10) | **8.6** (6.7–11.7): within uncertainty | 319 (156–970): pass |
| T1 limit of the drive port (× design T1; limit 10) | **8.6**, the common mode (6.7–11.7): within uncertainty | **0.7**, C(XY, qubit) 0.155 fF: fail |
| coupler T1 through its own flux line (× longest qubit T1; limit 10) | 14.6 (8.8–28.8): within uncertainty | 14.6 (8.8–28.8): within uncertainty |
| coupler T1 through the XY line (limit 10) | no XY line | **1.2**, C(XY, coupler) 0.110 fF: fail |
| drive on a neighbouring qubit (limit 10 %) | **15.6 %**, FQ8 → Q6 (10.4–22.7 %): fail | 1 %, XY5 → Q1: pass |
| drive power for 25 MHz Rabi (limit −55 dBm) | −76.1 dBm (−77.3 to −74.7): pass | −89.0 dBm: pass |
| line budget | **fails**: drive on a neighbour; common-mode T1 at its central value | **fails**: drive T1, coupler T1 through the XY line |

The band after each M_cm-derived figure is its range with M_cm ± (0.03 pH for the mesh + 8 % for the charge
distribution + 0.01 pH for the window), the three added as a worst case rather than combined as independent errors;
the bump model is varied separately below. A gate is *pass* or *fail* when the whole band lies on one side of its
limit, and *within uncertainty* when the band crosses it. The 0.03 pH is the largest change of an own line's M_cm
from 1 to 0.5 µm cells (0.025 pH, Q8) rounded up; the pick-up on Q6, solved on 1 µm cells, takes its own ±0.005 pH
(with ±0.03 pH its band would be 6.8–27.6 %, within uncertainty). With each own line's change in place of 0.03 pH, the
coupler's 0.010 pH gives 10.4–21.9×, a pass, and Q5's 0.005 pH gives the common mode 7.2–10.7×, still within
uncertainty. The separate mode's XY figures come from the capacitance extraction and carry none of these bands.

On the island's own charge distribution instead of the even spread (reciprocity, above), the own lines' M_cm is 4–6 %
lower and the pick-up on Q6 3 % higher: the common-mode T1 limit would be about 9.7× and the drive on Q6 about 17 %.

**Bump model.** The combined line's drive gates against the bump inductance and the quadrant fractions:

| bump model (combined line) | common-mode T1 (× design T1) | drive on a neighbour | drive power |
|---|---|---|---|
| L_b = 1 pH per bump | 9.0 | 14.4 % | −76.3 dBm |
| L_b = 2 pH (as gated) | 8.6 | 15.6 % | −76.1 dBm |
| L_b = 4 pH | 7.9 | 18.3 % | −75.6 dBm |
| quadrant fractions 1 / 0.5 (L_b = 2 pH) | 8.4 | 17.7 % | −75.9 dBm |

Even with the bump term halved, both gates fail at their central values. The separate mode's gates do not depend on
the bump model (common-mode T1 190–439×; its drive gates are capacitive).

**Neighbours at or near the line's frequency** (reported, not gated; the drive gate takes the two coupled neighbours
nearest the line's pad). The pick-up of the measure line FQ5 (Q5, 5.99 GHz) and the data line FQ8 (Q8, 5.29 GHz) on
every qubit within 180 MHz of the line's qubit, and on the gated neighbours, on 1 µm cells, as a fraction of the
victim's own drive (its role's M_cm on 0.5 µm cells, with the bump terms as the gate takes them). The crosstalk Rabi
rate is that fraction of 25 MHz; the excitation is the two-level bound Ω²/(Ω² + Δ²) for a continuous drive (for the
qubit at the line's own frequency, sin²(πx/2) during a π pulse on the line's qubit), and the Stark shift Ω²/2Δ.

| line | qubit | distance (µm) | detuning (MHz) | pick-up M_cm (pH), even / island charge | of its own drive, even / island charge | crosstalk Rabi rate (MHz) | excitation | Stark shift (kHz) |
|---|---|---|---|---|---|---|---|---|
| FQ5 | Q16 | 2546 | 0 | 0.0005 / 0.0011 | 0.08 % / 0.18 % | 0.02 | 2·10⁻⁶ | – |
| FQ5 | Q4 | 1273 | 60 | 0.0118 / 0.0140 | 1.9 % / 2.2 % | 0.47 | 6·10⁻⁵ | 1.9 |
| FQ5 | Q6 | 1273 | 60 | 0.0107 / 0.0112 | 1.8 % / 1.9 % | 0.45 | 6·10⁻⁵ | 1.7 |
| FQ5 | Q10 | 1273 | 120 | 0.0125 / 0.0153 | 2.1 % / 2.6 % | 0.53 | 2·10⁻⁵ | 1.2 |
| FQ5 | Q12 (window at the chip's edge) | 2846 | 120 | 0.0024 / 0.0024 | 0.4 % / 0.4 % | 0.10 | 6·10⁻⁷ | 0.04 |
| FQ5 | Q0 | 1800 | 180 | 0.0086 / 0.0103 | 1.4 % / 1.7 % | 0.34 | 4·10⁻⁶ | 0.3 |
| FQ5 | Q11 | 1800 | 180 | 0.0249 / 0.0246 | 4.2 % / 4.1 % | 1.04 | 3·10⁻⁵ | 3.0 |
| FQ5 | Q2 (gated neighbour) | 900 | 820 | 0.0767 / 0.0800 | 12.2 % / 12.7 % | 3.05 | 1·10⁻⁵ | 5.7 |
| FQ8 | Q7 | 1273 | 60 | 0.0096 / 0.0116 | 1.6 % / 1.9 % | 0.40 | 4·10⁻⁵ | 1.3 |
| FQ8 | Q9 | 1273 | 60 | 0.0082 / 0.0088 | 1.3 % / 1.4 % | 0.32 | 3·10⁻⁵ | 0.9 |
| FQ8 | Q2 | 1273 | 120 | 0.0025 / 0.0184 | 2.0 % / 4.5 % | 0.50 | 2·10⁻⁵ | 1.1 |
| FQ8 | Q14 | 1273 | 120 | 0.0129 / 0.0138 | 2.1 % / 2.3 % | 0.53 | 2·10⁻⁵ | 1.2 |
| FQ8 | Q1 | 1800 | 180 | 0.0051 / 0.0055 | 0.8 % / 0.9 % | 0.20 | 1·10⁻⁶ | 0.1 |
| FQ8 | Q3 | 1800 | 180 | 0.0065 / 0.0069 | 1.0 % / 1.1 % | 0.26 | 2·10⁻⁶ | 0.2 |
| FQ8 | Q13 | 1800 | 180 | 0.0119 / 0.0136 | 1.9 % / 2.2 % | 0.47 | 7·10⁻⁶ | 0.6 |
| FQ8 | Q15 | 1800 | 180 | 0.0229 / 0.0212 | 3.8 % / 3.5 % | 0.95 | 3·10⁻⁵ | 2.5 |
| FQ8 | Q6 (gated neighbour) | 900 | 640 | 0.0830 / 0.0858 | 15.6 % / 16.1 % | 3.91 | 4·10⁻⁵ | 11.9 |

Q2 and Q6 share the plaquette of Q8's SQUID ground: their FQ8 rows include a quarter of its bump term (0.010 pH).
The Rabi rate, excitation and Stark shift are from the even-spread column.

The one qubit at a line's frequency, Q16 for FQ5, is 2.5 mm away and picks up 0.08–0.18 % of its own drive: an
excitation of order 10⁻⁶ per π pulse. Qubits 60–180 MHz away pick up 0.4–4.5 %: excitation below 10⁻⁴ and Stark
shifts of up to 3 kHz at a 25 MHz Rabi rate. The gated neighbours, 640–820 MHz away, pick up 12–16 %: excitation of
order 10⁻⁵ and Stark shifts of 6–12 kHz. These are two-level estimates for a continuous drive. A shaped pulse excites a
detuned qubit less, the transmon's second excited level is not included, and the 10 % gate is a margin on the drive
ratio, not a statement of the error it causes.

**What changed from the previous revision.** Its table came from the method of moments with three faults, each of
which is now checked:

- apertures that the window clipped were held at the potential of infinity, among them the owner's etch, which reaches
  the window edge along its resonator's gaps: the result depended on the window. A test puts two slots beside a line
  where a 150 µm window clips them and a 300 µm one does not: as bounded holes M_cm moves by 0.0003 pH between the two
  windows, held it moves by 0.095 pH;
- with every aperture bounded but the owner's etch still clipped, M_cm looked converged in the window margin (Q8 0.557
  / 0.556 / 0.557 pH at 150 / 300 / 500 µm, 1 µm cells) only because it was clipped at all three; whole, it is
  0.609 pH. The window test on the two-qubit chip fails with the etch clipped;
- at the gates' 1.5 µm edge panels the method of moments moved M_cm by ±0.04 pH from one mesh to the next, and gave
  the coupler's M_cm anywhere between 0.009 and 1.39 pH. The gates now solve on the grid, which agrees with the method
  of moments on synthetic cases and with `tools/flux_check.py` on AF-17, and the gate on convergence fails a solve that
  still moves between two cell sizes.

With the corrected model the combined line's M_cm is 0.626 / 0.634 pH (was 0.565 / 0.561), its common-mode T1 limit
8.6× (was 10.5×), the drive on a neighbour 15.6 % (was 9.6 %), and the coupler's T1 limit through its own flux line
14.6× (was 5025×). M rose from 1.78 / 1.79 to 1.99 / 2.00 pH.

**Run time** (4 threads): `layout_gates gates` on AF-17 261–285 s combined (two runs) and 295 s separate (208 / 218 s
with the method of moments); of that the own lines' flux solves take about 100 s and the crosstalk solves 53–62 s, and
the reciprocity check adds 89 s. The budget solves one measure qubit, one data qubit and one coupler and their
neighbours in windows of the same size on any chip, so its cost does not grow with the chip. The `layout_checks` test
group 49 s (38 s); `layout_presets` 402 s (262 s).

## Fabrication gates (hard, expected-fail on the committed masks)

`include/qpuforge/fab_gates.hpp` turns the three high-severity findings above into hard gates on an assembled mask, and
`tests/test_fab_gates.cpp` checks that each is caught on a synthetic mutant: the LVS plane-ground rule (qubit and coupler SQUID
grounds and flux shorts on plane metal, coupler SQUIDs included by Finnian's decision, 29 Nov 2026, no junction touching another island, which also catches a SQUID on the XY pad or on a
shorted line), the strap load / inductance gate (one return per strap, at most 30 pH of strap inductance in a return
path; the 30 pH limit is Finnian's decision, 29 Nov 2026, the 0.5 µm strap thickness an assumption) and the flux-reach gate (Φ0/2 with at most 2 mA). The
AF-17 entries `gate_lvs_plane`, `gate_strap_load` and `gate_flux_reach` fail on the committed mask by design and are
registered as expected failures until the corrected geometry lands (they pass only on a printed `GATE_VIOLATION` line, so a crash cannot pass); the thresholds are not relaxed.

## Not modelled / open

- Full-wave electromagnetics of any part of the chip; the top chip and the bumps beyond the lumped estimates above.
- The apertures of the solve window other than the owner's etch are clipped bounded holes: up to 0.01 pH in M_cm from
  a 300 to a 500 µm margin.
- The coupler's charge distribution has not been checked by reciprocity; its ±8 % is taken from the qubits.
- The capacitance of the ground straps to the couplers and buses they span (about 0.2 fF per strap over a 6 µm strip
  at 3 µm height; not in the extraction cells).
- Any foundry DRC deck (airbridge and bump rules included); the in-house checks are the 4 µm / 4 µm merged-etch
  width/space check, the placement checks, and the connectivity and bump rules above.
- The choice between combined and separate control lines, and with it the line counts in the specs. In this model
  neither mode passes its drive gates on AF-17.
- The masks are design-study outputs. They are not fabrication-ready.
