# Design note: mask connectivity (SQUID landing, flux launcher, ground bumps and straps, control-line coupling)

Status: **redesign in progress; not ready to merge. Neither control-line mode passes on AF-17.** With the corrected
common-mode mutual ("Flux model" below, December 2026) the combined line fails the common-mode T1 limit (4.0× against 10×), the
drive on a neighbouring qubit (14.8 % against 10 %) and the couplers' T1 limit through their own flux lines (1.7× against
10×). The separate XY line fails its drive gates (T1 limit 0.7×, coupler 1.2×) and the coupler's. Figures in earlier
revisions of this note are superseded ("What changed", under Results). The connectivity, ground and bump gates pass on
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

Line budget (`line_budget`, `line_budget_crosstalk`), evaluated for a measure qubit, a data qubit and two couplers of each
chip (the measure qubit's first along x and first along y), at every qubit's idle frequency:

| gate | limit |
|---|---|
| I(Φ0/2), qubits and couplers | ≤ 2 mA |
| T1 limit of each qubit channel (flux line capacitive, through the loop at asymmetry ≥ 0.1, common mode; XY line) | ≥ 10 × design T1 |
| T1 limit of each coupler: through its own flux line (common mode, either mode); through an XY line (separate mode) | ≥ 10 × longest qubit design T1 |
| drive power for a 25 MHz Rabi rate, at the chip | ≤ −55 dBm |
| drive on a neighbouring qubit, as a fraction of its own drive (every coupled neighbour) | ≤ 10 % |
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

M_cm is the voltage that the line puts across the qubit's open junction, per jωI, averaged over the two arms of the
SQUID. By reciprocity it is the line's flux linked by the qubit's own current for 1 A through the junction: the sum over
the cells of the owner's etch of the line's flux times w, the stream function of that current. The current is found
from the charge, not assumed:

- A second solve on the same grid gives the charge on the metal with the island at 1 V and all other metal at 0 V.
  Divided by the island's total it is the displacement current that leaves each cell of the island and arrives at each
  cell of the other metal.
- No film current flows in the etch, and there the displacement current may be closed in the plane, along minus the
  gradient of the charge's 2D potential: the line's vector potential has no divergence in the plane, so a gradient
  links no flux. The junction current goes back from ground to island, half on each arm of the SQUID, with the two
  junctions on the end lines of its loop.
- Another conductor with a SQUID of its own in the same etch returns the charge that it receives to ground through that
  SQUID. On the committed AF-17 cells the etch of each of the 12 couplers along y joins a qubit's cut-out. Taking that
  conductor at 0 V holds well below its own frequency: with the couplers at 8.5 GHz M_cm of an own line would be 4–9 %
  larger on those cells (Q0, Q5 and Q8), under 1 % on the development cells (one evaluation, not in this code).
- w then follows step by step along the cells' edges, from one side of the SQUID round the island to the other. It is
  near −½ on one side and near +½ on the other; in between it is the share of the displacement current that has crossed.
  No centre, angle or cut is chosen, and a dead end of the etch (the gaps along the readout line) takes the value where
  it leaves the cut-out.

`FluxWindow` holds w for every cell. M_cm, its signed value and its value with another extraction's charge
(`flux_cm_by_charge`) all come from the one function that forms w (`detail::mode_weight`).

M_cm does not exist where a gap of the line opens into the owner's etch (its net flux is then not zero), where metal in
that etch has no way back for its charge, or where the loop is no SQUID between its conductor and ground. It is then not
a number, with the reason in the note; M and the flux reach stay. No limit accepts it: the T1 limit reads 0, the drive
crosstalk has no value, and the budget's summary and JSON name the solve.

**The committed BF-49 and GF-97 have such lines**: a gap of the flux line opens into the qubit's etch at every measure qubit
(24 and 48). With their cells (arm 113 µm, T-bar 120 µm) the ground strip between line and cut-out is under 4 µm there and
the sliver fill takes it away. The return current then bypasses the SQUID: M is 0.17–0.19 pH and I(Φ0/2) 5.5–6.2 mA
(BF-49, 2 µm cells; limit 2 mA), against 1.73 pH without the fill. The DRC is clean, `gate_ground_strip` covers strips
beside coupler and bus pads only, and `gate_flux_reach` covers AF-17 only: the line budget is what reports it. An arm 1 µm
longer, a T-bar 2 µm shorter, or the AF-17 development cells on BF-49 do not have the gap. `gate_drive_crosstalk` then
reads the worst of the pairs that have a value, which is a lower bound: above the 10 % the gate is missed whatever the
others are, within it the gate fails as not evaluated.

**Corrected in December 2026: the weight.** Until then w was θ/2π − ½, θ being the polar angle about the island's centre
of the ground metal nearest the cell. That takes the displacement current as even in angle and the ground edge of the
cut-out as star-shaped about the centre. It is not star-shaped: from the centre, the corner of ground over the −y
T-bar lies past the SQUID. On the AF-17 cells about 2000 cells of 1 µm above that bar were weighted −0.48, where the
stream function is +0.47. They carry 0.2 pH of the own line's flux. The charge adds another 0.1 pH: about 10 % of it
sits on the readout claw and 30 % on couplers and buses. The solve for the line's field, and with it M, was not
affected.

| M_cm (pH), AF-17 development cells, 900 µm | polar angle | corrected |
|---|---|---|
| Q5, own line (1 µm cells) | 0.621 | 0.922 |
| Q8, own line | 0.609 | 0.929 |
| Q12, own line | 0.398 | 0.788 |
| C5-1, own line | 0.201 | 0.504 |
| FQ5 on Q2 | 0.077 | 0.080 |
| FQ8 on Q6 | 0.083 | 0.084 |
| FQ8 on Q11 | 0.117 | 0.124 |

An own line's T1 limit goes as M_cm⁻², so the old figures were 2.2 times too high for Q5 and Q8 and 6.9 times too
high for the coupler (0.5 µm cells). **Every T1, crosstalk and drive-power figure made with the old weight is withdrawn**, those of
`af17-control-line-levers.md` included.

Two rules fix what the film is:

1. **Every aperture is a bounded hole**: its net flux is zero (no trapped flux). No aperture on the chip is open to
   infinity: the outline is 1100 µm beyond every element. The gates' windows do not reach it; a window that does is
   flagged, and there the film is taken to go on beyond the chip's edge (of the solves below, only FQ5 on the distant
   Q12).
2. **The window holds the owner's whole etch**: the aperture that holds the SQUID loop, found on the whole chip with
   the straps' spans taken out. It is the qubit's cut-out together with the gaps of its readout resonator, which join
   it at the claw: about 1000 × 670 µm on AF-17, ending with the resonator (it does not reach the feedline). Clipped by
   the window, its zero-net-flux condition would hold on the part inside only and M_cm would move with the window. On
   the two-qubit chip of the tests M_cm is −0.236 / −0.163 / −0.097 pH for window margins of 150 / 300 / 500 µm with
   the etch clipped, and 0.082 / 0.083 / 0.082 pH with it whole.

Two things are left out, and both matter:

- **The flux in the other apertures**: the line's own gaps, the etch round couplers and buses, and for a coupler the
  gaps of its body beyond the nearest straps.
- **What a strap is.** The solve takes a strap as film in the plane, which shorts the coupler or bus below it to ground.
  The real strap passes over that strip, which can then carry no net current along itself.

A study evaluation of both on these cells (one implementation, not in this code) adds about 8 % to a qubit's own M_cm
and leaves about 0.06 pH of the coupler's 0.50 pH. They are the next correction.

Settings, and what they move:

- **Window**: a margin of 300 µm (`kFluxMargin_um`) around the line and its pad, the loop, the owner and the owner's
  whole etch; the periodic grid adds film of 0.1 of the window's larger side. The other apertures in the window are
  bounded holes clipped by it. With margins of 300 / 500 / 900 µm, on 1 µm cells: Q8 0.929 / 0.920 / 0.911 pH, Q5
  0.922 / 0.916 / 0.910 pH, C5-1 0.504 at all three, FQ5 on Q2 0.080 / 0.092 / 0.090 pH, FQ8 on Q6 0.084 / 0.109 pH
  (300 / 500 µm). For a neighbour's line a margin of 300 µm cuts apertures off that matter: a pick-up can be a quarter
  low there. The crosstalk solves still use 300 µm. Film of 0.25 instead of 0.1 moves Q8 by 0.003 pH.
- **Cells**: 0.5 µm for the own lines (`kFluxGrid`), with the same solves on 1 µm cells as the gate on convergence
  above. On 2 / 1 / 0.5 µm cells the measure qubit Q5 has M_cm 0.890 / 0.922 / 0.936 pH and the data qubit
  Q8 0.876 / 0.929 / 0.953 pH: each halving moves it by 0.45 of the step before, so that the value on 0.5 µm cells is
  1–2 % low (0.012 and 0.020 pH). M on the same cells: 1.808 / 1.934 / 1.989 pH (Q5).
- **Crosstalk solves** (a line on a neighbour's SQUID and island): 1 µm cells (`kFluxCrossGrid`), the same window rule
  with the neighbour's whole etch. FQ8 on Q6 on 2 / 1 µm cells: 0.079 / 0.084 pH.
- **Tolerance**: both solves run to a relative residual of 1e-7. For the field, 1e-4 moves M_cm of Q8 by 0.3 % and
  1e-3 by 2 %. The charge solve holds both potentials; what it leaves on the etch (10⁻⁶ of the owner's charge) shows
  how far it has converged, and M_cm is not evaluated above 1 %. A solve that does not reach its tolerance is not
  evaluated either. A loose tolerance is not refused: with both solves at 1e-3 M_cm of Q8 is 8 % low, without a note.

Checks of the method:

- Against the method of moments (Babinet duality, 0.5 µm edge panels) on the three synthetic cases of the tests, in
  the same window: M within 4.3 %, M_cm within 2.4 %.
- The weight in closed form: round a disc in a round cut-out the charge is even and w is φ/2π − ½, φ counted from the
  SQUID. With the SQUID on each of the four sides the solve gives it within 0.0002, and a flux density B0 r sin φ links
  B0 (R³ − r³)/3, less the loop's own share, within 0.05 % (1 µm raster) (`flux_common_mode`).
- The side of the SQUID: an island with a T-bar at each end and the SQUID beside the lower bar. The etch between that
  bar, the arm and the ground's corner has a mean weight of +0.44, the polar angle gives it −0.48 (`flux_common_mode`).
- M_cm without a weight: on a perfect conductor the voltage between two points is jω times the line integral of the
  vector potential along the metal, so M_cm is also the sum of those integrals over the metal, weighted with the charge.
  In the tests the two forms agree within 10⁻⁶ pH: with three conductors and their SQUIDs in one etch, each as the owner,
  with a charge that is not the mode's, and within 10⁻⁵ pH on the committed coupler C0-2.
- Against `tools/flux_check.py`, an independent numpy implementation: the same discretisation for the field, its own charge
  solve, its own arms, and M_cm in the form without a weight. On the dumped window of Q8 and FQ8 (1 µm cells) both give M 1.9440 and
  M_cm 0.9288 pH.
  On 2 µm cells the two agree to 0.0001 pH for Q5 (development cells) and for Q0, C0-2 and C0-3 (committed cells). The
  smoke test `flux_against_numpy` repeats the comparison for Q8 (limit 0.001 pH) where python3 has numpy.
- The charge from another extraction (`layout_gates` prints it; not a gate): the method of moments' charge of the control
  window (1.5 µm panels) in place of the grid's moves M_cm of Q5 and of Q8 by −0.6 %, and FQ8 on Q11 by −0.9 %.
- The same result with 1 and 4 threads, bit for bit; the FFT against the direct transform to 1e-11.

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
1 µm cells, every coupled neighbour). Previews of these cells: [a plaquette](img/mask-connectivity-plaquette.png),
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
| flux in a neighbouring SQUID loop, of the own | ≤ 1.1 % | ≤ 1.2 % |
| M_cm, measure / data / couplers C5-1 and C5-2 (pH) | 0.936 / 0.953 / 0.500 and 0.536 | 0.406 / 0.360 / 0.500 and 0.536 |
| bump-return term added to M_cm of a qubit (pH) | 0.031 | 0.032 |
| change from 1 to 0.5 µm cells: M_cm / M (limit 0.05 pH / 5 %) | 0.024 pH / 2.8 %: converged | 0.012 pH / 2.7 %: converged |
| T1 limit, flux line capacitive / through the loop (× design T1) | 9133 / 363: pass | ≥ 9999 / 386: pass |
| T1 limit, common mode (× design T1; limit 10) | **4.0**: fail | 19.4: pass |
| T1 limit of the drive port (× design T1; limit 10) | **4.0**, the common mode: fail | **0.7**, C(XY, qubit) 0.155 fF: fail |
| coupler T1 through its own flux line, C5-1 and C5-2 (× longest qubit T1; limit 10) | 2.1 and **1.7**: fail | 2.1 and **1.7**: fail |
| coupler T1 through the XY line (limit 10) | no XY line | **1.2**, C(XY, coupler) 0.110 fF: fail |
| drive on a neighbouring qubit (limit 10 %) | **14.8 %**, FQ8 → Q11: fail | 1 %, XY5 → Q1: pass |
| drive power for 25 MHz Rabi (limit −55 dBm) | −79.8 dBm: pass | −89.0 dBm: pass |
| line budget | **fails**: common-mode T1, drive on a neighbour, coupler T1 | **fails**: drive T1, coupler T1 through either line |

How far these figures can be off, by the checks above: the own lines' M_cm is 1–2 % low for the 0.5 µm cells, and the
charge moves it by under 1 %. The flux in the other apertures, which is left out, adds about 8 % to an own line's M_cm
and moves a pick-up by −20 to +30 % (study values). That makes the common-mode T1 limit 3.3–4.1× and the drive on a
neighbour 11–19 %: both fail over the whole range. The coupler's figure is not settled. With straps that pass over its
body the solve gives a much smaller M_cm, which would lift its T1 limit through its own line above 10×; the qubit
lines beside it then have to be counted too.

**Two couplers stand for all**: the measure qubit's first along x (C5-1) and first along y (C5-2); the lower T1 limit
counts. Until December 2026 the budget solved C5-1 alone. Along y the couplers have a larger M_cm. On 2 µm cells the
development cells give 0.62 pH for the 12 along y against 0.56–0.57 pH for the 12 along x. The committed cells, where the
y couplers' etch joins a qubit's cut-out, give 1.80–1.81 pH against 0.54–0.55 pH. Cells of 2 µm only show the pattern: on
the mirrored chip C5-1 has 0.43 instead of 0.55 pH there, on 1 µm cells the two agree. On the gate's grid the committed
mask has 0.47 pH (2.3×) for C5-1 and 1.82 pH for C5-2, whose SQUID ground stands on a plaquette with two bumps: with their
0.75 pH the limit is 0.08×. Of that factor of 30, M_cm alone makes 15.

**Bump model.** The combined line's drive gates against the bump inductance and the quadrant fractions:

| bump model (combined line) | common-mode T1 (× design T1) | drive on a neighbour | drive power |
|---|---|---|---|
| L_b = 1 pH per bump | 4.1 | 14.0 % | −79.9 dBm |
| L_b = 2 pH (as gated) | 4.0 | 14.8 % | −79.8 dBm |
| L_b = 4 pH | 3.7 | 16.5 % | −79.5 dBm |
| quadrant fractions 1 / 0.5 (L_b = 2 pH) | 3.9 | 16.1 % | −79.7 dBm |

Even with the bump term halved, both gates fail. The separate mode's gates do not depend on the bump model (common-mode
T1 16.8–20.9×; its drive gates are capacitive).

**Neighbours at or near the line's frequency.** The table that stood here (the pick-up of FQ5 and FQ8 on every qubit within
180 MHz, with crosstalk Rabi rate, excitation and Stark shift) was made with the old weight. It is withdrawn and has to
be made again. The gate takes every coupled neighbour; with the corrected weight the largest of the eight is FQ8 on
Q11, 0.124 pH and 14.8 % of Q11's own drive.

**What changed.** With the weight corrected (December 2026, "Flux model") the combined line's M_cm is 0.936 / 0.953 pH
(was 0.626 / 0.634), its common-mode T1 limit 4.0× (was 8.6×), and the T1 limit of C5-1 through its own flux line 2.1×
(was 14.6×). The drive on a neighbour is 14.8 % (was 21.4 %): the neighbour's own drive grew by more than the pick-up.
M did not change.

Before that the table came from the method of moments with three faults, each of which is checked since (figures with
the weight of that time):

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

That correction took M_cm from 0.565 / 0.561 to 0.626 / 0.634 pH and M from 1.78 / 1.79 to 1.99 / 2.00 pH.

**Run time.** A flux solve with an M_cm takes about twice as long as before, because of the second solve for the charge:
6–13 s on 1 µm cells and 35–85 s on 0.5 µm cells (4 threads). `flux_reference` takes 83 s and `layout_checks` 48 s. The
budget solves one measure qubit, one data qubit, two couplers and their neighbours in windows of the same size on any
chip, so its cost does not grow with the chip.

## Fabrication gates (hard, expected-fail on the committed masks)

`include/qpuforge/fab_gates.hpp` turns the three high-severity findings above into hard gates on an assembled mask, and
`tests/test_fab_gates.cpp` checks that each is caught on a synthetic mutant: the LVS plane-ground rule (qubit and coupler SQUID
grounds and flux shorts on plane metal, coupler SQUIDs included by Finnian's decision, 29 Nov 2026, no junction touching another island, which also catches a SQUID on the XY pad or on a
shorted line), the strap load / inductance gate (one return per strap, at most 30 pH of strap inductance in a return
path; the 30 pH limit is Finnian's decision, 29 Nov 2026, the 0.5 µm strap thickness an assumption) and the flux-reach gate (Φ0/2 with at most 2 mA). The
AF-17 entries `gate_lvs_plane`, `gate_strap_load` and `gate_flux_reach` fail on the committed mask by design and are
registered as expected failures until the corrected geometry lands (they pass only on a printed `GATE_VIOLATION` line, so a crash cannot pass); the thresholds are not relaxed.

## Not modelled / open

- Full-wave electromagnetics of any part of the chip; the top chip and the bumps beyond the lumped estimates above. The
  top chip's ground lowers the tuning mutual M, on a 1050 µm study design from 1.40 to about 0.73 pH: the gate on I(Φ0/2)
  holds for one film only, and a mask that passes it can miss the 2 mA with both chips.
- The apertures of the solve window other than the owner's etch are clipped bounded holes: from a 300 to a 500 µm margin
  an own line's M_cm moves by up to 0.01 pH, a neighbour's pick-up by up to 0.025 pH.
- Couplers other than the measure qubit's first along x and first along y in the line budget (above).
- The charge of a coupler's mode has been checked against `tools/flux_check.py` only, not against the method of moments.
- The capacitance of the ground straps to the couplers and buses they span (about 0.2 fF per strap over a 6 µm strip
  at 3 µm height; not in the extraction cells).
- Any foundry DRC deck (airbridge and bump rules included); the in-house checks are the 4 µm / 4 µm merged-etch
  width/space check, the placement checks, and the connectivity and bump rules above.
- The choice between combined and separate control lines, and with it the line counts in the specs. In this model
  neither mode passes its drive gates on AF-17.
- The masks are design-study outputs. They are not fabrication-ready.
