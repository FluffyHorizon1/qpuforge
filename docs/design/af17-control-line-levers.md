# Design note: AF-17 control-line levers (pitch, junction asymmetry, line routing)

Status: **study and handover note, December 2026. Nothing here is in the committed mask, cells, reviews or results, and
no lever below is verified end to end.** Each lever meets both control-line gates in at least one setting as the gates
are coded; none keeps a margin larger than what the checks in "What the verification found" move the numbers by. The
owner picks the lever; this note is what the session that implements it starts from. The probes, patches, inputs and
logs are in `tools/af17_lever_study/` (its `README.md` has the build and run commands).

## Problem

Each AF-17 qubit has one control line, the combined flux/drive line (`FQ<n>`), shorted to the ground plane beside the
SQUID (`mask-connectivity.md`). The line couples to the qubit's own current through one mutual, and three things follow
from it:

- the qubit decays into the line: T1 = Z0 L_J / (ω M_eff)², gated at 10× the design T1;
- the line drives the qubit: Rabi rate ∝ M_eff I;
- a neighbour's drive crosstalk is its pick-up from the line over its own coupling, gated at 10 %.

A small own coupling helps T1 and hurts crosstalk; the pick-up is set by the geometry between the line and the
neighbour. With the series line dropped (3 Dec 2026: every drawn variant raised the pick-up) and the flux pad's collar
slot tuned per qubit class at a 1050 µm pitch, no slot width meets both gates: 9.91× and 10.55 % at 24 µm, 8.86× and
9.97 % at 23 µm. The owner asked (17 Dec 2026) for three levers to be tried: (a) a wider pitch, (b) a tighter SQUID
asymmetry, (c) re-routing the data qubits' lines.

## Rules

- **T1, amplitude rule.** The line's flux through the SQUID loop (mutual M) and its common-mode mutual M_cm reach the
  same operator through the same port, so they add as amplitudes: M_eff = M_cm ± d M / 2, with d = (I_c1 − I_c2) /
  (I_c1 + I_c2). The gate takes |M_cm| + 0.75 L_b/N + d M / 2 at d = 0.1 (`kAssumedSquidAsymmetry`), the worst sign.
  With the two limits the code prints, 1/√T1 = 1/√T1_cm + 1/√T1_loop. `layout.hpp` still gates the two channels
  separately; the study applies the rule in its probes.
- **Crosstalk, as coded** ("own-line"): (|M_cm(line i on j)| + 0.25 L_b/N(i)) / (M_cm(j's own line) − 0.75 L_b/N(j)),
  for every ordered pair of qubits that share a coupler (48 on AF-17).
- **Crosstalk, target-Rabi**: the same pick-up when line i carries the current that gives the target Rabi rate on its
  own qubit: the own-line ratio times k(j) self(j) / (k(i) self(i)), k = E_J (2 E_C / E_J)^¼. This is what a calibrated
  pulse on qubit i does to qubit j. On AF-17 it is 0.88–1.13 times the own-line ratio, pair by pair.
- **Classes.** B: no coupler on the launcher's −y arm (Q0, Q12 measure; Q1, Q3, Q9 data). A: the other twelve. Slots
  below are measure A / B, data A / B in µm; the coupler's collar slot is 44.5 µm on its short side throughout.

## Results

As the gates are coded (own-line solve on 0.5 µm cells, pick-ups on 1 µm cells, 300 µm window margin, d = 0.1 in T1
only). ✓: recomputed from the solver's mutuals by a second implementation (`recalc.py`), and for the 1150 µm row by a
re-run and by an independent checker's script. ○: one run, one coupler (C5-1), not checked further.

| lever | slots (µm) | worst T1 | crosstalk own-line / target-Rabi | coupler T1 | flux reach | die or requirement | as coded |
|---|---|---|---|---|---|---|---|
| none, 1050 µm | 24 / 16.5, 20 / 13.5 | 9.91× ✓ (Q16) | 10.55 % ✓ / 11.09 % ✓ | 40× ○ | 0.83 mA ✓ | 6.4 mm | fail |
| (a) 1100 µm | 24.5 / 16.5, 20 / 13.5 | 10.12× ✓ (Q12) | 9.59 % ✓ / 9.79 % ✓ | 43× ○ | 0.83 mA ✓ | 6.6 mm | pass |
| (a) 1150 µm | 24.5 / 16.5, 20 / 13.5 | 10.25× ✓ (Q12) | 8.67 % ✓ / 8.77 % ✓ | 41× ○ | 0.83 mA ✓ | 6.8 mm | pass |
| (b) 1050 µm | 23 / 16.5, 20 / 13.5 | 10.0× at \|d\| ≤ 0.040 ✓ | 9.97 % ✓ / 11.09 % ✓ | 40× ○ | 0.83 mA ✓ | junction pair within 8 % | pass own-line only |
| (b) 1050 µm | 22.5 / 15.5, 18 / 11 | 10.0× at \|d\| ≤ 0.013 ✓ | 9.44 % ✓ / 9.80 % ✓ | 40× ○ | 0.85 mA ✓ | within 2.6 % | pass |
| (c1) 1050 µm, data lines' single-slot feed 10 → 5 squares | 24.5 / 16.5, 29.5 / 23 | 10.00× ✓ (Q12) | 9.71 % ✓ / 9.79 % ✓ | 41× ○ | 0.83 mA ✓ | 6.4 mm | pass |
| (c2) 1050 µm, every pad's ground bumps on the qubit side | 6 / 4, 6 / 4 | 12.96× ✓ (Q16) | 8.73 % ✓ / 10.27 % ✓ | 49× ○ | 1.58 mA ✓ | 6.4 mm | pass own-line only |

LVS plane-ground, strap, placement and DRC checks are clean in every full run. The interim table sent on 17 Dec had
the target-Rabi column from drive powers rounded to 0.1 dB: 11.0, 9.80, 8.79, 9.73 and 10.39 % there are 11.09, 9.79,
8.77, 9.79 and 10.27 % here.

The same cases with what the verification adds:

| case | crosstalk with the asymmetry term in the drive, d = 0.1 (own-line / target-Rabi) | largest \|d\| meeting both gates | note |
|---|---|---|---|
| none, 1050 µm, 24 µm | 11.98 % / 12.41 % | none | |
| (a) 1100 µm | 10.96 % / 10.96 % | 0.033 / 0.020 | fails at d = 0.1; fails with converged pick-ups |
| (a) 1150 µm | 9.92 % / 9.82 % | 0.106 / 0.112 | converged pick-up: about 9.5 % without the term, 10.8 % with it |
| (b) 1050 µm, 23 µm | 11.22 % / 12.41 % | 0.003 / none | the lever as first reported does not survive |
| (b) 1050 µm, 22.5 µm | 10.60 % / 10.81 % | 0.013 / 0.013 | |
| (c1) | 11.04 % / 11.14 % | 0.024 / 0.017 | |
| (c2) | 9.64 % / 11.32 % | 0.135 / none | fails target-Rabi at any d |

## What the verification found

**1. The T1 rule holds.** Three calculations agree. (i) H_int = I (M_1 I_J1 + M_2 I_J2) with M_1,2 = M_cm ± M/2 the
mutuals of the line with the two junction paths gives I I_cΣ sin φ (M_cm ± d M / 2) at zero flux bias. (ii) A linear
circuit (island, shunt capacitor, two junction arms each with its emf, the line as 50 Ω) solved exactly for its complex
frequency gives T1 = Z0 L_J / (ω M_eff)² with that M_eff to all digits: 810 µs at d = 0, 653 and 1031 µs at d = ∓0.1
for M_cm 0.55 pH and M 1.25 pH; adding rates instead would give 800 µs. (iii) Exact diagonalisation of the asymmetric
SQUID transmon gives the same 0–1 matrix element, and M_cm ± d M / (2 r²) off the sweet spot (AF-17 sits at zero
bias). The code's M_cm is the right quantity for the rule: it counts the loop's own flux half to each side, that is,
not at all. Corrections, none of which changes the rule:

- `flux_loop_T1_us` and `flux_cm_T1_us(d M / 2)` differ by √(8 E_J E_C) / f01, 3.6–4.0 % in T1: the loop formula is
  the more pessimistic. The amplitude sum from the two printed limits therefore reads 0.3 % below
  `flux_cm_T1_us(M_cm + d M / 2)`.
- Both formulas use φ_01 = (2 E_C / E_J)^¼; the exact ⟨1|sin φ|0⟩ is 5–6 % smaller, so the code's T1 limits are 7–8 %
  (common mode) and 10–11 % (loop) below the exact ones. Junction capacitance lowers M_eff further, by about
  C_J / C_Σ (4 % for 4 fF in 96 fF).
- **Left out, and not conservative:** the line's capacitance to the island is a third amplitude through the same
  port. At the tool's own capacitive limit for the line (of the order of 9000× the design T1) it is about 3 % of the
  common mode's amplitude and moves T1 by about 6 % down or 7 % up, by a sign the tool does not determine. A qubit
  also decays into its coupled neighbours' lines: 1.3 % of its own-line rate at 1150 µm.
- **The worst-case sign is the right one for a gate that must hold for every qubit**: the sign is which junction came
  out larger. The size is the open question. The design's own junction spread (`Rn_spread_pct` 2 %) gives σ_d = 1.4 %:
  d = 0.1 is 7 σ, 3 σ is 0.042.

**2. The crosstalk numbers are reproduced; the metric misses two things.** The 48 pairs, both normalisations and every
value in the table were recomputed from the logged mutuals by `recalc.py`, and at 1150 µm by an independent script
with exact matrix elements (8.67 % and 8.84 %).

- **The asymmetry term is in the drive coupling too.** T1 and the drive use the same matrix element, so a qubit's
  coupling to its own line is M_cm ± d M / 2 for both. The sign that is worst for crosstalk is the opposite of the one
  that is worst for T1: a qubit cannot have both, but a gate over all qubits must allow each. At d = 0.1 it raises the
  ratios by a factor 1.10–1.14 (second table). `layout.hpp` does not do this; whether the gate should is the owner's
  decision.
- **The pick-ups are not converged at the gate's settings.** FQ7 on Q10 at 1150 µm: 0.04225 pH on 1 µm cells with a
  300 µm window margin; 0.04317 pH on 0.5 µm cells (+2.2 %); 0.04296 / 0.04361 / 0.04407 / 0.04434 pH with margins of
  500 / 700 / 1000 / 1400 µm (+4.9 % and still rising slowly). The own couplings fall instead: Q12 0.5549 pH becomes
  0.5486 pH on 0.25 µm cells and 0.5496 pH with a 1000 µm margin. Taken together (the two were not solved jointly)
  the ratio is about 9 % higher than the gate reads: about 9.5 % for the 1150 µm row and, if the same correction
  holds at the other pitches, above 10 % for the 1100 µm and (c1) rows.
- Neighbours that share no coupler were checked for one line only: FQ7 at 1150 µm puts at most 1.8 % (Q2, two
  pitches away) on the twelve qubits it shares no coupler with, against 8.7 % on its worst coupled neighbour
  (`logs/noncoupled_fq7_1150.log`). The capacitive pick-up was not looked at.

**3. The wider pitch under attack.**

- **Bump return.** The solve lets the line's return current re-enter the pad through cuts in the pad's ring towards
  its ground bumps. With the return through the −x bump alone the deciding pick-up at 1150 µm is 0.0655 pH (+55 %),
  through the −y bump alone 0.0296 pH (−30 %), with no ground bump drawn 0.0544 pH (+29 %); the line's M moves between
  1.02 and 1.74 pH. The gate's 8.67 % is 6.2–13.2 % over these. How the return divides between the two bumps is set
  in three dimensions (bumps, top chip) and is not in the model. This is the largest uncertainty of the study, it
  applies to every row, and it is why (c2) is powerful and unverified at once.
- **Re-synthesis.** The cell synthesis started from the 1050 µm cells with the pitch set to 1150 µm does not reach its
  targets: G measure–coupler +8.9 %, G measure–data −5.7 %, coupler E_C −2.3 %, the bus T-bar at its lower bound (the
  bus width, 6 µm), and a residual parked gap of 4.3 MHz (0.36 MHz at 1050 µm, which already fails the re-null check). The (a) rows above use
  the 1050 µm cells laid out at the wider pitch (gap 0.53 and 0.66 MHz). A wider pitch needs the coupler redesigned,
  not only re-synthesised.
- **Pitch scaling.** The pick-up on the +x neighbour, which sets the gate, falls as pitch^−2.5 (2.3–2.6 over the
  twelve pairs, and 2.2–2.8 in each step). The −y and +y neighbours' pick-ups do not follow one power between the two
  steps (exponents from 0.1 to 3.6; the 1050 µm run has the measure slot 0.5 µm narrower), so only the +x group
  should be extrapolated: about 7.8 % at 1200 µm as coded.
- **Slot resolution.** M_cm changes by about 0.035 pH per µm of slot: 0.5 µm, the solve's cell and a plausible etch
  bias, is 3 % of M_cm, 6 % of T1 and 0.3 points of crosstalk. The T1 margins of the passing rows (0–2.5 %) are
  inside it.

## How to reproduce

Build and run commands: `tools/af17_lever_study/README.md`. Solve settings unless a log says otherwise: own line on
0.5 µm cells warm-started from 1 µm, pick-ups on 1 µm cells, window margin 300 µm, every pair sharing a coupler in both
directions, d = 0.1, Z0 = 50 Ω. Where each number comes from (`tools/af17_lever_study/logs/`):

| number | log | command |
|---|---|---|
| none, 1050 µm (24, 23, 22.5 µm rows) | `full_1050_m24.log`, `full_1050_m23.log`, `full_1050_m22p5.log` | `full_check data/cells_p1050.json 24 16.5 20 13.5` (and `23 16.5 20 13.5`; `22.5 15.5 18 11`) |
| (a) | `full_1100.log`, `full_1150.log`; re-run `probe_1150_base.log` | `full_check cells_p1100.json 24.5 16.5 20 13.5` with `SLOT_LO=44.5` |
| (b) | the 1050 µm logs | `recalc.py data/qubit_values.txt <log>` prints the largest \|d\| |
| (c1), (c2) | `full_1050_data_feed5.log`, `full_1050_bumps_qubit_side.log` | `DATA_NSLOT=5 full_check … 24.5 16.5 29.5 23`; `DATA_BUMPSIDE=1 MEAS_BUMPSIDE=1 full_check … 6 4 6 4` |
| coupler T1 | `coupler_*.log` | `coupler_lines_t1 <cells> <slots> 44.5 5-1` |
| T1, crosstalk, asymmetry term, largest \|d\| | any full log | `recalc.py data/qubit_values.txt <log> [--d 0.042] [--pairs]` |
| convergence | `conv_*.log` | `lever_probe … grid=0.25`, `xgrid=0.5`, `margin=…`, `xmargin=…` |
| bump return | `bump_*.log` | `lever_probe … data_bump=2` (3, 4), `meas_bump=…` |
| re-synthesis | `synthesis_1150.log`, `data/cells_p1150_resynthesised.json` | `qpuforge gds … --synthesize --from start.json` |
| checks of the rule | `checks/*.py` | `python3 checks/circuit_check.py` and the others (formulas only) |

## Pitfalls

- **The pick-up is the line's unpaired current.** Where the centre conductor and its return are side by side the far
  field cancels. What a neighbour sees comes from the stretch with one slot only (the feed, 10 squares) and from how
  the return divides at the pad. Anything that lengthens the unpaired stretch raises every neighbour's pick-up: this
  is what the series-line variants did, and why the feed length and the bump arrangement are levers.
- **Slot widths snap to the solve's cell.** 23.75 µm is solved as 24, 23.2 as 23, 22.6 as 22.5; on the 1 µm cells of
  the pick-up solve 22.5 µm is drawn as 23. Use multiples of 0.5 µm and read the "twice the cell" value with that in
  mind.
- **`beta1(3)` inherits `alpha1_v11(3)`.** Moving AF-17's pitch in the preset moved Beta-1 at d = 3 and broke the
  `surgery` test; `alpha1_v11_at_pitch` keeps them apart (183c82d). The lattice follows the cell file's `pitch_um`,
  not the design JSON's positions.
- **A skipped solve read as a met gate** (crosstalk 0, coupler T1 1e300) until b0e2af0.
- **Sanitizer builds**: `gate_flux_reach` takes 450–480 s under ASan + UBSan (timeout 900 s); `gate_lines_measure` is
  disabled there.
- **Run solves one at a time.** A full check is 12 minutes alone on 4 threads and four to five times that when
  several run at once. The synthesis prints nothing for its first minutes.
- **The target-Rabi ratio needs the exact currents**, not the drive powers printed to 0.1 dB.

## Open

- A three-dimensional check of one pad transition (signal bump, two ground bumps, top-chip ground): it decides the
  pick-up by −30 % to +55 %.
- Whether the crosstalk gate takes the asymmetry term, and at which d (0.1 or a bound from the junction spread).
- Convergence settings of the pick-up solve (0.5 µm cells, a wider window) in the gate itself.
- The coupler at a wider pitch; BF-49 and GF-97 with any of this.
- The capacitive amplitude in T1, and capacitive pick-up in crosstalk.
