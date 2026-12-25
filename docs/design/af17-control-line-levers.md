# Design note: AF-17 control-line levers (pitch, junction asymmetry, line routing)

> **Withdrawn, 24 December 2026: every T1, crosstalk and slot figure in this note, and every verdict on a lever.** The
> common-mode mutual M_cm behind them was weighted with a polar angle that put part of the line's flux on the wrong side of the
> SQUID (`mask-connectivity.md`, "Flux model"). The own couplings are 0.2 to 0.3 pH larger than this note says. At the
> slots of the 1150 µm row the worst T1 is 5.6× instead of 10.25×, and 15 of the 17 qubits miss 10×. The case for a
> 1150 µm pitch rested on these figures. The owner decided for 1050 µm on 24 December (`af17-1050-decisions.md`).
>
> Still valid: the amplitude rule for T1 (point 1 of "What the verification found") and the mechanisms under "Pitfalls".
> The tuning mutual M and the flux reach hold for one film only. The top chip, which this note leaves out, lowers M: on a
> 1050 µm study design from 1.40 to about 0.73 pH, that is from 0.74 to 1.4 mA for Φ0/2 (two separate solvers). The tables and logs stay as the record of the study. They reproduce with the
> `layout.hpp` of `bf946a4`, not with the corrected one.

Status: **study and handover note, December 2026. Nothing here is in the committed mask, cells, reviews or results, and
no lever below is verified end to end.** Each lever meets both control-line gates in at least one setting on the
study's reading of them; none keeps a margin larger than what the checks in "What the verification found" move the
numbers by. The owner picks the lever; this note is what the session that implements it starts from. The probes,
patches, inputs and logs are in `tools/af17_lever_study/` (its `README.md` has the build and run commands).

## Problem

Each AF-17 qubit has one control line, the combined flux/drive line (`FQ<n>`), shorted to the ground plane beside the
SQUID (`mask-connectivity.md`). The line couples to the qubit's own current through one mutual, and three things follow
from it:

- the qubit decays into the line: T1 = Z0 L_J / (ω M_eff)², gated at 10× the design T1;
- the line drives the qubit: Rabi rate ∝ M_eff I;
- a neighbour's drive crosstalk is its pick-up from the line over its own coupling, gated at 10 %.

A small own coupling helps T1 and hurts crosstalk; the pick-up is set by the geometry between the line and the
neighbour. With the series line dropped (3 Dec 2026: every drawn variant raised the pick-up) and the flux pad's collar
slot tuned per qubit class at a 1050 µm pitch, no slot width meets both gates: 9.91× and 10.54 % at 24 µm, 8.86× and
9.98 % at 23 µm. The owner asked (17 Dec 2026) for three levers to be tried: (a) a wider pitch, (b) a tighter SQUID
asymmetry, (c) re-routing the data qubits' lines.

## Rules: what the code gates and what the study computes

The study's numbers are **not** the coded gates' readings. They extend the gates in two ways, both asked for by the
owner or by the independent check of 3 Dec:

- **T1, amplitude rule (study).** The line's flux through the SQUID loop (mutual M) and its common-mode mutual M_cm
  reach the same operator through the same port, so they add as amplitudes: M_eff = M_cm ± d M / 2, with d =
  (I_c1 − I_c2) / (I_c1 + I_c2). The study takes the worst sign at d = 0.1 (`kAssumedSquidAsymmetry`): 1/√T1 =
  1/√T1_cm + 1/√T1_loop from the two limits the code computes (M_cm with + 0.75 L_b/N). **The code gates the two
  channels separately** and takes d as at least 0.1, so it reads the common mode alone (12.3× where the rule gives
  9.9×) and no smaller d can change its verdict.
- **Crosstalk, every line (study).** (|M_cm(line i on j)| + 0.25 L_b/N(i)) / (M_cm(j's own line) − 0.75 L_b/N(j)), for
  every ordered pair of qubits that share a coupler (24 couplers, 48 pairs), each neighbour over its own solved
  coupling ("own-line"). **The code solves the lines of its representative qubits only** (two in the committed code,
  four with the split-slot patch) and divides by the representative cell of the neighbour's kind: from the same
  mutuals it reads 10.33 / 9.39 / 8.50 % where the study reads 10.54 / 9.59 / 8.67 % (1050 / 1100 / 1150 µm). The
  study's worst pairs are mostly lines the code does not solve.
- **Crosstalk, target-Rabi.** The same pick-up when line i carries the current that gives the target Rabi rate on its
  own qubit: the own-line ratio times k(j) self(j) / (k(i) self(i)), k = E_J (2 E_C / E_J)^¼. This is what a calibrated
  pulse on qubit i does to qubit j. It is 0.88–1.14 times the own-line ratio pair by pair at the three pitches,
  0.83–1.20 in the (b) 23 µm case and 0.59–1.71 in (c2).
- **Classes.** B: no coupler on the launcher's −y arm (Q0, Q12 measure; Q1, Q3, Q9 data). A: the other twelve. Slots
  below are measure A / B, data A / B in µm.

## Results

Own-line solve on 0.5 µm cells, pick-ups on 1 µm cells, 300 µm window margin, d = 0.1 in T1. ✓: the solver's value,
recomputed from its mutuals by a second implementation (`recalc.py`) and by an independent script; the 1150 µm row
also by a re-run. ○: one run of one coupler (C5-1), not checked further.

| lever | slots (µm) | worst T1, amplitude rule | crosstalk own-line / target-Rabi | coupler T1 | flux reach | die or requirement | verdict |
|---|---|---|---|---|---|---|---|
| none, 1050 µm | 24 / 16.5, 20 / 13.5 | 9.91× ✓ (Q16) | 10.54 % ✓ / 11.09 % ✓ | 40× ○ | 0.83 mA ✓ | 6.4 mm | fail |
| (a) 1100 µm | 24.5 / 16.5, 20 / 13.5 | 10.12× ✓ (Q12) | 9.59 % ✓ / 9.79 % ✓ | 43× ○ | 0.83 mA ✓ | 6.6 mm | pass |
| (a) 1150 µm | 24.5 / 16.5, 20 / 13.5 | 10.25× ✓ (Q12) | 8.67 % ✓ / 8.77 % ✓ | 41× ○ | 0.83 mA ✓ | 6.8 mm | pass |
| (b) 1050 µm | 23 / 16.5, 20 / 13.5 | 8.86× ✓; 10× at \|d\| ≤ 0.040 ✓ | 9.98 % ✓ / 11.09 % ✓ | 40× ○ | 0.83 mA ✓ | junction pair within 8 % | own-line only, by 0.02 points |
| (b) 1050 µm | 22.5 / 15.5, 18 / 11 | 8.39× ✓; 10× at \|d\| ≤ 0.013 ✓ | 9.44 % ✓ / 9.80 % ✓ | 40× ○ | 0.85 mA ✓ | within 2.6 % | pass at that d |
| (c1) 1050 µm, data lines' single-slot feed 10 → 5 squares | 24.5 / 16.5, 29.5 / 23 | 10.00× ✓ (Q12) | 9.70 % ✓ / 9.79 % ✓ | 41× ○ | 0.83 mA ✓ | 6.4 mm | pass |
| (c2) 1050 µm, every pad's ground bumps on the qubit side | 6 / 4, 6 / 4 | 12.96× ✓ (Q16) | 8.75 % ✓ / 10.27 % ✓ | 49× ○ | 1.58 mA ✓ | 6.4 mm | own-line only |
| (a) + (c1): 1150 µm, the feed 10 → 5 squares on every line | 34 / 26, 29.5 / 23 | 10.77× ○ (Q7) | 7.81 % ○ / 7.68 % ○ | 43× ○ | 0.75 mA ○ | 6.8 mm | pass |

- (b) is a change of rule, not of mask: it needs the assumed asymmetry lowered. The design's own junction spread
  (`Rn_spread_pct` 2 %, an assumption of its Monte Carlo and not a measurement) gives σ_d = 1.4 %: d = 0.1 is 7 σ,
  0.040 is just under 3 σ, 0.013 is under 1 σ.
- The coupler column is for a collar slot of 44.5 µm on its short side (the default is 38 µm): C5-1 through its own
  line and the combined lines within 1.6 pitches, amplitudes added per line, rates summed over lines. At 42 µm it is
  9.99×, at 38 µm its own line alone is 4.96×. The qubit columns do not depend on the collar; the full logs of the
  24 µm and 22.5 µm rows were run at 38 and 42 µm. The 40× was run with the 22.5 µm row's slots only.
- LVS plane-ground, strap, placement and DRC checks are clean in every full run. The last row is one `lever_probe`
  run (placement and DRC clean; LVS and strap not run), with the 1050 µm cells laid out at 1150 µm.
- The interim table sent on 17 Dec had the target-Rabi column from drive powers rounded to 0.1 dB: 11.0, 9.80, 8.79,
  9.73 and 10.39 % there are 11.09, 9.79, 8.77, 9.79 and 10.27 % here.
- The combination in the last row is the only case tried that meets both gates on every reading at d = 0.1 (second
  table). With the convergence correction of point 2 below it would read about 8.6 % without the asymmetry term and
  about 10.0 % with it (9.1 % at d = 0.042). It carries every caveat of the (a) rows: cells not re-synthesised, the
  bump return, one run.

The same cases with the asymmetry term also in the drive coupling (worst sign, d = 0.1; see below):

| case | crosstalk own-line / target-Rabi | largest \|d\| meeting both gates (own-line / target-Rabi) |
|---|---|---|
| none, 1050 µm, 24 µm | 11.98 % / 12.41 % | none |
| (a) 1100 µm | 10.96 % / 10.96 % | 0.033 / 0.020 |
| (a) 1150 µm | 9.92 % / 9.82 % | 0.106 / 0.112 |
| (b) 1050 µm, 23 µm | 11.22 % / 12.41 % | 0.003 / none |
| (b) 1050 µm, 22.5 µm | 10.60 % / 10.81 % | 0.013 / 0.013 |
| (c1) | 11.04 % / 11.14 % | 0.024 / 0.017 |
| (c2) | 9.64 % / 11.32 % | 0.135 / none |
| (a) + (c1), 1150 µm | 9.11 % / 8.74 % | 0.137 / 0.137 |

## What the verification found

**1. The T1 rule follows from the circuit; that the code's M_cm is the quantity it needs rests on the code's
definition.** With M_1 and M_2 the mutuals of the line with the two junction paths, H_int = I (M_1 I_J1 + M_2 I_J2) =
I I_cΣ sin φ ((M_1 + M_2)/2 ± d (M_1 − M_2)/2) at zero flux bias: the mean path's mutual plus d/2 times the loop's. A
linear circuit (island, shunt capacitor, two junction arms each with its emf, the line as 50 Ω) solved exactly for its
complex frequency gives T1 = Z0 L_J / (ω M_eff)² with that M_eff: 810 µs at d = 0, 653 and 1031 µs at d = ∓0.1 for
0.55 and 1.25 pH; adding rates instead would give 800 µs. Exact diagonalisation of the asymmetric SQUID transmon gives
the same 0–1 matrix element, and ± d M / (2 r²) off the sweet spot (AF-17 sits at zero bias). These checks start from
M_1,2 = M_cm ∓ M/2; they do not test that `layout.hpp`'s M_cm is (M_1 + M_2)/2. The code forms M_cm from the flux
through the owner's etch weighted by angle and leaves the loop's own flux out ("half to each side, i.e. not at all"),
which is the mean path by construction, but no separate calculation of M_1 and M_2 was made.

- `flux_loop_T1_us` and `flux_cm_T1_us(d M / 2)` differ by √(8 E_J E_C) / f01, 3.5–4.1 % in T1 over the 17 qubits: the
  loop formula is the more pessimistic, and as a common-mode mutual it is 1.017–1.020 d M / 2. The study's asymmetry
  terms use that value.
- Both formulas use φ_01 = (2 E_C / E_J)^¼; the exact ⟨1|sin φ|0⟩ is 5–6 % smaller, so the code's limits are 7–8 %
  (common mode) and 10–13 % (loop) below the exact ones. Junction capacitance lowers M_eff by about C_J / C_Σ (4 % for
  4 fF in 96 fF) in the circuit model.
- **Left out, and not conservative:** the line's capacitance to the island is a third amplitude through the same
  port (a circuit check confirms that it adds as an amplitude). At the capacitive limit the tool prints for the
  committed mask (≥ 710 ms; the study's geometry was not evaluated) it is about 3 % of the inductive amplitude and
  would move T1 by about 6 % either way, by a sign the tool does not determine. Subtracting from the drive coupling it
  would put the 1150 µm crosstalk with the asymmetry term at 10.3 %. A qubit also decays into its coupled neighbours'
  lines: 1.3 % of its own-line rate at 1150 µm.
- **The worst-case sign is the right one for a gate that must hold for every qubit**: the sign is which junction came
  out larger. The size of d is the open question (the bullet on (b) above).

**2. The crosstalk numbers are reproduced; the metric misses two things.** Every value of both tables, the 48 pairs
(none missing or doubled in any log) and both normalisations were recomputed from the logged mutuals by two further
scripts written independently of the probes. The logs print the mutuals to four decimals, which is ±0.02 points at
10 %; the table gives the solver's own values.

- **The asymmetry term is in the drive coupling too.** T1 and the drive use the same matrix element (in the code:
  the same M_cm and φ_01 in `flux_cm_T1_us` and `flux_drive_power_dBm`), so a qubit's coupling to its own line is
  M_cm ± d M / 2 for both. The sign that is worst for crosstalk is the one that is best for that qubit's T1: a qubit
  cannot have both, but a gate over all qubits must allow each. At d = 0.1 the worst ratio rises by a factor 1.10–1.14
  (1.08–1.27 pair by pair). `layout.hpp` does not do this; whether the gate should is the owner's decision.
- **The pick-ups are not converged at the gate's settings.** FQ7 on Q10 at 1150 µm: 0.04225 pH on 1 µm cells with a
  300 µm window margin; 0.04317 pH on 0.5 µm cells (+2.2 %); 0.04296 / 0.04361 / 0.04407 / 0.04434 pH with margins of
  500 / 700 / 1000 / 1400 µm (+4.9 %, still rising slowly). The own couplings fall instead: Q10 by 0.8 % with a
  1000 µm margin; Q12 and Q16 by 1.1 and 1.7 % on 0.25 µm cells (not monotonic from 1 µm, where a half-integer slot is
  drawn differently). Multiplied (they were not solved jointly) the ratio is 9–10 % above the gate's reading, and that
  is a lower bound: about 9.5 % for the 1150 µm row and, if the same holds at the other pitches, above 10 % for the
  1100 µm and (c1) rows and for (b) at 23 µm.
- **Pairs the gate does not cover.** One line was solved on every qubit: FQ7 at 1150 µm puts at most 1.8 % (Q2, two
  pitches away) on the twelve qubits it shares no coupler with, against 8.7 % on its worst coupled neighbour
  (`logs/noncoupled_fq7_1150.log`). But every coupled pair is a measure–data pair detuned by 520 MHz or more, while
  the diagonal neighbours are same-role qubits 60–120 MHz apart and twelve pairs have the same f01 (none nearer than
  two pitches; FQ7 on its partner Q9: 0.5 %). Whether those cost more error than the coupled pairs was not worked out.
  The capacitive pick-up was not looked at.

**3. The wider pitch under attack.**

- **Bump return.** The solve lets the line's return current re-enter the pad through cuts in the pad's ring towards
  its ground bumps. Varying one data line (FQ7 on Q10, 1150 µm): through the −x bump alone the pick-up is 0.0655 pH
  (+55 %), through the −y bump alone 0.0296 pH (−30 %), with no ground bump drawn 0.0544 pH (+29 %); the line's M
  moves between 1.02 and 1.74 pH. The own-line ratio is 6.2–13.2 % over these where the default gives 8.67 %
  (target-Rabi up to 14.0 %). A measure line behaves the same (FQ10 on Q14: 5.8–12.1 %). How the return divides
  between the two bumps is set in three dimensions (bumps, top chip) and is not in the model. This is the largest
  uncertainty of the study, it applies to every row, and it is why (c2) has a large effect and is unverified at once.
- **Re-synthesis.** One synthesis run, started from the 1050 µm cells with the pitch set to 1150 µm, did not reach its
  targets: G measure–coupler +8.9 %, G measure–data −5.7 %, coupler E_C −2.3 %, the bus T-bar at its lower bound (the
  bus width, 6 µm) from the first step, and a residual parked gap of 4.3 MHz (0.36 MHz at 1050 µm; the
  `layout_presets` check already fails at 0.21 MHz on the committed cells). Other starting points, bounds or free
  parameters were not tried, so this shows that the present parameter set does not carry over, not that none does.
  The (a) rows above use the 1050 µm cells laid out at the wider pitch (gap 0.53 and 0.66 MHz). With the
  re-synthesised cells and the same slots the own couplings are 0.12–0.15 pH higher (T1 7.2×, crosstalk 7.28 % /
  9.00 %): the slots have to be re-tuned after any change of the cells. Re-tuned to 28 / 20, 24.5 / 17.5 µm (seven
  qubits and four pairs solved) T1 is 10.40× and the own-line ratio 9.30 %, against 8.67 % in the (a) row; target-Rabi
  is 11.8 % because Q1 and Q9, both class B, now differ by 0.15 pH at the same slot, so the two classes do not carry
  over to these cells either.
- **Pitch scaling.** The pick-up on the +x neighbour, which sets the gate, falls as pitch^−2.5 (2.3–2.6 over the
  twelve pairs, 2.2–2.8 in each step). The ±y neighbours' pick-ups do not follow one power between the two steps
  (0.1 to 3.6; the 1050 µm run has the measure slot 0.5 µm narrower) and some −x pick-ups rise with the pitch (all
  below 0.015 pH). Extrapolating the +x group with the own couplings held gives about 7.8 % at 1200 µm.
- **Slot resolution.** M_cm changes by about 0.035 pH per µm of slot: 0.5 µm, the solve's cell and a plausible etch
  bias, is 3 % of M_cm, 6 % of T1 and 0.3 points of crosstalk. The T1 margins of the (a) and (c1) rows (0–2.5 %) are
  inside it.

## How to reproduce

Build and run commands: `tools/af17_lever_study/README.md`. Solve settings unless a log says otherwise: own line on
0.5 µm cells warm-started from 1 µm, pick-ups on 1 µm cells, window margin 300 µm, every pair sharing a coupler in both
directions, d = 0.1, Z0 = 50 Ω. Where each number comes from (`tools/af17_lever_study/logs/`; `$D` is
`tools/af17_lever_study/data`):

| number | log | command |
|---|---|---|
| none and (b), 1050 µm | `full_1050_m24.log` (collar 38), `full_1050_m23.log` (44.5), `full_1050_m22p5.log` (42) | `SLOT_LO=44.5 full_check $D/cells_p1050.json 24 16.5 20 13.5` (`23 16.5 20 13.5`; `22.5 15.5 18 11`); `SLOT_LO` moves the coupler line only |
| (a) | `full_1100.log`, `full_1150.log`; re-run of four qubits `probe_1150_base.log` | `SLOT_LO=44.5 full_check cells_p1100.json 24.5 16.5 20 13.5` |
| (c1), (c2), (a) + (c1) | `full_1050_data_feed5.log`, `full_1050_bumps_qubit_side.log`, `combo_1150_feed5_all.log`; slot tuning in `tuning/` | `SLOT_LO=44.5 DATA_NSLOT=5 full_check $D/cells_p1050.json 24.5 16.5 29.5 23`; `SLOT_LO=44.5 DATA_BUMPSIDE=1 MEAS_BUMPSIDE=1 full_check $D/cells_p1050.json 6 4 6 4`; `lever_probe cells=cells_p1150.json slots=34,26,29.5,23 slot_lo=44.5 data_nslot=5 meas_nslot=5 own=all pairs=all` |
| coupler T1 | `coupler_*.log` | `coupler_lines_t1 <cells> <slots> 44.5 5-1` |
| T1, both crosstalk ratios, asymmetry term, largest \|d\| | any full log | `recalc.py $D/qubit_values.txt <log> [--d 0.042] [--pairs]` |
| convergence | `conv_*.log` | `lever_probe … grid=0.25`, `xgrid=0.5`, `margin=…`, `xmargin=…` |
| bump return, uncoupled neighbours | `bump_*.log`, `noncoupled_fq7_1150.log` | `lever_probe … data_bump=2` (3, 4), `meas_bump=…`; `noncoupled=7` |
| re-synthesis | `synthesis_1150.log`, `$D/cells_p1150_resynthesised.json`; `full_1150_resynthesised.log`, `probe_1150_resynthesised_retuned.log` | `qpuforge gds … --synthesize --from start.json`; `lever_probe cells=$D/cells_p1150_resynthesised.json slots=28,20,24.5,17.5 …` |
| checks of the rule | `checks/*.py` | `python3 checks/circuit_check.py` and the others (formulas only) |

## Pitfalls

- **The pick-up is the line's unpaired current.** Where the centre conductor and its return are side by side the far
  field cancels. What a neighbour sees comes from the stretch with one slot only (the feed, 10 squares) and from how
  the return divides at the pad. Anything that lengthens the unpaired stretch raises every neighbour's pick-up: this
  is what the series-line variants did, and why the feed length and the bump arrangement are levers.
- **Slot widths snap to the solve's cell.** 23.75 µm is solved as 24, 23.2 as 23, 22.6 as 22.5; on the 1 µm cells of
  the pick-up solve 22.5 µm is drawn as 23. Use multiples of 0.5 µm and read the "twice the cell" value with that in
  mind.
- **"As coded" is narrower than it sounds.** The coded crosstalk gate solves the representative qubits' lines, and
  which of several equivalent qubits it picks moves its reading (7.3 to 8.7 % in the (c2) case); the coded T1 gate
  takes the channels separately. Say which reading a number is.
- **`beta1(3)` inherits `alpha1_v11(3)`.** Moving AF-17's pitch in the preset moved Beta-1 at d = 3 and broke the
  `surgery` test; `alpha1_v11_at_pitch` keeps them apart (5b920e4). The lattice follows the cell file's `pitch_um`,
  not the design JSON's positions.
- **A skipped solve read as a met gate** (crosstalk 0, coupler T1 1e300) until e45a38d.
- **Sanitizer builds**: `gate_flux_reach` took 450–480 s under ASan + UBSan on the relieved cells. The committed
  cells omit the corner relief: gcc ASan then takes 1300 s and clang ASan longer than 1800 s. The timeout is
  2700 s. `gate_lines_measure` is disabled there.
- **Run solves one at a time.** A full check is 12 minutes alone on 4 threads and four to five times that when
  several run at once. The synthesis prints nothing for its first minutes.
- **The target-Rabi ratio needs the exact currents**, not the drive powers printed to 0.1 dB.

## Open

- A three-dimensional check of one pad transition (signal bump, two ground bumps, top-chip ground): it decides the
  pick-up by −30 % to +55 %.
- Whether the gates take the amplitude rule, the asymmetry term in the drive, every line instead of the
  representative ones, and which d (0.1 or a bound from a measured junction spread).
- Convergence settings of the pick-up solve (0.5 µm cells, a wider window) in the gate itself.
- A separate calculation of the two junction paths' mutuals, to check M_cm against their mean.
- The coupler and bus at a wider pitch; BF-49 and GF-97 with any of this.
- The capacitive amplitude in T1; capacitive pick-up and near-resonant uncoupled pairs in crosstalk.
