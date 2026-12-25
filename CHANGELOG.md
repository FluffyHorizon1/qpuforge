# Changelog

All notable changes to qpuforge. Versions follow `MAJOR.MINOR.PATCH`; before 1.0, a minor release may change the API, and
every such change is listed under **API changes**.

## [Unreleased]

Clears the merged-etch width/space DRC of all three masks, makes their metal connectivity clean and gates it, and
brings every CZ pair class within the 2e-4 leakage limit of the Alpha gate. Each qubit SQUID now lands on a ground
lead, each qubit flux line is shorted to the plane, modelled airbridges ("ground straps") tie the enclosed ground to the
plane, and the XY line is moved out of the qubit's cut-out after an extraction of the control-line couplings showed a
sub-microsecond T1 limit (docs/design/mask-connectivity.md). The masks are DRC- and connectivity-clean in the model (2D
LVS-lite connectivity with modelled airbridges, treated as ideal ground); airbridges, EM and inductance are not
verified, and no foundry DRC deck has been run. **A review found three high-severity electrical problems with this
approach (shared ground bridge, flux lines that cannot tune the qubits, coupler-dominated XY drive): see Known issues.**

The decoding items of Phase Gamma: a union-find decoder, leakage-aware decoding from heralded leakage, per-shot impact
injection with an impact veto, and linear-time fault enumeration. Study: `examples/decoder_study.cpp` ->
`results/decoder_study.{txt,json}`.

A streaming union-find decoder for real-time decoding: it decodes a sliding window of rounds, commits the corrections
in the window's first rounds and moves on (`qpuforge qec --decoder uf-stream`). `decoder_study` section 5 compares it
with the batch decoder on the same syndromes.

Phase Gamma logical operations: lattice surgery between surface-code patches (logical Z_A Z_B and X_A X_B measurement,
and a three-patch CNOT). Each operation is checked noiselessly with a stabiliser tableau and simulated with the
Pauli-frame Monte Carlo. Study: `examples/surgery_study.cpp` -> `results/surgery_study.{txt,json}` (CZ model version 4).

Lattice surgery, next steps: one decoder pass that returns all observables of an operation (exact matching or
union-find on one graph whose edges carry an observable mask); a two-pass correlated decoder that uses the detectors
of both Pauli types; operations between patches that are not adjacent, through a routing strip; and a chip account for
two and three d = 5 patches with their routing region. `surgery_study` sections 4 to 6. The qubits that join a region
at a merge are now prepared just in time instead of at the start of the program, which moves every figure of an
operation with a merge (`results/surgery_study.{txt,json}` regenerated).

Lattice surgery, routes with bends and a decoder for real time: correlated union-find, the correlated decoder with
union-find in both passes, which needs no matching; an operation-count model of its cycles on two stated hardware
designs; the circuit-level fault distance of every decoded observable; and parity measurements through routes that
bend (an S between offset patches, a U bus below side-by-side patches), with CZ orders in the route chosen by a model
of hook errors. At d = 5 with Beta-1 physics correlated union-find gets some output of a CNOT wrong in 0.41 % of runs,
against 0.66 % for joint union-find and 0.40 % for correlated matching, and on the parallel-growth model each of the
1,600,000 shots of the study's decoder comparison is decoded within 4.84 µs of its last round. An S band only d deep
keeps the full distance; a U bus must be 2d − 1 deep for it (d = 3 and 5). New and changed in `surgery_study`:
sections 4, 4b, 5d and 6 (`results/surgery_study.{txt,json}` regenerated; every number of the other sections is
unchanged).

The next decoding items of Phase Gamma: herald weights derived from the leakage model, as an option beside the fixed
factors (which stay the default); heralding of data-qubit leakage through DQLR (measured: with heralds it is never
better than DQLR that dumps the leakage on a resolved difference); and an operation-count model of the streaming
union-find decoder with two stated hardware cost models. The hardware part is a model: nothing was synthesised or run
on an FPGA. At d = 7 and ten times Gamma-1's leakage the derived weights give 198 failures in 200,000 shots against 227
for the fixed factors (3.5 standard errors, shot by shot) and 375 without heralds. In the operation-count model, at
d = 7 and the chip's own noise with a 10-round window, a serial block-RAM decoder at 250 MHz keeps up on average, and
the largest backlog seen in 50,000 shots was 1205 rounds; with parallel cluster growth it was 4.7 rounds (the largest
values seen, not bounds). Runs on the same shots are compared shot by shot. Study: `examples/decoder_study2.cpp` ->
`results/decoder_study2.{txt,json}`.

A parallel-window ("sandwich") layout of the streaming union-find decoder (`qpuforge qec --decoder uf-parallel
[--commit C] [--buffer B] [--gap G]`), after Skoric et al., *Nat. Commun.* 14, 7040 (2023) and Tan et al.,
*PRX Quantum* 4, 040344 (2023), and a non-preemptive list schedule of those windows on K identical decoder units.
The sequential sliding window is unchanged. The cycle costs are the two models of
`docs/design/streaming-union-find-fpga.md`; nothing was synthesised. Differences from the papers (the first window
does not commit its lower buffer; Tan et al.'s seam offset of 0 is not representable) are in
`docs/design/parallel-window-union-find.md`. Study: `examples/parallel_window_study.cpp` ->
`results/parallel_window_study.{txt,json}`.

A leakage prior in the detector error model (`qpuforge qec --leak-prior`, off by default): the faults that leakage
causes, as edge probabilities, so that a shot without a herald is decoded with them in mind too. At ten times Gamma-1's
leakage and with exact matching it lowers the failures without heralds by 4.5%, 2.6% and 5.3% at d = 3, 5 and 7, and by
15.2% at d = 5 when the data qubits leak and only the reset removes leakage, so that it lasts for rounds. On top of
derived herald weights the figures are 2.7%, not resolved, 4.2% and 10.5%. At the chip's own leakage no change is
resolved at d = 3 and 5; d = 7 was not decoded there. Study: `examples/leak_prior_study.cpp` ->
`results/leak_prior_study.{txt,json}`.

Correlated decoding with union-find in both passes (`qpuforge surgery --decoder correlated-uf`), and three rules for
what the first pass of a two-pass decoder tells the second. The rules also repair the earlier two-pass decoder
(matching second): at d = 3 it decoded some single faults wrongly that joint matching decodes rightly (90 mechanisms
over 4 of the study's 22 points; none with the rules), and at an eighth of Beta-1's noise it failed 1.8 times as often
as joint matching (d = 3 memory, Z basis). At the chips' own noise the rules lower the failures by 3 % at d = 3 and by
up to 3 % at d = 5. On the same shots, with Beta-1 physics, two union-find passes fail 0.79 and 0.60 times as often as
one at d = 3 and 5 (memory, ZZ, XX and CNOT together) and 0.38 times at d = 7 (memory only), at 1.4 to 2.5 times the
decode time. As software they are no faster than exact joint matching. Cycle figures are the two models of
`docs/design/streaming-union-find-fpga.md`; nothing was synthesised, and the decoder works on whole experiments, not
in streaming windows. Study: `examples/correlated_uf_study.cpp` -> `results/correlated_uf_study.{txt,json}`,
`docs/design/correlated-union-find.md`.

Windowed decoding of lattice-surgery operations (`surgery_stream.hpp`): the sliding and parallel windows of the
union-find decoder on the joint graph of an operation, so that its early rounds are decoded while later ones are still
being measured. It says when each outcome is final, how its error grows with less look-ahead, and what waiting for a
merge outcome costs. Beta-1 physics, d = 5, ZZ on |00>, 200,000 shots: a merge outcome decided with the last merged
round is wrong 1.20 times as often as with batch union-find, one round later 1.05 times, one round earlier 2.41 times.
For a step that one patch waits for, one round after the merge is the best moment to decide at d = 5; with more
patches waiting it is the end of the merge. Decision times are the two cost models of
`docs/design/streaming-union-find-fpga.md`; nothing was synthesised, and no gate that acts on an outcome is simulated.
Study: `examples/surgery_stream_study.cpp` -> `results/surgery_stream_study.{txt,json}`.

A strict command line: each command accepts only its own options, and an unknown, misspelt or repeated option, a
missing value or a malformed number is a usage error (exit 1), reported before any file is read.

The qpuforge side of the atomforge → qpuforge materials contract (`docs/DATA_CONTRACT.md`): a reader for the
`forge.materials.v0` sidecar that atomforge writes, and a CLI flag that applies one before the device report.

A model of the flux lines and of their digital correction (`fluxline.hpp`), and a study of what the CZ gates of
Alpha-1 v1.1 and Beta-1 need from them (`examples/flux_distortion_study.cpp` -> `results/flux_distortion_study.{txt,json}`,
`docs/design/flux-line-predistortion.md`). The calibration does not use the model: no cache entry or review number changes.

The CZ with its spectator qubits (issue #36, `spectator.hpp`, `docs/design/cz-spectators.md`): the calibrated pair pulse
run with the nearest neighbours of mover and target, each behind its own parked coupler, against the pair-only model and
the analytic Landau-Zener term. It finds one channel the pair model misses: with the target at 5.11 GHz and a mover
neighbour at 5.29 GHz, |2_m 1_s> and |1_m 2_s> are 40 MHz apart during the flat top, and the CZ leaks 4-5e-4 per gate
(4 of 24 Alpha-1 v1.1 pairs). An opt-in budget term (`tunable_coupler.spectators`, off by default) adds the simulated
spectator error and leakage to `err_2q_ctrl` and `leak_2q`. Study: `examples/cz_spectator_study.cpp` ->
`results/cz_spectator_study.{txt,json}`. Off, no committed number, cache entry or CZ model version changes.

### Added
- AF-17 working design at 1050 µm, the four decisions approved on 24 December 2026 (`docs/design/af17-1050-decisions.md`,
  `docs/design/topchip-spec.md`, `designs/alpha1-v11/layout_cells_1050.json`). The cell file carries the seven changes
  (24 µm SQUIDs, a ground bridge over each readout, no lattice bump within 110 µm of a SQUID, the full 50 µm bump
  lattice within 400 µm of a flux-line end, flux slots 32/28/25/20 µm, coupler slots 67 µm on border metal and 65 µm
  on enclosed ground with the pad bumps behind the pad, and a 100 µm top-chip ground strip per coupler). A cell file
  with `two_chip` runs the control-line grid solves with both chips: kernel `|k|(1-exp(-2|k|h))` at a gap of 10 µm
  (tolerance ±2). The committed masks stay one film. A coupler's T1 limit counts its own flux line only. The openings
  in the top chip, and the owner's two external solvers, are not in this kernel; the table in the decision note is not
  reproduced here. The committed AF-17 GDS is regenerated from this assembler. A cell file that omits
  `corner_relief_gap_um` is drawn with no corner relief (the committed cells were synthesised without it; the in-code
  default stays 10 µm). A lattice bump
  whose metal was etched away is dropped, not reported as sitting in the etch. `layout_presets` prints the remaining
  misses of the committed masks (ground quality, bump count, extraction, and on AF-17 the drive and coupler-T1 limits)
  and does not fail on them. Placement, DRC, nets, straps and the parked gap stay hard. A coupler whose line-integral
  voltage is not defined still needs a finite common-mode mutual, and the two forms must agree when the integral is
  finite. A re-synthesis hits the 116 µm arm floor with E_C 4.1% low, so those cells were not committed. Test group
  `fab_readiness`. `gate_flux_reach` still passes on the committed mask (largest 0.758 mA). The 17 flux solves
  take 1300 s under gcc ASan and longer under clang ASan, so the timeout is 2700 s. The coverage job
  skips that test, and also `layout_checks` and `surgery_joint`, which pass the 600 s `-O0` cap.
  The coverage job allows 90 minutes. The gcc, clang and `-Werror` jobs allow 120 minutes.
- Simultaneous CZs on neighbouring pairs with both gates simulated (issue #36 item 5), `spectator.hpp`:
  `simulate_simultaneous_cz` runs the calibrated pulses of two pairs joined by one coupler in one register (4 levels per
  qubit and coupler, levels <= 9) and reports the crosstalk both - X - Y + idle in error, leakage and conditional phase.
  `SpectatorDrive` drives any element of a register, spectators can sit behind other spectators (`anchor` >= 2), and
  `spectator_flux_line_drive` follows a flux-line tail in time. Bad input throws `std::invalid_argument`: fluxes that are
  not finite, pulse times, steps or padding that are not lengths, a drive of more than 1e7 ns, elements without the
  levels they need, frequencies that are not those of the two pairs or of the coupler, couplings or a pulse left unset,
  two pulses on one element, a target CZ on a spectator that does not exist. The level checks also cover
  `simulate_cz_spectators` and `carry_pulse`, which crashed on some of these inputs.
- `cz_spectator_study --simultaneous` -> `results/cz_simultaneous.{txt,json}` (Alpha-1 v1.1, 38 overlapping pairs): the
  crosstalk is below 9e-6 for 31 of them. For the 7 with Y's mover about 40 MHz above X's target it is 1.6e-5 to 3.7e-5
  of leakage. In the one case scanned it moves by its own size, and can change sign, within +-10 MHz. No budget, cache
  entry or CZ model version changes (`docs/design/cz-spectators.md`).
- Test groups `cz_simultaneous` (64 checks) and `cz_simultaneous_chip` (4 checks, also labelled `slow`), label `pulse`,
  both with the sanitizer reduced mode. The coverage job excludes `cz_simultaneous` (COVERAGE_EXCLUDE).
- Tests for the q36 follow-ups (#85, refs #36), label `pulse`, on the Alpha-1 v1.1 pair 5-1 from the committed cache:
  group `cz_spectator_followups` (simultaneous CZ on the neighbouring pair 4-7, with spectator 4 following its own
  interaction flux; the flux-tail spectator effect on spectator 8, with the step error of a 1e-3 / 200 ns tail from
  `flux_line_eps_eff`; in both the decoupled limit reproduces `simulate_cz`) and group `cz_spectator_ls4` (the opt-in
  term's recipe at Ls = 4, checked against `cz_spectator_term` at Ls = 3 and against
  `results/cz_spectator_level_convergence.txt`; also labelled `slow`). Both have the sanitizer reduced mode of
  `cz_spectators`. Runtimes (g++ 14.2, Release, 8 threads): 17 s and 13 s; reduced mode 14 s and 16 s.
  The coverage job excludes `cz_spectator_followups` (COVERAGE_EXCLUDE): at -O0 it would pass the 600 s cap.
- `spectator.hpp`: `SpectatorQubit::flux_q_move` (default 0, parked): the spectator qubit's extra flux at the flat top,
  following the pair pulse's ramps, to model a simultaneous CZ on the spectator's own pair. With 0 every result is
  the same bits; `spectra` and the internal `diagonalise` take the ramp fraction as a defaulted argument.
- CI: a report-only `coverage (gcc)` job in `.github/workflows/ci.yml`. It is a separate gcc Debug
  build with `--coverage` at `-O0` (no sanitizers), runs `ctest -LE 'smoke|slow' -j$(nproc)` (the
  same exclusion as the PR sanitizer jobs; the `slow` label is from #69; ubuntu-24.04 runners
  have 4 vCPUs) and also `-E` for the `gate_lines` fixture cluster (`gate_lines_measure` is
  labelled slow but is still pulled in as `FIXTURES_SETUP` for `gate_drive_crosstalk` and
  `gate_coupler_t1`) and for the fill-proof strip gates (`gate_ground_strip`,
  `gate_strip_measure`), which time out at their 180 s `-O3`-sized TIMEOUT under `-O0
  --coverage`. It captures lcov (excluding `/usr`, `tests` and third-party paths), writes
  `lcov --summary` to the job step summary with a note that those tests are excluded, and
  uploads `coverage.info` plus the genhtml report as an artifact. The job has
  `continue-on-error: true` and no coverage threshold, so it never gates a merge. It runs on
  `push` and `pull_request` and is skipped on the nightly schedule, like the other PR jobs.
  Per-test CTest `TIMEOUT` properties are rewritten to 600 s (so `ctest --timeout 600` is
  not ignored; a hung test cannot exceed that). The job itself has a 60-minute timeout.
  The compile wrapper does not pass `-fprofile-update=atomic`: the Test step runs every
  process with `OMP_NUM_THREADS=1`, so counters are single-threaded, and separate ctest
  processes already merge `.gcda` via gcc file locking.
  Workflow permissions stay `contents: read`; artifact upload uses the Actions runtime token.
  Existing jobs are unchanged.
- AF-17 control-line lever study (docs/design/af17-control-line-levers.md, `tools/af17_lever_study/`): a handover note
  on the three levers the owner asked for on 17 Dec 2026 to meet the line T1 and drive-crosstalk gates together (a
  wider pitch, a tighter SQUID asymmetry, re-routed data lines), what a check of the rules and of the numbers found,
  and the probes, patches, inputs and logs to reproduce them. Study only: nothing under `include/`, no test, and no
  committed mask, cell file, review or result changes; the tools are not built by CMake or run by CI.
- Opt-in GPU frame sampler (`-DQPUFORGE_GPU=ON`, follow-on to #55; docs/design/gpu-frame-sampler.md): runs with heralded
  leakage (`FrameRunOptions::herald`, every weight rule) and with per-shot impact injection (`FrameRunOptions::impact`,
  with or without a veto) now sample on the GPU too, and so does `run_surgery_frame` / `run_surgery_decoders`. The
  impact's channel probabilities (which need `exp`) are evaluated on the host per impacted shot and the device draws
  against them from the shot's impact generator. Results stay bit-identical to the CPU sampler; decoding stays on the
  CPU. New GPU-build CTest entry `gpu_frame_digest` (the determinism digest with `QPUFORGE_FRAME_GPU=0` and `=1`);
  `gpu_frame_equivalence` / `gpu_frame_fallback` cover heralds, impacts and three surgery operations (243 checks).
  Default CPU build: no change in behaviour, results, cache keys or model versions.
- Hard fill-proof ground-strip gate, `tests/test_layout_strip.cpp`, two CTest entries (`ctest -L gate`):
  `gate_ground_strip` (every ground strip between an XY line and a coupler or bus pad, in the final mask after the
  ground-sliver fill, at least 4 µm, on AF-17, BF-49 and GF-97) and `gate_strip_measure` (the same widths, printed;
  that entry passes). The threshold is a literal in the test; the hard gate also fails if the library sliver
  threshold is looser. A violation prints `FAIL ` and exits 1, and when the check runs to completion also prints
  `GATE_VIOLATION <gate> <chip> <value>`. Until the scs-bot corrected geometry lands, the committed masks fail the
  gate by design (narrowest strip 0 µm on each chip), so `gate_ground_strip` is registered with
  `PASS_REGULAR_EXPRESSION "GATE_VIOLATION"` and the label `expected_fail` (`WILL_FAIL` is not used: a crash before
  the gate is evaluated then fails the test). When the geometry is fixed, flip it to a normal pass-on-exit-0 gate:
  remove `PASS_REGULAR_EXPRESSION` and drop `expected_fail`. In sanitizer builds only (detected
  from `-fsanitize` in `CMAKE_CXX_FLAGS`; there is no project sanitizer option), `gate_strip_measure`
  is not registered and `gate_ground_strip` runs on AF-17 only, still printing `GATE_VIOLATION`.
  Normal gcc, clang and werror builds keep the full three-chip workload; the 4 µm threshold is
  unchanged. This keeps the serial asan+ubsan (gcc) job under its 75-minute limit.
- Fabrication gates, `include/qpuforge/fab_gates.hpp` (not in `qpuforge.hpp`): `FabGates`, `fab_gates(L, flux_mo)`,
  `fab_gates_summary`, `fab_gates_json`; `grover_bar_pH`, `strap_length_um`, `strap_width_um`, `strap_inductance_pH`;
  `kMaxReturnsPerStrap` (1), `kMaxReturnStrap_pH` (30 pH, Finnian's decision, 29 Nov 2026),
  `kStrapThickness_um` (0.5 µm, assumed). Three hard gates on an assembled mask:
  - LVS plane-ground rule: every junction lands island-to-plane and touches no other island's metal (a SQUID on a
    shorted line is in the plane's component, so only the geometric rule sees it); every qubit and coupler SQUID
    (coupler SQUIDs too: Finnian's decision, 29 Nov 2026) ground and every qubit flux short is plane metal (no strap in the path); every flux return is continuous.
  - Strap load / inductance: at most one return circuit per ground strap; at most 30 pH of series strap inductance
    (Grover's bar formula, n straps of the path's mean length at the narrowest strap width) in any return path; every
    ground reaches plane metal.
  - Flux reach: every qubit flux line gives half a flux quantum in its SQUID loop with at most `kMaxHalfFluxQuantum_mA`
    (2 mA), from `flux_coupling`.
- Tests, `tests/test_fab_gates.cpp`, five CTest entries (label `fab`; outside the validation checks):
  `fab_gates_mutants` (a normal test: a synthetic reference cell passes all three gates; the mutants are each caught:
  two coupler SQUIDs sharing one strap, a flux short 80 µm further from the SQUID (I(Φ0/2) 0.57 → 29.5 mA), the qubit
  SQUID landed on the XY pad, and on the shorted flux line; also a 160 µm strap, 126 pH), `gate_lvs_plane`,
  `gate_strap_load`, `gate_flux_reach` (the gates on the committed AF-17 v1.1 mask) and `fab_gates_measure` (the AF-17
  numbers, printed; passes). AF-17 fails all three gates by design: qubit SQUIDs on plane metal 0/17, coupler SQUIDs
  7/24, flux shorts on plane metal 0/17, 24 coupler junctions touching their coupler flux line; up to 28 returns on one
  strap and 363 pH in one return path (SQ15); the flux lines carry no current past their short (one etch aperture).
  The three AF-17 gates are temporary hard gates pending the scs-bot/fab-readiness geometry, not relaxed gates: label
  `expected_fail`, and `PASS_REGULAR_EXPRESSION "GATE_VIOLATION"` (no `WILL_FAIL`). The program prints
  `GATE_VIOLATION <gate> AF-17 <value>` (e.g. `GATE_VIOLATION strap_load AF-17 363pH,28-returns-per-strap`) only after
  its AF-17 count asserts pass and the gate has fully run and found a violation, so a crash or an early exit fails the
  entry. When the geometry lands, replace the regex with `FAIL_REGULAR_EXPRESSION "FAIL "` and drop `expected_fail`.
  I(Φ0/2) with no current past the short is reported as `inf`.
- Hard control-line gates, `tests/test_layout_gates.cpp`, three CTest entries (`ctest -L gate`): `gate_drive_crosstalk`
  (worst XY drive crosstalk at most 10 %, main's `kMaxDriveCrosstalk`; not 5 %) and `gate_coupler_t1` (the T1 limit the
  XY line puts on a coupler at least 10× the longest qubit design T1, `kLineT1Margin`), plus the fixture
  `gate_lines_measure` that computes the control-line budget once and prints the numbers (that entry passes). The
  thresholds are literals in the test, and each hard gate also fails if the library constant is looser. A violation
  prints `FAIL ` and exits 1, and when the check runs to completion also prints `GATE_VIOLATION <gate> <chip> <value>`.
  These are hard gates, not relaxed ones. Until the scs-bot corrected geometry lands, the committed masks fail both by
  design, so the hard gates are registered with `PASS_REGULAR_EXPRESSION "GATE_VIOLATION"` and the label `expected_fail`
  (`WILL_FAIL` is not used: a crash before the gate is evaluated then fails the test). A completed violation also
  prints `expected_fail:` (thresholds not met, pending the scs-bot geometry). `ctest --output-on-failure` hides that
  on a pass, so the CI jobs that run the suite append `tools/expected_fail_summary.py` to the log and the job summary.
  When the geometry is fixed, flip each to a normal pass-on-exit-0 gate: remove `PASS_REGULAR_EXPRESSION` and drop
  `expected_fail`. In sanitizer builds only (detected from `-fsanitize` in `CMAKE_CXX_FLAGS`; there is no project
  sanitizer option), all three entries stay registered with the same command, labels, regex and timeout, but are
  `DISABLED` and labelled `sanitizer_disabled`: there is no sanitizer-safe reduced fixture, `gate_lines_measure` is
  about 552 s under gcc ASan, and the hard gates read the fixture that measure writes (running them without the file
  prints no `GATE_VIOLATION` and would fail the job). That keeps the asan/ubsan jobs and sanitizers-nightly green.
  `gate_lines_measure` also has the `slow` label from PR #69. Regular jobs run `ctest -LE smoke`, so `slow` does not
  drop it there. Normal gcc, clang and werror keep the full set enabled; the thresholds are unchanged. The fill-proof
  strip gate remains the `#63` entries in `test_layout_strip.cpp`.
- `tools/gds_preview.py` writes reproducible SVG/PDF files (fixed `svg.hashsalt`, no `Date` metadata): two renders of
  the same GDS are byte-identical (matplotlib 3.10.9). The committed SVGs are re-rendered with the next mask regeneration.
- `spectator.hpp` (included by `pulse.hpp`): `SpectatorQubit`, `make_spectator`, `designed_g12`, `SpectatorCZSystem`
  (pair + k spectators with their couplers; parity blocks; optional cap on the summed level number), `spectator_dressed`,
  `spectator_cz_crossing`, `carry_pulse` (moves the calibrated interaction flux by the shift of the |11>-|20> crossing),
  `simulate_cz_spectators` (dense or Chebyshev propagation; pair-block, traced and whole-register metrics),
  `process_fidelity_free_z`, `cz_err_2q_free_z`, `spectator_crossing` (one Landau-Zener passage, simulated and predicted),
  `cz_spectator_term`.
- `device.hpp`: `SpectatorCZSpec` / `ChipDesign::spectators` (design JSON `tunable_coupler.spectators`, written only when
  enabled). `pulse.hpp`: `CZCalibration::spectators_modeled`, `err_spectator`, `leak_spectator_sim` (calibration JSON
  keys only when enabled); `qpuforge cz` reports the term when on.
- `examples/cz_spectator_study.cpp` (no smoke test; `--smoke` runs a reduced set).
- Tests: group `cz_spectators` (label `pulse`, 21 checks, 155 s on 16 threads with g++ 16.2.0; the whole `pulse` label 317 s).
- `layout.hpp`, measurement only: the Phase A measurements of PR #28 (`440d5d0`) are back on `main`, without its
  gates, so that the gate tests can be built on `main`. Restored as in #28: the chip-level control-line budget
  (`LineBudget`, `line_budget(D, R, L, m, f_coupler_GHz, mo)`: XY and flux-line T1 limits, coupler T1 limit through the
  XY line `min_T1_coupler_us` / `ratio_coupler` / `worst_coupler`, drive crosstalk `max_drive_crosstalk` /
  `worst_crosstalk`, drive power, flux crosstalk, half-flux-quantum current; `line_budget_summary`, `line_budget_json`),
  `kMaxDriveCrosstalk = 0.10` as one named constant (10 %, decided by Finnian Bond 2026-11-28), `control_window`,
  `flux_coupling`, `PanelSolution`, and the ground-quality, junction-ownership and strap measurements of
  `ConnectivityReport` (`ground_ok()` and its counts). Report-only: `ConnectivityReport::clean()` stays the net check
  (`nets_clean()`), no test or program fails on `ground_ok()`, `LineBudget::ok()` or the line gates, `qpuforge gds`
  exits as before, and `connectivity_summary` / `connectivity_json` and the reviews' cell line budget print what they
  printed before. The hard gates are QA's gate tests and the fab checks that follow.
- Tests: group `layout_checks` (label `layout`, 35 checks on synthetic layouts, about 1 min under ctest), as in #28 except that
  `clean()` is asserted to be the net check.
- `fluxline.hpp`:
  - `FluxLine` (first-order sections, `FluxSection`, in cascade with the step response 1 + a exp(-t / tau), a
    single-pole low-pass, a delay), `FluxLineFilter` (its response to a held drive in closed form), `FluxAwg` (sample-and-hold, DAC resolution),
    `FluxChannel`, `Predistorter` (digital first-order inverses of a fit of the line), `flux_line_output` (the flux a
    channel delivers for a train of pulses).
  - `CZDrive`, `simulate_cz_drive` (the propagator and fidelity of `simulate_cz` for any mover and coupler flux),
    `cz_ideal_drive` (reproduces `simulate_cz`), `CZFrame`, `cz_frame`, `cz_fidelity_in_frame` (the fidelity with virtual Z
    gates calibrated in another context), `cz_offset_response` (added error per unit of constant flux offset, with free
    and with fixed virtual Z gates).
  - `FluxSetup`, `cz_gate_drive`, `cz_train_drive` (a gate on two channels, on its own or inside pulse trains),
    `cz_matched_command` and `flux_amplitude_scale` (the amplitude calibration on a distorted line), `cz_system_of` (the
    pair system of a stored calibration), `cz_starts` (CZ start times of a compiled program).
- `pulse.hpp`: `pair_system` (the system `design_pair_system` builds for a given direct coupling; no change of arithmetic).
- `examples/flux_distortion_study.cpp` and its smoke test (`smoke_flux_distortion_study`).
- Tests: group `flux_predistortion` (label `pulse`, 32 checks, about 3 s). 807 validation checks in all, in 50 groups;
  `results/test_output.txt` is a run of all of them, 0 failed.
- q17, FEM reference cross-check scaffold (decided by Finnian Bond 2026-11-28: both Elmer and Palace; deviation
  reported first, tolerance enforced later). `fem.hpp` (not in `qpuforge.hpp`; include it with `layout.hpp`):
  `FemReference`, the `qpuforge.fem_crosscheck.v0` reader / writer (`reference_from_json`, `reference_to_json`,
  `load_reference`), `import_elmer` (`CapacitanceMatrix.dat`, lumped → Maxwell), `import_palace` (`terminal-C.csv`),
  `FemTolerance` (`enforced = false`), `compare_fem`, `circuit_of`, `comparison_summary`, `comparison_json`.
  `docs/DATA_CONTRACT.md` §6. Test group `fem` (label layout) with synthetic fixtures in `tests/data/fem/`. No solver
  is a build dependency; no committed number changes.
- q18, opt-in flux-line distortion term (docs/design/flux-line-distortion.md; decided by Finnian Bond 2026-11-28:
  additive to `residual_ctrl_err`, off by default, no regeneration). `device.hpp`: `FluxTail`, `FluxLineSpec`,
  `ChipDesign::flux_line` (design JSON `tunable_coupler.flux_line`, written only when enabled). `pulse.hpp`:
  `flux_line_eps_eff`, `flux_distortion_err`, `CZCalibration::distortion_modeled`, `flux_eps_eff`, `err_distortion`
  (added to `err_ctrl`, hence `err_2q_ctrl`, when on; `cz_calibration_json` writes the two values only when on).
  `qpuforge cz` prints the term when on. Off, every output is unchanged; the CZ cache key and `CZModel::kVersion` are
  unchanged. Test group `flux_line` (label pulse; its checks are not in `results/test_output.txt`, which is not
  regenerated).
- `layout.hpp`:
  - `detail::place_ground_straps` (`detail::Strap`, `detail::IslandIndex`, `detail::island_index`,
    `detail::foot_comp`, `detail::UnionFindLite`; `kStrapW`, `kStrapMaxSpan`, `kStrapLinePenalty`,
    `kStrapCouplerPenalty`): ground straps (modelled airbridges, GDS layers 4 = span, 5 = feet) that tie every floating
    ground fragment and every shorted-line pocket to the ground plane, chosen by Kruskal over candidate straps. A strap
    never spans a qubit; it may span lines, coupler bodies and bus strips. `ChipLayout::straps`.
  - Unreachable ground fragments smaller than `kRemoveFragmentUm2` (2500 µm²) are etched away
    (`ConnectivityReport::fragments_removed`).
  - `ConnectivityReport::straps`, `straps_landed`, `strap_lines_crossed`, `strap_couplers_crossed`; `clean()` now also
    requires every strap to land.
  - `qubit_control_lines` (`kXYEnd`, `kXYLevel`), `line_coupling` (`LineCoupling`), `line_budget` (`LineBudget`,
    `kLineT1Margin`), `line_budget_summary`, `line_budget_json`: the qubit's capacitance to its XY line and to its
    shorted flux line (each panel weighted by sin(βz) from the short), and the T1 limit of each line at every qubit's
    idle frequency against its design T1. The reviews record it under `layout.control_lines`.
  - `extract_capacitance(..., excite, panel_charge)`: optional per-panel charges (`PanelCharge`).
  - `kSquidGap`, `kTongueW`: the qubit SQUID's span and ground-lead width.
- Gate criterion `connectivity` in the three reviews; `drc` now includes the mask width/space check; the control-line
  budget is printed and recorded (`layout.control_lines`), not gated.
- Tests: `layout_geometry` checks the strap placer (a pocket gets one strap, never over a qubit; a pocket ringed by a
  qubit gets none); `layout_presets` requires each committed chip to be connectivity-clean, with one junction per qubit
  and coupler and one flux line per qubit, and DRC 0 + 0. Four checks more than before (one and three).
- `docs/design/mask-connectivity.md`.
- `layout.hpp` (earlier in this cycle):
  - `detail::fill_ground_slivers`: mask clean-up that merges two cut-outs separated by a strip of ground narrower than
    the minimum (projection metric). It removes ground only; a gap that touches island metal is left to the DRC.
  - `detail::guarded_fill`: the clean-up with a connectivity guard: a fill that would cut ground off the ground plane
    is undone, and the DRC reports the neck it leaves. (`assemble_chip` no longer uses it: see Changed.)
  - `detail::metal_map` (`MetalMap`): exact connected components of the metal (outline minus etch) by scanline and
    union-find.
  - `ConnectivityReport` (`ChipLayout::conn`), `connectivity_summary`, `connectivity_json` (LVS-lite): conductors
    sharing metal, conductors on the plane, shorted lines (resonators, qubit and coupler flux lines) reaching the plane,
    floating ground fragments, junctions joining an island to the plane, ground straps. The reviews record it under
    `layout.connectivity` and gate it.
  - `detail::etch_of` (cut-outs minus metal, factored out of `assemble_chip`); `cell_ground_holes` (the same clean-up
    on the ground cut-outs of the extraction cells).
  - `set_bus_knob` / `bus_knob`, `kBusRetract`, `CouplerGeom::g_b` (`bus_end_gap_um` in the cell file),
    `CouplerGeom::bus_gap()`, `CouplerGeom::bus_tbar()`, `LayoutTargets::G_md_renull_margin`.
- `pulse.hpp`: `CZModel::leak_limit`, `CZModel::coh_limit`, `CZModel::leak_weight`;
  `optimize_cz(..., leak_weight, leak_limit, coh_limit)`.
- `alpha1_v11_review`: the Alpha simulation gate computed from per-pair maxima (`exit_criteria`), the extraction errors,
  the re-null check and the connectivity report.
- Tests: `layout_geometry` (bus knob, shorted staircase end, ground-sliver fill, metal map, guarded fill) and
  `layout_presets` (the three committed chips: placement clean, DRC 0 + 0, connectivity clean, extraction on target,
  exchange re-nullable; label `layout`, a few minutes). `pulse_cz` checks the two pair classes with the most leakage with and without the fallback.
- `docs/design/cz-leakage.md`.
- `unionfind.hpp`: `UnionFindDecoder`, Delfosse-Nickerson union-find with weighted growth and peeling
  (docs/design/union-find-decoder.md), with its work arrays `UFScratch`. `DecodeMethod::UnionFind`,
  `MatchingDecoder::union_find()`, `DecodeScratch::uf`; `qpuforge qec --decoder uf`.
- `qec.hpp`:
  - Heralded leakage (docs/design/heralded-leakage.md): `HeraldSpec` in `FrameRunOptions` (3-state readout of the
    measure qubits with a herald fidelity and a false-herald rate), `MatchingDecoder::decode_scaled` (exact matching on
    a per-shot re-weighted graph), `herald_touch_edges`, `herald_footprints`, `MemorySetup::herald_edges`.
    `qpuforge qec --herald [--herald-fidelity F] [--herald-false P] [--herald-factor X] [--herald-rule footprint|detector]`.
    The herald options need `--herald`; `--herald-fidelity`, `--herald-false` and `--herald-factor` are in [0, 1].
  - Impact injection and veto (docs/design/impact-veto.md): `ImpactSpec` and `VetoSpec` in `FrameRunOptions`,
    `BurstSpec::radius`, `impact_shot_seed`, `calibrate_veto`, `burst_floor_veto`. `qpuforge qec --bursts --veto
    [--veto-window R] [--veto-radius L] [--veto-false P] [--impact-p P] [--burst-radius L]`. `--veto` needs `--bursts`
    and these options need `--veto`; `--veto-false` and `--impact-p` are in [0, 1], `--veto-window` >= 1, and
    `--veto-radius` and `--burst-radius` >= 0.
  - `MemoryResult`: herald counts, impact and discard counts, `p_logical_kept`, `eps_kept`, `veto_hist`.
  - `MemorySetup::sim_xy`, `det_xy` (lattice positions); `FrameProgram::FMoment::known` (known basis state per slice).
  - `enumerate_faults_direct`: the 0.4 sparse enumeration, kept for timing comparisons.
- Tests: groups `union_find`, `heralds`, `impact_veto` (label qec); `fault_enumeration` now also checks the linear-time
  version and its scaling (a deterministic work count: the optional `steps` output of both enumerations); the
  thread-count determinism digest covers union-find, heralds, and impacts with the veto.
- `unionfind.hpp`: `StreamingUnionFind` and `StreamScratch`, sliding-window decoding over rounds with a commit region
  (docs/design/streaming-union-find.md); `FrameRunOptions::stream`; `DecodeScratch::stream`;
  `MemoryResult::stream_window_us_mean` and `stream_window_us_max`. `qpuforge qec --decoder uf-stream [--window W]
  [--commit C]` (6 and 3 rounds by default; both need `--decoder uf-stream`, and `--commit` must be smaller than
  `--window`). Test group `streaming_uf`; `decoder_study` section 5 (d = 7, 50 rounds).
- `surgery.hpp`:
  - Multi-patch geometry: `SurgeryLattice` (patches and merged regions on one qubit lattice), `region_faces`.
  - Schedules: `SurgerySchedule` / `SurgeryPhase`; `build_surgery` writes the circuit and derives the detectors across
    merges and splits, the reference bits and the classical-bit bookkeeping.
  - Protocols: `surgery_parity` (logical Z_A Z_B or X_A X_B measurement), `surgery_cnot` (three-patch CNOT with
    Pauli-frame corrections), `surgery_memory` (one patch), `surgery_experiment` (by name).
  - `StabilizerTableau`, `tableau_records` and `check_surgery_noiseless`: noiseless verification of detectors and
    observables on random measurement branches.
  - `surgery_chip`: a chip for the lattice with Alpha-1 v1.1 or Beta-1 physics.
  - `prepare_surgery`, `surgery_fault_signatures`, `run_surgery_frame`: one detector error model and exact matching
    decoder per observable, and the Pauli-frame Monte Carlo (thread-count independent).
- CLI: `qpuforge surgery [--op zz|xx|cnot] [--d 3,5] [--input ..] [--readout Z|X] [--chip beta1|alpha1_v11] ...`.
  `--op`, `--readout` and `--chip` are choices, `--d` takes odd distances from 3 to 15, and `--readout` applies to
  `--op cnot` only. Exit status 3 when a noiseless check fails.
- `examples/surgery_study.cpp` and `results/surgery_study.{txt,json}`; `docs/design/lattice-surgery.md`.
- Tests: `surgery` and `surgery_cnot` groups (82 checks); the determinism guard also covers
  `run_surgery_frame` (the ZZ measurement and the three-patch CNOT); a smoke entry for the study; `cli_*surgery*` guards
  for the command line (outside the validation checks).
- `surgery.hpp`, joint decoding: `SurgeryFault` and `surgery_faults` (each fault mechanism with its decoded detectors,
  a mask of the observables it flips and, on request, its detectors of the other Pauli type); `JointEdge`, `JointDEM`
  and `build_joint_dem` (one edge per detector pair: the probability of all its mechanisms, the mask of the most
  likely class, and counts of the edges and of the probability that one mask cannot represent); `SurgerySetup::jdem`
  and `SurgerySetup::joint`, a `MatchingDecoder` whose `decode()` returns the mask of all observables from one
  matching, or from one union-find pass with `DecodeMethod::UnionFind`.
- `surgery.hpp`, correlated decoding: `prepare_surgery(..., correlated = true)` builds a union-find decoder on the
  detectors of the other Pauli type and, for each of its edges, the joint-graph edges that share mechanisms with it.
  `SurgeryDecoder::Correlated` decodes the other type first, lowers the weights of the correlated edges to their
  conditional probability and runs exact matching on the joint graph.
- `surgery.hpp`: `SurgeryDecoder` (`Separate`, `Joint`, `SeparateUF`, `JointUF`, `Correlated`),
  `surgery_decoder_name`, and `run_surgery_decoders`, which decodes the same shots with several decoders and returns
  for each the error per observable, the shots with any observable wrong, the shots that differ from, are fixed or are
  broken relative to the first decoder, and the decode time per shot. `SurgeryResult` gains `decoder`, `decode_ns`,
  `differ`, `any_fixed` and `any_broken`.
- `surgery.hpp`, rules for the hints of two-pass decoding: `decode_correlated` is now the one decoder behind
  `SurgeryDecoder::Correlated` and `CorrelatedUF` (the second pass is a parameter). `CorrelatedOptions` holds the
  rules for the edges that one first-pass edge names: `HintSupport` (an edge needs a fired detector at one of its
  ends; a group in which no edge has one passes whole), `exclusive` (no two of them into one detector that did not
  fire, or into the boundary) and `HintWeights` (weighed against the likeliest of them). Its other switches are
  variants that the study measures and that are not the default: more than two passes, hints from every fully grown
  edge of the first pass, softened hints. `CorrelatedOptions::unfiltered()` is the decoder before the rules.
- `surgery.hpp`: `sweep_single_faults` and `sweep_fault_pairs` decode chosen faults with and without the hints, which
  shows a loss of distance that a Monte Carlo run at the chip's own noise hides. `run_surgery_decoders` takes options
  per decoder (`SurgeryDecoderSpec`), so one run compares several rules shot by shot, and `SurgeryResult::worse_than`
  counts the shots that one decoder gets wrong and another right. `run_correlated_profile` counts the operations of
  both passes and of the hint transfer between them, and prices them with `UFCostModel` (new members `hint_fixed`,
  `hint_row`, `hint_pair`, `hint_kept`).
- CLI: `qpuforge surgery --hints filtered|unfiltered` for the two-pass decoders.
- `examples/correlated_uf_study.cpp`, `results/correlated_uf_study.{txt,json}` and
  `docs/design/correlated-union-find.md`.
- Tests: group `correlated_uf` (63 checks, label `qec`) and 13 more checks in `surgery_joint` (84 now). The
  thread-count determinism digest and the GPU sampler's test cover the new decoder (the GPU test has not run on a
  device since). CLI guards for the two options, and a smoke run of the study (`smoke_correlated_uf_study`).
- `surgery.hpp`, routing: `surgery_parity`, `surgery_cnot`, `surgery_experiment` and `surgery_cnot_reference` take a
  `gap` (odd, default 1). With `gap` > 1 the patches are joined through a routing strip, d wide and `gap` long, which
  is merged with both patches for the measurement and read out at the split. Strips are straight.
- CLI: `qpuforge surgery --gap G` (odd, 1 to 15) and `--decoder separate|joint|uf|joint-uf|correlated|all`; `all`
  decodes the same shots with every decoder and prints decode times. Both are in the option table, the usage and the
  `cli_*` guards (`cli_surgery_even_gap`, `cli_surgery_bad_decoder`, `cli_ok_surgery_routing`, `cli_exit_status`).
- `examples/surgery_study.cpp`: section 4 (the shots of section 2 decoded with every decoder), section 5 (noiseless
  check and logical error against the strip length, Beta-1 physics, strips of 1, 3, 5 and 7 at d = 3 and 5) and
  section 6 (chip account for d = 5 patches and their routing region: qubits, couplers, feedlines, lines, design
  frequencies, collisions, fabrication Monte Carlo). `results/surgery_study.{txt,json}` regenerated; sections 1 to 3
  are unchanged.
- Tests: `surgery_joint` (57 checks) and `surgery_routing` (51 checks) groups. The determinism guard also covers
  `run_surgery_decoders` with every decoder and a routed XX measurement.
- `compiler.hpp`: `ScheduledOp` and `CompileOptions::retime`, an optional hook that receives the per-qubit ASAP schedule
  before it is cut into time slices and may move ops later. `compile()` checks the result (same ops, nothing earlier,
  durations, per-qubit order and no overlap kept, finite times) and throws otherwise. Without a hook nothing changes.
- `surgery.hpp`, just-in-time preparation: `build_surgery` records the qubits that join a region at a phase boundary
  (`SurgeryJoin`, `SurgeryExperiment::joining`), and `prepare_surgery` releases each one only when the rest of its
  region has finished the previous phase, then schedules the program as soon as possible again
  (`surgery_detail::retime_joining`, `surgery_detail::asap_with_release`; `SurgerySchedule::just_in_time`, on by
  default). `SurgeryTiming` (`SurgerySetup::timing`): the joining qubits, the ops delayed, how far ahead the qubits would
  be ready as soon as possible and are ready now, and the as-soon-as-possible length. `qpuforge surgery` prints the
  joining qubits and how early they would be ready.
- `surgery.hpp`: `SurgeryResult::differ_with`, the shots where a decoder's prediction differs from each decoder of the
  same run.
- `examples/surgery_study.cpp`: in 5b the logical that crosses the strip (ZZ on |++⟩ decoding X_A X_B, XX on |00⟩
  decoding Z_A Z_B) and, per point, the joint graph's mixed-mask edges and the shots where joint and separate
  union-find differ; 5c, the merge outcome and the crossing logical against the number of merged rounds (d, d + 2,
  d + 4) through a strip of 5; in section 4 the joint against separate union-find count; in section 6 the account at
  d = 3 as well and the fabrication Monte Carlo on every d = 5 lattice; a summary of what just-in-time preparation does
  to the durations. New JSON fields: `joining_qubits`, `joining_ahead_asap_ns`, `duration_asap_ns`, `differs_from`,
  `merged_rounds`, and `undetectable_logical` for routing points.
- Tests: in `surgery_joint`, a shot-by-shot recount of every tally of `run_surgery_decoders`, a hand-made graph on which
  union-find and matching disagree, `build_correlations` on a hand-made fault list, the fault masks against the
  per-observable enumeration, and the pairwise differences between decoders; in `surgery_routing`, a frozen digest of
  94 adjacent-patch experiments, the strip-length bound, the just-in-time schedule (margins counted independently,
  a CNOT with two separate rounds, the hook contract of `compile()`, a 100,000-shot comparison) and the d = 5 chip
  account. The determinism guard covers the pairwise differences and the just-in-time setup. CLI guards that decode
  shots with each decoder (`cli_ok_surgery_decoder_*`, `cli_ok_surgery_decoders_all`) and reject inputs that cannot be
  run (`cli_surgery_bad_input`, `cli_surgery_mixed_inputs`, `cli_surgery_no_observable`).
- `tools/results_policy.json` lists `results/surgery_study.{json,txt}`; the full tier of `check_reproducibility.py`
  runs `surgery_study --smoke` and compares the shot-independent fields of every entry it shares with the committed
  file (`compare_surgery_points`), and `compare` masks the study's decode times and runtime.
- `surgery.hpp`, correlated union-find: `SurgeryDecoder::CorrelatedUF` runs the two passes of the correlated decoder
  with union-find in the second as well (the lowered weights as the edge lengths of that call; `decode_scaled` with
  `DecodeMethod::UnionFind`). `surgery_decoder_two_pass` tells the two correlated decoders apart from the others.
- `surgery.hpp`, cost model: `run_surgery_uf_profile` (`SurgeryUFProfile`) decodes the shots of `run_surgery_decoders`
  with the operation counters of `unionfind.hpp` on, for joint union-find and correlated union-find (each shot one
  window), and turns the counts into cycles with `UFCostModel`. It returns histograms of the counts and of the cycles
  per shot (the reaction time with an idle decoder) and the decision time of the final round when the shots of a block
  follow each other. The counts and cycles are integers and each block's stream runs in order on one thread, so the
  result does not depend on the thread count.
- `surgery.hpp`, fault distance: `surgery_fault_distance` (`SurgeryFaultDistance`), the smallest number of single-fault
  mechanisms that flip a decoded observable and no decoded detector (the shortest odd cycle of the decoders' graph),
  with the mechanisms of one shortest cycle.
- `surgery.hpp`, routes with bends:
  - Regions: `SurgeryRect` and `SurgeryRegion::more` (a region is the union of rectangles, each with the boundary
    type of its outer edges); `SurgeryRegion::in_main`, `edge_of` and `cells`. `region_faces` decides every face next to
    the region by how many of its data are inside and refuses pinches, type changes along an edge, mixed concave corners
    and convex corners that would leave a data qubit unprotected. `make_surgery_lattice`, and `build_surgery` for the
    regions of the phases, also check the whole region (`surgery_detail::check_region`, `check_merged_region`): one
    piece, no hole, patches met only at their top or bottom (ZZ) or left or right (XX); with route rectangles also
    whole patches, two patches at least on every piece of route, and boundaries of the right type. A region with route
    rectangles that passes measures the parity of the patches that each piece of route joins, and nothing else.
  - Builders: `surgery_parity(..., gap, shift)` (an S: patch B moved sideways, the route bending twice through a band
    `gap` deep) and `surgery_parity_bus` (a U: two side-by-side or stacked patches merged through a bus along them).
    Bands and buses are 3 to 99 deep, shifts up to 98 and patches on a bus up to 99 apart (`surgery_detail::kMaxBend`).
    `surgery_detail::notch_corners` and `remove_cell` leave out the corner data qubits the face rules refuse;
    `surgery_detail::route_path` finds the route qubits of the conserved product.
  - CZ order: `surgery_detail::orient_route_hooks` (`SurgerySchedule::hook_aware_routes`, on by default) gives the
    other order to the route faces of the merge's type on anti-diagonal chains with no patch face
    (`surgery_detail::route_free_chains`, `turn_face`), so that their hook errors run along the band, if that raises
    the merged region's distance in a model with hooks (`surgery_detail::hook_distance`: errors on single data and the
    hooks of weight-4 faces, against logicals from a GF(2) kernel, `gf2_logicals`); otherwise every face keeps the
    patches' order. The study's S bands d deep take the turned orders (those 2d − 1 deep already reach d with the
    patches' orders), its U buses d and 2d − 1 deep keep the patches' orders, and an XX bus 6 deep at d = 5 is turned.
    `surgery_patch_orders` rebuilds an experiment with the patches' orders everywhere.
- CLI: `qpuforge surgery --decoder correlated-uf` (also in `all`), `--shift S` (zz, xx: an S route through a band
  `--gap` deep) and `--bus DEPTH` (zz, xx: a U route, the patches `--gap` apart). In the option table, the usage and the
  `cli_*` guards (`cli_ok_surgery_shift`, `cli_ok_surgery_bus`, `cli_surgery_odd_shift`, `cli_surgery_shallow_bus`,
  `cli_surgery_shift_and_bus`, `cli_surgery_cnot_bus`, `cli_surgery_shallow_band`, and the decoder guards).
- `examples/surgery_study.cpp`: correlated union-find in section 4; section 4b, the union-find decoders on the hardware
  cost model (cycles per shot, reaction time and stream decision time against the operation's duration); section 5d,
  routes with bends: (a) geometry, noiseless check and the hook model's distance with each order, and the choice
  against every subset of the free chains for 96 S and U routes at d = 3 and 5 (U every depth from 3 to 2d + 1 with
  the patches one apart, S every odd depth in that range and every even shift from 2 to 2d); (b) the fault distance of
  every decoded observable (with the hook model's for the conserved product) and the logical error, for S routes with
  hook-aware and patch orders and U routes d, d + 1 and 2d - 1 deep, against straight strips of the same depth; in
  section 6 three lattices more (a bus below two side-by-side patches, the same patches with the straight strip as well,
  an S). New JSON sections `uf_cost`, `bends_noiseless_check`, `bends_hook_model` and `bends`, compared by
  `check_reproducibility.py` on their shot-independent fields.
- Tests: group `surgery_bends` (42 checks, labels `qec` and `slow`), with straight strips 3 and 5 frozen by a digest
  of 112 circuits computed on `main` before routes with bends; in `surgery_joint` (92 checks, 21 more) the new decoder
  in the shot-by-shot recount, its gain over joint union-find, the cost profile against the decoders on the same shots
  and against a shot-by-shot recount of its cycle and stream accounting and of its predictions, and the fault distance
  of every d = 3 observable. The determinism guard covers the new decoder, the cost profile and a ZZ measurement through a bus.
- Tests: `cli_*` guards (label `unit`) for unknown options, missing values, malformed numbers and choices, repeated and
  extra arguments, one accepted invocation per command with every option given (two for `new`, a topology and
  `--preset`; three for `qec`: the burst options, then the decoding options and the streaming decoder at non-default
  values, matched against what the run echoes), the materials options, failed writes and the exit statuses;
  `cli_exit_status` also checks every option dependency and value range of `qec` and `analyze` on a chip file that does
  not exist (exit 1 before any file is read).
- `materials.hpp`: `load_materials` / `materials_from_json` read and check a `forge.materials.v0` sidecar, and
  `apply_materials` writes it into a `ChipDesign`. The sidecar's `Q_dielectric` (unit `dimensionless`) sets
  `ChipDesign::Q_dielectric` and its `junction_gap_ueV` (unit `ueV`) sets `ChipDesign::gap_ueV`; a value must be
  finite and > 0. With `MaterialsApplyOptions::use_loss_tangent`, a `loss_tangent` sets
  `Q_dielectric = 1 / loss_tangent` (the uniform-loss model of `analyze()`) when the sidecar's `Q_dielectric` is null
  or absent. A null value, such as each of atomforge's placeholders, changes nothing. `Rn_spread_pct` and the
  environment fields are never taken from a sidecar. The returned `MaterialsReport` has one line per quantity, applied
  or skipped, with the reason. A wrong schema, an unknown quantity, a wrong unit, a bad value or a mismatched `maps_to`
  throws `std::runtime_error` before the design is changed.
- CLI: `analyze --materials <sidecar.json> [--loss-tangent]` applies a sidecar, prints one line per quantity, then
  prints the device report. The chip JSON file is not changed. `--loss-tangent` without `--materials`, and an empty
  `--materials` value, are usage errors (exit 1), reported before any file is read.
- CLI: `--materials <sidecar.json> [--loss-tangent]` is also accepted by `run`, `budget`, `fab`, `qec`, `cz`, `synth-chip`
  and `hwgate`, through one shared loader, so a sidecar value reaches the emulators and the logical-error runs and is no
  longer silently dropped by a sub-command that did not know the flag. `layout` and `gds` declare it only to refuse it
  (a usage error, exit 1; they draw the chip from the chip JSON). When a sidecar changes `junction_gap_ueV`, the report line says that each qubit keeps its
  `Rn_kOhm`, so `E_J` and `f01` scale with the gap.
- Tests: the `materials` group (label `unit`, 25 checks), with sidecar fixtures in `tests/data/`, among them
  atomforge's placeholder sidecar byte for byte. Outside the validation checks: the `cli_materials`,
  `cli_materials_placeholder`, `cli_materials_loss_tangent`, `cli_materials_loss_tangent_opt_in`,
  `cli_materials_refused` and `cli_usage_materials` CLI guards, plus `cli_materials_fab`, `cli_materials_run`,
  `cli_materials_budget`, `cli_materials_run_refused`, `cli_materials_layout_refused`, `cli_materials_gds_refused`,
  `cli_materials_qec`, `cli_materials_cz_missing_chip`, `cli_materials_hwgate_missing_chip` and `cli_loss_tangent_alone`
  for the other sub-commands. `test_qpuforge` is built with `QPUFORGE_TEST_DATA`, the path of `tests/data`.
- `qec.hpp`, a leakage prior in the detector error model (docs/design/leakage-prior.md), opt-in:
  - `apply_leakage_prior(M)`, `build_leakage_prior`, `LeakagePrior` (`MemorySetup::leak_prior`): every consequence of
    leakage, with the probability that it happens in a shot, combined with the Pauli faults on the edges of the model;
    the decoder is rebuilt. `apply_leakage_prior(M, &heralds)` keeps only what silent readouts leave of it, for a
    decoder that uses those heralds; other uses of such a setup are refused. With derived weights a herald on top of a
    prior replaces what the weights hold for its readout; the fixed factors multiply the weights as before.
  - A consequence that would flip the bit of a readout at which the qubit is leaked does not flip it, because that
    readout is an assignment. The prior and the herald model take the edge of what is left from one rule
    (`frame_detail::LeakedReadout`), so a herald finds the prior's part on the edges that it re-weights.
    `LeakagePrior::moved_mass` and `unmoved_mass` count these consequences. With leaking data qubits and DQLR that
    transfers the leakage they are 11% of the prior. There the prior saves 8% of the failures without heralds (d = 5,
    ten times the leakage); with these consequences on the edge that they have without leakage it had no resolved gain.
    With a plain reset, where the qubit is read leaked again and again, both models leave them on that edge.
  - `leakage_defects` and `expected_defects`: the detection events that leakage causes, followed one excitation at a
    time, and those that an edge model predicts. `frame_detail::leak_faults`, `leak_events`.
  - `ShotRecord::leaked`: the leakage excitations of every shot, so that a comparison on the same shots can be split
    into those without and with leakage.
  - `qpuforge qec --leak-prior`: the prior in the runs with and without heralds and in the impact veto. The burst
    profile and the state-vector check are decoded without it.
  - `examples/leak_prior_study.cpp`, `results/leak_prior_study.{txt,json}`, `docs/design/leakage-prior.md`.
  - Tests: group `leak_prior` (75 checks, label `qec`; among them, for every heralded bit, that the prior and the herald
    model have each consequence on the same edge), CLI guards `cli_leak_prior*`, new terms in the thread-count
    determinism digest.
- `qec.hpp`, herald weights derived from the leakage model (docs/design/derived-herald-weights.md):
  - `HeraldSpec::derived`; `HeraldModel` (`MemorySetup::herald_model`), `build_herald_model`, `prepare_herald_model`.
    Per heralded readout: the probability that the qubit was leaked, and the probability of a fault on each
    decoder-graph edge given that it was. Weights are log-likelihood ratios; an edge more likely than not is applied.
  - `frame_detail::leak_chain` (`LeakChain`): one leakage excitation followed through the circuit with the sampler's
    transitions (forward pass, backward smoothing per readout, forward continuation).
  - `fault_signatures(F, E, list, steps)`: the linear-time enumeration for any list of mechanisms.
  - `qpuforge qec --herald --herald-weights fixed|derived` (default `fixed`; `--herald-factor` and `--herald-rule`
    apply to `fixed` only).
- Data-qubit leakage heralding (docs/design/data-leakage-herald.md): `LeakageSpec::dqlr_transfer` (`dqlr_transfer` in
  the chip JSON, written only when set), `NoiseModel::dqlr_transfer`, `FrameProgram::dqlr_transfer`,
  `FrameProgram::FMoment::dqlr_to`. The DQLR pulse leaves the leakage on the measure qubit, and that qubit's next
  3-state readout heralds it. `qpuforge qec --leakage-removal lrr+dqlr --herald --herald-weights derived --dqlr-herald`
  (without `--herald-weights derived` the fixed factors are used, which re-weight only the heralded qubit's own round).
- `unionfind.hpp`, for the hardware model (docs/design/streaming-union-find-fpga.md):
  - `UFOpCounts` and `UnionFindDecoder::decode_counted`: loads, growth steps, edge visits and updates, finds, pointer
    hops, unions, peeling steps, corrections. The plain `decode()` is the same template with an empty counter.
  - `StreamOptions` for `StreamingUnionFind::decode`: `scaled` (heralds through the streaming decoder), `predecode`
    (an isolated-pair pre-decoder), `count` (per-window counts in `StreamScratch::counts` and `cleared`).
    `StreamingUnionFind::global()`, `window_vertices`, `window_edges`, `committed_rounds`.
  - `UFCostModel`, with `serial_bram()` and `parallel_growth()`: cycles per window from the counts.
- `qec.hpp`: `run_stream_profile` and `StreamProfile`: histograms per window of every counter, of the cycles per
  committed round and of the queueing latency, for a list of cost models.
- `qec.hpp`: `ShotRecord` and `syndrome_hash`; `FrameRunOptions::record` and an optional last argument of
  `run_stream_profile`: the outcome and a hash of the syndrome of every shot, filled by shot index (independent of the
  thread count), so that two runs on the same shots can be compared shot by shot. `decoder_study2` gives every such
  comparison with its paired standard error.
- `examples/decoder_study2.cpp` and `results/decoder_study2.{txt,json}`; `docs/design/derived-herald-weights.md`,
  `data-leakage-herald.md`, `streaming-union-find-fpga.md`.
- Tests: groups `herald_weights` (13 checks), `dqlr_herald` (16) and `stream_ops` (6), label `qec`: 35 checks. The
  thread-count determinism digest also covers the herald model, derived weights through the batch and the streaming
  decoder, DQLR with heralding, the operation profile, and the per-shot records of two runs. CLI guards for the two new
  options, and `cli_herald_stream` (below).
- The previous test log (`main` at `8de7512`) held 500 validation checks: 346 on `main` before the decoding work (the
  321 of 0.4.0 plus 25 in `materials`), plus 21 from the decoding work (#20), 48 from fabrication readiness (#19), 3
  from the streaming decoder (#27) and 82 from lattice surgery (#21). The 0.4 groups now give 328: fabrication readiness
  added four `pulse_cz` checks and one `layout` check, the decoding work two `fault_enumeration` checks. The strict CLI
  (#24) adds CTest guards, not validation checks.
- `docs/DATA_CONTRACT.md`: an "Implementation status" section. The proposal text is unchanged.
- `materials.hpp`: `provenance` is an enumerated field on `forge.materials.v0` (decision D4, Finnian Bond,
  2026-11-28): `placeholder`, `assumed`, `literature`, `measured`, `dft-loss-tangent`, `participation-weighted`. A
  number must carry one, and `literature` / `measured` must name their source in `reference` (new member
  `MaterialsQuantity::reference`, printed on the report line). Values must lie in a physical range (`Q_dielectric`
  1e3–1e10, `loss_tangent` 1e-10–1e-3, `junction_gap_ueV` 10–3000 µeV). `produced_by.tool` is required, every
  `placeholders` entry must name a quantity in the file, and `contains_placeholders` must agree with the quantities.
  atomforge's writer already meets every rule. The `materials` group has 29 checks (4 new).
- CLI: `qpuforge materials apply <chip.json> <sidecar.json> --out <new-chip.json> [--loss-tangent]` (decision D2) writes
  a copy of the chip with the sidecar's accepted values and a `materials_source` block: the sidecar's file name and
  SHA-256, its `produced_by` and `system`, the loss-tangent opt-in, the gap policy and one entry per quantity (applied,
  before, after, provenance, reference). Each qubit keeps its `Rn_kOhm` (D1), so a new gap moves `f01`, as it does in
  memory. A chip that already has a `materials_source` keeps it as `previous`. `design_from_json` ignores the block, so
  the copy loads anywhere; `--out` naming an input file, a missing `--out` or another action than `apply` is refused,
  and nothing is written when a check fails. `materials.hpp` gains `materials_apply_file`, `materials_source_json`,
  `MaterialsApplyResult` and `materials_detail::sha256_hex` / `read_file`. The `materials` group has 34 checks (5 new),
  509 in all; CLI guards `cli_materials_apply*` and new `cli_exit_status` / `cli_help_command` lines.
- The `layout` / `gds` refusal of `--materials` now points at `qpuforge materials apply`.
- `designs/alpha1-v11/materials-alpha1-v11-handwritten.json` (decision D5, first half): the first sidecar with values,
  written by hand. `Q_dielectric` 3e6 and `junction_gap_ueV` 180 are the values Alpha-1 v1.1 already assumes, each with
  `provenance: "assumed"` and a `reason`; no number in it is presented as sourced, computed or measured, and
  `loss_tangent` is null. Applying it changes no Alpha-1 v1.1 number; it exercises the reader, the provenance checks and
  `materials apply --out` on a real design now, before the DFT bridge writes sidecars. Two `materials` checks (36 in the
  group, 511 in all) and the `cli_materials_alpha1_handwritten` guard.
- `surgery_stream.hpp`: `surgery_stream_decoder` (the joint graph of a `SurgerySetup` in sliding or parallel windows),
  `surgery_arrival` (when each classical bit, detector and round has been measured, from the compiled program),
  `surgery_stream_info` (the rounds whose edges carry each observable, the windows that commit them, and when its
  prediction is final) and `run_surgery_stream` (any number of window layouts against batch union-find on the shots of
  `run_surgery_decoders`, with decision times from the decoder cost models on any number of units). Test group
  `surgery_stream` (24 checks, about 3 s, label `qec`), smoke run of the study, design note
  `docs/design/windowed-surgery-decoding.md`.
- `qpuforge surgery --decoder uf-stream` and `uf-parallel`: joint union-find in sliding windows (`--window`, `--commit`,
  `--offset`) or in parallel ones (`--commit`, `--buffer`, `--seam`, on `--units` decoder units), after `joint-uf` on the
  same shots; they are not part of `all`. The command prints the errors and when each value is final, with the decode
  times of the two cost models. `--window`, `--commit` and `--buffer` are named as in `qpuforge qec`; its `--gap` is
  `--seam` here, where `--gap` is the routing strip; `--offset` and `--units` are new. The defaults follow the distance
  (2d/d and d/d/d). The default offset is that of the new `surgery_stream_offset` (`surgery_stream.hpp`): a commit
  boundary right after the last edge that carries the merge outcome, which is then final soonest.
- `StreamingUnionFind`: the window graphs keep an edge's observable mask (up to 8 observables; before, one bit). The
  sliding layout takes an `offset`, which sets where its commit boundaries fall in the shot, and `committing_window()`
  names the window that commits an edge. With offset 0 and one-bit edges nothing changes.

### Fixed
- `carry_pulse` moves a pulse with a negative interaction flux by the mirror image of the positive pulse's shift; it was
  moved the wrong way. `carry_pulse` and `spectator_cz_crossing` refuse `max_excitations` of 1 to 3, which leaves out
  states that dress the |11>-|20> crossing (at 2 and 3 the shift is about 20% too small). No committed number uses either.
- A model formed from measured data kept parts of the design's report. `model_from_measurement` put the measured values
  in place but left the summary (mean T1, T2 and gate errors, largest idle ZZ) at the design's, and with it T2 where
  only T1 was measured and a gate error where only its parts were. In the truth report of `synthesize_characterisation`
  (the true parameters of the virtual chip) the gate errors and the summary were the design's too, and T2 left out the
  hidden dephasing. Both functions now form these entries again, with the formulas of `analyze` and
  `calibrate_chip_cz`, and one function, `summarize_report`, forms the summary for all four. Where the one-qubit gate
  error was measured for some qubits only, that of the others uses the mean control error of the measured ones, as the
  noise model already did. A readout error that was not measured stays the design's. No program prints these reports, and
  the noise model and the hardware gates never read the fields, so no output and no committed result moves. Twelve new
  checks in `characterisation` (22 in the group) and two in `flux_line` (25).
- `StreamingUnionFind` (parallel windows): the constructor refuses a commit region shorter than the longest edge span.
  An edge that reached over a whole commit region was dropped by the seams on both sides, so no window committed it
  and a fault on it was decoded as two. The memory experiments' edges span one round, so nothing that ran before is
  refused.
- `calibrate_chip_cz` rewrites every calibrated pair's `zz_idle_kHz` but left `ChipReport::max_abs_zz_kHz` at the value
  `analyze` had formed before the calibration. On Alpha-1 v1.1 the summary read 5.000 kHz, the coupler's typed
  residual, where the calibrated pairs reach 4.465 kHz. It is now recomputed after the write-back over every pair of
  the report, as `analyze` forms it. The one program that prints the summary of a calibrated report is the surgery
  study's chip account (section 6): its max |ZZ| column reads 4.5 kHz in every row (was 5.0), and its two reference
  rows (one Beta-1 patch, Gamma-1) are calibrated like the lattice rows. No error rate, gate or review figure moves:
  `print_report`, `fab_monte_carlo` and `alpha1_review` read the summary of `analyze` alone, no gate reads the summary,
  and the Alpha-1 v1.1 review's "max 4.5" is taken from the calibrations themselves. Two `flux_line` checks (23 in the
  group; one with a pair that has no coupler, which is not calibrated and still counts), and `surgery_routing`'s chip
  account for two adjacent d = 5 patches now calibrates as the study does (one check).
- Derived herald weights (`HeraldSpec::derived`): two probabilities of the leakage chain did not match the frame
  sampler. `frame_detail::leak_chain` counted the Z that a leaked qubit puts on its CZ partner also when the leakage
  moves to that partner. The partner is then leaked, and its Pauli frame is not read again before it is reset or
  randomised, so that Z has no effect; it now belongs to the branch in which the leakage stays, as in `leak_faults` and
  `leak_events`. And the heralded readout is now an assignment, as in the sampler. Its own flip is certain when its
  noiseless value is 0; it was diluted by consequences that the assignment overrides, that Z among them. A consequence
  that would flip the heralded bit in a circuit without leakage is placed without that flip: the detectors that list
  the bit an odd number of times are toggled in its signature (`LeakChain::Consequence::replaced`;
  `HeraldModel::unmoved_mass` counts those that then have no graph edge and stay where they were). The derived weights
  change, and with them `results/decoder_study2.{txt,json}` and `results/leak_prior_study.{txt,json}` (regenerated; the
  runs without heralds and with the fixed factors are unchanged). `decoder_study2` also writes `model_unmoved_mass`.
  Test group `herald_weights` has 13 checks (5 new) and `dqlr_herald` 16 (9 new): the chain on a circuit with known
  answers, the heralded readout against the sampler, detectors that list a bit more than once, and the chain summed
  over all readouts against `leak_faults`.
- CI: `coverage (gcc)` is kept under its 60-minute job timeout. On CI the job's ctest started the tests strictly one
  after another although it passed `-j$(nproc)`, so on a slow runner the Test step alone took about 57 minutes and the
  job was cancelled at the cap (#94 `ecdcb2f`, #97 `7090098`); #95 `eb402fb` took 49 minutes. The six slowest tests
  still in that run are now excluded from coverage only (`coverage_slow_tail`: `coupler_and_flux`, `designs_v04`,
  `leakage_frame`, `flux_line`, `flux_predistortion`, `stream_ops`; 1415 s of the 3429 s of test time on #94). They
  still run in the gcc, clang and werror jobs, in the PR asan+ubsan jobs and in sanitizers-nightly. The exclusions are
  listed in the job summary. The Test step now asks for parallel ctest with `--parallel $(nproc)` and
  `CTEST_PARALLEL_LEVEL` and logs the requested job count. The 600 s per-test cap, the 60-minute job timeout and
  `continue-on-error: true` are unchanged.
- CI: `codeql.yml`, `security.yml` and `reproducibility.yml` use the concurrency form of `ci.yml` and `gpu.yml`
  (standard 7.9): the group is `${{ github.workflow }}-${{ github.event.pull_request.number || github.ref }}` and
  `cancel-in-progress` is `${{ github.event_name == 'pull_request' }}`, so only a superseded pull-request run is
  cancelled; pushes to main, scheduled and manual runs are not.
- Parallel-window union-find (#83 follow-up): `--decoder uf-parallel` with a `--buffer` or `--gap` near `INT_MAX`
  overflowed the window arithmetic (undefined behaviour: first-layer windows that held no detector, or a layout loop
  that ran until memory ran out). The constructor now lays the windows out with commit, buffer and gap capped at the
  shot's R + 1 rounds, which gives the same windows, and the CLI refuses `--buffer` or `--gap` above 1,000,000.
- Parallel-window union-find: the seam-connectivity check refused any seam with a detector that reaches no boundary,
  including a detector that no modelled fault flips (as when noise sources are switched off), which the seam decodes
  correctly. It now refuses only a seam detector cut off at the seam's closed time boundary, the case in which a
  defect could be left. Graphs with measurement errors only are still refused.
- Compiler: the default layout no longer strands the tail of a chain. `compile()` placed the logical qubits greedily
  from the chip's centre and nowhere else, which lays a chain out towards one edge and leaves its last qubits on the far
  side: GHZ-5 on a five-qubit line took 3 SWAPs where the identity layout takes none, GHZ-n on a line of n qubits n - 2
  from n = 4 on. The default now keeps the centre placement when the router needs no SWAP for it; otherwise it also
  routes the identity layout and the greedy placement from every other physical qubit and takes the first of them all
  with the fewest SWAPs, so it never takes more SWAPs than the centre placement or the identity. A circuit that fits one
  piece of a chip in two pieces now compiles (both of those layouts put it across the gap). The search counts SWAPs and
  nothing else, not the noise, the length of the schedule or the number of qubits to simulate: with fewer SWAPs the
  schedule is usually shorter but can be longer, much longer where one coupler of the chip is much weaker than the
  others and the circuit now runs across it. The circuit can also touch more physical qubits than before, or fewer
  (QFT-8 on a 3×3 chip: 34 SWAPs on nine qubits, before 37 on eight), which sets what a simulation costs and whether it
  fits a backend's limit. It costs about 20 ms for GHZ-97 on Gamma-1 and nothing where the centre placement needs no
  SWAP; where a candidate from every qubit would cost too much (very long circuits on the largest chips), a work limit
  keeps it to every k-th qubit as a seed. If none of those can be routed, which happens on a chip in pieces, the others
  are tried up to the first that can. The gates are read once for the whole search, so the gates on one qubit, of which
  a circuit can have millions, are not gone through again for every candidate. Nineteen checks in `compiler`.

  What moves: GHZ-n on a line of n qubits takes no SWAP; a GHZ state across the whole chip takes 3 SWAPs instead of 5 on
  the 17-qubit presets, 9 instead of 13 on Beta-1 and 11 instead of 19 on Gamma-1; QFT-6 takes 12 instead of 13 on the
  3×3 chip of the design study and 10 instead of 13 on the presets; the 48 random circuits of the `compiler` test take 7
  to 14 % fewer. `qpuforge run` and `qpuforge budget` therefore print other figures for circuits that are not native to
  the chip. No review, decoder or surgery number moves: those circuits are compiled with the trivial layout. Regenerated:
  - `results/design_study.{csv,txt}`, which moves in its QFT-6 column only. On the tunable-coupler chip the
    300-trajectory estimate goes 0.757 → 0.745 with a standard error of 0.023 on each, while the exact density-matrix
    fidelity of the two compiled circuits goes 0.752 → 0.764. On the fixed-coupling chips both circuits use the same six
    qubits; which logical qubit sits where, and when, then decides more than the one SWAP, because the ZZ interaction is
    always on (exact: 0.014 → 0.009 at g = 6 MHz, 0.018 → 0.048 at 8 MHz, against 0.016 for a fully mixed state). The CSV
    now quotes the variant name that contains a comma: that row had 13 fields under a header of 12.
  - `results/run_ghz5_{tunable,fixed}.txt` (`qpuforge run` of GHZ-5 on a 3×3 chip): no SWAP instead of one, state fidelity
    0.961 → 0.977 with tunable couplers and 0.848 → 0.942 with fixed ones. They now have a row in
    `results/PROVENANCE.md`, and the fast tier of `tools/check_reproducibility.py` regenerates them.
- Device model: a fixed coupling without capacitance (`"C_fF": 0`, one way to write a dead coupler in a chip file) is
  no coupler any more. It counted as one whose CZ never ends or, where the rest of the capacitance network leaves the
  pair a stray coupling, takes milliseconds or longer. Circuits were laid out across it, the mean CZ error of the
  report was infinite or above 1, and a distance-3 memory experiment gave a logical error rate as if the gate worked.
  `analyze` now names the pair in the warnings and does not count it as designed: circuits go around it, `compile()`
  throws where nothing leads around it, and a memory experiment that needs it is refused. On chips with tunable
  couplers nothing changes; there the coupler element carries the gate. No committed design has such a coupling. Three
  checks in `compiler` (26 in the group).
- Emulator: with more than 64 OpenMP threads `run()` could lose shots, crash or hang. It kept the counts in 64 maps, and
  two threads whose numbers are 64 apart wrote into the same one: with 160 threads on four cores 3 of 12 runs of 600,000
  shots reported fewer. Each trajectory now counts its own shots and adds them under a lock, so no storage is sized by a
  number of threads. Up to 64 threads the results are the same as before. One check in `xeb`.
- CLI: `qpuforge qec --herald --herald-weights derived --bursts --veto` stopped with exit status 2, because the setup of
  the veto runs had no herald model. The memory runs and the veto now make their setups in one place.
- `test_determinism`: the per-shot record of the run with derived herald weights was hashed in the same expression as the
  run that fills it, so the digest could hold the hash of an empty record (C++ does not fix the order of the two calls).
  It now hashes the filled record. Digests are compared within a test run only; none is stored.
- A noise model that does not fit the chip is refused. `execute`, `run`, `run_records`, `run_ghz_fidelity`,
  `run_density_fidelity` and `build_frame_program` (so `prepare_memory` and `prepare_surgery`) take the per-qubit
  vectors and the pair maps of a `NoiseModel` by physical qubit. They now throw `std::invalid_argument` when a vector
  that the run asks for does not have one entry per physical qubit, when a pair map names a qubit that the chip does
  not have, or when `leak_cz` names a qubit outside its pair, for example "build_frame_program: the noise model does
  not match the chip (T1_ns has 3 entries for 17 qubits)". A run without noise needs no vectors, and a channel that is
  switched off may leave its vectors empty (the frame builder needs `T1_ns` also while the leakage model is on). The
  command-line tool always forms the model from the chip it runs, so no result changes. Test group `noise_model_chip`
  (16 checks).
- **Flux coupling: the common-mode mutual M_cm counted part of the line's flux on the wrong side of the SQUID.**
  `flux_coupling` weighted the flux in the owner's etch with the polar angle, about the island's centre, of the nearest
  ground metal. The ground edge of a cross-shaped cut-out is not star-shaped about that centre: the etch above the −y
  T-bar was given the far side of the SQUID (weight −0.48 instead of +0.47). The weight is now the stream function of the
  owner's own current, from the charge on the metal with the island at 1 V (`detail::mode_weight`; derivation there and in
  `docs/design/mask-connectivity.md`). M_cm, its signed value and `flux_cm_by_charge` share it, on the grid and by the
  method of moments, and the polar-angle code is gone. On the AF-17 development cells (900 µm) the own lines' M_cm goes
  from 0.626 / 0.634 / 0.191 to 0.936 / 0.953 / 0.500 pH (measure, data, coupler): common-mode T1 8.6× → 4.0×, coupler T1
  14.6× → 2.1×, drive on a neighbour 21.4 % → 14.8 %. M, and with it the flux reach, does not change. **Every T1 limit,
  drive crosstalk and drive power made with the old weight is withdrawn**, including the tables of
  `docs/design/af17-control-line-levers.md` and with them the case for a 1150 µm pitch. On the committed AF-17 mask the
  coupler C5-1 is now at 2.3× (14.7× before), so AF-17 fails `gate_coupler_t1` as BF-49 and GF-97 do, and the drive on
  a neighbour is 31.5 % (158 % before). Both gates stay expected failures; no threshold changes.
  - Another conductor with a SQUID of its own in the owner's etch returns its charge through that SQUID (on the committed
    AF-17 cells each coupler along y shares its etch with a qubit).
  - Where M_cm does not exist (a gap of the line opens into the owner's etch, metal there has no way back for its charge,
    the loop is no SQUID) it is not a number, with the reason in `FluxCoupling::note`; M and the flux reach stay. A solve
    that does not reach its tolerance is not evaluated. No limit accepts either: T1 reads 0, the crosstalk has no value,
    the budget names the solve, and `gate_lines_measure` fails instead of recording an expected violation.
  - The committed BF-49 and GF-97 have such lines: at every measure qubit (24 and 48) the sliver fill takes away the ground
    strip between flux line and cut-out, so a gap of the line opens into the qubit's etch. These lines tune weakly too: M
    0.17–0.19 pH, 5.5–6.2 mA for Φ0/2 (BF-49; limit 2 mA). Nothing driven relative to them has a crosstalk.
    `gate_drive_crosstalk` then reads the worst of the pairs that have a value, a lower bound (`at_least` in the fixture
    and in `GATE_VIOLATION`), and only above the 10 %: 97 % on BF-49 (FQ18 → Q24) and 97 % on GF-97 (FQ41 → Q48). Within
    the 10 % such a bound decides nothing, and the gate fails as not evaluated; so it does when a solve is missing or did
    not converge.
  - Still left out: the line's flux in other apertures (its own gaps, the etch round couplers and buses). A ground strap is
    still taken as film that shorts the coupler below it to ground. Study values (one implementation): the first adds
    about 8 % to a qubit's M_cm, the two together leave about 0.06 pH of the coupler's 0.50 pH.
  - Tests: `flux_common_mode` (label `layout`): a round island with the SQUID on each of its four sides against the closed
    form; an island with T-bars, where the etch above the bar beside the SQUID must count on its own side (+0.44; the polar
    angle gives −0.48); three conductors with their SQUIDs in one etch, each as the owner; layouts without an M_cm; and the
    same M_cm from line integrals of the vector potential along the metal, without a weight. `layout_checks` repeats the
    last check on the two-qubit chip and `layout_presets` on a committed coupler. `tools/flux_check.py`
    (`flux_against_numpy`) computes M_cm that way too, with its own charge solve and its own junctions. `flux_reference`:
    new M_cm values and a coupler along y, M unchanged.
- **The line budget solves a coupler along x and one along y, and the lower T1 limit counts.** It solved one coupler,
  which stood for all. On the committed AF-17 mask `gate_coupler_t1` read C5-1 only, about 0.54 pH (2 µm cells; 0.47 pH on
  the gate's 0.5 µm cells), while the 12 couplers along y, whose etch joins a qubit's cut-out, have 1.80 to 1.81 pH (C5-2
  1.82 pH on the gate's). The gate now reads C5-2 there: 0.08× against 2.3× for C5-1, a factor of 30, of which M_cm alone
  makes 15 and the return through the two bumps of its plaquette (0.75 pH) the rest. BF-49 (C18-14) and GF-97 (C41-34) are alike: 1.82 pH and 0.04×, against 0.96×
  for C18-13. The development cells go from 2.1× to 1.7×. The gate stays an expected failure; no threshold changes. `representative_couplers` makes the choice (the measure qubit's first along x
  and first along y), `LineBudget::couplers` holds both solves, `coupler` and `coupler_flux` the one that counts, and the
  summary, the JSON (`couplers`) and `layout_gates` list both.
- **`beta1(3)` is at 900 µm again.** Moving AF-17 to 1050 µm (`alpha1_v11(3)`, under Changed) had also moved
  `beta1(3)`, which is built on it, so `surgery_chip` of one d = 3 patch (900 µm) no longer matched it and the `surgery`
  test failed in every CI job. `beta1` is built on `alpha1_v11_at_pitch(d, 900)` at every distance: the 1050 µm pitch
  is AF-17's alone.
- CLI: each command accepts only the options it reads. An unknown or misspelt option (`--shot 1000`, `-grid`, or another
  command's option such as `hwgate --hidden-dephasing-us`) used to be ignored without a word; it is now an error that
  names the option and the closest match, prints the command's usage and exits 1 before any file is read. So are an
  option given twice or without its value, a missing or extra positional argument, a malformed number (`--shots lots`;
  `--shots 1e5`, which `std::stoi` read as 1), a count out of range (`fab --samples 0` crashed, `run --traj 0` reported
  a fidelity of 1), a negative seed (`std::stoul` wrapped it) and an unknown choice (`--arch tunabel` gave a
  fixed-coupling chip; `--off contrl` and `--leakage-removal lrrr` did nothing). `new --preset` rejects the generator
  options it ignored, `new` takes one topology, `qec` rejects the `--burst-*` options without `--bursts` and a negative
  `--burst-rate` or `--burst-tau-ms`, and `budget` no longer accepts `--shots`, which it never used. For a misspelling
  that is a unique prefix of one option, the error names that option (`--burst-rad`: `--burst-radius`, not
  `--burst-rate`).
- CLI: `hwgate --out`, `cz --out`, the `synth-chip` data file and the `gds --cells` write-back fail with "cannot write"
  (exit 2) when the file cannot be opened or written, as `gds::write` does. `save_design` (`qpuforge new`) and
  `write_layout_svg` (`qpuforge layout`) throw likewise. All of them used to report "wrote" for a missing directory.
- Measurement records: a classical bit keeps the last measurement written to it, in the order of the circuit. `run()`
  gave the OR of the final measurements of a bit, and in a circuit that resets or reuses a qubit the last one in time
  won, which can be another one. `run_records()` returns the final measurements too; in a circuit that neither resets
  nor reuses a qubit its records were all 0. `run()` counts any number of classical bits (those from 64 on were lost or
  mixed up with the first ones). A measurement into a classical bit that the circuit does not have is refused. An error
  inside a trajectory of `run_records()` or `run_ghz_fidelity()` reaches the caller; it ended the program. Group
  `dynamic_circuits` (85 checks, 3 before).
- `qpuforge run` of a circuit that resets a qubit, or uses one again after its measurement, printed "state fidelity
  nan" and called the ideal output distribution uniform. It now says that there is no state fidelity and that each
  trajectory gives one shot. `qpuforge budget` printed a table of "nan" for such a circuit and now refuses it (exit 2),
  as does `run_density_fidelity()`, which compared with the state after one random set of outcomes.
  `run_ghz_fidelity()` ignored `RunOptions::noisy`.
- `qpuforge run` and `budget`: `ghz:N`, `qft:N` and `bv:N` wider than the chip are refused before the circuit is built
  (`qft:30000` has 450 million gates). Guards `cli_run_reused_qubit`, `cli_budget_reused_qubit`, `cli_circuit_too_wide`.
- Review and study programs (`alpha1_v11_review`, `beta1_review`, `gamma1_review`, `decoder_study`, `decoder_sweeps`,
  `decoder_study2`, `surgery_study`, `flux_distortion_study`): `provenance.source_commit` and `provenance.source_tree_dirty` now describe the tree the program was
  built from. They were compile definitions (`QPUFORGE_GIT_SHA`, `QPUFORGE_GIT_DIRTY`; no longer read) computed when
  CMake configured the build directory, so a directory configured at one commit and rebuilt after later commits kept
  writing the old commit into its outputs. The stamp is now taken on every build: the target `qpuforge_git_stamp_update`
  runs `cmake/git_stamp.cmake`, which rewrites the one source file of a small static library (`qpuforge_git_stamp`) only
  when the commit or the dirty flag changes. A new commit costs one small compile and one relink per program, and a build directory
  does not have to be configured again before a recorded run. The Makefile rules `<program>/fast` skip a program's
  dependencies and therefore do not take the stamp. The dirty flag means what it did (tracked files modified, untracked
  files not counted) but is now read at every build: a build made after a recorded run has rewritten its tracked output
  files records `true`. Outside a git checkout or without git the stamp is `"unknown"` / `false`, as it is for a program
  compiled by hand (`examples/git_stamp.hpp`), and the build still works; a source tree unpacked inside another
  repository no longer takes that repository's commit. Two new CTest guards (label `unit`, reported as skipped where git
  is not installed): `git_stamp` runs the script on a scratch repository, and `git_stamp_wiring` configures a copy of
  `CMakeLists.txt` once, with a few lines in place of each program source, and builds it again after each commit. Every
  program that includes `git_stamp.hpp` must then print the new commit, and nothing but the stamp may be compiled.
  `fp_contract_flags` now requires the `QPUFORGE_COMPILE_OPTIONS` line for every `add_executable` and `add_library` in
  `CMakeLists.txt` (the target helper, `test_determinism` and the new library).

- OpenQASM reader: a statement that cannot be read in full is refused, with its text, for example "qasm: h takes 1
  qubit, got 2 in 'h q[0],q[1]'". Some were misread until now: `h q[0],q[1];` acted on `q[0]` only, `rx(1,2) q[0];`
  dropped the second parameter, and `q[1x]` was index 1. A missing `;` could drop the next statement, or the last one,
  without a word, and an included file other than `qelib1.inc` was skipped. The reader now checks the number of
  operands and parameters, the form `name[number]` and the version in the header (2.0 only). It refuses registers of
  different sizes in one gate or measurement, a qubit used twice in one gate, a register name used twice, any other
  include file, a parameter that is not a finite number or is longer than 1000 characters, and a program without qubits
  or beyond a million qubits or classical bits or ten million gates. The README lists what is read. Group `qasm` (20
  checks, 3 before), the guard `cli_bad_circuit_file` and a `cli_exit_status` line.
- OpenQASM reader: `-a^b` in a parameter is −(a^b), as usual; it was read as (−a)^b, so `rz(-2^2)` turned the other way
  round. A `//` comment in a file whose lines end with CR alone ends with its line; it took the rest of the file with
  it. A byte-order mark before the header is skipped. `u2` and `u3` with very large angles give a unitary matrix: the
  sum φ + λ in one of its entries was rounded (from about 1e12 on by more than 1e-5) or overflowed.
- `simulate_logical()` and `run_ghz_fidelity()` have the limit of 28 qubits that `run()` has, and `random_xeb()` refuses
  an edge that does not join two qubits of the circuit. `simulate_logical()` skipped the native operations of compiled
  programs and resets, and ignored that a qubit had been measured. It now refuses native operations, a reset after a
  gate on the qubit, and a qubit that is used again after its measurement.
- `qft(n)` for n > 31 and `bernstein_vazirani(n, secret)` for n > 64 no longer build wrong gates.
- `qpuforge qec --decoder uf-stream --herald` decoded with the batch union-find decoder in two places. The
  "decoded without heralds" comparison copied the options before the streaming decoder was attached. And
  `run_memory_frame` sent every shot that had a herald to `decode_scaled`, whatever `FrameRunOptions::stream` said, so
  the run itself was a mixture of the two decoders. Heralds now go through the streaming decoder
  (`StreamOptions::scaled`), and the comparison copies the run's own options. `cli_herald_stream` pins it: with heralds
  that never fire, the run and its comparison must agree, and must differ from `--decoder uf`.
- **Lattice surgery: qubits that join at a merge waited, prepared, from the start of the program.** `compile()`
  schedules every qubit as soon as possible, and a gap or strip qubit or a new seam face has nothing to wait for, so it
  was reset at time 0 and, apart from what it could do with other such qubits, idled until the patches had finished
  the phases before the merge, under T1, T2 and coherent ZZ: 0.8 µs for two patches and up to 4.6 µs for the CNOT's
  A–T region with Beta-1 physics (up to 5.8 µs with Alpha-1 v1.1). It is now prepared just in time (see Added); the
  study's figures before this change include that wait.
- Lattice surgery docs: "the strip costs error in the merge outcome only" was wrong. The logical that crosses the strip
  (X_A X_B through a ZZ merge, Z_A Z_B through an XX merge) includes every strip qubit of its column at the split and
  pays for the strip too; the study measures it now (5b) and the note says so, with the trade between merged rounds and
  that logical (5c, Limitations). The decoder bullets now give the ranges the study prints (the correlated decoder's
  d = 3 band and its decode-time ratio were misquoted), and the claim that the correlated decoder keeps its gain
  through strips is backed by the strip table.
- Two-pass correlated decoding (`SurgeryDecoder::Correlated`, `qpuforge surgery --decoder correlated`): the edges that
  one edge of the first correction names are alternatives, and all of them were made cheaper as if they were
  independent. At d = 3 some single faults were then decoded wrongly that joint matching decodes rightly. With the
  rules above no fault of the detector error model is, at any point of `results/correlated_uf_study.txt`. (Leakage is
  not in that model. A single leakage event can still be decoded wrongly with hints and rightly without.)
  `results/surgery_study.txt` was made with the earlier decoder and stands: `surgery_study` is pinned to it.
- `run_surgery_decoders` timed every decoder on a shot straight after the decoders before it in the list had decoded
  the same shot, so its time depended on its place in the list. Each decoder is now timed over blocks of shots on its
  own. The decode times in `results/surgery_study.txt` are from before. What a joint matching
  decoder saves over one per observable was 2.1–3.5× there and is 1.4–2.3× with the new timing
  (`results/correlated_uf_study.txt`, section 1; for the XX measurement at d = 5 with Alpha-1 v1.1 physics 3.5× then,
  2.1× now). README, ROADMAP and the Gamma-1 spec have the new figure.
- ROADMAP: the fabrication yield of the "2 × d5 + routing" lattices was quoted as 98–99 % for every lattice; it had
  been run on three lattices at 0.5 % junction spread. Section 6 now runs it on every d = 5 lattice at 0.5 % and 2 %.
- `qpuforge surgery`: inputs it cannot run (`--input 0`, mixed bases such as `0+`, a CNOT whose inputs leave no
  deterministic observable for the chosen readout) are usage errors (exit 1), reported before the chip is built; they
  used to fail while running (exit 2).
- `surgery_detail::check_gap` had no upper bound: a strip length near `INT_MAX` overflowed the lattice coordinates.
  Strips longer than 999 are refused.
- `build_surgery` gave a face measured for the first time a detector whenever its data had once been prepared in its
  basis. If a route keeps cells of the route in the phase before (two buses in a row), the earlier faces have randomised
  those data, and the detector fired at random without noise. The data must now have been prepared just before that
  round. No builder makes such a schedule: their circuits, detectors and references do not change.
- `build_surgery` read out a patch that ends before the last phase in the basis of its preparation and ignored its
  `final_basis`, which it now uses. No builder ends a patch early.
- Tests: the "strip of length 1 gives the adjacent-patch circuit" check compared two identical calls; it now compares a
  digest of 94 adjacent-patch experiments with the value computed before routing was added. The decoder tallies
  (`differ`, `any_fixed`, `any_broken`), the correlated decoder's weight factors and the union-find paths had no test
  that a wrong value would fail.
- `tools/check_reproducibility.py compare` reported two correct runs of the surgery study as different when a decode
  time had another number of digits (73.37 µs in one run, 112.45 µs in the other): the mask of section 4's decode_us
  column kept the padding in front of the number. The padding is now masked with it, and `ci_tools_masking` checks this
  and that a changed error count still counts as a difference.
- **The idle ZZ of two coupled qubits with the same frequency was wrong.** `analyze`, `coupler_exchange_null`,
  `CZSystem::dressed` and `spectator_dressed` took as the energy of |00⟩, |01⟩, |10⟩ and |11⟩ that of the eigenstate on
  which the state has the largest weight. With equal frequencies |01⟩ and |10⟩ mix half and half, both could take the
  same eigenstate, and the ZZ was then off by the distance between the two: for two transmons at 5 GHz with g = 5 MHz
  −9,566 kHz instead of 434 kHz, with the same dressed frequency for both and a fidelity of 0.14 instead of 0.85 for a
  simulated GHZ-2 circuit (`run_density_fidelity`). Now no eigenstate stands for two states (`dressed_columns`,
  `core.hpp`). Affected were designs with two identical coupled qubits, and frequency plans that give second neighbours
  the same frequency: `new --plan 2`, `--plan 4` on grids with three or more rows or columns, and any plan with
  `--stagger-MHz 0`. Qubits 1 and 7 of `--grid 3x3 --plan 4 --g-MHz 5` had 18.4 kHz instead of 0.0015 kHz; other pairs
  were wrong only after the design had been written to a file and read back. The default plan of a grid is not affected.
  With a tunable coupler it also happened to qubits that are not equal, up to 0.4 MHz apart in `coupler_exchange_null`
  for g = 12 MHz and g_qc = 120 MHz, and further apart the closer the coupler is to them.

### Changed
- **CI: `gpu.yml` fails on a toolkit without `nvcc`** (#90 follow-up). If `nvidia-cuda-toolkit` installs but `nvcc` is not on
  PATH, the GPU job now fails with an error instead of emitting a notice and exiting 0. The only skip left is the missing
  CUDA device. Every `actions/checkout` step in `gpu.yml` and `ci.yml` now sets `persist-credentials: false`.
- `qpuforge qec` says how its impact section is decoded: the burst profile by exact matching, without heralds and
  without a leakage prior, whatever `--decoder` names, and the veto by batch union-find if a streaming decoder is named.
  Only the text is new.
- `qpuforge qec --decoder uf-parallel`: commit, buffer and gap default to the chip's code distance (they were 3 rounds
  each), as in the papers the layout follows. Shorter buffers cost failures at d = 7: 27 and 21 with buffers of 2 and
  4 rounds, against 19 with 7 and 18 for batch union-find (`results/parallel_window_study.txt` §1, 10,000 shots). The
  sliding window (`uf-stream`) keeps its defaults.
- `StreamingUnionFind` (sliding window): the constructor refuses window - commit below the longest edge span (it
  assumed one round). Every graph built in this repository spans one round, so nothing that ran before is refused.
  `StreamScratch::residual` counts the detectors a decode left uncleared.
- Tests: `parallel_windows` builds each test chip's device report once per distance (the group ran in 91 s with the
  new checks, now 25 s), and adds checks of the window graphs against the documented time-boundary rules, of tied and
  queued releases in the list schedule, of graphs with measurement errors only, of `INT_MAX` commit, buffer and gap,
  and of heralds and the pre-decoder through the parallel layout. `cli_herald_stream` also runs
  `--decoder uf-parallel`: its run and its comparison without heralds must use the parallel-window decoder, not batch
  union-find.
- **AF-17 fabrication gates are normal gates.** `gate_lvs_plane`, `gate_strap_load` and `gate_flux_reach` pass on the
  committed AF-17 mask with this branch's geometry (LVS plane-ground: 41/41 junctions landed, every qubit and coupler
  SQUID and every qubit flux short on plane metal; strap gate: at most 0 returns per strap, 0 pH of series strap
  inductance; flux reach: 17 lines, largest I(Φ0/2) 0.63 mA against 2 mA). As the entry under Added describes, they
  are registered with `FAIL_REGULAR_EXPRESSION "FAIL "` and without the `expected_fail` label, and pass on exit 0. As
  expected failures they had printed no `GATE_VIOLATION` line on this branch, so CTest reported them as failed.
  Thresholds unchanged.
- **Gates re-pointed to the combined flux/drive line (owner's decision, 3 Dec 2026).** The masks have no XY lines
  (each qubit is driven through its flux line), so three gates that read the XY lines are re-pointed. Thresholds
  unchanged.
  - `gate_ground_strip` / `gate_strip_measure` (4 µm, 60 µm search distance) measure the ground strip between each
    combined flux/drive line (`FQ<n>`) and each coupler or bus pad, or between XY lines and those pads on a chip
    that has XY lines. No combined line comes within 60 µm of a coupler or bus pad on AF-17, BF-49 or GF-97
    (nearest metal 87–89 µm), so no strip there can be narrower than 4 µm. The gate is met and prints the nearest
    distance. It is vacuous, and fails as a setup error, only when a chip has no drive line or no coupler/bus
    island. Before, a chip with no pair within 60 µm failed as vacuous. `gate_ground_strip` is now a normal gate
    (`FAIL_REGULAR_EXPRESSION "FAIL "`, no `expected_fail`), also in sanitizer builds (AF-17 only).
  - `gate_drive_crosstalk` (10 %) reads the crosstalk solve (`line_budget_crosstalk`): the drive the
    representative measure and data qubits' lines put on every coupled neighbour, through the common-mode mutual
    of the flux solve, against the neighbour's own. Before, it read the XY lines' capacitive crosstalk, which is 0
    without XY lines. `line_budget_crosstalk` now solves every coupled neighbour; it solved the two nearest the
    line's pad before (the owner decided on 3 Dec 2026 that the 10 % gate covers every coupled neighbour). On the
    committed masks: AF-17 158 % (FQ5 → Q8), BF-49 80 %, GF-97 80 % (with the old weight of M_cm, see Fixed). Still an
    expected failure.
  - `gate_coupler_t1` (10×) reads the T1 limit of the representative coupler through its own flux line (common
    mode, `LineBudget::ratio_coupler_flux`). Before, it read the T1 limit through the XY lines, which is unbounded
    without them. AF-17 14.7×, BF-49 6.3×, GF-97 6.4× (with the old weight of M_cm, see Fixed). Still an expected
    failure.
  - `gate_lines_measure` runs the crosstalk solve too: about 700 s for the three chips on 4 threads (TIMEOUT 600 →
    1800 s).
  - A skipped solve cannot read as a met gate. A budget without its crosstalk solve holds drive crosstalk 0, and
    one without a coupler solve a coupler T1 of 1e300: written to the fixture, both read as met gates (before this
    re-pointing, `gate_lines_measure` did not run the crosstalk solve). `gate_lines_measure` now fails, and writes
    nothing, if a chip's budget is not evaluated, its crosstalk solve did not run, its crosstalk is still 0 or its
    coupler T1 is still at the default; `gate_drive_crosstalk` and `gate_coupler_t1` fail as a setup failure,
    printing no `GATE_VIOLATION`, on a row with those values. New entries, seconds each and no solve:
    `gate_lines_selftest` (the checks themselves) and `gate_lines_unevaluated_crosstalk` / `_coupler_t1` (both
    gates on `tests/data/gate_lines_unevaluated.txt`, the values such a budget wrote, must fail on its three rows;
    without the check both pass, 9 checks passed and 0 failed).
- **`gate_flux_reach` TIMEOUT 300 → 900 s.** It solves the flux coupling of all 17 lines: 78–102 s in the normal CI
  builds, but over 300 s under ASan + UBSan, where it timed out (gcc and clang).
- **AF-17 qubit pitch 1050 µm; the lattice follows the cell file's pitch (owner's decision, 3 Dec 2026).**
  `alpha1_v11(3)` lays AF-17 out at 1050 µm (900 µm before; the extended variants keep 900 µm). `assemble_chip`
  places the qubits on the design's lattice scaled to the cell file's pitch (`CellSet::pitch`), so a cell file
  decides the mask's pitch. A cell file at 900 µm (the committed AF-17 cells until they are re-synthesised, the
  development cells in `tests/data/layout`) lays AF-17 out at 900 µm exactly as before: masks, gate values and
  `flux_reference` are unchanged. The committed `designs/alpha1-v11/alpha1_v11.json` still has the 900 µm positions
  until AF-17 is regenerated.
- **`cz_spectators` test, sanitizer builds only.** When `CMAKE_CXX_FLAGS` contains `-fsanitize` (the CI asan+ubsan
  jobs), CMake sets `QPUFORGE_SANITIZER_REDUCED=1` on the `cz_spectators` entry and the test runs a reduced mode: every
  check still runs, on less work (0.4 ns ramp step on both sides of each comparison, a quarter flat top in the
  decoupled-limit and coupling-scale comparisons, coupling scales 0.1 and 0.01, chip term on the mover side only).
  Normal builds run the full workload unchanged.
- **Qubit SQUID.** `xmon` cuts a 10 µm ground lead out of the qubit's (−x, −y) inner corner, 10 µm from the SQUID stub;
  the SQUID region bridges stub → lead. Before, it ended in etch on its ground side (0 of 17 qubit SQUIDs landed). A
  junction now counts as landed only if it joins an island to the ground plane.
- **Qubit flux line** shorted again into the (−x, −y) corner next to the SQUID (the corner is strapped to the plane).
- **XY line** ends open outside the qubit's cut-out, 247 µm right of and 279 µm below the qubit centre (it ran into the
  qubit's (+x, −y) corner and coupled 3.0 fF: a T1 limit of 0.2 µs at 5.5 GHz). Now 0.029–0.030 fF on AF-17.
- **Sliver fill** in `assemble_chip` is no longer guarded (`detail::guarded_fill` stays in the library): ground a
  fill cuts off is strapped back or removed. AF-17's four ground necks are gone.
- **Cells re-synthesised** (warm start) with the SQUID ground lead, and every mask, preview and review regenerated.
  AF-17: arms 123.4 / 125.7 µm (127.4 / 129.8 before); E_C within 0.12 %, couplings within 5.0 %, readout C −0.5 %.
  Beta-1 cells (also GF-97): E_C within 0.08 %, couplings within 5.4 %, readout C +0.3 %. Both re-null the parked
  exchange (AF-17 couplers 102 MHz below their sweet spot).
- **Masks**: DRC 0 + 0 on all three; metal connectivity clean on all three: 0 floating ground fragments (143 / 405 /
  821 before), every shorted line and every SQUID on the plane, with 122 / 373 / 774 ground straps (AF-17 / BF-49 /
  GF-97).
- **Gates.** The mask width/space DRC (`drc`) and metal connectivity (`connectivity`) are gated in the Alpha, Beta and
  Gamma reviews (ROADMAP.md). The control-line T1 budget (10× the design T1) is reported, not gated: AF-17 23.8× (XY) /
  22.4× (flux); the Beta-1 cells (BF-49, GF-97) 11.4× / **9.7×**. Alpha-1 v1.1: 7 of 7 criteria; Beta-1: 10 of 10;
  Gamma-1: 9 of 9.
- `qpuforge gds` prints the connectivity summary and exits 2 unless both the DRC and the connectivity are clean.
- `tools/gds_preview.py` draws the ground straps.
- **Layout cells.** The bus is never drawn narrower than its strip: below that, the direct-coupling knob of the
  synthesis pulls the bus ends back from the qubits instead of shrinking the T-bar to a sliver (0.075 µm on the 0.4
  AF-17 cells, 0.25 µm on BF-49). The synthesis aims the direct coupling 1.5 % above target so that the parked exchange
  can always be re-nulled by parking the coupler below its sweet spot.
- `stair(..., short_end)` trims the trench beside a shorted end, so the short meets the ground without the 1 µm etch slit
  0.4 left beside each qubit flux-line "short" (a DRC width violation at every qubit).
- **Mask DRC** (width + space violations), 0.4 → now: AF-17 34 + 202 → 0 + 0, BF-49 98 + 504 → 0 + 0,
  GF-97 194 + 1,016 → 0 + 0.
- **CZ calibration (CZ model version 4).** A pair whose plain `1 - F_avg` calibration fails the 2e-4 leakage limit is
  re-calibrated with the objective `1 - F_avg + 10 · leakage`; the repeat is kept only if it meets the limit, its
  1 − F_avg is no worse and it stays within 5e-4. 15 of the 16 pair classes keep their version-2 calibration bit for bit.
  5.81/5.29 GHz (Q8–Q11 on AF-17) goes from 2.33e-4 to 1.60e-5 leakage and from 4.06e-4 to 3.55e-4 coherent error; its
  gate is 3.5 ns longer and its total CZ error 0.5 % higher. Largest leakage over the 16 classes: 1.20e-4 (5.87/5.29).
  `results/cz_cache.json` regenerated; caches of other model versions are rejected.
- Regenerated on the merged tree with CZ model version 4 and the new cells (`results/PROVENANCE.md`): the three reviews
  at 100000 shots, `BETA-1.md` and `GAMMA-1.md`, the Alpha-1 v1.1 characterisation rehearsal, the three GDS files and
  their previews, and the test log. Alpha-1 v1.1: memory-Z 0.377 % ± 0.004 % per round, memory-X 0.360 %, Λ(3→5)
  projection 2.95 ± 0.18; the Alpha gate, now computed per pair, passes. Beta-1 and Gamma-1 pass every criterion (counts under Gates above).
- `enumerate_faults` is linear in the number of rounds (docs/design/linear-fault-enumeration.md): faults are propagated
  to the next measurement cut and finished with precomputed per-qubit tails. Output unchanged, fault by fault.
- The matching decoder's DP, blossom and greedy paths read distances through an oracle, so that `decode_scaled` can
  reuse them; results of `decode` are unchanged.
- **Behaviour change:** a malformed number, an unknown circuit (`ghz:x`) and an unknown `--basis`, `--decoder`,
  `--preset` or `--phase` value are usage errors (exit 1); they used to exit 2, numbers with "error: stoi". The usage
  text and README document the exit statuses: 0 done, 1 usage error, 2 error while running (also `gds`: layout not
  DRC- and connectivity-clean), 3 `hwgate`: gate not passed, `surgery`: a noiseless check failed.
- CLI: the usage text lists every option of every command (`budget --seed`, `qec --seed --cache --leakage-removal`,
  `synth-chip --cache`, `hwgate --seed --cache` and most `new` options were missing), and a usage error prints the
  usage of its command only. Options may come before the positional arguments.
- `build_surgery`: a face that ends at a split and whose whole support is read out there in its basis closes with a
  detector (the faces inside a routing strip), and a face that ends is forgotten, so that a face returning in a later
  phase is not compared with a measurement from before its data were read out. Neither case occurs in the schedules of
  PR #21 (adjacent patches): their circuits, detectors and results are unchanged.
- **Lattice surgery results move:** with the joining qubits prepared just in time, every operation with a merge after
  the first round has a new schedule, so its error model and logical errors change (the circuits do not).
  `results/surgery_study.{txt,json}` are regenerated and every figure quoted from them is updated in
  `docs/design/lattice-surgery.md`, README, ROADMAP and the Gamma-1 spec. With Beta-1 physics at d = 5 the CNOT on
  |00⟩ gets some output wrong in 0.62 % of runs instead of 0.71 % (0.40 % instead of 0.42 % with correlated matching),
  and in 1.09 % instead of 1.82 % through strips of 7, where 142 qubits used to wait up to 4.6 µs; the ZZ outcome stays
  within the Monte Carlo error (0.15 % against 0.14 %). The study's graphs have no hyperedge any more, and those of
  sections 4 and 5b no edge with mixed observable masks; the operations take up to 0.9 % longer (4.4 % through a strip
  of 7 at d = 3).

### Breaking CLI changes

The strict option table (#24) and the follow-up for `--help` change what scripts can rely on. The list is limited to what
the entries under Fixed do not already state; unknown, misspelt, repeated and misplaced options, `budget --shots` and the
`qec` option dependencies are described there.

- `new --plan` accepts only 2, 4 or 8 (`--plan expects 2, 4 or 8, got '16'`, exit 1), as the usage line always said and
  `device.hpp` handles. Other values used to be accepted.
- `--help`, `-h` and `help` print the usage to stdout and exit 0, and `<command> --help` or `-h` (also `help <command>`)
  prints that command's usage only, exit 0. Before the strict table (#24), `--help` was an unknown command: the usage went to
  stdout with exit status 1. Since #24 it was an unknown option: a message and the usage on stderr, exit 1. Scripts that
  treated exit 1 as "help shown" must now expect 0. `--help` as the value of an option that takes one (`run --off --help`)
  is still that option's bad value, a usage error.
- The `cli_help`, `cli_help_short`, `cli_help_word` and `cli_help_command` guards (label `unit`) run `tests/check_cli_help.cmake`,
  which asserts exit status 0, an empty stderr and the usage text on stdout; a pass regex alone cannot see the exit status.

### API changes
- `compiler.hpp`. **Behaviour change:** `compile()` with the default layout (`CompileOptions::layout == "auto"`) returns
  a different `layout_initial`, and with it different SWAPs, schedule, number of simulated qubits and fidelity, wherever
  the identity or the greedy placement from another physical qubit needs fewer SWAPs than the placement from the chip's
  centre. A circuit that the centre placement routes without a SWAP compiles exactly as before, and `"trivial"` and
  `"manual"` are unchanged. New in `compile_detail`: `chip_centre`; `greedy_layout(nl, gates, G, seed)`, the former
  `auto_layout` with the seed as a parameter (from `chip_centre(G)`, with the gates that `lower()` returns, it is the old
  default and can be passed as a manual layout); `bring_together`, the router's rule; `routed_swaps`; `auto_layout` is now
  the search and has an optional `work_limit`; `layout_candidate_work`; `interactions`, what the search keeps of the
  gates. `ChipGraph::connected(a, b)`.
- `emulator.hpp`. **Behaviour change:** where several outcomes of a circuit that is measured at its end are equally likely
  (to one part in 10⁹), `RunResult::ideal_top` is the first of them as a bit string, and `p_ideal_top` is how often that
  one was sampled. It was the one that a hash map listed first, so what `qpuforge run` prints for a GHZ state depended on
  the standard library: 11111 for GHZ-5 with libstdc++, now 00000. `results/run_ghz5_{tunable,fixed}.txt` change in that
  line and in the run time. One check in `xeb`.
- `emulator.hpp`: `execute`, `run`, `run_records`, `run_ghz_fidelity` and `run_density_fidelity`, and `qec.hpp`:
  `build_frame_program`, throw `std::invalid_argument` for a noise model that does not fit the chip (see Fixed). New in
  `emu_detail`: `NoiseReads`, `execute_reads`, `require_noise_model`.
- `unionfind.hpp`: the sequential constructor of `StreamingUnionFind` has a last parameter `offset` (default 0: the
  windows as before).
- `layout.hpp`: the weight of M_cm (see Fixed). `flux_cm_by_charge(window, panels, charges, dropped = nullptr)` takes the
  charge on the panels of every conductor (was: the centres and charges of the island's panels) and returns not a number
  when there is no M_cm. `FluxCoupling::M_cm_pH` and `M_cm_signed_pH` are not a number until evaluated (were 0);
  `FluxCoupling::etch_squids` is new. `FluxWindow` holds each cell's weight (`cell_weight`), the grid of the mode (`mode`),
  the straps and the other SQUIDs in the owner's etch in place of `qx`, `qy`, `theta0`, `cell_theta` and `cell_source`; its
  cells include the SQUID loop's, and a window used for a second solve is cleared first. `FluxGrid::zone_um` and
  `kFluxZone_um` are gone. `FluxGrid::common_mode = false`, or the last parameter of the method-of-moments overloads, solves
  for M alone. `LineBudget::drive_ok()` and `flux_ok()` are false for a budget that was not evaluated.
  `line_budget_mesh_check` and `line_budget_undefined` are new, and the budget's JSON may hold `solves_without_a_result`.
  `LineBudget::couplers` is new: `line_budget_evaluate` chooses `coupler` and `coupler_flux` from it, so a budget put
  together by hand sets `couplers`.
  `layout_gates flux --dump` writes `mode_charge`, `straps` and `other_squids` in place of `island_centre`, `theta0` and
  `island_charge`; `layout_gates` and `tools/flux_check.py` no longer take `--zone`.
- `layout.hpp`: `design_pitch_um(D)`, `at_pitch(D, pitch)` and `ChipLayout::pitch_um` (the pitch the qubits were
  placed at); `assemble_chip` places the qubits at `CellSet::pitch`; `line_budget_crosstalk` solves every coupled
  neighbour and orders them by the laid-out positions. `presets.hpp`: `alpha1_with_coupling(d, g, pitch_um = 900)`,
  `alpha1_v11_at_pitch(d, pitch_um)` (`alpha1_v11(d)` is it at 1050 µm for d = 3 and 900 µm otherwise).
- `surgery.hpp`: `run_surgery_decoders` and `run_surgery_frame` have a last parameter `gpu` (default -1: on if
  `QPUFORGE_FRAME_GPU=1`, as `FrameRunOptions::gpu`); ignored in CPU builds. `qec.hpp`: `frame_detail::impact_onset`,
  `impact_active`, `impact_decay`, `impact_channel` (the impact draws of `run_memory_frame` / `sample_shot`, factored
  out unchanged). GPU builds: the C interface `frame_gpu_abi.h` is at version 2 (herald fields, `qf_gpu_impact`, an
  extra `qf_gpu_sample` argument); `frame_gpu::sample` takes optional `frame_gpu::Hooks`.
- `pulse.hpp`. **Behaviour change:** after `calibrate_chip_cz(D, R, ...)`, `R.max_abs_zz_kHz` is the largest `|zz_idle_kHz|` over the
  pairs of `R` as the calibration leaves them: calibrated pairs with their calibrated idle ZZ, pairs without a coupler
  unchanged (for a report as `analyze` forms it, with each pair listed once). It used to keep the value `analyze` had
  formed. `analyze` alone gives what it gave before. Code that took
  the maximum over `R.pairs` itself to avoid the stale summary gets the same value from the summary now.
- `device.hpp`: `summarize_report(ChipReport&)` forms the summary of a report from its entries; code that changes
  entries calls it afterwards. In `MeasuredModel::R` and the `truth` report of `synthesize_characterisation` T2, the gate
  errors and the summary follow the measured (scattered) values; they used to keep some of the design's.
- `layout.hpp`: the cell-level control-line budget of the reviews is `CellLineBudget` (was `LineBudget`; same members,
  same `line_budget(D, R, S, mo)`, `line_budget_summary`, `line_budget_json` overloads); `LineBudget` is #28's chip-level
  budget. `extract_capacitance` takes an optional `PanelSolution*` (was `excite` and `std::vector<PanelCharge>*`), as in #28.
- `surgery.hpp`: `prepare_surgery` has a sixth parameter `correlated` (default `false`), `run_surgery_frame` a fourth
  parameter `decoder` (default `SurgeryDecoder::Separate`), and `surgery_parity`, `surgery_cnot`, `surgery_experiment`
  and `surgery_cnot_reference` a last parameter `gap` (default 1). Calls written for the earlier signatures compile
  and give the same results. `SurgerySetup` and `SurgeryResult` have new members; `SurgerySetup` holds a
  `std::unique_ptr` more and stays move-only. New names in `qpuforge`: `SurgeryFault`, `JointEdge`, `JointDEM`,
  `SurgeryDecoder`, `build_joint_dem`, `surgery_faults`, `surgery_fault_signatures_of`, `surgery_decoder_name`,
  `run_surgery_decoders`; `surgery_fault_signatures` has an overload taking a fault list.
- `surgery.hpp`, two-pass decoding. **`SurgeryDecoder::Correlated` and `CorrelatedUF` apply the hint rules of
  `CorrelatedOptions` by default**, so their failures differ from before on the same seed; `CorrelatedOptions::unfiltered()` gives the earlier
  decoder shot for shot. `run_surgery_decoders` and `run_surgery_frame` have a new last parameter `correlated` (a
  `CorrelatedOptions`, after `gpu`), and `run_surgery_decoders` has an overload that takes a list of
  `SurgeryDecoderSpec`. Calls with a list of decoders compile as before, except an empty list `{}` and a list in which
  each decoder has braces of its own: those fit both overloads.
  The rows of `SurgerySetup::correlated` are sorted likeliest first (they were in the order of the joint edges);
  `SurgerySetup` has the new members `correlated_relative`, `correlated_back`, `correlated_back_relative`,
  `correlated_back_pairs`, `other_hyperedge_faults` and `other_hyperedge_p`, and `SurgeryResult` has `worse_than` and
  `correlated`. New names in `qpuforge`: `CorrelationTable`, `correlation_pairs`, `HintSupport`, `hint_support_name`,
  `HintWeights`, `CorrelatedOptions`, `CorrelatedCounts`, `CorrelatedScratch`, `decode_correlated`, `FaultSweep`,
  `sweep_single_faults`, `sweep_fault_pairs`, `surgery_decoder_two_pass`, `SurgeryDecoderSpec`, `CorrelatedProfile`,
  `run_correlated_profile`.
- `unionfind.hpp`: `UFCostModel` has the new members `hint_fixed`, `hint_row`, `hint_pair` and `hint_kept` (0 unless
  set; `serial_bram()` and `parallel_growth()` set them) and `hint_cycles`.
- `qec.hpp`: `FaultSignature` (and `SurgeryFault` in `surgery.hpp`) has the new member `channel`, the number of the noise
  channel that the mechanism is an outcome of. The fault enumerations set it; two mechanisms with one number exclude
  each other. -1, the default, stands for a mechanism of its own.
- `compiler.hpp`: `CompileOptions` has a third member, `retime` (empty by default: `compile()` is unchanged for every
  caller that does not set it), and `ScheduledOp` is a new name in `qpuforge`.
- `surgery.hpp`: `SurgerySchedule::just_in_time` (default `true`) changes the compiled schedule of every surgery
  experiment that has qubits joining at a merge; set it to `false` for the as-soon-as-possible schedule of before.
  `SurgeryExperiment::joining`, `SurgerySetup::timing` and `SurgeryResult::differ_with` are new members, `SurgeryJoin`
  and `SurgeryTiming` new names. `surgery_detail::check_gap` refuses strips longer than `surgery_detail::kMaxGap` (999).
- `surgery.hpp`, routes with bends: `SurgeryRegion` has a new last member, `more` (aggregate initialisation with the
  five values of before still compiles, with a missing-initialiser warning under `-Wextra`). `SurgeryDecoder` has a new
  enumerator, `CorrelatedUF`. `surgery_parity` has a new last parameter `shift` and `surgery_experiment` two, `shift`
  and `bus` (all default 0: calls written for the earlier signatures compile and give the same circuits).
  `region_faces` and `make_surgery_lattice` refuse regions that break the face rules, are in separate pieces or have a
  hole (no rectangle does). `make_surgery_lattice` also refuses a main rectangle with a negative width or height, which
  used to pass as a region without data, a straight strip of the wrong type for its patches (an XX merge of two
  stacked ones), an origin or a size above 2048 data qubits (`surgery_detail::kMaxCoord`), a distance above 2047 (the
  builders too, before they compute with it), two patches that share data qubits, and a region that is no merge but
  has a rectangle with a route's edges. `build_surgery` checks the regions of the phases like `make_surgery_lattice`,
  and refuses a face with no measure qubit on the lattice, two regions of a phase that share a data qubit, a schedule
  without one `init_flip` (0 or 1) per patch, and an init or final basis that is neither Z nor X. It also refuses two
  kinds of schedule that could run with a wrong result: route data that go straight from one merge into another (X_A
  X_B or Z_A Z_B could be lost; the same merge may go on with a deeper or shallower route), and a flipped input of a
  patch merged from the start, if the flip ends on a side that the route joins, at a face without route data (a
  detector fired without noise). No builder makes any of these. `SurgerySchedule::hook_aware_routes` (default `true`)
  changes the CZ order of route faces in bent routes only, and only where the hook model's distance rises.
  `SurgeryFault` and `surgery_fault_distance` are declared earlier in the header (before `build_surgery`, which uses
  the search), with the same definitions.
- `qec.hpp`: `MatchingDecoder` has a second constructor, `MatchingDecoder(n_det, edges)`, from any list of edges with
  members `a`, `b`, `obs` and `p`. `obs` may be a mask of up to 8 observables; `decode()` and `decode_scaled()` then
  return the XOR of the masks along the matching instead of 0 or 1. The constructor from a `DetectorErrorModel` is
  unchanged.
- `UnionFindDecoder::decode` is now a wrapper around a private template; its signature and results are unchanged.
  `StreamingUnionFind::decode(defects, ws)` is unchanged; `decode(defects, ws, StreamOptions)` is new. `StreamScratch`
  gained members. A `StreamingUnionFind` now also keeps the whole detector graph (`global()`).
- `circuit.hpp`: `check_circuit(const Circuit&)` throws `std::runtime_error` for an operation that is not a logical one,
  for a gate with the wrong number of qubits, with a qubit outside the circuit or one qubit twice, with an angle or a
  matrix that is not finite, or with a matrix that is not unitary to 1e-3, and for a measurement into a classical bit
  outside the circuit. `compile_detail::lower` (so `compile()`), `simulate_logical` and `tableau_records` call it.
  `parse_qasm` refuses what it cannot read in full (see Fixed) and has a second parameter, the largest number of gates
  (default ten million). `simulate_logical()` and `run_ghz_fidelity()` refuse more than 28 qubits. The former also
  refuses a circuit that resets a qubit after a gate on it or uses one again after its measurement, the latter a logical
  qubit that the program does not have, and `edge_layers` (so `random_xeb`) an edge that does not join two qubits of the
  circuit.
- `compiler.hpp`: `Compiled::measures` and the list `meas` that `compile_detail::lower` fills hold one measurement per
  classical bit, the last one written to it. An earlier one has classical bit -1 in the gates that `lower` returns. In a
  dynamic program it keeps its `MEASURE` op with that bit, and `build_frame_program` gives it a bit of its own after
  those of the circuit (`FrameProgram::nclbits` is then larger than `Compiled::nclbits`). `emulator.hpp`:
  `RunResult::dynamic` is new, and `ideal_top` is empty for a dynamic program. `run_density_fidelity` throws
  `std::runtime_error` for a circuit that resets a qubit or uses one again after its measurement; `compile`, `run`,
  `run_records` and `build_frame_program` throw it for a classical bit out of range. `emu_detail::record_to_bits`
  replaces `key_to_bits`.
- `FrameRunOptions::stream` together with heralds used in the decoder: the shots with a herald are decoded by the
  streaming decoder (they were decoded by the batch one). The streaming decoder must then be built from the setup's
  own detector error model; `run_memory_frame` throws otherwise.
- `unionfind.hpp` adds `UFOpCounts`, `UFCostModel`, `StreamOptions` and the `uf_detail` namespace to `qpuforge`;
  `qec.hpp` adds `HeraldModel`, `StreamProfile`, `ShotRecord`, `fault_signatures`, `build_herald_model`,
  `prepare_herald_model`, `run_stream_profile`, `syndrome_hash`, and `frame_detail::LeakChain` / `leak_chain`.
  `FrameRunOptions` has a new member `record` (default `nullptr`) and `run_stream_profile` an optional last parameter
  `record`; calls written before compile unchanged and give the same results.
- `qec.hpp` adds `LeakagePrior`, `LeakageDefects`, `build_leakage_prior`, `apply_leakage_prior`, `require_prior_use`,
  `leakage_defects`, `expected_defects` and, in `frame_detail`, `LeakFaults` / `leak_faults`, `LeakEvents` /
  `leak_events`, `LeakStep`, `replay_leak_steps`, `SignedWeight` and `LeakedReadout`. `leak_chain` takes an optional
  last argument that keeps only the consequences whose flip a leaked readout replaces. `MemorySetup` has a new member
  `leak_prior` (empty by default), `ShotRecord` a new member `leaked` and a member function `resize`.
- `herald_footprints` takes the fault list that its signatures belong to, as its third argument (it listed the
  program's Pauli faults itself).
- `run_memory_frame` with heralds and a streaming decoder compares that decoder's edges, their weights and logical bits
  with the setup's own and throws if they differ. It compared only the number of edges.
- `BurstSpec` is now defined before `FrameRunOptions` (same members, plus `radius`, default 0).
- `frame_detail::FaultDesc` (internal) gained `owner`.
- `enumerate_faults(F, E, long* steps = nullptr)` and `optimize_cz(S, fluxc_on, t_rise, dt, max_eval, leak_weight = 0,
  leak_limit = 1, coh_limit = 1)` gain optional arguments. 0.4 calls compile unchanged; `optimize_cz` called without
  them has no leakage fallback (`calibrate_cz_pair` passes the `CZModel` values).
- `CZModel::kVersion` is 4 (was 2): a CZ cache of another model version, such as one written by 0.4, is ignored with a
  warning and its calibrations are re-simulated.
- New header `include/qpuforge/materials.hpp`, included by `qpuforge.hpp`. It adds `MaterialsQuantity`,
  `MaterialsProducer`, `MaterialsSidecar`, `MaterialsApplyOptions`, `MaterialsReportLine`, `MaterialsReport`,
  `materials_from_json`, `load_materials`, `apply_materials` and the `materials_detail` namespace to `qpuforge`. Code
  that includes `qpuforge.hpp`, defines one of these names itself and uses `using namespace qpuforge` can now hit an
  ambiguity.
- New headers `include/qpuforge/unionfind.hpp`, included by `qec.hpp`, and `include/qpuforge/surgery.hpp`, included by
  `qpuforge.hpp`. They add `UFScratch`, `UnionFindDecoder`, `StreamScratch`, `StreamingUnionFind` and the
  lattice-surgery names (`Surgery*`, `StabilizerTableau`, `make_surgery_lattice`, `region_faces`, `build_surgery`,
  `surgery_*`, `tableau_records`, `check_surgery_noiseless`, `prepare_surgery`, `run_surgery_frame` and the
  `surgery_detail` namespace) to `qpuforge`, with the same possible ambiguity; for the union-find names, also in code
  that includes only `qec.hpp`.
- `save_design` and `write_layout_svg` (`device.hpp`) throw `std::runtime_error` when the file cannot be opened or
  written; they used to return as if it had been written.
- The materials reader changes nothing else: chip JSON files and the output of `qpuforge analyze` without
  `--materials` are as before.
- Stricter sidecar validation (D4): a hand-written sidecar whose numbers have no `provenance`, an unknown one, or a
  `literature` / `measured` value without `reference` is now rejected (`std::runtime_error`), as is a value outside the
  ranges above, a sidecar without `produced_by.tool`, or inconsistent `placeholders` / `contains_placeholders`.

### Known issues
- **Open review findings on the mask connectivity now on `main`** (details in docs/design/mask-connectivity.md). The
  approach is known to be electrically wrong on the points below. A redesign is in progress. Its first step, the
  stricter checks of PR #28, is on `main` already and the committed masks fail them (`layout_presets`, 9 checks;
  `qpuforge gds` reports "metal connectivity NOT clean" for them); the corrected geometry is not on `main` yet:
  - the SQUID ground lead and the flux-line short share one modelled airbridge to the plane (galvanic T1 channel,
    estimated 0.1–1 µs; the pocket is treated as ideal ground);
  - the flux-line short couples only ~0.004–0.011 pH to the SQUID loop (~90–290 mA for Φ0/2): the flux lines do not
    yet tune the qubits;
  - the XY bump pad is ~30 µm from two coupler pads (C ≈ 1.4–1.6 fF against 0.036 fF to the qubit): the 0.03 fF /
    23.8× control-line figures do not hold;
  - the connectivity gate counts single-bridge chains as ideal ground; the junction rule and the control-line model
    lack mutation-resistant tests; `line_budget` overstates the flux T1 limit by (f01/5.5 GHz)².
- **Control-line budget missed on BF-49 and GF-97.** The flux line's T1 limit is 9.7× the design T1 of the worst
  qubit (budget 10×), so the budget is reported, not gated. The XY line meets it (11.4×).
- **No foundry DRC deck has been run.** The masks pass the in-house checks (placement, 4 µm width/space on the merged
  etch layer, metal connectivity, control-line budget). Corner-to-corner spacing and airbridge rules are not checked.
- **Ground straps are modelled, not extracted.** A strap's capacitance to the coupler body or bus strip it crosses
  (about 0.2 fF over a 6 µm bus at 3 µm bridge height) is not in the extraction cells.
- **The flux lines' mutual inductance to the SQUID loops** (the flux coupling itself and its own T1 channel) is not
  modelled; the control-line budget covers their capacitive coupling only.

## [0.4.0] (unreleased)

Finishes the software side of Phases Alpha and Beta and starts Phase Gamma: an exact decoder at any number of defects,
memory experiments in both bases, correlated error bursts, hardware-gate evaluation from measured data, Beta-1 rev C and
the Gamma-1 (GF-97) distance-7 design. It also adopts thread-count-independent Monte Carlo and folds in the 0.3
follow-up fixes: JSON and GDSII hardening, and the scope of two PR #2 changes (the Alpha-1 v1.1 direct coupling and the
CZ flux-noise term). See the README "What's new in v0.4" table.

### Added
- `matching.hpp`: `BlossomMatcher`, Edmonds' blossom algorithm for minimum-weight perfect matching (dense, primal-dual,
  O(n³), integer weights).
- `qec.hpp`:
  - Exact decoding at any number of defects. `DecodeMethod` selects `Auto` (dynamic programme up to 8 defects, blossom
    above), `DP`, `Blossom`, `Greedy` or `Legacy` (the 0.3 behaviour: exact up to 22 defects, greedy above).
  - Memory experiments in the X basis: `memory_experiment(S, rounds, basis)`; `prepare_memory(..., basis)`.
  - Correlated bursts from high-energy impacts: `BurstSpec`, `burst_noise`, `burst_floor`.
  - Syndrome and decoder statistics in `MemoryResult`: `detection_by_round`, `mean_defects`, `max_defects`,
    `frac_over_22`, `decode_us_per_shot`.
  - `FrameRunOptions`: run a memory experiment with another setup's decoder, or with a chosen decode method.
  - `enumerate_faults` follows only the qubits a fault touches, skips time slices without an operation on them, and
    runs in parallel: 8.5× faster on the Gamma-1 chip at 14 rounds on two cores. The 0.3 routine is kept as
    `enumerate_faults_reference`; the two agree fault by fault.
- `characterise.hpp`: the `qpuforge.characterisation.v0` data file, `model_from_measurement`,
  `evaluate_hardware_gate` (Alpha and Beta hardware gates from ROADMAP.md) and `synthesize_characterisation` (a virtual
  chip for rehearsal).
- `presets.hpp`: `plan_readout` (at most 9 resonators per feedline) and `gamma1()`. `device.hpp`: `f01_for_11_20`.
- CLI: `synth-chip`, `hwgate`, `qec --basis Z|X|both`, `qec --bursts`, `qec --decoder exact|legacy|greedy`,
  `new --preset gamma1`, `gds --synthesize --from`.
- Designs: Beta-1 rev C, Gamma-1 (GF-97), and the Alpha-1 v1.1 characterisation plan.
- `examples/gamma1_review.cpp`; `examples/review_util.hpp` (shared by the Beta and Gamma reviews); `tools/fill_spec.py`.
- Thread-count-independent Monte Carlo (`docs/design/deterministic-mc.md`). Every frame-simulation shot draws from its
  own generator, seeded by `frame_shot_seed(seed, shot)`, and partial sums are added in a fixed block order; the
  trajectory emulator adds its sampled XEB in trajectory order. Results are bit-identical for any `OMP_NUM_THREADS` and
  OpenMP schedule.
- `presets.hpp`: `alpha1_with_coupling(d, g_GHz)`. `device.hpp`: `ChipDesign::cz_flux_noise` (design JSON
  `gates.cz_flux_noise`).
- Tests: eleven new groups (`matching`, `fault_enumeration`, `memory_bases`, `bursts`, `characterisation`,
  `designs_v04`, and the serialisation groups `json`, `gds`, `json_rfc`, `json_depth`, `gds_write`), checks of the
  opt-in flux term and the 4 MHz direct coupling in `coupler_and_flux`, and the tuned-anharmonicity |11⟩–|20⟩ test in
  `transmon`: 321 checks in all (186 in 0.3.0), and a third review smoke test. Outside the validation checks: the
  `determinism` (1, 2, 3, 4 and 8 threads in one process) and `determinism_env` (separate processes under
  `OMP_NUM_THREADS` = 1, 2, 4, 8) guards, the `fp_contract` and `fp_contract_flags` build-flag guards, and the
  `cli_version`, `cli_version_short` and `cli_usage` CLI guards.

### API changes
- **`MatchingDecoder::decode(defects, DecodeScratch&, DecodeMethod = Auto)`** replaces
  `decode(defects, std::vector<double>& cost, std::vector<int>& choice)`. `DecodeScratch` holds the work arrays of both
  matchers, and reports the matching weight and the method used.
- `prepare_memory(D, R, nm, rounds, basis = 'Z', build_decoder = true)` and
  `run_memory_frame(M, shots, seed, FrameRunOptions = {})` gain optional arguments. 0.3 calls compile unchanged.
- `memory_z_experiment(S, rounds)` is now a wrapper for `memory_experiment(S, rounds, 'Z')`. `MemoryExperiment` gains
  `detector_round` and `basis`.
- **Behaviour change:** shots with more than 22 defects are now decoded exactly. Logical error rates of long or large
  experiments drop; nothing changes where shots stay below 22 defects (distance 3 up to 25 rounds). Pass
  `DecodeMethod::Legacy` (`qpuforge qec --decoder legacy`) to reproduce 0.3 results on the same syndromes.
- **Behaviour change:** `beta1()` is rev C. Its readout plan has 6 feedlines (was 3), with resonators from 6.90 GHz in
  60 MHz steps. `gds` no longer overwrites a cell file it was asked to load.
- **Behaviour change:** `ChipReport` pairs: `cz_interaction_GHz` is solved at the anharmonicity the moving qubit has at
  the interaction point (`f01_for_11_20`), 1–2.5 MHz above the 0.3 estimate.
- `tools/fill_beta_spec.py` is replaced by `tools/fill_spec.py beta` (and `gamma`).
- **Behaviour change:** the frame Monte Carlo seeds every shot separately. The same seed therefore gives a different,
  statistically equivalent sample than 0.3, and the same sample at any thread count. `openmp_threads` in the review
  provenance is informational.
- **Behaviour change:** `alpha1_v11()`, and through it `beta1()` and `gamma1()`, keep the 4 MHz direct qubit–qubit
  coupling (`alpha1_with_coupling`). Since PR #2 they had inherited 1 MHz from `alpha1()`, so the presets no longer
  reproduced the committed design files; they do again. `alpha1()` (Alpha-1 v1.0) stays at 1 MHz.
- **Behaviour change:** the CZ flux-noise term is added to `PairReport::err_2q` only when `ChipDesign::cz_flux_noise`
  is on: on for `alpha1()`, off for `alpha1_v11()`, whose pulse calibration carries its own flux terms. Design JSON
  without `gates.cz_flux_noise` follows `tunable_coupler.model_coupler`. Fixed-coupling and generic tunable designs get
  their pre-PR #2 `e_2q` back. The term is still computed and printed for every design. Neither change moves a logical
  error rate or circuit fidelity: the emulators take the control error and their own decoherence model, not `err_2q`.
- `Json::parse` rejects input that is not RFC 8259 JSON (see Fixed).

### Changed
- Every review output except the historical Alpha-1 v1.0 review (`results/alpha1_review.*`: pre-PR #2 model, not
  regenerated), and `results/design_study.*` and `results/test_output.txt`, were regenerated from `802ceb7` with CZ
  model version 2, the exact decoder and the thread-count-independent Monte Carlo (`results/PROVENANCE.md`).
- Build: every target is compiled with `-ffp-contract=off` (`QPUFORGE_COMPILE_OPTIONS`), so `-march` / FMA choices no
  longer change results; `fp_contract` and `fp_contract_flags` check it.
- The Beta and Gamma reviews report both memory bases, the largest per-pair CZ leakage, and the mask-level DRC counts.
- The Beta gate adds a 100-round detection-rate stability criterion and an extraction criterion for the layout.
- Review smoke runs shorten the long experiments (setup time is quadratic in the number of rounds).

### Fixed
- **Error bars of fitted logical error rates were too small.** The reviews took the error of a fit over several round
  counts from the last round count alone. The slope of a free-intercept fit is less certain than that: by about 20 % for
  five round counts and 40 % for four. `fit_eps_per_round_err` propagates the binomial errors of all points through
  the fit; it is checked against the scatter of 4,000 synthetic fits. Every ± on a fitted value, and on a Λ derived
  from one, is wider than in 0.3. Single-run estimates were already correct.
- JSON: `Json::parse` accepts only RFC 8259 numbers and string escapes (`\uXXXX` is decoded; unknown escapes and raw
  control characters are rejected), and `dump` escapes control characters. Nesting deeper than 256 levels throws
  ("json: nesting too deep") instead of overflowing the stack.
- GDSII: `gds::write` throws if the output file cannot be opened or written.
- Build: the `fp_contract` guard is built with the same flags as the real targets (`QPUFORGE_COMPILE_OPTIONS`), so a
  build that drops `-ffp-contract=off` fails it.
- CLI: the usage text lists `--version` / `-V`.

### Known issues
- CZ leakage: the worst frequency combination leaks 2.3e-04 per gate, above the 2e-4 limit of the Alpha
  simulation gate (mean 5.7e-05). Alpha-1, Beta-1 and Gamma-1 share the same 16 frequency combinations, so the
  pair class appears on all three chips (Q8–Q11 on AF-17).
- No layout passes the merged-etch width/space DRC (4 µm / 4 µm, projection metric): AF-17 has 34 width + 202 space violations,
  BF-49 rev C 98 width + 504 space violations, and GF-97 194 width + 1,016 space violations. The
  masks are not fabrication-ready.
- Setting up a memory experiment takes time quadratic in the number of rounds (single-fault enumeration).
- The hardware-gate chain has only been run on synthetic data from the virtual chip.

## [0.3.0] - 2026-11-27


First tagged release. Adds pulse-level CZ calibration, a leakage-modelled QEC frame simulator, layout synthesis with
GDSII output, and the Alpha-1 v1.1 (AF-17) and Beta-1 (BF-49) designs. See the README "What's new in v0.3" table.

### Added
- `pulse.hpp`: a qubit–coupler–qubit charge Hamiltonian, piecewise-exact CZ propagation, and 3-knob calibration. Also
  flux-noise and spectator-crossing error terms, plus per-pair calibration of a whole chip with an on-disk cache.
- `qec.hpp`: a per-qubit leakage flag next to the Pauli frame. It models CZ leakage injection, transport, seepage,
  leakage-removing reset and data-qubit leakage removal (DQLR).
- `layout.hpp`, `gds.hpp`: method-of-moments capacitance extraction, parametric cells, Gauss–Newton cell synthesis,
  chip assembly, DRC and a GDSII writer.
- `core.hpp`: Householder + implicit-QL tridiagonal eigensolver (`sym_eigen_tri`).
- Circuits: mid-circuit `reset` (OpenQASM `reset`, `Circuit::reset`, `Op::RESET`) and dynamic-circuit detection.
- CLI: the `cz` and `gds` sub-commands, plus `qec --leakage-removal` and `--version`.
- `device.hpp` (PR #2): an Alpha-1 three-transmon coupler model. With `ChipDesign::tc_model` (design JSON
  `tunable_coupler.model_coupler`, plus `g_qc_MHz` and `coupler_EC_GHz`), `analyze()` parks a coupler transmon at the
  exchange null (`coupler_exchange_null()`) and takes the idle ZZ from a three-level diagonalisation of qubit, coupler
  and qubit, instead of the typed `tc_residual_zz_kHz`. New `PairReport` fields: `coupler_f_GHz`, `coupler_J_MHz`.
- `device.hpp` (PR #2): a CZ flux-noise term. `analyze()` finds the flux of the higher qubit at the CZ interaction
  point and adds the short-time 1/f infidelity there (`flux_dephasing_rate()`, `flux_pulse_infidelity()`) to `e_2q`.
  New `PairReport` fields: `cz_flux`, `cz_df_dflux`, `cz_flux_err`. For Alpha-1 it is 2.0–4.6e-5 per CZ.
- CLI (PR #2): `qpuforge analyze` prints two new pair columns, `flux_e` (CZ flux-noise error) and `c_GHz` (coupler
  park frequency).
- `docs/WHITEPAPER.md` (PR #2): "Transmon anharmonicity and the Alpha-1 processor", with the AF17 layout figures
  `docs/af17-*.png` (an earlier drawing that does not match `AF17_v11.gds`).
- Tests (PR #2): new `coupler_and_flux` CTest group (label `physics`).

### API changes
- **`Op::RESET` is a new enumerator, appended after `Op::X`.** All existing `Op` values keep their 0.2 numbering. A
  pre-release build of 0.3 put `RESET` between `MEASURE` and `BARRIER`, which renumbered `BARRIER`, `RZ`, `SX` and `X`.
  If you serialised `Op` as an integer with that pre-release, re-generate the data. Code that `switch`es over `Op`
  must handle `RESET`.
- **`compiler.hpp`: `lower(const Circuit&, meas&, bool& dynamic)`** is new. It reports whether the circuit has
  mid-circuit measurement feed-forward or resets. The 0.2 signature `lower(const Circuit&, meas&)` is still available
  as an overload that discards the flag.
- `NoiseModel::only()` accepts `"reset"` and `"leakage"`.
- `ChipDesign` gains `tc_model` and `tc_coupler_EC` (PR #2). Design JSON without `model_coupler` loads with the
  coupler model off.
- `ChipDesign` gains `coupler` (`CouplerElement`) and `leakage` (`LeakageSpec`). Old chip JSON files still load, with
  physical couplers off.
- **Behaviour change:** `LeakageSpec::model` defaults to `true`. As a result, the Pauli-frame QEC model applies
  `leak_1q` = 1e-6 per single-qubit gate, plus seepage, to old chips too. To get 0.2 behaviour, set
  `"leakage": {"model": false}`.
- **Behaviour change (PR #2): Alpha-1 direct coupling is 1 MHz (was 4 MHz).** `alpha1()` sets `g = 0.001`, so the
  link capacitance is 0.035 fF (was 0.14 fF), and it turns the coupler model on. Alpha-1 idle ZZ is now computed,
  −4.3 to −13.8 kHz, not the typed 5 kHz. `designs/alpha1/alpha1.json` and `examples/alpha1.json` were updated to
  match. `alpha1_v11()` and `beta1()` are built from `alpha1()`, so they inherit the 1 MHz coupling too (it was 4 MHz
  when their v0.3 review outputs were generated); see the open issue on Alpha-1 v1.1 / Beta-1 coupling.
- **Behaviour change (PR #2): `e_2q` from `analyze()` includes the CZ flux-noise term for every design whose higher
  qubit is tunable**, not just Alpha-1. Pulse-calibrated pairs (v1.1, Beta-1 reviews) overwrite `e_2q` with the
  calibrated value, so their review CZ errors are not affected, but abstract and fixed-coupling models are: mean `e_2q`
  of `gen0_surface17()` rises from 4.09e-3 to 5.98e-3, and of a 3×3 fixed-coupling grid at g = 3 MHz from 3.87e-3 to
  5.15e-3. Committed outputs generated before PR #2 (`results/design_study.*`, the Gen-0 row of the Alpha-1 ladder) do
  not include it.

### Changed (release clean-up)
- **CZ model:** the default coupler truncation is now `Lc = 4` (was 3); qubit/coupler/qubit levels are 4/4/4.
  - Lc = 3 was not converged: it left a 4e-3 rad conditional-phase error. At Lc = 4, one more level changes the phase
    by 6e-5 rad.
  - Per-pair calibration is about 1.6× slower.
  - All CZ calibrations and review outputs were regenerated. Headline changes are within Monte Carlo error. One
    exception: Alpha-1 v1.1 pair Q8–Q11 now leaks 2.3e-4 per CZ (was 1.3e-4), above the 2e-4 gate limit; the mean is
    5.7e-5.
- **CZ cache:** the cache is versioned (`CZModel::kVersion = 2`).
  - Keys include the time step, optimiser budget, level truncations and charge cutoffs.
  - The file is wrapped as `{schema, model_version, entries}`; unversioned or other-version files are ignored with a
    warning and re-simulated.
  - `results/cz_cache.json` was regenerated by the review runs.
- **Wording:** "leakage-aware QEC" is now "leakage-modelled QEC". Leakage is simulated, but the decoder does not use it.
- **DRC:** new minimum width/space check on the merged etch layer (4 µm, projection metric).
  - The AF-17 and BF-49 first-cut layouts do not pass it. "DRC clean" claims were reworded.
  - The Beta exit criterion now covers placement and island spacing only.
- **QEC:** `summarize()` warns when fault mechanisms flipping more than two detectors are missing from the matching
  graph (new `hyperedge_p`), and when faults flip the logical without any detector.
- **Specs:** BETA-1 caveats added: no leakage herald in the decoder; Λ is a matched-model best case;
  `residual_ctrl_err` is an assumed allowance.
- **Review programs:** they take `--out`, `--cache` and `--smoke`, and write a provenance block (see
  `results/PROVENANCE.md`). Review outputs are generated by code only; there are no hand-written additions.
- **Tests:** 186 checks (was 96; includes the PR #2 `coupler_and_flux` group), split into labelled CTest entries, plus two review smoke tests.

### Fixed
- `gds`: record lengths over 65,530 data bytes (polygons with more than 8,190 vertices) now throw instead of silently
  wrapping. Coordinates are range-checked. BGNLIB/BGNSTR carry the real date (or `SOURCE_DATE_EPOCH`).
- clang `-Wc++20-extensions` (structured binding captured in a lambda) in `calibrate_cz_pair`.
- `-Wunknown-pragmas` flood in builds without OpenMP.
- The test suite no longer writes a fixed `/tmp/qpuforge_test.gds`.

### Known issues
- PR #2 changes that are not yet reflected in committed outputs: the Alpha-1 v1.0 review (`designs/alpha1/alpha1_review.*`,
  `results/alpha1_review.*`) predates the coupler model, the 1 MHz coupling and the flux term; the v1.1 / Beta-1 outputs
  were generated at 4 MHz coupling and without the flux term in `analyze()`.
- `docs/WHITEPAPER.md` describes a tuned-α |11⟩–|20⟩ solve that `analyze()` does not do; `analyze()` uses the idle-α
  estimate `f_partner − α_idle`, about 2 MHz low.
- Alpha-1 v1.1 pair Q8–Q11 leaks 2.3e-4 per CZ, above the 2e-4 gate limit.
- The AF-17 and BF-49 first-cut layouts fail the merged-etch width/space DRC (4 µm / 4 µm, projection metric):
  AF-17 has 34 width + 202 space violations, and BF-49 has 98 width + 602 space violations. The masks are not
  fabrication-ready.
