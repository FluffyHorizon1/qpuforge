# Design note: a leakage prior in the detector error model

Status: implemented in PR #99 (`LeakagePrior`, `build_leakage_prior`, `apply_leakage_prior`, `leakage_defects`,
`expected_defects`, `frame_detail::leak_faults`, `frame_detail::leak_events` in `include/qpuforge/qec.hpp`;
`qpuforge qec --leak-prior`). Opt-in: a setup that does not call `apply_leakage_prior` decodes as before, bit for bit.
Study: `examples/leak_prior_study.cpp` → `results/leak_prior_study.{txt,json}`. Since that PR the prior holds a
consequence that would flip the bit of a leaked readout where the herald model has it, on the edge without that flip.
The numbers of the study are from this version.

## Purpose

The detector error model is built from the Pauli faults of the circuit (`enumerate_faults`). Leakage is simulated, but
it is not in that model: the decoder takes every detection event that leakage causes for a Pauli fault, at the Pauli
fault's probability. Derived herald weights (`derived-herald-weights.md`) correct the weights around a readout that
heralds. They do nothing for a shot without heralds, so the leakage that the readout misses, and data-qubit leakage
before it reaches a measure qubit, stay invisible to the decoder. That note lists this as a limit.

This note puts the faults of leakage into the model itself and measures what that is worth.

In short: at ten times Gamma-1's leakage and with exact matching the prior lowers the failures without heralds by 4.5%,
2.6% and 5.3% at d = 3, 5 and 7, and at d = 5 by 15.2% when the data qubits leak and only the reset removes leakage, so
that it lasts for rounds. On top of derived herald weights the figures are 2.7%, not resolved, 4.2% and 10.5%. At the
chip's own leakage no change is resolved at d = 3 and 5; d = 7 was not decoded with the prior there, because its
failures are too few. With leaking data qubits and DQLR that transfers the leakage to the measure qubits, the prior
saves 8% of the failures without heralds at ten times the leakage (d = 5, one set of shots). One limit is the form of
the model: independent edges cannot hold that the faults of one leakage excitation come together. What that costs in
failures is not measured.

## What is added

`frame_detail::leak_faults` walks the circuit once and gives every consequence of leakage with the probability that it
happens in a shot. The transitions are those of the sampler (`sample_shot`), to first order in the leakage
probabilities, that is, for one excitation at a time:

| Event | Consequence |
|---|---|
| a CZ leaks its moving qubit | X and Z on the partner, each with probability 1/2 |
| a CZ with a leaked qubit, and the leakage stays (probability 1 − `transport`) | Z on the partner with probability 1/2 |
| a CZ with a leaked qubit, and the leakage moves to the partner (`transport`) | X and Z on the qubit that returns, each 1/2 |
| readout of a leaked qubit | the bit is flipped if its noiseless value is 0, unchanged if it is 1, and flipped with probability 1/2 if it is not deterministic |
| DQLR pulse, seepage | X and Z on the qubit that returns, each 1/2 |
| reset, if it removes leakage | the excitation ends, with no error |

Each consequence is a Pauli after a moment of the circuit or a flipped readout bit. `fault_signatures` gives the
detectors and the logical bit that it flips, as for any Pauli fault. `build_leakage_prior` collects the probabilities
per edge of the model; consequences on the same edge combine as independent faults, p ← p(1 − q) + q(1 − p). A
consequence that flips one or two detectors but has no Pauli fault with the same signature becomes a new edge. One that
flips more than two is left out and its probability reported (`dropped_mass`).

**A leaked readout takes a flip out.** The readout of a leaked qubit is an assignment: the bit reads \|1⟩ whatever the
Pauli frame says. So a consequence that would flip this bit in a circuit without leakage does not flip it, and without
the flip it can belong on another edge. That holds for the excitations that are on the measure qubit at this readout c,
and the consequence is split: the part Z_c · P(consequence \| leaked at c) goes on the edge without the flip, the rest
keeps its signature. The herald-aware prior (below) does the same with ρ_c in place of Z_c. Edge and probabilities are
those of the herald model (`frame_detail::LeakedReadout` and `leak_chain`; "The heralded readout is an assignment" in
`derived-herald-weights.md`), so the prior and the herald model have every consequence on the same edge. If the graph
has no edge for what is left, the consequence stays where it is without leakage, in both.

This matters when the data qubits leak and DQLR transfers the leakage: a data qubit then returns randomised right before
the round in which its measure qubit is read out leaked. In that case (d = 5, at ×1 and at ×10) it concerns 11% of the
prior's probability: 8% are on another edge for it, 3% have no edge without the flip. In the study's other cases it
concerns at most 0.7%.

This is for a reset that removes leakage: an excitation is then leaked at one measure-qubit readout at most. After a
plain reset the qubit is read leaked again in the rounds that follow, each of these readouts takes a flip out, and where
that leaves the consequence depends on how long the leakage lasts. There neither model takes anything out.

`apply_leakage_prior(M)` combines these probabilities with those of the setup's model and rebuilds the decoder. The
edges of the decoder graph keep their indices: the model keeps its edges in place and new ones go to the end. The herald
model is built again if leakage brings new edges, or changes which of two parallel edges the decoder keeps. The herald
footprints of the fixed factors (`heralded-leakage.md`) are built again with the faults of leakage among those of a
measure qubit's round.

## Two versions of the prior

**Blind** (`apply_leakage_prior(M)`): every excitation counts in full, whatever a readout says.

**Herald-aware** (`apply_leakage_prior(M, &heralds)`), for a decoder that uses heralds. A readout that stays silent is
evidence against leakage. With herald fidelity f and false-herald rate r, the readout of a leaked qubit is silent with
probability 1 − f and that of any other qubit with 1 − r. To first order, an excitation that is on a measure qubit at
its readout is therefore

    s = (1 − f) / (1 − r)

times as likely once that readout has been silent: 0.05 at f = 0.95 and r = 1e-3. The herald-aware prior multiplies
every consequence by s for each measure-qubit readout on the course of its excitation, before and after the consequence.
The readouts before it are part of the forward pass. Those after it come from a sweep backwards over the circuit, which
gives for each operation the expected product of the factors on the rest of the course. What no readout sees, data-qubit
leakage that ends before it reaches a measure qubit, stays in full.

**A herald on top of a prior.** The weights now hold leakage at readout c already, with a probability ρ_c: Z_c, the
herald model's probability that the qubit is leaked there, for the blind prior, and what silent readouts leave of it for
the herald-aware one (`LeakagePrior::rho`). With derived weights a herald on c replaces ρ_c by its posterior π_c
(`derived-herald-weights.md`): an edge with the conditional fault probability q gains (π_c − ρ_c) q / (1 − 2 ρ_c q) and
not π_c q. A herald that says nothing (f = r) then changes nothing, which the tests check. The herald finds the prior's
part on the edges that it re-weights, because both have every consequence on the same edge. The replacement is not exact
where several consequences share an edge, and the fixed factors do not take ρ_c out at all (for both see Limits).

**Which one to use.** `qpuforge qec --leak-prior` puts the blind prior into the runs with and without heralds and into
the impact veto; the burst profile and the state-vector check are decoded without it. On Gamma-1, with all shots of a
case counted, the herald-aware prior is nowhere better on a resolved difference and in two of the four repeated cases
worse, and with the blind one the same model serves the runs with and without heralds. On another chip the order can be
the other way round (see Limits). The herald-aware prior is in the library. Its weights are only right for a decoder
that uses heralds of that fidelity and false rate; every function that decodes with the setup's own model refuses it
otherwise.

## What an edge model cannot hold

The prior puts every consequence on an edge as an independent fault, at the probability that it happens. Two properties
of leakage do not fit that form.

1. **The consequences of one excitation happen together.** A leaked measure qubit puts a Z on each of its remaining
   partners with probability 1/2, all in the same round. A leaked data qubit does the same to its measure qubits round
   after round for as long as it stays leaked. The places where the excitation can have started, on the other hand,
   exclude each other. Independent faults with the same probabilities hold neither.
2. **A leaked qubit's readout does not show what its partners carry.** In the sampler a CZ with a leaked qubit passes no
   frame, and the leaked qubit reads \|1⟩ whatever its frame says. A fault on a data qubit therefore does not reach the
   readout of a neighbour that is leaked at their CZ. For the faults of the same excitation an edge can hold this, and the
   prior does ("A leaked readout takes a flip out" above). For the Pauli faults of the circuit it cannot: their edges are
   the same in shots with and without leakage.

`leakage_defects` computes the detection events that leakage causes without the edge form, to measure what this costs.
It follows the excitations one by one (`frame_detail::leak_events`). The course of an excitation is a list of steps. At
each step it stays on its qubit, moves or ends, and every branch carries its own consequences. For each branch and
detector the model keeps the probability times the mean sign of the detector (`SignedWeight`), so consequences of one
branch cancel as they do in the sampler, and consequences of branches that exclude each other are never combined. The
readout of a leaked qubit is an assignment: every detector that holds the bit takes the sign of the detector without it,
so what earlier consequences and Pauli faults did to that bit is replaced. The result is exact for one excitation, up to
two cut-offs that are far below what the comparisons here resolve, and first order overall: the excitations of a shot
are taken not to overlap.

## Validation

`leak_prior` (tests/test_qpuforge.cpp, 75 checks):
- hand-made cases with known answers: an excitation that may have ended before each of two consequences fires their
  detector with probability 1/4, where independent faults give 5/16; at a CZ the Z on the partner comes with the staying
  branch only; an excitation without any consequence is still counted; a leaked readout whose noiseless value is 1 takes
  back what a Pauli fault did to the bit, so that the detector fires less often;
- leakage as the only noise of the d = 3 test chip (6 rounds, 400,000 shots) in nine configurations: measure or data
  qubits leaking, a reset that removes leakage or not, DQLR that dumps or transfers, `transport` 0, 0.05 and 0.5,
  leakage at single-qubit gates, both memory bases, seepage within a time slice. The excitations per shot are within 2%
  and the detection events within 2.5% of the excitation model. The edge model predicts more than 1.3 times the sampled
  events in every one;
- the probability of every consequence by two routes, one forward pass (`leak_faults`) and the excitations one by one
  (`leak_events`): differences below 1e-3 of the largest value;
- for every heralded bit, the prior and the herald model have each consequence on the same edge. In ten leakage
  configurations of the d = 3 chip both are compared, readout by readout and edge by edge, with a reference that follows
  the excitations one by one and puts each signature together from the classical bits that the consequence flips. The leak
  probabilities are about 1e-8, so that nothing of second order is left, and every CZ has its own, so that errors at
  different readouts cannot cancel. With a leakage-removing reset (eight configurations) the consequences of the herald
  model and every edge of the prior, blind and herald-aware, are within 1e-5 of the reference, and what the prior holds of
  the excitations that a readout sees is the sum of the herald model's consequences, each times Z_c, within the same
  bound. With a plain reset both models have every consequence on the edge that it has without leakage. The rule itself is
  checked on a hand-made experiment;
- with the chip's Pauli noise and 14 rounds, the detection events that leakage adds are within 3.5% of the excitation
  model;
- both priors against a direct count, for five ways in which leakage ends: single excitations are walked through the
  circuit with the sampler's rules and random numbers. The totals on the edges agree within 2% (blind) and 5%
  (herald-aware);
- what `apply_leakage_prior` does: each edge holds its Pauli probability combined with the prior's, no edge of the
  decoder graph moves or gets heavier, a second prior on the same setup and a setup without a decoder are refused, and a
  setup without a leakage model is left alone;
- a herald that never fires gives the blind prior; with the leakage-removing reset ρ_c = s Z_c; heralds that say nothing
  (f = r) change none of 80,000 decodings with derived weights, on either prior;
- edges that only leakage has: with leakage as the only noise the prior brings every edge of the graph. The herald model
  and the footprints of the fixed factors reach them, and heralds lower the failures on the same syndromes by more than
  four paired errors with the derived weights and with the fixed factors;
- refused uses: a herald-aware prior without heralds, with heralds that are drawn but not used, with another fidelity or
  false rate, and for the stream profile; any leakage prior for the state-vector check, whose emulator has no leakage;
  heralds with a streaming decoder that was built before the prior, or whose edges carry other logical bits;
- decoding at d = 5 (10 rounds, CZ leakage 2e-3, 20,000 shots, the same syndromes), with exact matching and with
  union-find. With data-qubit leakage the blind prior lowers the failures by more than four paired errors, and on top of
  derived herald weights by more than three (the herald-aware prior by more than two). With measure-qubit leakage
  neither prior costs as much as three paired errors; a smaller cost is not excluded (see Limits);
- one streaming window over the whole shot gives the batch union-find count on the model with the prior.

`results/test_output.txt` was recorded before the herald model was corrected and before the prior took its edges from
it: this group has 39 checks there, and its counts with a prior or with derived weights will change when the log is next
regenerated. The thread-count determinism digest (`tests/test_determinism.cpp`) covers both priors, a decoded run on each
and the excitation model.
`tests/check_cli_leak_prior.cmake` checks that `--leak-prior` reaches the decoder of the run with heralds, of its
comparison without them (batch and streaming) and of the impact veto, and that it leaves the burst profile and the
state-vector check alone.

## Results on Gamma-1

`results/leak_prior_study.txt`: memory-Z, 14 rounds, herald fidelity 0.95 and false-herald rate 1e-3, CZ leakage as
calibrated (×1) and ×10. In sections 2 and 3 the runs without a prior use the seeds of `decoder_study2` and give its
failure counts.

### The models against the sampler

Section 1 of the study: leakage as the only noise, 400,000 shots per point. The last two columns are the deviations of
the two models from the sampled detection events; the error is that of the sampled mean.

| d | CZ leakage | excitations per shot | detection events per shot, sampled | excitation model | edge model |
|---|---|---|---|---|---|
| 3 | ×1 | 0.0164 | 0.0268 ± 0.0004 | +2.4% ± 1.4% | +59% |
| 3 | ×10 | 0.1611 | 0.2592 ± 0.0012 | +1.6% ± 0.5% | +56% |
| 5 | ×1 | 0.0568 | 0.1045 ± 0.0009 | −0.2% ± 0.9% | +55% |
| 5 | ×10 | 0.5555 | 0.9948 ± 0.0020 | +1.3% ± 0.2% | +55% |
| 7 | ×1 | 0.1208 | 0.2315 ± 0.0015 | −0.5% ± 0.6% | +54% |
| 7 | ×10 | 1.1841 | 2.2076 ± 0.0038 | +1.1% ± 0.2% | +55% |

- **The excitation model matches the sampler** at the chip's own leakage, within two standard errors (1.7, 0.3 and 0.8
  at d = 3, 5 and 7). At ten times the leakage it is 1.1 to 1.6% too high: it is first order, and the excitations of a
  shot then overlap (1.18 per shot at d = 7).
- **On Gamma-1 as designed the edge model predicts 54 to 59% more detection events than leakage causes**, at every
  distance and at both rates. That is what the independent form costs. Where the leakage of data qubits lasts it costs
  more: the edge model adds 1.8 to 1.9 times what the excitation model adds with the reset alone, and 2.0 times with the
  DQLR transfer. With DQLR that dumps the leakage it is 1.5 times, against 1.6 on Gamma-1 as designed by the same
  measure (sections 2 and 3, with the chip's Pauli noise).

### Failures with and without the prior

Section 2, Gamma-1 as designed: the measure qubit is the leaking partner of every CZ, and its reset removes leakage.
Each cell of a comparison is the difference in failures on the same shots with its paired standard error √(a + b), where
a and b are the shots that fail in one run only, and z in brackets. "Prior" is the blind prior, which is what
`--leak-prior` applies. Without heralds:

| d | CZ leakage | shots | exact: no prior | prior | difference (z) | union-find: no prior | prior | difference (z) |
|---|---|---|---|---|---|---|---|---|
| 3 | ×1 | 100,000 | 1111 | 1111 | 0 ± 4.0 (0.0) | 1143 | 1137 | −6 ± 2.4 (−2.4) |
| 3 | ×10 | 100,000 | 1835 | 1759 | −76 ± 17.4 (−4.4) | 1951 | 1882 | −69 ± 16.8 (−4.1) |
| 5 | ×1 | 100,000 | 225 | 224 | −1 ± 2.2 (−0.4) | 244 | 243 | −1 ± 2.6 (−0.4) |
| 5 | ×10 | 100,000 | 603 | 606 | +3 ± 9.1 (+0.3) | 638 | 645 | +7 ± 9.6 (+0.7) |
| 7 | ×10 | 200,000 | 375 | 345 | −30 ± 7.5 (−4.0) | 380 | 367 | −13 ± 7.4 (−1.8) |

On derived herald weights:

| d | CZ leakage | shots | exact: derived | + prior | difference (z) | union-find: derived | + prior | difference (z) |
|---|---|---|---|---|---|---|---|---|
| 3 | ×1 | 100,000 | 1092 | 1093 | +1 ± 3.9 (+0.3) | 1113 | 1107 | −6 ± 2.4 (−2.4) |
| 3 | ×10 | 100,000 | 1522 | 1486 | −36 ± 15.0 (−2.4) | 1543 | 1525 | −18 ± 13.9 (−1.3) |
| 5 | ×1 | 100,000 | 207 | 208 | +1 ± 1.7 (+0.6) | 225 | 223 | −2 ± 2.8 (−0.7) |
| 5 | ×10 | 100,000 | 386 | 399 | +13 ± 7.4 (+1.8) | 424 | 424 | 0 ± 8.0 (0.0) |
| 7 | ×10 | 200,000 | 198 | 190 | −8 ± 6.0 (−1.3) | 210 | 206 | −4 ± 5.3 (−0.8) |

Section 3, a stress case at d = 5 (100,000 shots per row): the data qubit is the leaking partner of every CZ. With the
reset alone its leakage lasts for rounds; DQLR removes it once per round, or moves it to the measure qubit
(`data-leakage-herald.md`). Without heralds:

| scheme | CZ leakage | exact: no prior | prior | difference (z) | union-find: no prior | prior | difference (z) |
|---|---|---|---|---|---|---|---|
| reset alone | ×1 | 302 | 304 | +2 ± 5.1 (+0.4) | 304 | 310 | +6 ± 4.7 (+1.3) |
| +DQLR (dump) | ×1 | 254 | 254 | 0 | 272 | 274 | +2 ± 1.4 (+1.4) |
| +DQLR (transfer) | ×1 | 314 | 314 | 0 ± 4.2 (0.0) | 332 | 330 | −2 ± 4.7 (−0.4) |
| reset alone | ×10 | 1734 | 1488 | −246 ± 24.3 (−10.1) | 1712 | 1472 | −240 ± 24.0 (−10.0) |
| +DQLR (dump) | ×10 | 458 | 438 | −20 ± 8.1 (−2.5) | 484 | 465 | −19 ± 8.7 (−2.2) |
| +DQLR (transfer) | ×10 | 1124 | 1034 | −90 ± 18.4 (−4.9) | 1165 | 1075 | −90 ± 18.9 (−4.8) |

On derived herald weights:

| scheme | CZ leakage | exact: derived | + prior | difference (z) | union-find: derived | + prior | difference (z) |
|---|---|---|---|---|---|---|---|
| reset alone | ×1 | 282 | 286 | +4 ± 4.7 (+0.9) | 291 | 296 | +5 ± 4.8 (+1.0) |
| +DQLR (dump) | ×1 | 253 | 253 | 0 | 271 | 273 | +2 ± 1.4 (+1.4) |
| +DQLR (transfer) | ×1 | 280 | 283 | +3 ± 3.6 (+0.8) | 299 | 299 | 0 ± 4.2 (0.0) |
| reset alone | ×10 | 1240 | 1098 | −142 ± 19.0 (−7.5) | 1272 | 1152 | −120 ± 19.2 (−6.2) |
| +DQLR (dump) | ×10 | 459 | 433 | −26 ± 8.1 (−3.2) | 484 | 461 | −23 ± 8.9 (−2.6) |
| +DQLR (transfer) | ×10 | 611 | 614 | +3 ± 12.0 (+0.3) | 639 | 641 | +2 ± 12.2 (+0.2) |

In all these cases the prior adds no new edge to the model, and every consequence has one.

With DQLR that transfers the leakage the prior gains at ×10 without heralds: −90 ± 18.4 of 1124 failures with exact
matching and −90 ± 18.9 of 1165 with union-find, 8% each. It gains only because the consequences of a leaked readout are
on the edge without the flip. With all of them on the edge that they have without leakage, as in the study before that
change, the same shots gave 1118 and 1151 failures, no resolved gain (−6 ± 14.1 and −14 ± 13.9). On derived herald
weights no change is resolved, before or after: there the heralds report the leakage, and the measure qubits' readouts
see 0.50 of the 0.56 excitations per shot.

### What the prior is worth at ten times the leakage

Section 4 repeats four of these points with fresh seeds and more shots, with exact matching. Both sets together:

| ×10 | shots | without heralds | change | on derived herald weights | change |
|---|---|---|---|---|---|
| d = 3 | 500,000 | 9410 → 8986 | −4.5% ± 0.4% | 7827 → 7612 | −2.7% ± 0.4% |
| d = 5 | 900,000 | 5379 → 5239 | −2.6% ± 0.5% | 3602 → 3580 | −0.6% ± 0.6% |
| d = 7 | 1,000,000 | 1837 → 1739 | −5.3% ± 1.0% | 1071 → 1026 | −4.2% ± 1.3% |
| d = 5, data qubits leak | 300,000 | 4967 → 4213 | −15.2% ± 0.8% | 3557 → 3185 | −10.5% ± 0.9% |

- **Without heralds the prior lowers the failures at every point**, by 2.6 to 5.3% for Gamma-1 as designed and by 15.2%
  when the data qubits leak and only the reset removes leakage, so that it lasts for rounds.
- **On top of derived herald weights it saves fewer failures**: 2.7% at d = 3, 4.2% at d = 7 and 10.5% with leaking data
  qubits. At d = 5 no change is resolved. The heralds already tell the decoder about most leaked measure qubits. On
  their own they lower the failures by 17, 33 and 42% at d = 3, 5 and 7 and by 28% with leaking data qubits.
- **At the chip's own leakage no change is resolved** with exact matching at d = 3 and 5 (tables above): d = 3 has 1111
  failures without and 1111 with the prior in 100,000 shots, d = 5 has 225 and 224. The paired errors are 0.4% and 1.0%
  of these failures: a change as large as at ×10 would have shown at d = 3, but hardly at d = 5 (2.6% of 225 failures is
  6 shots), and one ten times smaller at neither. With union-find, d = 3 has 6 failures fewer (−6 ± 2.4: 6 shots, all in
  one direction); that point was not repeated. d = 7 was not decoded at the chip's own leakage: its 72 failures in
  200,000 shots (`decoder_study2`) are too few to show a change of a few per cent.
- **DQLR remains the better answer to data-qubit leakage.** At ×10 the reset alone has 1098 failures with derived
  heralds and the prior, DQLR that dumps the leakage 458 with neither.

### Where the gain comes from

Every comparison is split by whether any leakage excitation started in the shot (`ShotRecord::leaked`). Differences in
failures of the same sets:

| ×10 | shots without an excitation | no heralds: in shots without one | in shots with one | derived heralds: in shots without one | in shots with one |
|---|---|---|---|---|---|
| d = 3 | 85% | −172 ± 29.5 of 4515 | −252 ± 24.9 of 4895 | −163 ± 29.2 of 4789 | −52 ± 15.4 of 3038 |
| d = 5 | 57% | −3 ± 12.1 of 914 | −137 ± 24.5 of 4465 | +1 ± 12.4 of 978 | −23 ± 18.2 of 2624 |
| d = 7 | 31% | −2 ± 4.7 of 94 | −96 ± 16.9 of 1743 | −7 ± 5.0 of 104 | −38 ± 13.2 of 967 |
| d = 5, data qubits leak | 57% | +22 ± 9.2 of 310 | −776 ± 40.9 of 4657 | +9 ± 9.2 of 338 | −381 ± 31.6 of 3219 |

- **At d = 5 and 7 and with leaking data qubits the gain is a gain on leakage.** With leaking data qubits the prior even
  costs a little in shots without leakage (+22 ± 9.2): there it reckons with faults that did not happen.
- **At d = 3 part of it is not.** 172 of the 424 failures saved without heralds, and 163 of the 215 with them, are in
  shots in which nothing leaked. A likely reason, not tested here: matching looks for the likeliest set of errors and
  not for the likelier logical outcome, near-ties between the two outcomes are frequent in a small code, and the prior
  tips them. This part says nothing about leakage.

### The herald-aware prior is no better on Gamma-1

Both on derived herald weights, both sets of section 4. The second column is what silent readouts leave of the blind
prior's probability:

| ×10 | herald-aware / blind probability | blind | herald-aware | aware − blind (z) | relative |
|---|---|---|---|---|---|
| d = 3 | 13% | 7612 | 7808 | +196 ± 32.6 (+6.0) | +2.6% ± 0.4% |
| d = 5 | 13% | 3580 | 3588 | +8 ± 20.9 (+0.4) | +0.2% ± 0.6% |
| d = 7 | 13% | 1026 | 1058 | +32 ± 13.6 (+2.4) | +3.1% ± 1.3% |
| d = 5, data qubits leak | 46% | 3185 | 3312 | +127 ± 21.3 (+6.0) | +4.0% ± 0.7% |

The herald-aware prior holds the right probability of a fault given that no readout heralded it. It still gives more
failures at d = 3 and with leaking data qubits, by 6 standard errors, and probably at d = 7 (2.4); at d = 5 the two are
level. In the first set alone it was ahead at d = 5 (−16 ± 7.1); the repeat with eight times the shots does not confirm
that (+24 ± 19.6). At d = 3 three quarters of the difference is again in shots without leakage. For leaking data qubits
the next section points to a likely reason: the right probability for each edge is not the best one for a decoder that
takes the edges to be independent. For Gamma-1 as designed it gives none: there the strength of the prior hardly matters
between ×3 and ×30 (d = 5, no heralds). This is a result for these points, not a general ranking (see Limits).

### The strength of the prior

Section 5: the ×10 shots of d = 5 (200,000 each, no heralds, exact matching) decoded with the prior of a chip that leaks
×3 to ×300. Change against no prior (1192 failures as designed, 3322 with leaking data qubits), and the difference in
failures split as above:

| prior of | as designed | without an excitation | with one | data qubits leak | without an excitation | with one |
|---|---|---|---|---|---|---|
| ×3 | −2.4% ± 0.7% | +4 ± 4.2 | −33 ± 7.5 | −6.9% ± 0.7% | +1 ± 5.7 | −231 ± 22.4 |
| ×10 | −2.9% ± 1.1% | +15 ± 6.7 | −50 ± 11.5 | −16.4% ± 1.0% | +8 ± 8.2 | −553 ± 33.0 |
| ×30 | −2.2% ± 1.5% | +24 ± 8.6 | −50 ± 15.2 | −24.5% ± 1.3% | +42 ± 11.7 | −856 ± 42.4 |
| ×100 | −0.7% ± 1.9% | +47 ± 11.1 | −55 ± 19.9 | −26.0% ± 1.6% | +146 ± 16.3 | −1011 ± 51.7 |
| ×300 | +19.3% ± 2.5% | +165 ± 16.1 | +65 ± 25.6 | +20.6% ± 2.2% | +763 ± 30.2 | −80 ± 65.1 |

- **As designed the strength hardly matters at d = 5** between ×3 and ×30 (2.2 to 2.9% fewer failures). This does not
  carry over to d = 3, where part of the gain is not about leakage: in trial runs that are not part of the committed
  study a prior of ×3 gives clearly less there than one of ×10.
- **With leaking data qubits a prior that is three to ten times too strong does better than the right one**:
  −24.5% ± 1.3% and −26.0% ± 1.6% against −16.4% ± 1.0%. A likely reason, not tested in the study: the faults of a
  long-lived excitation come in groups, independent edges with the right probabilities make such a group too unlikely,
  and a stronger prior makes up for part of that. The price is paid in shots without leakage (+146 ± 16.3 at ×100), and
  at ×300 it outweighs the gain.

### How far these numbers can be read

Sections 2 to 4 print 104 comparisons over all shots of one set. 36 of them are beyond two standard errors, where chance
alone would give about 4. They are not independent: exact matching and union-find decode the same shots, and points with
the same seed share many of theirs. The statements above rest on the two sets together (section 4) and on section 5. A
single difference of two to three standard errors in the tables of sections 2 and 3 should not be read on its own.

## Limits

- **First order.** One excitation at a time, as for the derived herald weights.
- **Independent faults.** The two points of "What an edge model cannot hold". The prior has the right probability for each
  consequence and the wrong joint statistics.
- **Not every consequence of a leaked readout has an edge without the flip.** Some then flip three or four detectors,
  or two that no fault connects. They stay on the edge that they have with the flip, in the prior and in the herald
  model. With leaking data qubits and the DQLR transfer these are 3% of the prior's probability (d = 5), in the study's
  other cases at most 0.6%. After a plain reset all of them stay.
- **Several consequences on one edge.** The prior holds each at its own probability. A herald takes out ρ_c times their
  combination as independent faults given the leak, which is less than ρ_c times their sum: on Gamma-1 at ×10, d = 3 and
  5, 7 to 14% less than what the prior holds of the excitations that a readout sees (trial runs that are not part of the
  committed study). The difference stays on the edge after a herald. It is small against π_c times the combination, which
  the herald puts there.
- **A leaked readout counts as a certain flip** if the bit's noiseless value is 0. In the sampler the bit reads 1, which
  is no flip if earlier faults have already turned that stabiliser's value. The longer the memory, the more often that
  is so, and the prior is then too high for these edges. `leakage_defects` has the effect, an edge probability cannot.
  Derived herald weights share this limit.
- **Which prior is better depends on the chip and its leakage.** The study compares the two on Gamma-1 only, where the
  herald-aware one is not better. In trial runs that are not part of the committed study it is the other way round on
  the d = 5 test chip of `leak_prior` with derived herald weights and a measure-qubit leakage of 2e-3 per CZ (500,000
  shots): the herald-aware prior gives about 1% fewer failures than the blind one (−203 ± 53.2 of 17,874 with exact
  matching, −175 ± 57.9 of 19,159 with union-find), and the blind one no fewer than no prior (+124 ± 58.8 and
  +30 ± 64.0). At a quarter of that leakage, and on Gamma-1 at ×40, such runs resolve no difference between the two.
  What decides the order is open. `--leak-prior` applies the blind prior in every case.
- **The fixed herald factors are not adapted to the prior.** They are the default of `--herald` and multiply weights
  that the prior has already lowered, so ρ_c stays in. `qpuforge qec --herald --leak-prior` decodes this way; the study
  has no run with it.
- **The repeat (section 4) and the strength test (section 5) use exact matching.** With union-find there is one set of
  shots per point, and on Gamma-1 as designed it resolves no gain at d = 5 and 7.
- **Weights are only lowered by heralds.** After a nearly certain herald an edge is applied and keeps the complement of
  its probability. With a prior that complement can be smaller than the edge's own probability, and the decoder then
  keeps the latter (`decode_scaled` cannot raise a weight). This needs q (π_c + ρ_c) > 1. With the blind prior and an
  edge that the leaked readout flips for certain, that is a leak probability above about √(r / f) at the readout, 3% at
  the false-herald rate of 1e-3. In the study the largest leak probability at a measure-qubit readout is 0.42%.
- **Memory experiments only.** `apply_leakage_prior` takes a `MemorySetup`. Lattice surgery (`surgery.hpp`) has its own
  setup and no leakage prior.
- **Order of construction.** A streaming decoder has to be built after the prior is applied, from the changed model.
  With heralds an outdated one is refused; without heralds it is not noticed and decodes with the old weights.
- **The leakage parameters are taken as known**, like the herald fidelity and false rate.

## Next step

The strength test suggests where more can be gained when leakage lasts: in the correlation between the faults of one
excitation. A decoder that keeps them together would not need a prior of the wrong strength. Two candidates are a second
decoding pass that raises the other edges of an excitation once the first pass has used some of them, as the correlated
decoder of lattice surgery does for the two Pauli types, and a search that takes "one excitation with this course" as a
single hypothesis with its own cost. Neither is implemented.
