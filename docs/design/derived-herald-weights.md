# Design note: herald weights derived from the leakage model

Status: implemented and merged into `main` in PR #35 (`HeraldSpec::derived`, `HeraldModel`, `frame_detail::leak_chain`,
`build_herald_model`, `prepare_herald_model` in `include/qpuforge/qec.hpp`). The fixed-factor rules of
`heralded-leakage.md` are unchanged and remain the default. Two probabilities of the chain were corrected after that
merge: the Z that a leaked qubit puts on its CZ partner counts only if the leakage stays, and the heralded readout is
an assignment. Every number in this note is from the corrected model.

## Purpose

A herald says that a measure qubit read out as |2⟩. The decoder of `heralded-leakage.md` answers with fixed factors: the
edges of that qubit's round are multiplied by 0.4 and its own measurement edge is erased. The factors were found by a
sweep on one chip and one leakage rate. They do not know how likely a herald is to be false, which CZ the leakage most
likely started at, or what a leaked qubit does to each neighbour.

The frame simulator has a definite leakage model, so those probabilities can be computed. This note derives the edge
weights from it.

## The leakage model, as one excitation moving through the circuit

`frame_detail::leak_chain` follows a single leakage excitation with exactly the transitions of
`frame_detail::sample_shot`:

| Event | What the sampler does | In the chain |
|---|---|---|
| CZ leaks | with the pair's probability the moving qubit leaves the subspace; its partner is randomised | an excitation starts on the mover; the partner gets X and Z, each with probability 1/2 |
| single-qubit gate leaks | probability `leak_1q` | an excitation starts; no other effect |
| CZ with one leaked qubit | random Z on the partner; with probability `transport` the leakage moves to the partner and the first qubit returns randomised | with probability `transport` the excitation moves and the old qubit gets X and Z, each 1/2; otherwise it stays and the partner gets Z with probability 1/2 |
| measurement of a leaked qubit | reads \|1⟩, whatever its Pauli frame says | the bit is flipped if its noiseless value is 0, unchanged if it is 1, and flipped with probability 1/2 if it is not deterministic |
| reset | removes leakage if the reset is leakage-removing | the excitation ends, with no error |
| DQLR pulse | removes a data qubit's leakage with probability `dqlr_eff`; the qubit returns randomised | the excitation ends (or moves to the measure qubit, see `data-leakage-herald.md`); X and Z on the data qubit, each 1/2 |
| seepage | ends the leakage at 2/T1; the qubit returns randomised | the same, accumulated between two operations of the qubit |

The sampler draws the random Z of a CZ whether or not the leakage then moves. If it moves, that Z has no effect: the
partner is now leaked, its operations are skipped, and its Pauli frame is not read again before the qubit is reset or
randomised. The chain therefore has the Z only in the branch in which the leakage stays.

The chain is first order in the leakage probabilities: it never has two leaked qubits at once. With that, the position
of the excitation is a Markov chain over (qubit, time), and three passes give everything a herald needs.

1. **Forward.** One pass over the program gives a(q, t), the probability that qubit q is leaked just before each of its
   operations. At a measure-qubit measurement c this is the prior Z_c = P(leaked at readout c).
2. **Backward, per readout.** b(q, t) is the probability that an excitation on q at time t is on the heralded qubit at
   its readout. The pass runs backwards from the readout through the same transitions. Smoothing then gives the
   probability of everything that happened before the readout, given that the qubit is leaked there:
   - the leakage started at a given CZ: p_leak · b / Z_c. This is the answer to "when did it most likely start";
   - qubit q was leaked during a given CZ: a(q, t) · b(q, t) / Z_c;
   - the leakage moved from q to its partner at a given CZ: a(q, t) · transport · b(partner) / Z_c.

   The pass goes back at most `max_rounds` rounds of the heralded qubit (8 by default) and stops earlier once the starts
   it has found add up to 1 − `cutoff` (1e-3). What is left is the probability that the leakage began earlier than the
   pass reached: before the look-back window or, if the pass stopped at the cutoff, a remainder below 1e-3. The largest
   such remainder over all readouts is reported as `HeraldModel::worst_unexplained`.
3. **Forward, per readout.** From the heralded qubit at its readout the excitation is followed forward until it has
   ended with probability 1 − `cutoff`, again for at most `max_rounds` rounds. With the leakage-removing reset this is
   one operation: the reset ends it. Without it the excitation goes on to the next rounds.

How long leakage persists follows from the removal scheme through these same transitions. With the leakage-removing
reset a measure qubit's leakage ends at its reset, so it lasts less than one round. A data qubit's leakage is ended only
by transport to a measure qubit (5% per CZ in Gamma-1's design; four CZs per round in the bulk), by seepage or by DQLR,
so without DQLR the backward pass has to look several rounds back whenever the herald comes from leakage that moved in
from a data qubit.

Every consequence is a single Pauli placed after a time slice, or a flipped readout bit, with its probability given
the leak. `fault_signatures` (the linear-time fault enumeration of `linear-fault-enumeration.md`, opened to any list of
mechanisms) gives the detectors and the logical bit that each one flips. A consequence that flips one or two detectors
is a decoder-graph edge. Consequences on the same edge are combined as independent faults,
p ← p(1 − q) + q(1 − p). The result is, per readout bit c, the list `HeraldModel::cond[c]` of
(edge, P(fault on that edge | qubit leaked at c)).

**The heralded readout is an assignment.** Given that the qubit is leaked at readout c, the bit reads 1 whatever the
Pauli frame says. So its own flip is certain when its noiseless value is 0, and a consequence that would flip bit c in a
circuit without leakage does not flip it. This matters most for the DQLR transfer (`data-leakage-herald.md`): the
removal pulse returns the data qubit randomised just before the round of the heralded readout, and in a circuit without
leakage a Pauli on it can flip the bit of the measure qubit that now holds the leakage. The backward pass finds these
consequences by carrying the measured operator back through the circuit along with the excitation. For each of them
`build_herald_model` takes the flip out by toggling the detectors of bit c in the signature. A detector is the parity
of its bits, so these are the detectors that list bit c an odd number of times. Then:

- nothing is left: flipping bit c was its only effect, and it is skipped;
- a decoder-graph edge is left: the consequence goes on that edge;
- something else is left (three or four detectors, or two that no fault connects): it stays on the edge of its full
  signature, which stands for the same Pauli and so for the same correction. The model reports the probability of these
  consequences as `unmoved_mass`. On Gamma-1 it is 0.3% of the conditional probability (`model_unmoved_mass` in
  `results/decoder_study2.json`).

This is for a reset that removes leakage. It ends the leakage after the readout, so an excitation is leaked at one
measure-qubit readout at most. After a plain reset the qubit is read leaked again in the rounds that follow, and a rule
for one readout would put the same consequence on another edge for every herald. There every consequence stays on the edge
of its full signature. The leakage prior (`leakage-prior.md`) takes its edges from the same rule
(`frame_detail::LeakedReadout`), so that a herald finds there what it replaces.

Edges whose conditional probability is below `min_prob` (5e-3) are left out: each would add less than π_c × 5e-3 to
its edge's fault probability, and every re-weighted edge adds two terminals to the exact decoder's per-shot graph
(`decode_scaled`). On Gamma-1 the pruning removes 3 to 4% of the conditional probability (at d = 5, 15.2 of 458.7 at ×1
and 15.6 of 455.1 at ×10: `model_pruned_mass` against `model_pruned_mass` + `model_kept_mass` in
`results/decoder_study2.json`). Its effect on the failure counts is not part of the committed study.

`prepare_memory` does not build the model; `prepare_herald_model(M)` does, once per setup.

## From a herald to weights

For a heralded bit c, with herald fidelity f and false-herald rate r:

    π_c = Z_c f / (Z_c f + (1 − Z_c) r)

is the probability that the qubit really was leaked. Every edge e in `cond[c]` gains the fault probability π_c · q_e.
For each edge touched by any herald of the shot, the decoder combines its own prior p_e with these (as independent
faults), giving p'_e, and decodes with the log-likelihood ratio

    w'_e = log((1 − p'_e) / p'_e).

Two cases need care.

- **p'_e > 1/2.** The fault is more likely than not, so the weight would be negative. The edge is applied instead: its
  two detectors are toggled, its logical bit enters the prediction, and it keeps the weight of the complement,
  log(p'_e / (1 − p'_e)). This is the usual treatment of a negative edge in matching. It is what happens to the
  measurement edge of a Z-type measure qubit when a herald is probably true: a leaked qubit reads |1⟩, the noiseless
  value is 0, so the bit is wrong with a probability close to π_c (0.685 against π_c = 0.689 in the example below), not
  1/2. The fixed rule erases that edge (probability 1/2).
- **Weights are only lowered.** `decode_scaled` is exact only when edges get cheaper. Combining independent faults never
  makes an edge dearer: 1 − 2p'_e = (1 − 2p_e) ∏ (1 − 2π_c q_e) over the heralds that touch it, so
  min(p'_e, 1 − p'_e) ≥ p_e, also after the edge is applied. The decoder still clamps the probability at p_e, against
  rounding. With a leakage prior (`leakage-prior.md`) an edge gains (π_c − ρ_c) q_e / (1 − 2 ρ_c q_e) instead of
  π_c q_e. After a nearly certain herald its complement can then be below p_e, and the clamp keeps p_e.

Exact matching uses `decode_scaled` on the re-weighted graph, and union-find takes the new lengths, as for the fixed
rule. The streaming decoder now takes them too (`StreamOptions::scaled`): each window that holds a re-weighted edge
decodes with its new length.

## What the derived weights look like

`results/decoder_study2.txt`, section 1, prints a worked example at d = 5: the readouts of round 7 with the largest leak
probability, one of a Z-type measure qubit (its bit feeds two detectors of the memory-Z experiment) and one of an X-type
measure qubit (its bit feeds none), with their likeliest edges.

At Gamma-1's own leakage the Z-type qubit is leaked at its readout with probability 2.36e-04. With a
false-herald rate of 1e-3 a herald on it is true with probability 0.183:

| Edge | P(fault \| leaked) | p: prior → with herald | weight: prior → derived | fixed rule |
|---|---|---|---|---|
| its measurement edge | 1.000 | 9.5e-03 → 0.189 | 4.65 → 1.46 | 0.00 |
| another edge | 0.245 | 4.1e-03 → 0.049 | 5.50 → 2.98 | 2.20 |
| another edge | 0.125 | 1.4e-03 → 0.024 | 6.54 → 3.69 | 2.61 |
| another edge | 0.078 | 2.1e-03 → 0.016 | 6.17 → 4.10 | 2.47 |

The same qubit at ten times the leakage (P(leaked) 2.33e-03, herald true with probability 0.689):

| Edge | P(fault \| leaked) | p: prior → with herald | weight: prior → derived | fixed rule |
|---|---|---|---|---|
| its measurement edge | 1.000 | 9.5e-03 → 0.685 | 4.65 → 0.78 (applied) | 0.00 |
| another edge | 0.248 | 4.1e-03 → 0.173 | 5.50 → 1.56 | 2.20 |
| another edge | 0.127 | 1.4e-03 → 0.088 | 6.54 → 2.33 | 2.61 |
| another edge | 0.078 | 2.1e-03 → 0.056 | 6.17 → 2.83 | 2.47 |

The X-type qubit at ten times the leakage (herald true with probability 0.663); its own bit feeds no detector, so
all of its effect is on the data qubits it touches:

| Edge | P(fault \| leaked) | p: prior → with herald | weight: prior → derived | fixed rule |
|---|---|---|---|---|
| another edge | 0.388 | 3.8e-03 → 0.259 | 5.56 → 1.05 | 2.23 |
| another edge | 0.278 | 1.5e-03 → 0.185 | 6.52 → 1.48 | 2.61 |
| another edge | 0.169 | 1.4e-03 → 0.113 | 6.58 → 2.06 | 2.63 |
| another edge | 0.061 | 3.6e-03 → 0.044 | 5.63 → 3.08 | 2.25 |

Three things differ from the fixed rule. A herald that is probably false lowers the weights of the fixed rule's
footprint less than the fixed rule does: at ×1 the measurement edge falls from 4.65 to 1.46, where the fixed rule
erases it, and the other three edges shown fall by 34 to 46%, where the fixed rule takes 60% off. Edges outside the
footprint, which the fixed rule leaves alone, are lowered too (at ×1 the fifth edge of the X-type qubit in the study
output goes from 4.65 to 4.43). A herald that is probably true does more than erase: the measurement edge is applied.

And the data edges are not treated alike. The partner of the CZ where the leakage started is randomised (X and Z, each
with probability 1/2), and each later CZ at which the qubit stays leaked puts a Z on its partner with probability 1/2.
The Hadamard that follows an X-type CZ turns such a Z into a bit flip, so for the X-type qubit the errors build up
through the round: the partner of the last CZ is the likeliest to carry one and the partner of the first the least
(0.388, 0.278, 0.169 and 0.061 at ×10, in near-equal steps), because the leakage can have started at any of the four
CZs and only the partners from that CZ on are affected. For the Z-type qubit the Z errors on its data partners are not
seen by the detectors of the memory-Z experiment. Its data edges come mainly from the X that the randomisation puts on
the partner of the CZ where the leakage started, so they follow the leak probabilities of its four pairs, not the order
of the CZs. The study does not print which partner an edge belongs to; this reading follows from the leakage model and
the per-pair leak probabilities, not from the study output.

## Validation

`herald_weights` (tests/test_qpuforge.cpp), d = 5 test chip, 10 rounds, measure-qubit CZ leakage 2e-3, leakage-removing
reset, 20,000 shots, checks:
- that the chain gives the known answers on a circuit of two qubits: Z on the partner with probability
  (1 − `transport`)/2 at a CZ where the leakage may stay, and none at a CZ where it moved;
- that the model's true heralds per shot (the sum of the priors times the fidelity) are within 5% of the sampler's;
- the heralded readout against the sampler, with leakage as the only noise and a herald on every leaked readout and on no
  other. For every readout with noiseless value 0 that feeds two detectors, the bit's own flip is certain in the model as
  in the sampler. Given one excitation, each of the bit's two detectors fires in the model, averaged over these readouts,
  within 0.2 of the sampled frequency (see "Independent faults on a graph" under Limits). The consequences that lose
  their flip of the heralded bit are exactly those that flip it when they are propagated forward through the circuit
  without leakage. Listing bits twice more in detectors, which leaves every parity as it was, leaves the model as it
  was;
- that the 8-round look-back leaves less than 0.05 of a herald unexplained, and that the conditional probability on
  consequences without a graph edge is below 2% of the probability kept;
- that on the same syndromes the derived weights give at most 1.02 times the failures of the fixed factors and fewer
  than 0.8 times those without heralds, with exact matching and with union-find;
- that heralds that never fire give the failure count of a run without heralds, and that building the model does not
  change the fixed-factor result;
- that with heralds one streaming window over the whole shot gives exactly the batch union-find counts, and that with a
  6-round window committing 3 the derived weights give fewer than 0.8 times the failures without heralds;
- that the per-shot records (`ShotRecord`) hold every failure and that the three runs (no heralds, fixed, derived) see
  the same syndrome on every shot.

`results/test_output.txt` was recorded before the herald model was corrected. The counts with derived weights that it
shows for this group come from the earlier model and will change when it is next regenerated. The others hold: 928
failures without heralds and 694 with the fixed factors (exact matching), 984 and 763 (union-find).

`dqlr_herald` checks the chain through the DQLR transfer (`data-leakage-herald.md`). The thread-count determinism
digest includes the model, a derived-weight run (batch and streaming) and that run's per-shot record.

## Results on Gamma-1

`results/decoder_study2.txt`, section 1: memory-Z, 14 rounds, leakage-removing reset, herald fidelity 0.95 and
false-herald rate 1e-3, CZ leakage as calibrated (×1) and ×10. Each row is one set of syndromes decoded three ways
(the per-shot records show the same syndrome on every shot). Failures, with the change against no heralds:

| d | leakage | shots | heralds per shot (leaked) | exact: none | fixed | derived | union-find: none | fixed | derived |
|---|---|---|---|---|---|---|---|---|---|
| 3 | ×1 | 100000 | 0.13 (12%) | 1111 | 1177 (+6%) | 1092 (-2%) | 1143 | 1194 (+4%) | 1113 (-3%) |
| 3 | ×10 | 100000 | 0.26 (57%) | 1835 | 1609 (-12%) | 1522 (-17%) | 1951 | 1634 (-16%) | 1543 (-21%) |
| 5 | ×1 | 100000 | 0.39 (14%) | 225 | 226 (+0%) | 207 (-8%) | 244 | 247 (+1%) | 225 (-8%) |
| 5 | ×10 | 100000 | 0.85 (61%) | 603 | 416 (-31%) | 386 (-36%) | 638 | 445 (-30%) | 424 (-34%) |
| 7 | ×1 | 200000 | 0.79 (14%) | 72 | 65 (-10%) | 65 (-10%) | 76 | 65 (-14%) | 65 (-14%) |
| 7 | ×10 | 200000 | 1.76 (62%) | 375 | 227 (-39%) | 198 (-47%) | 380 | 235 (-38%) | 210 (-45%) |

Because the three runs of a row decode the same shots, they are compared shot by shot. Each cell is the difference in
failures, first minus second, with its paired standard error √(a + b), where a and b are the shots that fail in one
run only (McNemar), and z = difference / error:

| d | leakage | decoder | fixed − none | derived − none | derived − fixed |
|---|---|---|---|---|---|
| 3 | ×1 | exact | +66 ± 13.0 (z +5.1) | −19 ± 6.2 (z −3.0) | −85 ± 12.2 (z −7.0) |
| 3 | ×1 | union-find | +51 ± 13.4 (z +3.8) | −30 ± 7.2 (z −4.2) | −81 ± 12.2 (z −6.6) |
| 3 | ×10 | exact | −226 ± 26.2 (z −8.6) | −313 ± 26.2 (z −11.9) | −87 ± 14.5 (z −6.0) |
| 3 | ×10 | union-find | −317 ± 28.1 (z −11.3) | −408 ± 28.2 (z −14.5) | −91 ± 14.5 (z −6.3) |
| 5 | ×1 | exact | +1 ± 7.0 (z +0.1) | −18 ± 5.7 (z −3.2) | −19 ± 5.9 (z −3.2) |
| 5 | ×1 | union-find | +3 ± 7.3 (z +0.4) | −19 ± 5.6 (z −3.4) | −22 ± 6.0 (z −3.7) |
| 5 | ×10 | exact | −187 ± 17.3 (z −10.8) | −217 ± 17.7 (z −12.2) | −30 ± 10.2 (z −2.9) |
| 5 | ×10 | union-find | −193 ± 17.9 (z −10.8) | −214 ± 18.4 (z −11.6) | −21 ± 9.6 (z −2.2) |
| 7 | ×1 | exact | −7 ± 3.6 (z −1.9) | −7 ± 3.3 (z −2.1) | +0 ± 1.4 (z +0.0) |
| 7 | ×1 | union-find | −11 ± 4.4 (z −2.5) | −11 ± 3.6 (z −3.1) | +0 ± 2.4 (z +0.0) |
| 7 | ×10 | exact | −148 ± 14.8 (z −10.0) | −177 ± 15.5 (z −11.4) | −29 ± 8.3 (z −3.5) |
| 7 | ×10 | union-find | −145 ± 15.5 (z −9.4) | −170 ± 15.7 (z −10.8) | −25 ± 8.2 (z −3.1) |

- **The model matches the sampler.** True heralds per shot from the model and from the Monte Carlo agree to within 3% in
  all six cases (for example 1.0910 against 1.0908 at d = 7, ×10).
- **At ten times the leakage the derived weights beat the fixed factors at every distance**, for both decoders, by 2.2
  to 6.3 paired standard errors. At d = 7, exact matching goes from 375 failures to 227 with the fixed factors and 198
  with the derived weights: 49 shots fail only with the fixed factors and 20 only with the derived weights, so the
  difference of 29 is 3.5 standard errors. Union-find goes from 380 to 235 and 210 (3.1). The closest case is
  union-find at d = 5 (445 against 424, 2.2 standard errors).
- **At the chip's own leakage most heralds are false** (12 to 14% are true), and what matters is not to be misled by
  them. At d = 3 the fixed factors give more failures than no heralds at all: 1177 against 1111 with exact matching
  (5.1 standard errors) and 1194 against 1143 with union-find (3.8). The likely cause, not tested here, is that erasing
  a measurement edge on a false herald opens a free path in a small code. The derived weights give fewer failures than
  no heralds (1092 and 1113, 3.0 and 4.2 standard errors). At d = 5 the fixed factors change the count by one (226
  against 225: 25 shots fail only with them, 24 only without heralds), and the derived weights give 207 (3.2 standard
  errors below no heralds). At d = 7 both give 65 against 72 without heralds with exact matching (1.9 and 2.1 standard
  errors) and 65 against 76 with union-find (2.5 and 3.1): a gain at the edge of what 200,000 shots resolve.
- **Union-find follows exact matching** in every row, at 0 to 10% more failures with the derived weights.

## Limits

- **First order.** The chain has one leaked qubit at a time. Two excitations that meet (a CZ between two leaked
  qubits) are not modelled; at ten times Gamma-1's leakage a measure qubit is leaked about 0.1% of the time
  (`leak_frac_meas` of the reset alone at ×10 in section 2 of the study: 9.5e-04 at d = 5, 1.0e-03 at d = 7), so such
  meetings are rare.
- **Each herald on its own.** A herald's posterior uses that herald only. A readout that did *not* herald is not used
  as evidence, and two heralds caused by the same excitation are counted as two independent ones. With the
  leakage-removing reset this is nearly exact, because a measure qubit's leakage does not survive its reset. Without
  it, a qubit that stays leaked for several rounds is heralded several times and its faults are over-weighted.
- **No leakage prior without a herald**, unless it is added: `leakage-prior.md` (`--leak-prior`, off by default) puts
  the faults of leakage into the detector error model. Without it that model has none. A shot without heralds is then
  decoded exactly as before, so the leakage that the readout misses (5% at fidelity 0.95) and all data-qubit leakage
  before it reaches a measure qubit stay invisible to the decoder.
- **Independent faults on a graph.** The consequences of one leak are correlated (the partners of one leaked measure
  qubit all get their Z errors in the same round), and the places where it can have started exclude each other. The
  matching graph takes each edge's marginal probability and drops both. That is why the two detectors of a heralded bit
  fire more often in the model than in the sampler: on average by up to 0.15 in the three cases that `herald_weights` and
  `dqlr_herald` compare. Consequences that flip more than two detectors would be dropped; none occur in the six circuits
  of section 1 (`model_dropped_mass` is 0 for all of them).
- **The heralded bit and the other faults.** The model takes the flip of the heralded bit out of the consequences of the
  leakage, not out of the ordinary faults of the detector error model. An ordinary fault that would flip that bit does
  not flip it in a leaked readout either, but its edge stays where it is. So a certain own flip tells the decoder more
  than the readout knows: a leaked readout says nothing about the errors before it, which an erased edge (probability
  1/2) would express. Whether erasing the edge decodes better is not part of the committed study.
- **The herald parameters are taken as known.** The fidelity and the false-herald rate enter π_c directly. A wrong
  false-herald rate changes every weight; the sensitivity has not been measured.
- **Window.** Leakage that began more than `max_rounds` rounds before the herald is not attributed. On Gamma-1 as
  designed and without DQLR this is at most 0.0204 of a herald (`model_worst_unexplained` in
  `results/decoder_study2.json`, printed as 0.017 to 0.020 in sections 1 and 2 of the study); with DQLR the backward pass
  reaches the cutoff within the window, so it is at most 0.001. When the data qubit is the leaking partner of every CZ
  (the stress points of section 2) it is up to 0.24 of a herald without DQLR (0.232 at ×1 and 0.238 at ×10, at d = 5
  and 7), because data-qubit leakage is then removed only by transport or seepage and lasts several rounds; with DQLR
  it is again at most 0.001.
