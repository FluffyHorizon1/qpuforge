# Design note: heralding data-qubit leakage through DQLR

Status: implemented and merged into `main` in PR #35 (`LeakageSpec::dqlr_transfer`, `NoiseModel::dqlr_transfer`,
`FrameProgram::dqlr_transfer`, `qpuforge qec --leakage-removal lrr+dqlr --herald --herald-weights derived
--dqlr-herald`). Off by default. The herald model behind the numbers below was corrected after their run
(`derived-herald-weights.md`); they are being regenerated. The measured result is negative: with heralds the transfer
is nowhere resolved ahead of DQLR that dumps the leakage, and it is resolved behind it in five of the eight cases
studied: see "Results".

## The problem

The herald of `heralded-leakage.md` is the three-state readout of the measure qubits. Data qubits are not read out
during the memory, so their leakage is invisible. On Gamma-1 the measure qubit is the moving (leaking) partner of every
CZ. A data qubit becomes leaked only when a leaked measure qubit hands its leakage over (transport, 5% per CZ). With
the leakage-removing reset alone it then stays leaked until transport hands the leakage back or it seeps out, which
takes several rounds, and in each of them the four neighbouring measurements are randomised.

## Which herald is physically available

Data-qubit leakage removal (DQLR) is already in the leakage model: after the measure qubit's reset, a pulse couples the
data qubit's |2⟩ to that measure qubit. In the 0.4 model the excitation is then dumped: the pulse sits inside the reset
slot, the reset takes it away, the data qubit returns in a random computational state with probability `dqlr_eff`
(0.98), and nothing records that it happened.

The readout that can see a data qubit's leakage is therefore the measure qubit's, and only if the excitation is still
on the measure qubit when it is next read. The model here is:

- The removal pulse comes after the measure qubit's leakage-removing reset, as before. With probability `dqlr_eff` it
  moves the leakage from the data qubit onto the measure qubit: the data qubit returns randomised (X and Z, each with
  probability 1/2), and the measure qubit is now leaked. Physically this is a full exchange |2⟩_data |0⟩_meas →
  |0⟩_data |2⟩_meas, for example the leakage iSWAP |20⟩ → |11⟩ followed by the |11⟩ → |02⟩ exchange that the CZ uses.
  This is an assumption of the model; no pulse for it has been simulated.
- Nothing dumps the excitation. The measure qubit stays leaked through the next round: its CZs put a random Z on each
  data partner, it can hand the leakage on by transport, and its syndrome bit for that round is lost (it reads |1⟩).
- **Which readout, and when.** The herald is the three-state readout of that measure qubit at the end of the round
  after the pulse: the same readout that heralds the measure qubit's own leakage, with the same fidelity and
  false-herald rate (`HeraldSpec::fidelity`, `false_rate`). For a pulse after round r, the herald arrives with the
  readout of round r + 1 and says: one of this measure qubit's DQLR partners was leaked before round r + 1, or this
  measure qubit leaked during round r + 1. The leakage-removing reset after that readout clears the measure qubit.
- If the measure qubit is already leaked when the pulse arrives, the pulse does nothing and the data qubit stays
  leaked. This cannot happen with the leakage-removing reset, except when two data partners of one measure qubit are
  leaked in the same round.

The extension to the leakage model is this one flag. `FrameProgram::FMoment::dqlr_to` records which measure qubit each
pulse couples to (the pairing of `prepare_memory`, unchanged). With the flag off, the sampler makes the same random
draws as before, so every earlier result is unchanged. `--dqlr-herald` needs `--leakage-removal lrr+dqlr`: without the
leakage-removing reset the transferred excitation would stay on the measure qubit until it seeps out.

A herald with less damage would read the measure qubit a second time right after the pulse (the |20⟩ → |11⟩ step
alone, then a two-state readout and a reset). That adds a readout and a reset to every round. It needs a change to the
circuit schedule and is not modelled here.

## Decoder: the window the leakage can have lasted

The weights come from the leakage chain of `derived-herald-weights.md`, which follows the excitation through the
transfer. For a heralded readout of measure qubit m in round r + 1, the backward pass finds:

- m leaked at one of its own CZs in round r + 1, with the consequences of `derived-herald-weights.md`;
- a data partner d was leaked and transferred after round r. The pass then continues backwards on d: through round r,
  and through earlier rounds with probability 1 − `dqlr_eff` for each removal that must have failed, until it finds
  the CZ where the leakage started. Every CZ of d in that window at which the leakage stays on d puts Z on the measure
  qubit on the other side with probability 1/2, weighted by the probability that d was leaked there. The transfer itself
  randomises d. A Pauli it leaves there can flip bits of the next round, but not the heralded one: a leaked qubit reads
  |1⟩ whatever its Pauli frame says, and the model takes that flip out (`derived-herald-weights.md`).

So the data qubit's edges are re-weighted over the window its leakage can have lasted, and the measure qubit's edges
over the round it carried the excitation. With `dqlr_eff` = 0.98 almost all of the weight is on the round before the
herald. Nothing in the decoder is specific to DQLR: the same code produces the weights with the flag on or off.

A fixed-factor rule for this herald does not exist. The footprint rule re-weights only the heralded measure qubit's own
round, which is half of what the herald points at.

## Validation

`dqlr_herald` (tests/test_qpuforge.cpp), d = 5 test chip, 10 rounds, the data qubit as the leaking partner of every
CZ at 2e-3, leakage-removing reset and DQLR, 20,000 shots, checks:
- that the true heralds per shot of the sampler and of the model agree to within 5% with the transfer, and to within
  15% with the dump, where only leakage that reaches a measure qubit by transport is seen;
- the heralded readout against the sampler, as in `herald_weights` (`derived-herald-weights.md`), for data-qubit leakage
  with the reset alone and with the transfer: the bit's own flip is certain in both, and its two detectors fire, averaged
  over the readouts, within 0.2 (reset alone) and 0.1 (transfer) of the sampled frequency;
- the chain against the leakage faults computed without any herald (`frame_detail::leak_faults`): with the transfer every
  excitation is read exactly once, so the consequences found for each readout, weighted with the probability that its
  qubit is leaked and added up over the readouts, must give the probability per shot of every consequence. They do to
  within 0.5%;
- that with the transfer more than 0.8 true heralds arrive per leakage event, and more than five times as many as with
  the dump;
- that the transfer leaves the measure qubits leaked more than five times as long as the dump, and the data qubits less
  than 1.5 times as long;
- that the derived weights lower the transfer's failures by more than 30%;
- that the look-back leaves less than 0.01 of a herald unexplained with the transfer;
- that the flag without DQLR changes nothing, shot by shot;
- that the per-shot records hold every failure, and that the dump and the transfer see the same syndrome on more than
  10% of the shots but not on all of them.

The counts the group prints are not in `results/test_output.txt`, which predates it. The thread-count determinism
digest includes a run with the transfer.

## Results

`results/decoder_study2.txt`, section 2. Gamma-1, memory-Z, 14 rounds, 100,000 shots per point, derived weights.
"Designed" is Gamma-1 as calibrated: the measure qubit leaks at the CZ. "Data leak" is a stress case: the data qubit is
the leaking partner of every CZ, at the same rates.

How the schemes are compared. Within a scheme, the runs without and with heralds decode the same syndromes. The dump
and the transfer have the same circuit and seed: a shot makes the same random draws in both until a removal pulse finds
a leaked data qubit, so the shots in which none does are identical (36.6 to 99.6% of the shots, the fewest where data
qubits leak at ×10), and the two are compared shot by shot. The reset alone has no removal pulse and a round 30 ns
shorter, so its syndromes are not those of DQLR (at most 0.25% of the shots agree), and that comparison takes the
unpaired error √(n₁ + n₂). A paired difference is given as difference ± √(a + b), where a and b are the shots that fail
in one of the two runs only, with z = difference / error.

Failures of 100,000 shots, exact matching, without heralds → with heralds; last column, the transfer against the dump
with heralds, shot by shot:

| d | case | leakage | LRR alone | LRR + DQLR (dump) | LRR + DQLR with herald | transfer − dump, with heralds |
|---|---|---|---|---|---|---|
| 5 | designed | ×1 | 230 → 224 | 267 → 257 | 272 → 257 | +0 ± 2.4 (z +0.0) |
| 5 | designed | ×10 | 594 → 418 | 632 → 405 | 676 → 434 | +29 ± 9.5 (z +3.0) |
| 5 | data leak | ×1 | 302 → 282 | 254 → 253 | 314 → 281 | +28 ± 8.1 (z +3.4) |
| 5 | data leak | ×10 | 1734 → 1239 | 458 → 458 | 1124 → 609 | +151 ± 24.2 (z +6.2) |
| 7 | designed | ×1 | 38 → 31 | 43 → 41 | 52 → 46 | +5 ± 2.6 (z +1.9) |
| 7 | designed | ×10 | 182 → 94 | 137 → 70 | 168 → 96 | +26 ± 6.3 (z +4.1) |
| 7 | data leak | ×1 | 83 → 70 | 45 → 45 | 52 → 39 | −6 ± 4.5 (z −1.3) |
| 7 | data leak | ×10 | 851 → 545 | 94 → 94 | 356 → 146 | +52 ± 14.2 (z +3.7) |

What the table shows:

- **The herald works as a herald.** With the transfer, about as many true heralds arrive per shot as the model predicts
  (d = 7, data leak, ×10: 1.0121 sampled, 1.0176 from the model). In the data-leak case at ×10 decoding with them
  removes 46 and 59% of that scheme's failures (d = 5: 1124 → 609; d = 7: 356 → 146; 18.6 and 12.2 paired standard
  errors), where the dump's heralds remove none (458 → 458, 94 → 94). On the designed chip the transfer's heralds remove
  36 and 43% at ×10, about as much as the dump's (36 and 49%), because there they mostly see the measure qubits' own
  leakage.
- **It does not pay.** With heralds the transfer is never better than the dump on a resolved difference. Shot by shot,
  the dump is better in all four rows at ×10, by 26 to 151 failures (3.0 to 6.2 standard errors; with union-find at
  d = 5, 2.7 and 6.2), and in the data-leak case at d = 5 and ×1 (281 against 253, 3.4). On the designed chip at d = 5
  and ×1 the two are level (257 each; with union-find 274 against 277, 1.0 standard errors in the transfer's favour).
  At d = 7 and ×1 neither difference is resolved: the dump is ahead by 5 ± 2.6 on the designed chip (1.9 standard
  errors) and the transfer by 6 ± 4.5 in the data-leak case (1.3).
- **Why.** Leaving the excitation on a measure qubit for a round costs that qubit's syndrome bit and puts random phases
  on its data partners (four in the bulk). In the data-leak case the herald recovers most of that damage, not all of
  it: at ×10 its heralds cut the transfer's excess over the dump from 666 to 151 failures at d = 5 (1124 → 609, against
  458 → 458) and from 262 to 52 at d = 7 (356 → 146, against 94 → 94), by 77% and 80%. The transfer still has 1.3 and
  1.6 times the dump's failures, against 2.5 and 3.8 times without heralds.
- **On Gamma-1 as designed, DQLR itself is marginal.** The reset alone and DQLR are different circuits (DQLR's round is
  30 ns longer, and each pulse adds a Pauli error with probability 5e-4), so they are compared with the unpaired error.
  At the chip's own leakage DQLR has more failures at both distances (with heralds 257 against 224 at d = 5 and 41
  against 31 at d = 7), the direction the Beta-1 review found on its own chip (d = 5, 50 rounds, 2.6 standard errors:
  `designs/beta1/BETA-1.md`), but neither difference is resolved here: +33 ± 21.9 (1.5 standard errors) and +10 ± 8.5
  (1.2); with union-find at d = 5, +45 ± 22.6 (2.0). At ×10 it is level at d = 5 (405 against 418 with heralds,
  −13 ± 28.7) and ahead at d = 7 by 1.9 standard errors with heralds (70 against 94) and 2.5 without (137 against
  182). The data qubits here leak only by transport.
- **Where data qubits leak directly, DQLR matters far more than any herald**: at d = 7, ×10, the leakage-removing
  reset alone gives 851 failures (545 with heralds), the dump 94 (24.6 and 17.8 unpaired standard errors). At the
  chip's own leakage the dump is ahead of the reset alone there too, by 3.4 standard errors without heralds and 2.3 with
  at d = 7 (45 against 83 and 70), by 2.0 and 1.3 at d = 5 (254 against 302, 253 against 282). The measure-qubit heralds
  still help the reset-only scheme at ×10 (851 → 545 at d = 7, −36%; 1734 → 1239 at d = 5, −29%; 13.8 and 17.2 paired
  standard errors), because a data qubit's leakage is seen once transport hands it to a measure qubit, and the chain
  then points back at the rounds it spent on the data qubit. It points back at most 8 rounds, and with the reset alone a
  data qubit can stay leaked for longer: for the reset alone in the data-leak case the look-back leaves up to 0.24 of a
  herald unexplained (0.23 at ×1 and 0.24 at ×10, at both distances), against 0.018 to 0.020 on the designed chip and
  0.001 with DQLR. The rounds before the look-back are not re-weighted, so these gains come from a chain cut off at 8
  rounds.

Conclusion: with this model of the transfer, heralding data-qubit leakage by leaving it on the measure qubit is not
worth doing. With heralds it is behind the dump wherever the difference is resolved (all four points at ten times the
leakage, and the data-leak case at d = 5 at the chip's own leakage) and nowhere resolved ahead of it. DQLR that dumps
the leakage is the better use of the same pulse. The option stays in the code, off by default, as the measured
comparison.

## Limits

- The transfer is modelled as one pulse with the efficiency and the Pauli error of the existing DQLR (`dqlr_eff`,
  `dqlr_err`). The extra |11⟩ → |02⟩ step would have its own error and leakage; neither is included, so the transfer
  is, if anything, flattered.
- The second-readout variant, which would avoid leaving a measure qubit leaked for a round, is not modelled.
- **Counting error.** A count of n failures has a relative error of about 1/√n: 2 to 7% for the counts at d = 5 (224
  to 1734 failures), but 7 to 18% for most counts at d = 7 (31 to 182 failures; only three are larger, all in the
  data-leak case at ×10: the reset alone, 851 and 545, and the transfer without heralds, 356). The reset alone and DQLR
  are compared on different syndromes, with the unpaired error: two counts of about 40 must differ by about 18
  failures, nearly half of either, to be two standard errors apart. The dump and the transfer, and the runs with and
  without heralds, are compared shot by shot, which resolves much smaller differences: the transfer's 5 extra failures
  at d = 7, designed, ×1 are 1.9 paired standard errors, and would be 0.5 unpaired.
- **Look-back.** With the reset alone and data-qubit leakage, the 8-round look-back leaves up to 0.24 of a herald
  unexplained (`model_worst_unexplained` in `results/decoder_study2.json`); the reset-only gains with heralds in the
  data-leak case come from a chain cut off at 8 rounds.
- The limits of `derived-herald-weights.md` apply: first order in the leakage, each herald on its own.
