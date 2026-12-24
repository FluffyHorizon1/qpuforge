# Design note: correlated decoding with union-find in both passes

Status: implemented in software (`decode_correlated`, `SurgeryDecoder::CorrelatedUF`, `CorrelatedOptions`,
`sweep_single_faults`, `sweep_fault_pairs`, `run_correlated_profile`; `qpuforge surgery --decoder correlated-uf
[--hints unfiltered]`). The cycle figures are a model of two decoder designs. **Nothing here was synthesised or run on
an FPGA.** `examples/correlated_uf_study.cpp` writes `results/correlated_uf_study.{txt,json}`; every figure below is
from that run unless a test or another file is named.

## Question

`lattice-surgery.md` left the two-pass correlated decoder as an offline reference. Its second pass was exact matching
on re-weighted edges, 7–15 times slower than joint matching (`results/surgery_study.txt`), and it had not been tried
with a union-find second pass. This note answers three questions.

1. Does the gain survive when the second pass is union-find as well? **Yes.** With Beta-1 physics two union-find
   passes fail 0.79 and 0.60 times as often as one at d = 3 and 5 (memory, ZZ, XX and CNOT together) and 0.38 times at
   d = 7 (memory only). A matching second pass does a little better: union-find second fails 1.03 and 1.05 times as
   often at d = 3 and 5, and at d = 7 the two do not differ within the error.
2. Does the second pass use what the first pass found correctly? **It did not**, with either second pass: at d = 3
   some single Pauli faults that the one-pass decoder corrects were decoded wrongly. Three rules mend that, and are
   now the default for both. This is the larger part of the note.
3. What do two passes cost against one? In the hardware model of `streaming-union-find-fpga.md` 1.8 to 2.4 (serial) or
   2.1 to 2.9 (parallel growth) times the cycles. In software 1.4 to 2.6 times the decode time, and 1.1 to 6.7 times
   that of one exact joint matching pass: as software there is no gain in speed over matching.

## The two passes

A run decodes the detectors of one Pauli type. A mechanism that flips one or two detectors of each type (a Y error on
a data qubit, most two-qubit errors of a CZ) is an edge e of the decoded graph and an edge o of the other type's graph
at once. `prepare_surgery(..., correlated = true)` builds a union-find decoder on the other type's graph
(`SurgerySetup::other_uf`) and a table: for each edge o, the edges e that share a mechanism with it, each with the
factor that takes e's weight down to what c = p(e and o) / p(o) makes it. The numerator is the summed probability of
the mechanisms that flip exactly o and exactly e; the denominator is the probability that an odd number of o's
mechanisms fire. An entry is kept only where it lowers the weight.

- **Pass 1** decodes the other type's defects with union-find. Its correction is a set of edges o.
- **Hints.** Each o of that correction names the edges of its table row. Which of them are made cheaper, and by how
  much, is the subject of the next two sections.
- **Pass 2** decodes the joint graph with those weights: exact matching (`SurgeryDecoder::Correlated`, through
  `MatchingDecoder::decode_scaled`) or union-find (`SurgeryDecoder::CorrelatedUF`). Union-find works with integer edge
  lengths, round(16 × weight). A hinted length that rounds to 0 is an erasure, united before any growth.

Both are one function, `decode_correlated(setup, defects, other defects, scratch, second pass, options)`. A shot
without defects of the decoded type predicts no flip and runs neither pass; without defects of the other type it is
the plain one-pass decoder.

## The edges named by one first-pass edge are alternatives

The edges that one o names (a group) are not independent. One mechanism behind o fired, so at most one of the edges it
names did. The first version lowered all of them, each to log((1 − c)/c), the weight of an edge that fires with
probability c on its own. That goes wrong in two ways. Both have a hand-worked model in the tests (`correlated_uf`).

- **Two alternatives in a chain.** Detectors a and m lie between two boundaries, boundary — a — m — boundary, with
  union-find lengths 62, 71 and 71, and the two boundaries differ in an observable. One o shares a mechanism with a–m
  and another with m–boundary; given o, either has length 28. A rarer mechanism flips a and o together and is
  corrected by a's own boundary edge, length 62. With both hints applied the path a–m–boundary costs 56 and wins.
- **An alternative and an ordinary edge.** Detectors 0 and 1 have boundary edges of length 64 and are joined by an
  edge of length 74. One o often comes with 1–boundary (c = 0.38) and rarely with 0–1 (c = 0.0103). Weighed on their
  own, 1–boundary drops to 8 and 0–1 only to 73. The mechanism that flips both detectors and o is then decoded as
  1–boundary and an ordinary 0–boundary, 72 in all.

Either way **one fault is decoded wrongly**, with a union-find second pass and with a matching one. On the chips,
decoding every fault mechanism that flips a decoded detector on its own (section 2a of the study; these are the Pauli
faults of the detector error model, and leakage has its own section below; the other 18 of the 22 points have none,
with or without the rules below):

| d = 3 | mechanisms | broken by unfiltered hints: union-find second, matching second | with the rules |
|---|---|---|---|
| memory-Z, Beta-1 | 30,598 | 35 (1.6e-3), 36 (1.6e-3) | 0, 0 |
| CNOT on \|00⟩, Beta-1 | 131,156 | 30 (1.4e-3), 31 (1.4e-3) | 0, 0 |
| CNOT on \|00⟩, Alpha-1 v1.1 | 126,612 | 20 (1.7e-3), 19 (1.7e-3) | 0, 0 |
| CNOT on \|++⟩, Alpha-1 v1.1 | 126,509 | 4 (3.5e-4), 4 (3.5e-4) | 0, 0 |

"Broken" is decoded wrongly with the hints and rightly by the one-pass decoder of the same kind. In brackets, the
summed probability of those mechanisms, per shot. (The one-pass decoders get at most 40 mechanisms of a point wrong
themselves, with a summed probability of at most 5.0e-6.) At distance 5 and 7 no single fault is broken. At distance 5
pairs of faults are, although two faults are within that code's reach: 19 of 7,995,834 pairs drawn in proportion to
their probability for the memory, 4 of 7,998,494 for the CNOT on \|00⟩ and 21 of 7,999,255 for the Alpha-1 one
(section 2b). None of the 1,999,476 pairs drawn for the d = 7 memory is.

`results/surgery_study.txt` did not show this. At the chips' own noise these failures are a small part of all
failures, and the decoder still beat joint matching. They are failures below the code distance, though, so their share
grows as the noise falls. (That iterating between the two graphs can cost distance had been reported for a related
union-find decoder; see Sources.) Section 2c takes the d = 3 memory in both bases and multiplies every error
probability by k. Unfiltered hints break single faults in the Z basis and none in the X basis:

| k | Z basis: one pass, union-find | two passes, unfiltered hints | two passes, the rules | X basis: one pass, union-find | two passes, unfiltered hints | two passes, the rules |
|---|---|---|---|---|---|---|
| 1 | 12,076 | 10,532 | 8,882 | 11,513 | 9,308 | 8,777 |
| 1/2 | 3,262 | 3,299 | 2,376 | 3,103 | 2,549 | 2,311 |
| 1/4 | 941 | 1,174 | 734 | 858 | 735 | 652 |
| 1/8 | 271 | 424 | 214 | 250 | 241 | 193 |

(shots with a wrong observable, of 1,000,000.) **At an eighth of Beta-1's noise two passes with unfiltered hints fail
1.6 times as often as one pass in the Z basis.** In the X basis their gain over one pass has shrunk from 19 % to 4 %,
within the error. With the rules two passes fail 0.79 (Z) and 0.77 (X) times as often as one.

## Three rules for the hints

`CorrelatedOptions` applies three rules to each group. All are on by default.

- **Support** (`HintSupport`). The decoded syndrome has to agree with the hint. `OneEnd` lowers an edge only where a
  detector at one of its ends fired; `BothEnds` asks for both. The default, `Group`, is `OneEnd` where the group has
  such an edge at all; where it has none, every edge passes this rule. That is so for 53 to 63 % of the groups
  (section 4). The usual reason is an error that only the other type sees; such errors are 72 % of the first graph's
  error probability in the d = 3 memory. Then none of the group's edges fired, and making edges cheaper away from
  every defect does little harm. But a second fault can also have cancelled the detectors of the edge that did fire,
  or the first pass can have named an edge that did not fire. The syndrome does not tell these cases apart. The
  fallback is kept because the decoder fails less often with it ("one end fired, exclusive" against the default in the
  table below).
- **Exclusive**. Of the edges that pass, taken from the likeliest down (largest c; ties to the lower edge index), one
  is left alone if it would be the second edge of its group to reach a vertex that did not fire, a detector or the
  boundary. A path through such a vertex along two edges of one group is the chain above.
- **Weights** (`HintWeights::Relative`). The edges of a group are weighed against each other. The likeliest keeps the
  weight it has on its own, log((1 − c_max)/c_max), and any other costs log(c_max/c) more, the logarithm of how much
  less likely it is. So the likeliest edge and an ordinary one win against a rarer edge of the group only where that
  is the likelier explanation. In the second model above 0–1 now costs 66, and wins against 72. A likeliest edge with
  c_max ≥ 1/2 costs nothing (an erasure), since neither decoder takes a negative weight. An edge that two groups name
  takes the smaller of its two weights.

`CorrelatedOptions::unfiltered()` is the decoder before these rules. `examples/surgery_study.cpp` is pinned to it, so
`results/surgery_study.txt` still describes what that program runs; `--hints unfiltered` selects it on the command
line (`qpuforge surgery --decoder correlated --hints unfiltered`).

### What each rule does

Section 2b of the study, union-find second pass. Failures are shots with a wrong observable out of 100,000 (200,000
for d = 7), on the same shots; the last two columns are what is left below the distance.

| Rule (relative weights unless named) | memory-Z d = 3 | memory-Z d = 5 | memory-Z d = 7 | CNOT d = 3 | CNOT d = 5 | CNOT, Alpha-1 d = 3 | CNOT, Alpha-1 d = 5 | single faults broken, all of these | pairs of faults broken at d = 5: memory, CNOT, CNOT Alpha-1 |
|---|---|---|---|---|---|---|---|---|---|
| every named edge, independent weights (unfiltered) | 1,069 | 117 | 38 | 2,164 | 414 | 7,522 | 2,796 | 85 | 19, 4, 21 |
| every named edge | 1,063 | 116 | 38 | 2,171 | 417 | 7,508 | 2,786 | 84 | 20, 5, 20 |
| one end fired | 900 | 124 | 44 | 2,046 | 424 | 7,343 | 2,920 | 0 | 10, 2, 15 |
| both ends fired | 987 | 169 | 62 | 2,209 | 523 | 7,649 | 3,553 | 0 | 99, 17, 40 |
| group | 898 | 114 | 38 | 2,030 | 404 | 7,321 | 2,808 | 0 | 10, 2, 15 |
| every named edge, exclusive | 969 | 132 | 36 | 2,167 | 438 | 7,576 | 3,011 | 0 | 9, 1, 13 |
| one end fired, exclusive | 896 | 123 | 43 | 2,056 | 416 | 7,338 | 2,923 | 0 | 5, 1, 13 |
| group, exclusive, independent weights | 905 | 115 | 36 | 2,040 | 404 | 7,338 | 2,850 | 2 | 4, 0, 15 |
| **group, exclusive (the default)** | 892 | 115 | 38 | 2,041 | 400 | 7,322 | 2,841 | 0 | 5, 1, 13 |

- **The support rule does most of it.** With it and the relative weights (row "group") no single fault is broken, and
  the d = 3 points have 171, 134 and 201 failures fewer than with unfiltered hints. Its fallback is worth having:
  without it ("one end fired, exclusive") every column has more failures than the default, by 4 to 82. Asking for both
  ends is too strict.
- **The exclusive rule** in place of the support rule (row "every named edge, exclusive") also repairs every single
  fault, but with more failures at d = 3 and 5. Next to the support rule it is there for pairs of faults: of about
  8,000,000 at each d = 5 point, 5 are broken with it and 10 without at the memory, 1 and 2 at the CNOT, and 13 and 15
  at the Alpha-1 CNOT. It is the least certain of the three. What it does to the failures at d = 5 is small: on the
  larger runs of section 2d 0.8 % fewer at the memories (41 ± 20 of 5,090) and 0.2 % more at the Alpha-1 CNOT (62 ± 37
  of 28,605), where the table above has more with it as well (33, z 2.9). It is kept because a broken pair is a
  failure below the distance, whose share grows as the noise falls.
- **Relative weights** alone repair little (row "every named edge"). They close the last gap: with independent weights
  the other two rules still leave 2 broken single faults on the Alpha-1 CNOT on \|00⟩ at d = 3.

### Failures with and without the rules

A hint that is withheld can also have been right, so the rules could cost failures where the code corrects the wrong
ones anyway. Summed over the points of a distance in section 1, on the same shots, failures with the rules minus
failures with unfiltered hints:

| d | points | union-find second pass | matching second pass |
|---|---|---|---|
| 3 | 10 | −839 ± 48 (of 29,659) | −792 ± 50 (of 28,872) |
| 5 | 10 | +12 ± 33 (of 8,929) | +37 ± 33 (of 8,332) |
| 7 | 2 | +2 ± 3 (of 66) | +1 ± 4 (of 61) |

At d = 3 the rules are a clear gain. At d = 5 and 7 these runs show no difference. The largest at a single point is at
the Alpha-1 CNOT on \|00⟩, where the rules have 45 more failures with union-find second (z 2.2) and 40 more with
matching second (z 2.0). Section 2d has more shots at d = 5, with seeds of its own. In brackets, the difference to the
default on the same shots:

| Section 2d, d = 5 | shots | second pass | one pass of its kind | the default | unfiltered hints | without the exclusive rule |
|---|---|---|---|---|---|---|
| memory-Z, Beta-1 | 2,000,000 | union-find | 4,626 | 2,471 | 2,570 (+99, z +4.5) | 2,492 (+21, z +1.5) |
| memory-Z, Beta-1 | 2,000,000 | matching | 4,309 | 2,380 | 2,454 (+74, z +3.3) | 2,378 (−2, z −0.1) |
| memory-X, Beta-1 | 2,000,000 | union-find | 4,731 | 2,619 | 2,679 (+60, z +2.8) | 2,639 (+20, z +1.4) |
| memory-X, Beta-1 | 2,000,000 | matching | 4,419 | 2,468 | 2,508 (+40, z +1.9) | 2,475 (+7, z +0.5) |
| CNOT on \|00⟩, Beta-1 | 500,000 | union-find | 3,410 | 1,959 | 1,949 (−10, z −0.6) | 1,957 (−2, z −0.2) |
| CNOT on \|00⟩, Beta-1 | 500,000 | matching | 3,166 | 1,840 | 1,838 (−2, z −0.1) | 1,833 (−7, z −0.6) |
| CNOT on \|00⟩, Alpha-1 v1.1 | 1,000,000 | union-find | 48,545 | 28,605 | 28,895 (+290, z +4.6) | 28,543 (−62, z −1.7) |
| CNOT on \|00⟩, Alpha-1 v1.1 | 1,000,000 | matching | 44,838 | 26,895 | 27,088 (+193, z +3.1) | 26,824 (−71, z −1.9) |

**The rules lower the failures at d = 5 too**: with a union-find second pass by 3.0 % at the memories (z 5.2) and 1.0 %
at the Alpha-1 CNOT (z 4.6), with a matching one by 2.3 % (z 3.7) and 0.7 % (z 3.1). At the Beta-1 CNOT neither shows a
difference (−10 ± 17 of 1,959, −2 ± 17 of 1,840). They also leave fewer broken pairs of faults (section 2b): 5 against
19 at the memory, 1 against 4 at the CNOT and 13 against 21 at the Alpha-1 CNOT. At d = 7 there are 400,000 shots in all
with some 70 failures, too few to tell.

At the Alpha-1 CNOT the two sections disagree. Per 100,000 shots the rules have 45 ± 20 failures more in section 1 and
29 ± 6 fewer in section 2d with union-find second, and 40 ± 20 more and 19 ± 6 fewer with matching second: 3.5 and 2.8
standard errors apart. Only the seed and the number of shots differ between the two runs. A longer run sides with
section 2d: section 1's seed carried on to 1,100,000 shots (`run_surgery_decoders` with seed 1520 and union-find second,
not part of the study) has 31,427 failures with the rules and 31,781 without, 32 ± 6 fewer per 100,000. Over the
1,100,000 shots that the study itself has here the rules save 0.8 % with union-find second (z 3.7) and 0.5 % with
matching second (z 2.4).

### What the rules do not fix

- **Pass 1 can be wrong.** Its correction is a union-find correction of the other type's defects. Where it names an
  edge that did not fire, the hints point at the wrong edges. Pairs of faults are still broken at d = 5: 5 at the
  memory, 1 at the CNOT on \|00⟩ and 13 at the Alpha-1 one, of about 8,000,000 each. So two passes do not reach the
  full distance. (Nor does one: it gets 1, 2 and 9 of the same pairs wrong, of which the hints repair 1, 2 and 5.)
- **A group can put two edges on a fired detector.** The exclusive rule looks only at vertices that did not fire.
- **Different groups are independent of each other**, though two edges o of one correction can come from one mechanism
  that pass 1 split.

### Leakage

The faults counted so far are the Pauli mechanisms of the detector error model. Leakage is in every Monte Carlo run,
but the tables and the weights know nothing of it. Section 2e has shots in which it is the only error. **At d = 3 a
leakage event can still be decoded wrongly with hints and rightly without.** In such shots two passes with the rules
fail more often than one with a matching second pass (both bases) and with a union-find one in the X basis. At d = 5
they fail less often. The rules were not made for leakage: against unfiltered hints they fail more often in the Z
basis at d = 3 and less often in the X basis.

| Section 2e, leakage only | leaked qubits a shot | joint matching | two passes, matching: unfiltered, rules | joint union-find | two passes, union-find: unfiltered, rules |
|---|---|---|---|---|---|
| memory-Z, d = 3 | 0.0167 | 489 | 528, 571 (z +5.8) | 597 | 553, 586 (z −0.6) |
| memory-X, d = 3 | 0.0166 | 477 | 578, 538 (z +4.6) | 462 | 571, 527 (z +4.9) |
| memory-Z, d = 5 | 0.0572 | 64 | 42, 44 (z −3.0) | 61 | 41, 45 (z −2.4) |
| memory-X, d = 5 | 0.0572 | 40 | 33, 30 (z −2.2) | 40 | 25, 26 (z −3.0) |

(shots with a wrong observable, of 1,000,000; z: with the rules, against one pass of the same kind on the same shots.)

One event is enough to defeat either decoder at d = 3 (far more of these shots fail than have two), so these failures
fall only as fast as the noise, and the others faster. Taking an eighth of the figures here, leakage alone makes about a
third of the failures that two union-find passes with the rules leave at k = 1/8 in the table of less noise above (73 of
214 in the Z basis, 66 of 193 in the X basis) and about a quarter of those of one pass (75 of 271 and 58 of 250). The
hints cause 18 and 15 of them and repair 19 and 7.

**So at d = 3 the rules do not keep two passes ahead of one at every noise.** Where leakage alone defeats two passes more
often than one (matching second in both bases, union-find second in the X basis), they fall behind once the noise is low
enough. With b·k failures from leakage (b from this table) and a·k² others (a fitted to the four values of k in section
2c) that happens near a fiftieth of Beta-1's noise. This is an extrapolation: no run is below an eighth. At distance 5
leakage alone favours two passes.

## Variants that are not the default

Section 3 of the study, on the same shots as the default. The d = 5 comparisons that 100,000 shots leave open are
repeated on more shots in section 2d; its figures follow the table.

| Variant | memory-Z, Beta-1, d = 5 | CNOT on \|00⟩, Beta-1, d = 3 | CNOT on \|00⟩, Beta-1, d = 5 | CNOT on \|00⟩, Alpha-1 v1.1, d = 5 |
|---|---|---|---|---|
| default | 115 | 2,041 | 400 | 2,841 |
| four passes | 116 (z +0.6, time ×1.9) | 2,026 (z −2.2, time ×1.9) | 386 (z −2.6, time ×2.0) | 2,769 (z −5.2, time ×2.0) |
| hints from every fully grown edge of pass 1 | 116 (z +0.2, time ×1.0) | 2,022 (z −1.4, time ×1.1) | 415 (z +1.7, time ×1.0) | 2,925 (z +3.2, time ×1.0) |
| weights lowered 0.75 of the way | 114 (z −0.2, time ×0.9) | 2,052 (z +0.6, time ×1.0) | 406 (z +0.6, time ×0.9) | 2,872 (z +1.2, time ×1.0) |
| weights lowered half of the way | 129 (z +1.6, time ×0.9) | 2,146 (z +4.7, time ×0.9) | 435 (z +2.7, time ×0.9) | 3,196 (z +9.5, time ×0.9) |

At d = 5 on more shots (in brackets, the difference to the default):

| Section 2d, d = 5, union-find second pass | shots | default | four passes | hints from every fully grown edge of pass 1 | weights lowered 0.75 of the way |
|---|---|---|---|---|---|
| memory-Z, Beta-1 | 2,000,000 | 2,471 | 2,394 (−77, z −6.3) | 2,570 (+99, z +4.2) | 2,571 (+100, z +4.0) |
| memory-X, Beta-1 | 2,000,000 | 2,619 | 2,571 (−48, z −3.7) | 2,735 (+116, z +4.8) | 2,634 (+15, z +0.6) |
| CNOT on \|00⟩, Beta-1 | 500,000 | 1,959 | 1,917 (−42, z −4.1) | 2,038 (+79, z +4.0) | 1,995 (+36, z +1.8) |
| CNOT on \|00⟩, Alpha-1 v1.1 | 1,000,000 | 28,605 | 27,860 (−745, z −16.7) | 29,958 (+1,353, z +15.8) | 29,133 (+528, z +6.3) |

**Four passes** lower the failures by 1.8 to 3.1 % at these points (z −3.7 to −16.7). The 100,000 shots of the first
table do not show it for the memory, where only 3 shots differ. They take 1.9 to 2.0 times the decode time, and two
passes stay the default. **Hints from every fully grown edge** raise the failures, by 4.0 to 4.7 % (z 4.0 to 15.8).
**Softened hints** are worse at half strength, and at 0.75 by 0.6 to 4.0 % (z 0.6 to 6.3).

## Cost

**Software.** Two union-find passes take 1.4 to 2.6 times the decode time of one, and a matching second pass 1.3 to 2.2
times that of a union-find one at d = 3 and 2.7 to 8.2 times at d = 5 and 7. **Against one exact joint matching pass two
union-find passes are no faster**: they take 2.9 to 6.7 times its time at d = 3 and 1.1 to 3.0 times at d = 5 and 7,
least at the noisiest and largest graphs (the d = 5 CNOTs with Alpha-1 physics). The case for union-find is the hardware
model below. For the CNOT on \|00⟩ at d = 5 with Beta-1 physics: 8.1 µs a shot for one union-find pass, 19.3 µs for two,
115 µs with matching second and 14.4 µs for joint matching, on one thread. The rules also make the matching second pass
faster, since fewer edges are re-weighted: with unfiltered hints it takes 1.2 to 1.6 times as long. These are wall times
on one machine, each decoder timed over blocks of shots on its own. The two d = 3 memories, the first points of the run,
were timed while other programs were running; without them two union-find passes take 1.7 to 2.6 times as long as one
and 1.1 to 5.4 times as long as joint matching.

**Cycle model.** `run_correlated_profile` counts the operations of both decoders shot by shot and prices them with the
two models of `streaming-union-find-fpga.md` at 250 MHz (serial with block-RAM tables; parallel growth with a cell per
vertex and edge). A pass costs what `UFCostModel::cycles` gives for its counts. The hint transfer between the passes
is priced by four new members of `UFCostModel`, on these assumptions:

- The correlation table is a read-only memory with one row per edge of the first graph. A row's pairs are stored
  likeliest first, each with the two ends of the edge it names and its hinted length, so the order the exclusive rule
  needs and the relative weights are fixed when the table is built. Nothing is sorted or computed at run time.
- A pair is let through or refused as it is read. The one decision that needs the whole row is the fallback of the
  support rule: a row in which no edge has a fired end is read a second time, and charged twice.
- The table is a memory in both designs. A transfer fills the 4-stage pipeline of `streaming-union-find-fpga.md` once:
  4 cycles, as for each phase of a pass on the serial design.
- Serial design: 1 cycle per row read (the address of its pairs), 2 per pair (the vertex records of its two ends, one
  read of the vertex table per cycle; the pair streams from its own memory), 2 per pair let through (the marks of its
  ends written, while the edge's length is read, compared and written). Marks are forwarded to the pairs behind in the
  pipeline.
- Parallel-growth design: 1 cycle per row read and 1 per pair. Syndrome bits and marks are registers, and the edge
  cell compares and loads its length in the cycle the pair is read. The first pass runs on another graph, nearly as
  large as the joint one (432 detectors and 2,250 edges beside 480 and 2,475 at the d = 5 CNOT on \|00⟩ with Beta-1
  physics). It needs cells of its own, or an array that can hold either graph. Area is not modelled.

The passes run one after the other, so a shot's cycles are the sum of its parts. Mean cycles per shot:

| Point | operation | serial: one pass | two passes (first + hints + second) | parallel growth: one pass | two passes (first + hints + second) |
|---|---|---|---|---|---|
| memory-Z, Beta-1, d = 3 | 10.2 µs | 114 | 203 (79 + 18 + 106), ×1.8 | 18 | 39 (13 + 9 + 17), ×2.1 |
| memory-Z, Beta-1, d = 5 | 10.3 µs | 507 | 1,023 (410 + 73 + 540), ×2.0 | 45 | 118 (40 + 34 + 44), ×2.6 |
| memory-Z, Beta-1, d = 7 | 10.4 µs | 1,294 | 2,813 (1,052 + 155 + 1,607), ×2.2 | 79 | 222 (72 + 69 + 80), ×2.8 |
| CNOT on \|00⟩, Beta-1, d = 3 | 6.0 µs | 255 | 491 (197 + 42 + 252), ×1.9 | 33 | 78 (27 + 20 + 31), ×2.4 |
| CNOT on \|00⟩, Beta-1, d = 5 | 9.1 µs | 1,895 | 4,222 (1,586 + 204 + 2,431), ×2.2 | 108 | 299 (100 + 91 + 108), ×2.8 |
| CNOT on \|00⟩, Alpha-1 v1.1, d = 3 | 7.6 µs | 436 | 948 (382 + 72 + 494), ×2.2 | 46 | 122 (42 + 33 + 47), ×2.7 |
| CNOT on \|00⟩, Alpha-1 v1.1, d = 5 | 11.5 µs | 4,698 | 11,255 (4,295 + 339 + 6,622), ×2.4 | 172 | 499 (165 + 147 + 187), ×2.9 |

On the parallel-growth model every shot of these seven points is decoded in less time than its operation takes (at
most 0.69 of it, 0.17 on average at the busiest point). On the serial model the average exceeds the operation at d = 7
and for the d = 5 CNOTs; for one pass it does so only for the Alpha-1 one. The hint transfer is 23 to 31 % of the
two-pass cycles with parallel growth and 3 to 9 % on the serial design. 53 to 63 % of the rows read have no fired end
and are read twice.

These are whole-experiment decodes. A real-time decoder would work in windows, as `streaming-union-find.md` and
`parallel-window-union-find.md` do for one pass, and would run both passes in each window. That is not built.

## Relation to the decoder of PR #95

PR #95 (lattice surgery: routes with bends, a cost model) added two union-find passes under the same name,
`SurgeryDecoder::CorrelatedUF`, with every edge that the first correction names lowered as if on its own: the decoder of
this note with unfiltered hints. What is said above about single faults at d = 3 applies to it. The two were written
independently and run the same shots: at its 16 operations the failures of the four decoders they share agree in all 64
cases, and so do the cycles of the one-pass decoder at the 4 operations priced in both (24 figures).

`CorrelatedUF` now applies the three rules unless it is given `CorrelatedOptions::unfiltered()` (`--hints unfiltered`).
The correlated figures of `lattice-surgery.md` and `results/surgery_study.txt` are for unfiltered hints, and so is
`run_surgery_uf_profile`, the cost profile of PR #95.

That profile and `run_correlated_profile` price the hint transfer differently. `run_surgery_uf_profile` charges one
cycle per table entry on both hardware models. `UFCostModel::hint_cycles` charges the pipeline fill, each row and each
pair, and on the serial design each pair let through, because the rules have to look up both ends of an edge. The passes
themselves are counted and priced alike, except that a shot without defects of the decoded type runs no first pass in
`run_correlated_profile`.

## Verification

Test group `correlated_uf` (label `qec`), `surgery_joint`, and the thread-count determinism guard.

- **Hand-worked models.** A graph on which the four decoders give four different masks (matching 8, union-find 12, two
  passes with matching 16, with union-find 20), so a test can tell which decoder ran; hint strengths on either side of
  the point where the hinted edge wins; four passes; the calls that are refused. The chain above, where each of the
  first two rules alone and the default give the right boundary; which edges each rule keeps, the fallback of the
  support rule included. The second model above. Fault sweeps of these models, where a mechanism that the hints break
  and one that they repair are counted as such, and one that only matching decodes rightly tells the two one-pass
  decoders apart. A group whose likelier edge has the larger weight factor, one whose edges tie, and one whose
  likeliest edge is more likely than not.
- **A second implementation.** For one model, with an erasure among its hints, the expected results come from a
  separate program with its own tables and exact matching and a port of the union-find decoder: the masks of the four
  decoders for four sets of other-type defects, the nine operation counts of each pass, and the cycles of the two
  passes (247 serial, 76 with parallel growth).
- **The tables** against the fault list of a d = 3 memory of 14 rounds, with the probability of an odd number of
  mechanisms from the product formula: which edges each row holds, their factors for both ways of weighing, and their
  order.
- **Shot-by-shot recount.** On 6,000 shots of that memory, thirteen named variants, and one more per shot with options
  drawn at random, are decoded again outside `decode_correlated`: passes from `UnionFindDecoder::decode` and
  `MatchingDecoder::decode_scaled`, the rules written out again from their description. The prediction, the hints and
  (with a union-find second pass) the correction agree in every shot. Unfiltered hints have a second recount with no
  rules in it: every pair in the rows goes to `decode_scaled`. `surgery_joint` recounts the two decoders on the ZZ
  measurement and the CNOT in both bases, three of these four setups with several observables.
- **The correction.** In every shot the second pass's correction is a set of distinct edges whose ends give back the
  defects and whose masks give the prediction. On every fourth shot with hints the decode is repeated on a decoder
  rebuilt with the hinted probabilities and decoded plainly, with the same prediction and correction; shots with an
  erasure among the hints are left out, since no probability below one half expresses one.
- **Controls.** With empty tables the decoder is plain union-find. With unfiltered hints it is, shot by shot, the
  decoder of `results/surgery_study.txt`: `decode_scaled` on every pair of the rows, in whatever order they come. With
  the other-type defects of the shot before, it is worse than with its own by more than three standard errors. Against
  one pass on 40,000 shots it is better by more than three.
- **Sweeps and counts.** The single-fault and fault-pair sweeps against a recount, the pair sweep and its estimate per
  shot against exact shares from every ordered pair of a seven-mechanism model, with and without two mechanisms that
  exclude each other, and both on a list with mechanisms that they have to leave out. The numbers of the noise channels
  (`fault_enumeration`): one for each place with a chance of an error, and any two outcomes of a channel make a third.
  The hint counts, and the defects loaded, growth steps and corrections of each pass, against the recount. Every cycle
  histogram of the cost profile against a shot-by-shot recount, on the two designs and on a model in which no two prices
  are equal, with two passes and with four. There the other operations of a pass are those that
  `UnionFindDecoder::decode_counted` gives outside the profile.
- **Mutations.** Eighty deliberate faults in the new code (a wrong order, tie, weight, mark, count, cost, draw or
  channel number) each fail the group or `fault_enumeration`. This was a one-off check of the tests, not a CTest entry.
- **Determinism.** The digest of `tests/test_determinism.cpp` covers the new decoder, unfiltered hints, four passes,
  options per decoder, the cost profile and both sweeps at 1, 2, 3, 4 and 8 threads.
- **Command line** (CTest). `--decoder correlated-uf` alone and in `all`. The program prints the hints that the run's
  decoders report (`SurgeryResult::correlated`), so the output shows that `--hints unfiltered` reached them. `--hints`
  with a one-pass decoder and a misspelt value are usage errors (exit 1).

## Committed run

`results/correlated_uf_study.{txt,json}`, command in `results/PROVENANCE.md`. One patch in memory for 14 rounds at
d = 3, 5 and 7 in both bases (Beta-1 physics; the seeds of the Gamma-1 review's distance scaling) and the 16
operations (d = 3 and 5) of `results/surgery_study.txt`, section 2, with its seeds: 100,000 shots a point, 200,000 at
d = 7. Sections 2c to 2e have 500,000 to 2,000,000 shots a point. The failures of the decoders that this program
shares with `surgery_study` and with the Gamma-1 review equal the committed ones in all 86 cases.

Failures summed over the points of a chip and a distance, on the same shots:

| Chip, d (points) | joint matching | joint union-find | two passes, matching: unfiltered, rules | two passes, union-find: unfiltered, rules | two passes over one, union-find | union-find over matching second |
|---|---|---|---|---|---|---|
| Beta-1, d = 3 (6) | 9,814 | 10,088 | 8,096, 7,681 | 8,328, 7,921 | 0.79 (z −32.4) | 1.03 (z +8.6) |
| Beta-1, d = 5 (6) | 2,186 | 2,361 | 1,346, 1,355 | 1,433, 1,420 | 0.60 (z −23.9) | 1.05 (z +4.1) |
| Beta-1, d = 7 (2) | 163 | 177 | 61, 62 | 66, 68 | 0.38 (z −8.9) | 1.10 (z +1.2) |
| Alpha-1 v1.1, d = 3 (4) | 24,928 | 25,615 | 20,776, 20,399 | 21,331, 20,899 | 0.82 (z −44.0) | 1.02 (z +11.0) |
| Alpha-1 v1.1, d = 5 (4) | 11,457 | 12,442 | 6,986, 7,014 | 7,496, 7,521 | 0.60 (z −52.6) | 1.07 (z +12.6) |

Against joint matching, the better of the two one-pass decoders here, two union-find passes fail 0.81, 0.65 and 0.42
times as often at d = 3, 5 and 7 with Beta-1 physics, and 0.84 and 0.66 times at d = 3 and 5 with Alpha-1 v1.1
physics. A matching second pass fails less often still, by 2 to 7 % at d = 3 and 5; at d = 7 the difference is 6
shots, within the error.

## What is not claimed

- No hardware. The cycle figures are a model of two designs, with the assumptions above for the hint transfer.
- No real-time decoder. The decodes are of whole experiments; the windowed version is not built.
- Not the best use of the correlations. Pass 1 is union-find. A mechanism that flips more than two detectors of a type
  is outside that type's graph and outside the tables (`SurgerySetup::other_hyperedge_p`, `JointDEM::hyperedge_p`).
- Not a proof of distance. The single-fault sweep is exhaustive for the Pauli mechanisms of the detector error model
  (at the study's points none lies outside the two graphs). Leakage is not among them: it is in every Monte Carlo run
  and in no list of faults (section 2e). Pairs are sampled, and nothing above two faults is swept, so d = 7 rests on
  the Monte Carlo runs.
- The "per shot" figure for broken pairs in the study is an estimate of scale only: it takes each pair on its own,
  whatever else the shot holds. A draw of two outcomes of one noise channel (two of the fifteen Paulis after one CZ,
  say) is no pair, since a shot has at most one of them. Such draws are not decoded (`FaultSignature::channel`).
- Not a test of each rule with a matching second pass. The rules were taken one by one with union-find second. With
  matching the study has all three against none, and the default without the exclusive rule at d = 5 (section 2d).
- The edge masks are not updated under a hint. No edge of the study's graphs has mechanisms with different masks.

## Sources

The two-pass idea is Fowler's: A. G. Fowler, "Optimal complexity correction of correlated errors in the surface code",
arXiv:1310.0863. PyMatching 2.3 ships two-pass correlated matching (`enable_correlations=True`) and cites that paper.
Correlated matching decoded experimental data in Google Quantum AI, *Nature* 638, 920 (2025), arXiv:2408.13687; the
real-time decoder of that paper is a matching decoder that also re-weights edges for correlations, so correlated
decoding in real time has been shown, with matching. (Their *Nature* 614 (2023) paper, arXiv:2207.06431, used it in
simulations, and belief-matching and a tensor network on the data.) Related decoders that use both Pauli types:
Higgott et al., *Phys. Rev. X* 13, 031007 (2023), arXiv:2203.04948 (belief-matching); deMarti iOlius et al., *Phys.
Rev. A* 108, 022401 (2023), arXiv:2212.11632; Yuan and Lu, arXiv:2202.11239; Cain et al., arXiv:2403.03272 (correlated
decoding across transversal gates). Union-find: Delfosse and Nickerson, *Quantum* 5, 595 (2021), arXiv:1709.06218;
Delfosse and Zémor, *Phys. Rev. Research* 2, 033042 (2020), arXiv:1703.01517; Huang, Newman and Brown, *Phys. Rev. A*
102, 012419 (2020), arXiv:2004.04693 (weighted growth).

The nearest relative of the decoder here is in T.-H. Lin and C.-Y. Lai, "Union-Intersection Union-Find for Decoding
Depolarizing Errors in Topological Codes", arXiv:2506.14745. Their iterative union-find decoder (IRUF) hands the
correction on one graph to the other graph as erasures, and back, a set number of times. They state that it does not
guarantee to correct every error up to half the code distance. **So a loss of distance under such hints was reported
there first**, for erasures, with code-capacity and phenomenological noise. Their remedy (UIUF) takes the qubits
common to the clusters on both graphs as erasures for one more pass on each, with a proof that it corrects errors up
to half the distance. The decoder here differs in that it lowers weights to conditional ones, for circuit-level noise.
Its rules were found from the failures above and come without a proof: they repair the single faults, and some pairs
of faults still defeat it at d = 5. It has not been compared with either. Whether other two-pass decoders use such
rules was not checked.
