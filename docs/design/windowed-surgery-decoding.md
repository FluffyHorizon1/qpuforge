# Design note: windowed decoding of lattice-surgery operations

Status: implemented in software (`include/qpuforge/surgery_stream.hpp`; observable masks and window offsets in
`StreamingUnionFind`, `unionfind.hpp`). Study: `examples/surgery_stream_study.cpp`, results in
`results/surgery_stream_study.{txt,json}`. The decoder times are the cost model of `streaming-union-find-fpga.md`.
**Nothing here was synthesised or run on hardware, and no conditional gate is simulated.**

## Question

`surgery.hpp` decodes a lattice-surgery operation in one piece, after its last round. A decoder that keeps up with the
chip has to commit corrections while the operation is still running, as `streaming-union-find.md` and
`parallel-window-union-find.md` do for a memory. Two things are different in an operation:

- One detector graph carries several observables: the outcome of the merge and the logical values of the patches.
- One of them, the merge outcome, is produced in the middle of the operation, and a computation may have to act on it.

So the questions are how far a window has to look ahead before an outcome can be trusted, at what time an outcome is
final, and what it costs to wait for it.

## What has to wait for the decoder, and what does not

The Pauli corrections of the protocols in `surgery.hpp` (the byproducts of a split, the corrections of the CNOT) never
have to wait. Every operation of this library maps Paulis to Paulis, so the corrections are tracked in the Pauli
frame, and a later decode can still revise them. These operations can run at full speed with a decoder that is
arbitrarily late.

A step that is not a Pauli and depends on a measurement outcome has to wait until that outcome is decoded and final.
The standard case is a T gate by state injection: a ZZ merge with a magic state, then an S on the data patch if the
outcome is 1. This library has no such gate. What this note gives is what such a step would see: the time at which the
decoded merge outcome is final, the probability that it is wrong, and the logical errors of the patches while they
wait.

## The decoder

The graph is the joint graph of `lattice-surgery.md` (`SurgerySetup::jdem`): one edge per pair of detectors, with a
mask of the observables it flips. `StreamingUnionFind` cuts it into windows exactly as it cuts a memory's graph, and
the window graphs keep the masks. The prediction is the XOR of the masks of the committed edges, so one pass gives
every observable. Before, a window graph kept one bit per edge.

```cpp
const auto S = surgery_stream_decoder(M, window, commit, offset);        // sliding windows
const auto P = surgery_stream_decoder(M, ParallelWindows{c, b, g});      // parallel windows
const auto A = surgery_arrival(M, D.t_readout_ns);                       // when each bit, detector and round is measured
const auto I = surgery_stream_info(M, S, &A);                            // when each observable is final
const auto r = run_surgery_stream(M, {&S, &P}, shots, seed, options);    // errors against batch, decision times
```

**Offset.** The sliding windows of a memory can start anywhere: every round looks the same. In an operation the commit
boundaries fall somewhere relative to the merge, and that decides when the merge outcome is final (below). `offset` O
puts the boundaries O rounds earlier: windows start at −O, C − O, 2C − O, … and are cut at round 0, so the first
window commits C − O rounds. With O = 0 the windows are those of a memory.

**Buffer.** A window must hold at least as many rounds past its commit region as the longest edge spans. In the memory
experiments that is one round. Seven of the study's 11 operation graphs have a few edges over two rounds. They come
from the coherent ZZ phase between a data qubit and a face qubit next to it, which acts as two errors at once. The
data error is seen by one neighbouring face in round r and by the other in round r + 1; the other half is a wrong
readout of that second face in round r + 1, which its detectors of rounds r + 1 and r + 2 show. The two flips at r + 1
cancel, and what is left joins round r to round r + 2. There are 1 to 6 such edges in each of these graphs, with a
summed probability of at most 2e-7. (With one round before and after the merge, the schedule of `surgery_study`, the
ZZ measurement and the CNOT on |00⟩ have none at d = 3.) Rather than drop them, the constructor refuses a window with
less than two rounds of look-ahead on these graphs, as it does for any graph with longer edges. A parallel layout must
also commit at least that many rounds at a time: an edge that reached over a whole commit region would be dropped by
the seams on both sides, and no window would commit it.

## When an outcome is final

Every edge of the graph is committed by exactly one window. In the sliding layout it is the window whose commit region
holds the edge's earlier end; in the parallel layout it is the first-layer window whose commit region holds an end, or
else the seam that holds both. A prediction is the XOR of the masks of the committed edges. So the prediction of an
observable can change only while a window that commits an edge carrying it is still to be decoded, and it is final
once all of those are done.

Which rounds carry the merge outcome? For a ZZ measurement the outcome is the product of the seam's Z faces in the
first merged round, r₀. Before the merge that product is Z_A Z_B, so an X error on either patch flips it, from the
preparation on. From r₀ on the value is fixed on the chip, and only an error within round r₀ can falsify it, above all
a wrong readout of a seam face; the comparison with the next round, a detector of round r₀ + 1, shows that. So the
outcome is carried by edges up to round r₀ + 1 and by none after it (`first_edge_round`, `last_edge_round`). The
patches' own logicals, and every output of the CNOT, are carried by edges up to the readout.

With L rounds of look-ahead past that last edge, the outcome is final when round r₀ + 1 + L has been measured and
decoded. The last merged round is r₀ + d − 1, so

- L = d − 2 decides with the last merged round, "+0" in the tables;
- each further round of look-ahead decides one round later;
- windows that commit C rounds at a time add the rounds by which the commit region reaches past r₀ + 1: none if a
  commit boundary falls right after it (**aligned**), up to C − 1 if it does not.

There is a reason to expect most of the gain to be in hand at L = d − 2. The seam's faces are measured in the d merged
rounds and never again: the gap qubits are read out in the other basis at the split and say nothing about them. A
window that ends with the merge therefore holds every detector of the seam. What it lacks is the rounds after the
merge on the patches' own faces, which help with error chains that run through both. With less look-ahead the window
also lacks merged rounds, and a wrong first readout is outvoted by fewer repetitions.

`final_round` is the round after which the prediction cannot change, whatever is measured later. It is a property of
the layout and holds in every shot.

## Decision times

Rounds are not equally long and not in step across the lattice: patches run as soon as possible, and joining qubits
are prepared just in time. `surgery_arrival` therefore takes the times from the compiled program. A bit exists when
its readout ends, a detector when its last bit does, and a window can start when its last detector is complete and the
windows it depends on are done. The patches are read out while the last syndrome round is, so the final readout adds
no round of time and the last windows of a program arrive together. The memory notes count the readout as one more
round of time (`run_stream_profile`), so the waits given there cannot be compared with the ones here.

`run_surgery_stream` counts the operations of every window decode and prices them with the two cost models of
`streaming-union-find-fpga.md`: S, serial on block RAM, and P, parallel cluster growth, both at 250 MHz. The windows
of a shot are placed on K identical units (`ListSchedule`) that are idle when the shot starts. The decision time of an
outcome is the end of the last window that commits an edge carrying it, or the time its own bits have been measured if
that is later. A decoder that takes no time gives the static times of `surgery_stream_info`.

Not included: moving the syndrome from the readout chain to the decoder and the decision back to the control system.

## On the command line

`qpuforge surgery --decoder uf-stream` runs an operation through sliding windows, `--decoder uf-parallel` through
parallel ones. Both come after `joint-uf` on the same shots, which is batch union-find on the same graph.

```bash
qpuforge surgery --op zz --d 3 --pre 3 --post 3 --shots 200000 --seed 7300 --decoder uf-stream --cache results/cz_cache.json
```

```
    decoder: joint union-find in sliding windows of 6 rounds committing 3, 1 round early (6/3+1): 3 windows
    logical error m_ZZ     0.01039 +- 0.00023
    logical error Z_A      0.00799 +- 0.00020
    logical error Z_B      0.00788 +- 0.00020
    any observable wrong   0.01930 +- 0.00031
    against joint union-find on the same shots: 75 predictions differ; any wrong fixed in 27 shots, broken in 43
    when each value is final, in us from the start of the program (merge over at 4.56):
      value     after                no decode time           parallel growth                    serial
                                                               mean    99.9 %            mean    99.9 %
      m_ZZ      8 of 9 rounds                  6.03            6.10      6.46            6.46     12.51
      Z_A       the readout                    6.75            6.80      7.10            7.16     14.16
      Z_B       the readout                    6.75            6.80      7.10            7.16     14.16
    decode times: cost models of a decoder with 1 unit at 250 MHz, nothing synthesised. Work per shot: 3 % (parallel growth) and 15 % (serial) of
    the program's duration
```

- The defaults follow the distance: windows of 2d rounds that commit d, or d/d/d in parallel. `--window`, `--commit`,
  `--buffer` and `--seam` change them. (`--seam` is the `gap` of `ParallelWindows`; `--gap` is the routing strip here.)
- Without `--offset`, `surgery_stream_offset` puts a commit boundary right after the last edge that carries the merge
  outcome. If every value needs the readout with such windows, as in the CNOT, the offset is 0.
- `--units` is the number of decoder units of the parallel layout. Sliding windows wait for one another, so a second
  unit would stay idle, and `uf-stream` does not take the option.
- A layout must fit the longest edge of the graph (see **Buffer** above). If it does not, the command stops before the
  shots and names the options.
- With the default schedule, one round before and after the merge, a window of 2d rounds holds a whole ZZ or XX
  measurement, and the command says so. `--pre` and `--post` add the rounds that make windows useful.
- With the schedule and the seeds of the study the command prints the study's figures.

## Results

`surgery_stream_study` on Beta-1 physics: d rounds of separate patches, d merged rounds, d rounds after the split;
200,000 shots per point at d = 3 and 5 (100,000 for the CNOT) and 100,000 at d = 7. All layouts decode the same shots
as batch union-find, so differences are paired. The full tables, with every offset and percentile, are in
`results/surgery_stream_study.txt`.

**How much a merge outcome gains from later rounds.** Everything measured up to the round of the decision is decoded
in one window ("prefix"). The entries are errors relative to batch union-find; the round is counted from the last
merged one.

| outcome | d | wrong with batch | −3 | −2 | −1 | +0 | +1 | +2 | +3 |
|---|---|---|---|---|---|---|---|---|---|
| m_ZZ | 3 | 1.0360 % |  |  |  |  | 1.02 | 1.00 | 1.00 |
| m_XX | 3 | 1.0675 % |  |  |  | 1.15 | 1.03 | 1.00 | 1.00 |
| m_ZZ | 5 | 0.3075 % |  |  | 2.41 | 1.20 | 1.05 | 1.00 | 1.01 |
| m_XX | 5 | 0.3270 % |  |  | 2.30 | 1.20 | 1.04 | 1.02 | 1.01 |
| m_ZZ | 7 | 0.1170 % | 7.64 | 2.74 | 1.68 | 1.26 | 1.11 | 1.09 | 1.09 |

At d = 3 and 5 an outcome decided with the last merged round is wrong 1.15 to 1.20 times as often as with batch
union-find, one round later 1.02 to 1.05 times, and two rounds later the difference is below 2 %. Deciding before the
merge is over costs far more: at d = 5 one round early it is 2.3 to 2.4 times. The seam's faces are the reason, as
above: a round of the merge that is missing is a repetition of the measurement that is missing. For the ZZ measurement
at d = 3 there is no "+0" entry, because its graph needs two rounds of look-ahead. At d = 7 the picture is the same
with fewer events (117 wrong outcomes with batch union-find): with the last merged round 40 shots go wrong that batch
gets right against 9 the other way round, one round later 17 against 4, one round earlier 98 against 19.

The outcome also carries what happened to the patches before the merge, since an earlier logical flip of either one
changes Z_A Z_B. With d rounds before it that is about 1.5e-3 of the 3.1e-3 at d = 5, whatever the look-ahead. Compare
differences, not ratios, when the operation around the merge is another one.

**A decoder that slides.** With windows that commit one round and hold L more, every correction is made with L rounds
of look-ahead. Errors in any outcome, relative to batch:

| operation | d | L = 1 | 2 | 3 | 4 | 5 | 6 | 8 | 10 |
|---|---|---|---|---|---|---|---|---|---|
| ZZ on \|00⟩ | 3 |  | 1.11 | 1.01 | 1.01 |  |  |  |  |
| ZZ on \|++⟩ | 3 | 1.29 | 1.06 | 1.02 | 1.01 |  |  |  |  |
| XX on \|++⟩ | 3 | 1.36 | 1.11 | 1.01 | 1.01 |  |  |  |  |
| CNOT on \|00⟩ | 3 |  | 1.10 | 1.02 | 1.01 |  |  |  |  |
| CNOT on \|++⟩ | 3 | 1.36 | 1.09 | 1.01 | 1.01 |  |  |  |  |
| ZZ on \|00⟩ | 5 |  | 2.77 | 1.38 | 1.14 | 1.06 | 1.04 | 1.03 |  |
| ZZ on \|++⟩ | 5 | 4.84 | 1.88 | 1.25 | 1.10 | 1.06 | 1.05 | 1.04 |  |
| XX on \|++⟩ | 5 |  | 2.77 | 1.38 | 1.13 | 1.07 | 1.05 | 1.02 |  |
| CNOT on \|00⟩ | 5 |  | 2.46 | 1.30 | 1.12 | 1.07 | 1.05 | 1.04 |  |
| CNOT on \|++⟩ | 5 |  | 2.33 | 1.30 | 1.12 | 1.05 | 1.04 | 1.03 |  |
| ZZ on \|00⟩ | 7 |  | 10.98 | 3.72 | 1.92 | 1.33 | 1.24 | 1.14 | 1.08 |

The rule of the memory notes holds: the look-ahead has to be about the distance, and more is needed as the distance
grows. L = d keeps every operation within 7 % of batch at d = 3 and 5, but costs 16 % at d = 7 (+41 −14 shots), where
L = 10 still costs 8 %. L = 2 multiplies the errors by 1.9 to 2.8 at d = 5 and by 11 at d = 7. The last window commits
its L + 1 rounds together with the readout, so at small L the loss per round of a longer program is larger than these
figures.

**Where the commit boundaries fall.** At d = 3 and 5, windows of 2d rounds that commit d stay close to batch at every
offset, with 1.00 to 1.03 times its errors over all operations; parallel windows d/d/d have 1.00 to 1.03 times. At d =
7 the two offsets that were run give 1.05 times, +15 −6 shots (aligned) and 1.14 times, +26 −3 shots. What the offset
does decide is when an outcome is final. ZZ on |00⟩, time after the end of the merge, mean / 99.9th percentile:

| d | windows | final | no decode time | P, parallel growth | S, serial | work P / S |
|---|---|---|---|---|---|---|
| 3 | 6/3+1 (aligned) | +2 | +1.47 µs | +1.53 / +1.89 µs | +1.89 / +7.95 µs | 3 % / 15 % |
| 3 | 6/3+2 | +4 | +2.19 µs | +2.25 / +2.60 µs | +2.65 / +11.58 µs | 3 % / 15 % |
| 3 | par 3/3/3 | +4 | +2.19 µs | +2.30 / +2.96 µs | +2.92 / +13.20 µs | 3 % / 17 % |
| 5 | 10/5+3 (aligned) | +2 | +1.47 µs | +1.73 / +2.59 µs | +5.02 / +46.72 µs | 6 % / 70 % |
| 5 | 10/5+4 | +6 | +3.66 µs | +3.90 / +4.78 µs | +8.20 / +69.43 µs | 6 % / 71 % |
| 5 | par 5/5/5 | +6 | +3.66 µs | +4.07 / +5.55 µs | +9.80 / +87.17 µs | 6 % / 77 % |
| 7 | 14/7+5 (aligned) | +2 | +1.47 µs | +2.05 / +3.48 µs | +16.28 / +150.34 µs* | 9 % / 192 % |
| 7 | 14/7 | +7 | +5.12 µs | +5.69 / +7.20 µs | +25.51 / +192.30 µs* | 9 % / 194 % |

(*: more work than time. The decoder falls behind, and the figure grows with the rounds before the merge.) Aligned, a
commit region ends with round r₀ + 1 and the outcome is final two rounds after the merge at every distance. Not
aligned, it waits for up to d − 1 rounds more. (At d = 3 and 5 the last of those is the readout, which comes together
with the round before it.) An aligned boundary costs nothing: the control system knows when it merges.

The model with parallel growth adds 0.25 µs on average at d = 5, a third of a round, so the wait is set by the rounds
and not by the decoder. The serial model is no candidate here. During an operation one graph covers the patches and
the seams between them. With windows of 2d rounds the ZZ measurement keeps it busy 70 % of the time at d = 5, with a
99.9th percentile of 47 µs, the CNOT needs 119 %, and the ZZ measurement at d = 7 192 %. Parallel growth needs 6, 8
and 9 %.

**What waiting costs.** A patch that waits keeps running syndrome rounds and can fail in them. In memory experiments
of 50 rounds on the same physics, with batch union-find, an idle patch suffers a logical flip in one basis or the
other with probability 1.57e-3, 3.11e-4 and 6.7e-5 per round at d = 3, 5 and 7. Set against the errors that an early
decision adds (the difference to batch, paired), this gives the cost of a decision for a step that n patches wait for.
Cost × 10⁴, waits with the decode time of parallel growth:

| outcome | d | n | −1 | +0 | +1 | +2 | best |
|---|---|---|---|---|---|---|---|
| m_ZZ | 3 | 1 |  |  | 19.5 ± 0.5 | 33.5 ± 0.4 | +1 |
| m_ZZ | 3 | 2 |  |  | 37.2 ± 0.6 | 67.1 ± 0.8 | +1 |
| m_ZZ | 3 | 10 |  |  | 178.8 ± 2.1 | 335.5 ± 3.9 | +1 |
| m_XX | 3 | 1 |  | 17.4 ± 1.1 | 20.3 ± 0.6 | 33.3 ± 0.4 | +0 |
| m_XX | 3 | 2 |  | 18.7 ± 1.1 | 37.4 ± 0.7 | 66.2 ± 0.8 | +0 |
| m_XX | 3 | 10 |  | 29.1 ± 1.2 | 173.8 ± 2.1 | 329.4 ± 3.9 | +0 |
| m_ZZ | 5 | 1 | 43.5 ± 1.6 | 7.2 ± 0.7 | 5.8 ± 0.4 | 7.6 ± 0.2 | +1 |
| m_ZZ | 5 | 2 | 43.5 ± 1.6 | 8.1 ± 0.7 | 10.1 ± 0.4 | 15.2 ± 0.4 | +0 |
| m_ZZ | 5 | 10 | 43.5 ± 1.6 | 15.9 ± 0.7 | 44.6 ± 1.2 | 75.4 ± 1.9 | +0 |
| m_XX | 5 | 1 | 42.6 ± 1.6 | 7.7 ± 0.7 | 5.6 ± 0.4 | 8.0 ± 0.3 | +1 |
| m_XX | 5 | 2 | 42.6 ± 1.6 | 8.8 ± 0.7 | 9.9 ± 0.4 | 15.4 ± 0.4 | +0 |
| m_XX | 5 | 10 | 42.6 ± 1.6 | 17.5 ± 0.7 | 43.9 ± 1.1 | 74.8 ± 1.9 | +0 |
| m_ZZ | 7 | 1 | 7.9 ± 1.1 | 3.6 ± 0.7 | 2.5 ± 0.5 | 2.9 ± 0.4 | +1 (+2) |
| m_ZZ | 7 | 2 | 7.9 ± 1.1 | 4.1 ± 0.7 | 3.8 ± 0.5 | 4.9 ± 0.5 | +1 (+0) |
| m_ZZ | 7 | 10 | 8.1 ± 1.1 | 8.2 ± 0.8 | 13.7 ± 1.1 | 20.5 ± 1.6 | −1 (+0) |

In brackets: rounds whose cost is within one standard error of the best. (ZZ at d = 3 has no window that ends with the
merge.)

## What follows for a design

- **Put a commit boundary right after the round that follows the start of a merge.** It costs nothing, and the outcome
  is final up to d − 1 rounds sooner than with a boundary in the wrong place.
- **Decide with the last merged round or with the one after it.** For a step that one patch waits for, the best moment
  is the last merged round at d = 3 and the round after it at d = 5. At d = 7 it is the round after it too, but the
  minimum is flat: the next round costs the same within the errors. The more patches wait, the earlier. With ten of
  them it is the last merged round at d = 5, and at d = 7 the last merged round and the one before it cost the same
  within the errors. Two rounds after the merge is never the best: the errors it still removes are fewer than those
  the patches collect meanwhile.
- **The decision and the corrections can use different windows.** A window that ends with the merge settles the
  outcome, and the usual windows with d rounds of look-ahead correct the patches. The rounds of the merge are then
  decoded twice. If the two decodes disagree on the outcome, the later one does not help: the step has been taken, and
  that is the error counted here.
- **The operation sets the decoder's size.** While two patches are merged, one window holds both of them and the seam.
  A decoder that is fast enough for one patch can be too slow for an operation.

## Limits

- **A model.** Decode times are operation counts priced by two assumed designs (`streaming-union-find-fpga.md`).
  Nothing was synthesised, and the times leave out the way from the readout chain to the decoder and back to the
  control system.
- **No conditional gate.** The cost of a decision is a sum of two measured parts. No circuit in this library acts on
  an outcome, so the sum itself was not simulated.
- **One operation, decoder idle at its start.** Where the work exceeds the time (marked *), the decision times grow
  with the rounds before the merge and have no steady state.
- **Adjacent patches, d merged rounds, Beta-1 noise.** Routes between the patches, straight or bent, are not in this
  study (a straight strip makes the merge outcome worse, `lattice-surgery.md`), and neither are other numbers of merged
  rounds, which move the balance. d = 7 is the ZZ measurement on |00⟩ only.
- **The price of waiting** comes from single patches in memory experiments, not from the two patches of the operation.
- **Plain union-find.** No heralds, no leakage prior, no pre-decoder and no correlated second pass in the windows.
- **Clearing the syndrome.** The constructor checks that every part of a window reaches a boundary for parallel
  windows only. With the full noise models all windows do; with reset errors alone some sliding windows do not and can
  leave a defect (`SurgeryStreamResult::residual_shots`).

## Checks

Test group `surgery_stream` (24 checks, about 3 s), on bare coupling graphs with a hand-made noise model:

- **Masks.** On a graph made by hand every single error returns its mask (1, 2, 4 or 128) through 13 layouts. An edge
  over two rounds is committed whole in eight more, and four layouts too short for it are refused.
- **Windows.** For six operations (the ZZ and XX measurements and the CNOT in both bases, and a ZZ measurement through a
  route with two bends; d = 3, 3 rounds before and after each merge of 3; the three graphs on |00⟩ have edges over two
  rounds) and eight layouts each, the commit regions partition the rounds, and the window that commits each edge, the
  rounds that carry each observable and the final rounds and times equal a computation from the rounds alone. The same
  figures are worked out by hand on a small graph.
- **Offset.** `surgery_stream_offset` is worked out by hand on two small graphs, and compared with every other offset on
  the six operations, for commit regions of 1 to 5 rounds: none makes an outcome final sooner.
- **Corrections.** On 7,200 random syndromes the committed edges clear the syndrome, the prediction is the XOR of
  their masks, and one window over the whole shot predicts what batch union-find predicts.
- **Finality, by experiment.** Flipping random detectors after an outcome's final round never changes its prediction
  (2,700 trials). Flipping detectors in the final round itself does, in every layout with a final round before the
  readout, so the round is not later than it has to be.
- **Shots.** The run decodes the shots of `run_surgery_decoders`: the batch counts are equal. Windows with two rounds
  of look-ahead are worse than batch by more than 3 standard errors on the same shots, longer ones stay within 5 %.
- **Times.** Arrival times of a program written by hand. A decoder that takes no time gives the static times in every
  shot, one slower than the rounds gives the closed form of its queue, and more units are never later.
- **Refusals.** A decoder or arrival times of another operation, also of one with as many detectors and observables
  (ZZ on |00⟩ and XX on |++⟩, the CNOT on |00⟩ and on |++⟩), and a decoder whose graph differs in one mask, one end or
  one detector.
- **Determinism.** Every tally and histogram is the same with one and four threads. The determinism digest of the
  existing decoders is byte-identical with and without the changes to `unionfind.hpp`.

On the command line, CTest runs both window decoders on a ZZ measurement and checks the layout and the round and time at
which the outcome is final. It also checks the refusals: an option of another decoder or out of range is a usage error,
and a layout too short for the graph stops before the shots.

The study repeats two of them on every shot of every point: one window over the whole shot equals batch union-find,
and every correction clears its syndrome.
