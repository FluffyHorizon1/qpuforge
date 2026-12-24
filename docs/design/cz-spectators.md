# CZ with spectator qubits (issue #36, opt-in term)

Status: **implemented, term off by default.** Scope: issue #36 (split from q18, `docs/design/q17-q18-feasibility.md`).
The calibration stays pair-only; spectators are evaluated on the calibrated pulse. With the term off no committed number,
CZ cache entry or `CZModel::kVersion` changes.

Numbers below are from `cz_spectator_study` (CZ model v4, the 16 Alpha-1 v1.1 pair classes of `results/cz_cache.json`,
and Beta-1). See "Provenance of the numbers" at the end.

## Model

`spectator.hpp`: `SpectatorCZSystem` = mover + target + their coupler (4/4/4 levels, exactly `simulate_cz`'s system) plus
k spectators, each attached to the mover or the target through **its own coupler, parked at its sweet spot**, with the
designed `g12` of that pair taken from the cache. The calibrated pair pulse is carried over by the shift of the |11>-|20>
crossing that the spectators cause (`carry_pulse`; exact for k = 1, additive for k = 2). Propagation is dense for small
bases and Chebyshev (sparse) otherwise; the basis is split into parity blocks and can be capped on the summed level
number.

Spectators: every neighbour of the mover and of the target other than the partner. Truncation used for every table:
spectator 3 levels, spectator coupler 4 levels, summed level number <= k + 6.

### Cost (reference class 5.99/5.11 GHz, spectators 5.29 and 5.23 GHz on the mover, one thread)

| k | product basis | kept states | time per gate | propagator |
|---|---:|---:|---:|---|
| 0 | 64 | 64 | 0.08 s | dense (`simulate_cz`) |
| 1 | 768 | 446 | 1.90 s | Chebyshev, carry-over exact |
| 2 | 9216 | 3327 | 58 s | Chebyshev, carry-over additive |

The issue's estimate (64 -> 192 -> 576) left out the spectator's coupler; it needs 3-4 levels (below), hence the larger
bases. k = 2 at 58 s per gate on this run is affordable for a study, not for a calibration loop.

### Truncation (reference class, spectator 5.29 GHz on the mover, k = 1)

| Ls | Lsc | levels <= | states | 1-F (s=1) | leak (s=1) | term leak | term err |
|---:|---:|---|---:|---:|---:|---:|---:|
| 3 | 2 | all | 384 | 1.44e-03 | 1.37e-03 | 6.67e-04 | 1.09e-04 |
| 3 | 3 | all | 576 | 8.87e-04 | 8.51e-04 | 4.16e-04 | 1.14e-06 |
| 3 | 4 | all | 768 | 8.82e-04 | 8.46e-04 | 4.13e-04 | 1.04e-06 |
| 3 | 4 | 7 (used) | 446 | 8.82e-04 | 8.46e-04 | 4.13e-04 | 1.04e-06 |
| 3 | 5 | 8 | 623 | 8.82e-04 | 8.46e-04 | 4.13e-04 | 1.04e-06 |
| 2 | 4 | 7 | 340 | 5.34e-05 | 2.00e-05 | 0 | 4.6e-08 |
| **4** | 4 | 8 | 667 | 3.74e-04 | 3.39e-04 | **1.60e-04** | 6.1e-07 |
| **5** | 4 | 9 | 908 | — | 3.38e-04 | **1.59e-04** | 6.1e-07 |
| 5 | 4 | all | 1280 | — | 3.38e-04 | **1.59e-04** | 6.1e-07 |

Converged in the spectator coupler (Lsc >= 4), the level cap (>= k + 7 here) and the time step (dt 0.05 ns gives the same
row). The leakage channel needs the spectator's |2> (Ls = 2 shows nothing), and going from 3 to 4 spectator levels lowers
the leakage term from 4.13e-4 to 1.59e-4. **Ls = 5 matches Ls = 4.** On the same reference row, term leak is 1.593e-4 at
levels <= 9 and 1.593e-4 with no cap; the relative change from Ls = 4 is 0.09%, and cap 9 agrees with the full product.
The spectator level count has converged at 4. The study still uses Ls = 3, so its leakage figures are an upper estimate by
a factor of 2.59 relative to that converged value. The Ls = 5 rows are `results/cz_spectator_level_convergence.{txt,json}`
(1-F was not recorded there; leak, the term and the state count were).

## Validation

- **Decoupled spectators** (couplings 0, full product basis, dense), all 16 classes, spectator in |0> and |1>, against
  `simulate_cz`: worst |dF| 2.2e-13, |dleak| 2.1e-13, |dphase| 2.5e-11 rad. (The smoke run gave 7.6e-14 / 7.7e-14 /
  9.9e-12 rad on its reduced set.)
- **Landau-Zener**, constructed crossing (reference class, spectator 5.23 GHz crossed on the ramp, direct coupling moved off
  its nulled value by dg12):

| dg12 MHz | gap MHz | one passage, simulated | Landau-Zener | chip formula (2 passages) |
|---:|---:|---:|---:|---:|
| 0.0 | 0 | 6.0e-14 | 5.6e-16 | 2.0e-16 |
| 0.5 | 1.316 | 1.0503e-04 | 1.0499e-04 | 2.1264e-04 |
| 1.0 | 2.633 | 4.2004e-04 | 4.1991e-04 | 8.5054e-04 |
| 2.0 | 5.265 | 1.6790e-03 | 1.6789e-03 | 3.4021e-03 |
| 4.0 | 10.53 | 6.6979e-03 | 6.7032e-03 | 1.3607e-02 |

  One passage matches Landau-Zener to 1e-3 relative. The chip formula (`calibrate_chip_cz`) adds two passages
  incoherently; in the whole gate they interfere, so the transfer per |1_m 1_s> state is between 0 and 4 single passages,
  2 on average. The analytic term is right on average.

## Comparison: Alpha-1 v1.1, 16 pair classes

Columns: pair-only 1-F (`simulate_cz`); the worst spectator of the class (k = 1); pair-block 1-F with the spectator in |0>,
in its worst state, and traced over its computational states; the budget term (register leakage and non-leakage error,
minus spectator in |0>); the analytic Landau-Zener term the chip already carries (`LZ chip`).

| class f_m/f_t | 1-F pair | worst spectator | 1-F s=0 | 1-F worst | 1-F traced | LZ chip | term leak | term err |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| 5.81/5.11 | 4.24e-05 | mover 5.29 | 6.39e-05 | 1.16e-03 | 6.10e-04 | 1.7e-17 | **5.46e-04** | 9.4e-07 |
| 5.93/5.11 | 2.17e-05 | mover 5.29 | 5.54e-05 | 8.81e-04 | 4.68e-04 | 1.1e-18 | **4.11e-04** | 1.1e-06 |
| 5.99/5.11 | 2.68e-05 | mover 5.29 | 5.29e-05 | 8.82e-04 | 4.67e-04 | 3.4e-18 | **4.13e-04** | 1.0e-06 |
| 5.87/5.11 | 2.07e-05 | mover 5.29 | 6.76e-05 | 8.91e-04 | 4.79e-04 | 2.9e-18 | **4.10e-04** | 1.1e-06 |
| 5.87/5.29 | 2.08e-04 | target 5.99 | 1.21e-03 | 1.22e-03 | 1.21e-03 | 0 | 7.4e-06 | 1.7e-07 |
| 5.81/5.17 | 3.57e-05 | target 5.93 | 7.74e-04 | 7.80e-04 | 7.76e-04 | 0 | 2.7e-06 | 1.8e-07 |
| 5.87/5.17 | 3.46e-05 | target 5.93 | 7.84e-04 | 7.90e-04 | 7.86e-04 | 0 | 2.8e-06 | 1.9e-07 |
| 5.81/5.23 | 1.48e-04 | target 5.99 | 9.36e-04 | 9.41e-04 | 9.37e-04 | 0 | 2.2e-06 | 1.6e-07 |
| 5.99/5.17 | 5.51e-05 | target 5.93 | 8.07e-04 | 8.12e-04 | 8.09e-04 | 0 | 2.1e-06 | 2.2e-07 |
| 5.87/5.23 | 1.10e-04 | target 5.99 | 9.22e-04 | 9.27e-04 | 9.23e-04 | 0 | 2.1e-06 | 1.7e-07 |
| 5.93/5.23 | 8.39e-05 | target 5.99 | 9.16e-04 | 9.21e-04 | 9.18e-04 | 0 | 2.0e-06 | 1.8e-07 |
| 5.93/5.17 | 4.18e-05 | target 5.99 | 7.97e-04 | 8.01e-04 | 7.98e-04 | 0 | 1.6e-06 | 2.1e-07 |
| 5.81/5.29 | 3.55e-04 | target 5.99 | 1.23e-03 | 1.23e-03 | 1.23e-03 | 0 | 1.2e-06 | 7.9e-08 |
| 5.99/5.23 | 7.06e-05 | target 5.87 | 9.20e-04 | 9.23e-04 | 9.20e-04 | 0 | 9.9e-07 | 2.0e-07 |
| 5.93/5.29 | 1.35e-04 | target 5.99 | 9.52e-04 | 9.56e-04 | 9.53e-04 | 0 | 9.7e-07 | 1.8e-07 |
| 5.99/5.29 | 1.02e-04 | target 5.81 | 9.43e-04 | 9.45e-04 | 9.43e-04 | 0 | 4.5e-07 | 1.7e-07 |

Every spectator of every class, the conditional-phase change and the mover-spectator ZZ beyond idle are in
`cz_spectator_study.txt` section 3. The pair-only to spectator-in-|0> rise (e.g. 3.6e-05 -> 7.7e-04 for target-side
spectators) is the dressing of the pair by a parked neighbour with the pulse not re-calibrated; the budget term excludes it
(it is measured against spectator in |0>), because the real pair is calibrated with its neighbours present.

**k = 2 against two k = 1 terms:** largest difference 1.6e-6 per CZ over all classes, so summing single-spectator terms
(what the budget term does) is adequate.

### Beta-1, the 6 pairs with the largest summed term

| pair | f_m/f_t | summed leak | summed err | k=2 worst two (leak) | current leak_2q | err_2q_ctrl |
|---|---|---:|---:|---:|---:|---:|
| 18-24 | 5.81/5.11 | 5.56e-04 | 1.5e-06 | 5.49e-04 | 4.21e-05 | 5.31e-04 |
| 38-44 | 5.81/5.11 | 5.55e-04 | 1.4e-06 | 5.49e-04 | 4.21e-05 | 5.31e-04 |
| 20-26 | 5.81/5.11 | 5.50e-04 | 1.4e-06 | 5.49e-04 | 4.21e-05 | 5.31e-04 |
| 40-46 | 5.81/5.11 | 5.49e-04 | 1.2e-06 | 5.49e-04 | 4.21e-05 | 5.31e-04 |
| 30-24 | 5.99/5.11 | 4.17e-04 | 1.6e-06 | 4.16e-04 | 2.68e-05 | 5.55e-04 |
| 28-22 | 5.99/5.11 | 4.16e-04 | 1.5e-06 | 4.16e-04 | 2.68e-05 | 5.55e-04 |

### The budget term through `calibrate_chip_cz` (mover and target side)

| chip | pairs | err_spectator mean / worst | leak_spectator_sim mean / worst | pairs > 2e-4 | mean leak_2q off -> on | mean err_2q_ctrl off -> on |
|---|---:|---|---|---:|---|---|
| Alpha-1 v1.1 (AF-17) | 24 | 6.5e-07 / 1.4e-06 | 7.6e-05 / 5.5e-04 | 4 | 4.80e-05 -> 1.24e-04 | 1.062e-03 -> 1.063e-03 |
| Beta-1 (BF-49) | 80 | 8.0e-07 / 1.7e-06 | 9.2e-05 / 5.6e-04 | 16 | 4.95e-05 -> 1.42e-04 | 5.657e-04 -> 5.665e-04 |

## Findings

1. **The analytic Landau-Zener term is correct** where it applies (one passage to 1e-3; two passages right on average).
2. **One channel is missing from the pair model and from the analytic term:** target at 5.11 GHz with a mover-side
   neighbour at 5.29 GHz. During the flat top |2_m 1_s> and |1_m 2_s> are about 40 MHz apart; the mover is not swept
   through a |11>-|20> crossing with the spectator, so `LZ chip` is 0, yet the CZ leaks 4-5.5e-4 per gate. That is 10-20x
   the pair's current `leak_2q` (1.9-4.2e-5). It hits 4 of 24 Alpha-1 v1.1 pairs and 16 of 80 Beta-1 pairs, all with the
   5.11 GHz target.
3. **Non-leakage error is negligible:** at most 1.7e-6 per CZ from spectators, against `err_2q_ctrl` of 0.5-1e-3, which
   `residual_ctrl_err` already covers. Spectator conditional phase beyond the idle ZZ is below 1e-3 rad.
4. **Magnitude:** the leakage figure in (2) is from 3 spectator levels. On the reference class, 4 and 5 levels agree at
   1.59e-4, 2.59x below the 3-level term (truncation table). The channel is real; that 4-level number is the converged
   size, and the study's 3-level figures are high by that factor.

## Recommendation on the opt-in term

**Keep the term, keep it off by default, and use it for design reviews and sensitivity runs.**

- Off by default honours the issue's non-goal (no change to default outputs) and costs nothing.
- Do **not** turn it on by default yet: the opt-in term still uses 3 spectator levels. On the reference class that is
  2.59x the converged 4- and 5-level value (finding 4). Turning it on would raise mean `leak_2q` 2.6x (Alpha-1 v1.1) and
  2.9x (Beta-1) on that 3-level estimate.
- Do act on the channel itself: it is a frequency-plan collision (target 5.11 GHz, mover neighbour 5.29 GHz). The next
  frequency-plan revision should avoid it or check it with the term on; that is cheaper than budgeting the leakage.
- `err_spectator` could be dropped from `err_ctrl` without loss; it is kept so the term is complete, and it changes
  `err_2q_ctrl` by under 0.1 %.

Follow-ups: the spectator level count has converged (Ls = 4 and 5 agree); evaluating the opt-in term at Ls = 4 is a
separate change. Issue #36 item 5 is covered by the two sections below: first a simplified version as tests, then both
gates of two neighbouring pairs in one register and the flux tail followed in time.

Follow-up tests (#85). These cover all three items as tests. The defaults and the opt-in term are unchanged.

- Simultaneous CZ on a neighbouring pair (`cz_spectator_followups` A): pair 5-1 runs at the same time as pair 4-7.
  Spectator 4, behind target 1, follows its own interaction flux on the pair pulse's ramps (`SpectatorQubit::flux_q_move`).
  Its partner and CZ coupler are not simulated. With the spectator decoupled, the pair block is `simulate_cz`'s
  (to 1e-13). The deviation falls with the coupling scale. On the chip, the register error changes by 2e-6 out of 7.0e-4,
  and the mover-spectator conditional-phase excess moves by 1.7e-5 rad.
- Flux-tail spectator effect (`cz_spectator_followups` B): a 1e-3, 200 ns tail gives a step error of 9.2e-4 over the
  35 ns hold, applied to both flux steps. The single CZ gets worse (3.2e-3 with the tail). Spectator 8's share of the
  error barely moves (leakage share 4.13e-4 to 4.53e-4, conditional phase by 3e-6 rad). So the tail is a pair-level
  amplitude error, not a new spectator channel.
- The opt-in term at Ls = 4 (`cz_spectator_ls4`, labelled `slow`): the term's recipe at Ls = 4 gives a leakage of
  1.595e-4 per CZ, against 4.130e-4 at Ls = 3 (2.59x). This matches `results/cz_spectator_level_convergence.txt`. The
  term itself still uses Ls = 3.

Runtime (g++ 14.2, Release, 8 threads): 17 s and 13 s. In the PR CI of #93 (run 49965880212), `cz_spectator_followups`
in its sanitizer reduced mode took 48.08 s in `asan+ubsan (gcc)` and 21.09 s in `asan+ubsan (clang)`;
`cz_spectator_ls4` is labelled `slow`, so the PR sanitizer jobs do not run it.

## Simultaneous CZs, both gates simulated (issue #36 item 5)

The follow-up test above moves one qubit of the neighbouring pair and leaves its partner out. `simulate_simultaneous_cz`
runs both calibrated pulses in one register: X mover - coupler - X target - link coupler - Y mover - coupler - Y target,
4 levels per qubit and coupler, levels summed to at most 9 (6064 states). On Alpha-1 v1.1 every link joins one pair's
target to the other pair's mover. Three runs share the register: both gates, X alone, Y alone. The crosstalk is
both - X - Y + idle, for the error, the leakage and the conditional phase between the two linked qubits.

`cz_spectator_study --simultaneous` (`results/cz_simultaneous.{txt,json}`) covers every two pairs of Alpha-1 v1.1 that are
joined by one coupler and whose gates overlap somewhere in the compiled memory experiment: 38 cases.

| Y mover on its flat top minus X target | cases | crosstalk error |
|---|---:|---|
| about +42 MHz | 7 | +1.6e-5 to +3.7e-5, nearly all leakage |
| +100 MHz and more | 31 | -2.1e-6 to +8.1e-6 |

- **For 31 of 38 cases the effect is negligible,** and the simplified model (spectator moved, no partner) agrees to 7e-6.
- **For 7 cases it is not negligible, and the simplified model misses it** (it gives less than 6e-7). They are 11-8 with
  5-1, 6-8 with 5-1, 6-8 with 10-13, 6-8 with 11-15, 10-8 with 6-3, 10-8 with 11-15 and 5-8 with 11-15. The channel is
  finding 2's: Y's mover is partly in |2> during its gate, and |2 1> and |1 2> of the linked qubits are about 40 MHz
  apart. Without Y's partner there is no |2>. The largest case adds 3.7e-5 to a two-gate error of 1.27e-3. That is about
  as much as one gate's leakage budget (`leak_2q`, 1.9e-5 to 4.2e-5 for the four Y gates) and 2 % of its total error
  (1.8e-3 to 2.0e-3).
- **The conditional phase between the linked qubits** is at most 1.2e-4 rad.
- **These seven numbers depend on the frequencies to about 10 MHz.** Each parked coupler pulls a qubit by about 10 MHz, and
  the register leaves out the other neighbours of its four qubits. Moving X's target in 10-8 with 6-3 (with 10-8
  recalibrated each time) gives:

  | offset (MHz) | -20 | -10 | -5 | 0 | +5 | +10 | +20 |
  |---|---:|---:|---:|---:|---:|---:|---:|
  | crosstalk error | -1.6e-6 | +3.4e-6 | +1.9e-5 | +3.7e-5 | +3.5e-5 | -3.9e-5 | -3.1e-4 |
  | Y alone | 6.5e-5 | 6.5e-5 | 5.7e-5 | 6.5e-5 | 1.3e-4 | 3.0e-4 | 9.6e-4 |

  So read them as "a few 1e-5, either sign". A negative value means the two gates together leak less than the sum of
  the two alone. Closer to the resonance, Y's own spectator leakage is the larger problem.
- **Truncation:** for the same case, the level cap (8, 9, 10), a fifth level on Y's qubits and half the time step change
  the crosstalk by at most 0.1 %. Three levels are 7 % low, once Y's pulse follows its crossing.
- **Flux tail in time:** a 1e-3, 200 ns tail on 5-1 with spectator 8, 4 levels. Followed in time, the CZ error is 1.370e-3,
  against 1.407e-3 for the fixed step error used above. The spectator's leakage share is 1.790e-4 against 1.794e-4
  (1.595e-4 without a tail), and 20 ns of tail after the gate adds nothing to it. The fixed step error is good enough.

Recommendation: no change to the budget. The fix is the one already recommended for the single CZ, a frequency plan that
keeps Y's mover away from X's target; staggering these seven combinations would also remove the overlap.

Not covered: two pairs joined by two couplers (a ring; 9 more overlapping combinations), gates that start at different
times (both start together here, the worst case for the overlap but not proven to be for the phase), and three or more
simultaneous CZs.

## Configuration

Design JSON, under `tunable_coupler`:

```json
"spectators": {"enabled": true, "target_side": true}
```

Absent or `"enabled": false` means off; `target_side: false` keeps only the mover's neighbours. Written back only when
enabled. When on, `calibrate_chip_cz` simulates each unique (pair class, spectator, side) once with k = 1, in parallel,
and adds `err_spectator` to `err_ctrl` (so `err_2q_ctrl` and `err_total`) and `leak_spectator_sim` to `leak_2q` and
`err_total`, after the unchanged sums. The terms are not cached on disk, so the CZ cache key and `CZModel::kVersion` are
unchanged; `qpuforge cz` prints a `spectators` line and `--out` adds the two keys per pair.

## What "off" guarantees

Nothing is simulated or written; `err_ctrl`, `err_total`, `err_2q_ctrl` and `leak_2q` are the same bits. The
`cz_spectators` test group (label `pulse`) checks the decoupled limit, the Landau-Zener passage, and that a design with the
term configured but off gives byte-identical calibration JSON. Runtime: 155 s (16 threads, g++ 16.2.0, Release); the
whole `pulse` label (`pulse_cz`, `flux_predistortion`, `flux_line`, `cz_spectators`) 317 s, all passing.

## Provenance of the numbers

From `cz_spectator_study` (deterministic, no seeds), g++ 13.3.0, Release, 16 OpenMP threads on a 4-core host, finished
2026-11-30T15:28:29Z, runtime 494 s, built from `e4f82d4fa6e16313e31e42bd2b7b79867645991f` with `source_tree_dirty: false`.
Command: `OMP_NUM_THREADS=16 ./build/cz_spectator_study --out results --cache results/cz_cache.json` (`--out results`
alone copies the cache onto itself and throws). Wall-clock fields in the cost table are from that run. The Ls = 5 rows
are not in that study. They are `results/cz_spectator_level_convergence.{txt,json}`: g++ 13.3.0, Release, 4 OpenMP
threads, finished 2026-11-30T15:35:06Z, runtime 73 s, built from `9212c2ad423e27822f1bf32713b19d9b1d865af2` (clean).
Command: `OMP_NUM_THREADS=4 ./build/cz_spectator_study --level-convergence --out results --cache results/cz_cache.json`.

The simultaneous CZs are `results/cz_simultaneous.{txt,json}`: g++ 16.2.0 (MSYS2 UCRT64, Windows), Release, 8 OpenMP
threads, started 2026-12-24T02:39:36Z, runtime 1611 s on a busy 16-thread machine, built from
`698c28b853e413de95eceeaf261d4d29adad68d1` (clean). Command, with the path of the build directory:
`OMP_NUM_THREADS=8 ./build/cz_spectator_study --simultaneous --out results --cache results/cz_cache.json`.
