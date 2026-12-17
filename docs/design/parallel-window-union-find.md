# Design note: parallel-window union-find and a K-unit latency model

Status: implemented in software (`StreamingUnionFind` with `ParallelWindows`, `ListSchedule`,
`run_stream_profile`'s `units` argument, `qpuforge qec --decoder uf-parallel`). The latency figures are a model of
K identical decoder units. **Nothing here was synthesised or run on an FPGA.**
`examples/parallel_window_study.cpp` writes `results/parallel_window_study.{txt,json}` (Gamma-1, the syndromes of
`decoder_study` section 5 when the CZ model version matches). This note does not copy those counts.

## Question

`streaming-union-find.md` decodes windows one after another. A long memory is then one chain, so a second decoder
unit does not shorten it. The papers below decode independent windows at the same time and fix the seams afterwards.
This note records how that layout is built here, which checks the constructor applies, and what the K-unit schedule
measures.

## The layout

`ParallelWindows {commit, buffer, gap}` (C, B, G), all at least 1. Two layers, in the order the schedule sees them:

1. **First-layer windows.** Window k commits rounds `[k (C + G), k (C + G) + C)` and also holds B rounds on each
   side (cut short at the ends of the shot). Both time boundaries are open: an edge that leaves the window is tied
   to the boundary vertex. The window decodes the syndrome as measured. It depends on no other window.
2. **Seams.** The G rounds between two commit regions, and the rounds after the last commit region. Both time
   boundaries are closed: an edge into a commit region is dropped. The seam decodes the syndrome the first layer
   left, and it commits every correction edge it keeps. It depends only on the two first-layer windows beside it
   (one, for a seam at the end of the shot).

The commit regions partition the rounds: each round is committed by exactly one window. The sequential sliding
window (`StreamingUnionFind(n, edges, rounds, window, commit)`) is the same per-window spec with one dependency, the
previous window. Its graphs and results are unchanged.

Inner decoder: the weighted union-find of `union-find-decoder.md` (Delfosse and Nickerson growth, then peeling),
the same one the batch decoder uses. A first-layer window that holds the whole shot is that batch decoder. The test
`parallel_windows` checks this on one window (`ParallelWindows{16, 3, 3}` over a 15-round d = 5 memory): the failure
counts are equal.

### Where the sizes come from

Three papers. The mapping onto (C, B, G) is this code's reading of them; it is not a quote of a parameter table.

- L. Skoric, D. E. Browne, K. M. Barnes, N. I. Gillespie and E. T. Campbell, *Parallel window decoding enables
  scalable fault tolerant quantum computation*, Nature Communications **14**, 7040 (2023),
  <https://doi.org/10.1038/s41467-023-42482-1>. Their numerics set the commit and each buffer to d
  (`n_com = n_buf = d`), so a first-layer window is 3d rounds, and they separate those windows so the second-layer
  window is also 3d rounds with smooth time boundaries and no buffer of its own. In this code that middle-window
  geometry is commit d, buffer d, gap 3d. Two differences, both stated in the study output: their first window
  commits its first 2d rounds (the commit and the lower buffer); this code's first window commits only C rounds,
  with an open past boundary like the others. Their argument that every error chain of length at most d sits inside
  one window is for that geometry and their noise model. This code does not prove it.
- X. Tan, F. Zhang, R. Chao, Y. Shi and J. Chen, *Scalable Surface-Code Decoders with Parallelization in Time*,
  PRX Quantum **4**, 040344 (2023), <https://doi.org/10.1103/PRXQuantum.4.040344>. Their sandwich decoder is the
  same two layers (type-1 windows, open on both sides, decoded together; type-2 windows, closed on both sides,
  decoded after their neighbours). The benchmark they report uses step and buffer `(d + 1) / 2` and seam offset 0,
  so adjacent cores overlap by one detector layer and the type-2 window is one layer. Commit regions here partition
  the rounds, so that overlap is not representable. The study row marked "near Tan" uses commit and buffer
  `(d + 1) / 2` and a gap of 1 round. It is not their published point.
- H. Bombín, C. Dawson, Y.-H. Liu, N. Nickerson, F. Pastawski and S. Roberts, *Modular decoding: parallelizable
  real-time decoding for quantum computers*, arXiv:2303.04846 (2023). They prove a soundness theorem: if each
  sub-decoder is sound and a buffer of width about d separates a committed correction from data the sub-decoder
  does not have, the modular decoder keeps the fault distance. Their edge-vertex split follows the logical blocks
  of a lattice-surgery circuit. It is not a `(commit, buffer, gap)` triple for a memory experiment, and no row of
  the study is labelled as theirs. The buffer sweep (B from 1 to d at C = G = d) is where a buffer of width d is
  measured in this code.

## Constructor checks

Edges of the memory graph span at most one round (`edge_span()`). The parallel constructor refuses B < span or
G < span: an edge that touches a commit region reaches at most `span` rounds out of it, so it stays inside that
window's buffer and does not touch the next commit region. It also refuses a layout that would commit one detector
edge in two windows (`max_edge_commits() > 1`). A seam whose time boundaries are both closed must have every vertex
joined to the boundary vertex; otherwise a syndrome left in that component could not be cleared. The sequential
constructor does not apply the seam check (its past boundary is closed and its future boundary is open).

`parallel_windows` checks, on the test chip:

- 144 layouts (1, 5, 9 and 14 rounds; commit 1, 2, 3 and 20; buffer 1, 2 and 4; gap 1, 2 and 3): the commit regions
  partition the rounds, the dependencies match the two layers, and every edge is committed by one window. Commit,
  buffer or gap of 0 is refused (12 calls).
- 8,000 syndromes at d = 3 and 5 (four layouts, 1,000 syndromes each): the committed edges clear the syndrome, and
  no edge is committed twice.
- Every single fault of weight at most 2 that batch union-find decodes correctly is decoded the same way.
- At d = 5, 15 rounds, 30,000 shots, seed 811: one first-layer window matches batch union-find's failure count, and
  the layouts whose buffer is at least 3 rounds stay under 1.10 times that count. This 1.10 is a test bound on
  that sample, not a fitted logical error and not a result for Gamma-1.
- A two-round edge is refused unless buffer and gap are both at least 2 (3 of 6 pairs refused, 3 accepted). A seam
  with no path to the boundary is refused; the same cut inside a commit region, and a single window with no seam,
  are not.

## K identical units

`ListSchedule` is a non-preemptive list schedule. Job j is released when it has arrived and every job it depends on
has finished. Released jobs start in order of release (ties: the earlier job), each on the unit that is free first
(ties: the lower index), and run for `cost[j]` without preemption. With one unit and each job depending on the one
before, the finish times are the single-queue recurrence
`finish[j] = max(finish[j - 1], arrive[j]) + cost[j]`, the same floating-point operations. The test checks that
recurrence on 200 random chains, and that three units do not change a chain. It also checks a hand schedule: three
first-layer jobs arriving at 4, 8 and 10 with cost 5, and two seams of cost 2 that need their two neighbours. On one
unit the finish times are 9, 14, 19, 21, 23. On two units they are 9, 13, 15, 15, 17.

`run_stream_profile(..., units)` places each window on that schedule. The cost of a window is `UFCostModel` applied
to its operation counts (`streaming-union-find-fpga.md`: serial block RAM, or parallel cluster growth, both at
250 MHz). An instantaneous model (every window costs nothing) is only in the study, so the wait is the rounds
themselves.

Three times, all in cycles of that model, reported as a fraction of the round:

- **Window latency.** From the window's arrival (its last round has been measured) until that window finishes.
- **Decision time of a round.** From that round's arrival until every window that commits a round up to and
  including it has finished. The final data readout counts as a round. Over a continuous stream the shots of a
  block run end to end and the units start idle at each block; the sequential layout is one chain across the block,
  and the parallel layout's shots do not depend on each other.
- **Reaction time of a shot.** The decision time of its final round, with the units idle at the start of that shot.

The test checks the histogram totals (each window, round and shot once per schedule), that a sequential chain is
unchanged at 3 units, and that on the parallel layout the mean decision time does not get worse as the unit count
goes from 1 to 2 to 4. On the serial model at d = 5, 12 rounds, 6,000 shots, seed 88, two units have a strictly
smaller mean stream decision time than one. The value is a wall-clock-free cycle count of that sample; the study
prints the Gamma-1 figures.

## Committed run

`results/parallel_window_study.{txt,json}`, command in `results/PROVENANCE.md`. Gamma-1, memory-Z, 50 rounds,
10,000 shots per point, seed 601, CZ model version 4. That is the first 10,000 shots of the per-shot stream used by
`decoder_study` section 5, which prints 50,000. Failure counts here are not those counts.

At d = 7, batch union-find has 18 failures and exact matching 16 (paired difference -2 +/- 2.0). The default parallel
layout, commit/buffer/gap = 7/7/7, has 19 failures (+1 +/- 1.0 against batch). The Skoric middle-window sizes, 7/7/21,
have 18 (+0 +/- 1.4). A buffer of one round, 7/1/7, has 46 (+28 +/- 5.7, 2.56 times batch). The same one-round buffer at
d = 5 (5/1/5) has 128 failures against batch's 62 (+66 +/- 9.2).

The latency model, serial block RAM at 250 MHz, layout 7/7/7: 156.1 cycles per committed round, 85 % of the round
(the round is 730.4 ns, 182.6 cycles). Stream decision time, mean / 99.9th percentile / largest seen: 95.50 / 1605.7 /
1734.3 rounds on one unit, and 27.17 / 487.1 / 930.0 rounds on two units. Parallel cluster growth: 10.0 cycles per
round (5 % of the round); the largest stream decision time seen on one unit is 29.3 rounds. These are the largest
values in this sample of 10,000 shots, not bounds, and they are the model's cycles, not a measurement of hardware.
The rest of the table, including d = 3 and 5, is the text file.

## What is not claimed

- No FPGA, no clock measurement, no resource count. The cycle costs are the assumptions in `UFCostModel`.
- No proof that the fault distance is preserved. Bombín et al. prove that under their buffering condition; Skoric
  et al. report no noticeable gap against a global decoder for their sizes and noise. Here the comparison is
  numerical, shot by shot against batch union-find, on the syndromes the study names.
- The decoder still runs on a whole shot. The window order is the one a stream would deliver; rounds are not read
  from a device.
- Lattice-surgery graphs are not windowed here.
- The first-window commit of Skoric et al. (2d rounds) and Tan et al.'s seam offset of 0 are not implemented.
