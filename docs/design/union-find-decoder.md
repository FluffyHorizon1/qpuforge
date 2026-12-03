# Design note: union-find decoder

Status: implemented and merged into `main` in PR #20 (`include/qpuforge/unionfind.hpp`, `DecodeMethod::UnionFind`).

## Purpose

Phase Gamma needs real-time decoding at under 1 µs per round, first on an FPGA. The exact decoder (dynamic programme
or Edmonds' blossom on all-pairs shortest paths) stays the reference. Union-find is the usual hardware candidate: with
boundary lists it runs in almost-linear time, and it needs no shortest paths and does no matching. This implementation is the software model
of such a decoder, so its accuracy can be measured against the exact one on the same syndromes.

## Algorithm

The graph is the matching decoder's: detectors plus one boundary vertex. For each detector pair, the most likely
edge is kept, with weight w = log((1 − p)/p) and its logical-flip bit.

- **Weighted growth** (Huang, Newman and Brown 2020). Each edge has an integer length `round(16 w)`, at least 1.
  Every cluster with an odd number of defects that does not contain the boundary grows along all edges on its border:
  rate 1 from each odd cluster at an end, so 2 when both ends are growing. The step jumps straight to the next time
  an edge becomes fully grown, so the number of iterations does not depend on the length scale. Fully grown edges
  are merged in ascending edge order (union by size, path halving), and the parity and boundary flag of each merged
  cluster are updated. Growth stops when no odd cluster lacks the boundary.
- **Peeling** (Delfosse and Zémor). The fully grown edges form an erasure. A BFS spanning forest of them is built,
  rooted at the boundary first, then at any other reached vertex. It is peeled from the leaves inwards: a marked
  vertex adds its tree edge to the correction and moves its mark to its parent. The XOR of the correction's
  logical-flip bits is the prediction, and the correction itself is left in `UFScratch::correction`.
- **Reset.** Only the vertices and edges the previous call touched are reset, so a call costs time in proportion
  to the clusters it grows, not to the graph.

Because the boundary is a single vertex, every cluster that reaches it is neutral. This matches the matching
decoder's convention.

The same decoder accepts per-call length changes (`decode(defects, ws, &scaled)`). Heralded edges are shortened, and
an edge whose length rounds to 0 is an erasure: it is merged before growth starts. See `heralded-leakage.md`.

## Validation

`union_find` (tests/test_qpuforge.cpp), d = 3 and 5, both bases:
- 12,000 syndromes, sampled from the error model at 3× its probabilities or uniformly at random: every correction
  clears its syndrome.
- Every single-fault mechanism of the circuit that the graph represents (55,917): union-find decodes all of them
  correctly. Another 19 mechanisms are outweighed by a likelier path of the other parity; the exact decoder also
  gets them "wrong", and the test checks that their weight explains it.
- Logical error on the same syndromes (40,000 shots at d = 3, 6 rounds; 60,000 at d = 5, 5 rounds):
  ratio to exact 1.01 (d = 3, Z), 1.03 (d = 3, X), 1.08 (d = 5, Z), 1.08 (d = 5, X). The test requires < 1.5.

Gamma-1, 14 rounds, same syndromes (`results/decoder_study.txt`, section 2; 100,000 shots, 200,000 at d = 7):

| d | basis | exact ε per round (failures) | union-find ε (failures) | ratio | decode µs per round, exact / UF |
|---|---|---|---|---|---|
| 3 | Z | 8.43e-4 (1167) | 8.83e-4 (1222) | 1.05 | 0.11 / 0.06 |
| 3 | X | 8.32e-4 (1152) | 8.34e-4 (1155) | 1.00 | 0.03 / 0.09 |
| 5 | Z | 1.37e-4 (191) | 1.54e-4 (215) | 1.13 | 0.32 / 0.37 |
| 5 | X | 1.45e-4 (202) | 1.55e-4 (217) | 1.07 | 0.31 / 0.38 |
| 7 | Z | 3.18e-5 (89) | 3.36e-5 (94) | 1.06 | 0.96 / 0.79 |
| 7 | X | 2.64e-5 (74) | 2.97e-5 (83) | 1.12 | 0.97 / 0.85 |

At d = 7 union-find has 5 and 9 more failures than exact matching (89 → 94, 74 → 83); the study gives totals, not
the shot-by-shot (paired) counts that would say whether that difference is significant. Decode times are single-core
software wall clock (11.5 defects per shot at d = 7) and say little about hardware.

## Limits

- The software implementation is not optimised for speed. At a few defects per shot the exact dynamic programme is
  faster in software (test chip, d = 5, `results/test_output.txt`: about 1.0 µs per shot against 1.8 µs); at
  Gamma-1 d = 7 union-find is already slightly faster (0.79 against 0.96 µs per round). The comparison that matters
  is the number of operations per defect on hardware, which this code does not model.
- There is no cluster-size bound, and this batch decoder sees a whole shot. Its sliding-window version for
  real-time decoding is `StreamingUnionFind` (`streaming-union-find.md`, PR #27).
- Each growth step walks every member of each growing cluster, not a separate list of its boundary vertices. Below
  threshold clusters stay small and the cost is close to linear in the defects, but the worst case is quadratic in
  the cluster size. Keeping a boundary list per cluster gives the almost-linear bound of Delfosse and Nickerson.
