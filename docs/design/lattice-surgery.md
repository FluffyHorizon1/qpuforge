# Design note: lattice surgery

Status: implemented in `include/qpuforge/surgery.hpp` and merged into `main` in PR #21 (Phase Gamma, ROADMAP.md).
Joint and correlated decoding, routing strips and the chip account were added in PR #30. Correlated union-find
decoding with a hardware cost model, the circuit-level fault distance and routes with bends were added in PR #95.
The rules for the hints of both two-pass decoders have their own note, `correlated-union-find.md`.
Study: `examples/surgery_study.cpp`, results in `results/surgery_study.{txt,json}`.

## Goal

Phase Gamma needs logical operations between surface-code patches: a logical ZZ and XX measurement between two
patches, and from those a logical CNOT. qpuforge 0.4 could only run a single patch (`memory_experiment`). This note
describes the multi-patch layer: geometry, merge and split schedules, detectors and observables across the merge and
split boundaries, decoding, and how it is verified.

## Geometry

Coordinates are those of `surface.hpp`: data qubit (i, j) at (2i+1, 2j+1), face (A, B) at (2A, 2B). A *region* is a
w × h rectangle of data qubits with an even origin and odd w and h. Its faces follow the rotated-code rules of
`rotated_surface_code`: weight-2 X faces on the top and bottom boundaries, weight-2 Z faces on the left and right, X
where A + B is even, and the same CZ order (X faces NW NE SW SE, Z faces NW SW NE SE). Because the origin is even, the
type of a face depends only on its position, so a face keeps its type and its measure qubit whichever region it
belongs to. Only its support changes (weight 2 on a patch boundary, weight 4 inside a merged region).

A *patch* is a d × d region. Two patches one gap row apart (A at (0, 0), B at (0, d+1)) merge into a d × (2d+1) region.
The faces in the two seam rows that neither patch has are all Z type, and their product is Z on A's bottom row times Z
on B's top row, which is Z_A Z_B: every gap qubit lies in exactly two of them. The X faces of the seam rows are the
patches' own boundary faces, extended from weight 2 to weight 4 by two gap qubits. Two patches one gap column apart
merge into a (2d+1) × d region in the same way with the roles of X and Z exchanged. The lattice (`SurgeryLattice`) is
the union of every region the schedule uses; qubits are numbered row by row, as in `surface.hpp`, so a single patch
gets the numbering, the couplers and the chip of `rotated_surface_code`.

| Merge | Gap qubits prepared in | New seam faces | Product of their first outcomes | Gap read out at the split in |
|---|---|---|---|---|
| ZZ (patches stacked vertically) | \|+⟩ | Z | Z_A Z_B | X |
| XX (patches side by side) | \|0⟩ | X | X_A X_B | Z |

**Routing strips.** Two patches that are not adjacent are joined through a routing strip: a block of data qubits, d
wide and g long (g odd), between them. In the builders this is the `gap` argument; g = 1 is the single gap row or
column above. Patch B then sits at (0, d+g) for a ZZ measurement and at (d+g, 0) for XX, and the merged region is
d × (2d+g) or (2d+g) × d. Nothing else changes in the protocol: the strip qubits are prepared like gap qubits, the
strip is merged with both patches for the rounds of the measurement, and it is read out at the split.

- The new faces of the measured type are the (d+1)(g+1)/2 faces of that type in the strip and at its two ends. Every
  strip qubit lies in exactly two of them and every seam-row qubit of a patch in one, so their product is still
  Z_A Z_B (or X_A X_B).
- The strip also has (d−1)(g−1)/2 faces of the other type that touch no patch. Their data are prepared in their basis,
  so they are deterministic from the first merged round, and they end at the split (see Detectors).
- Each strip row adds d data qubits and d measure qubits (d = 5: a strip of 3 has 20 more qubits than adjacent
  patches). It adds no rounds: the measurement still takes d merged rounds, whatever the strip length.

**Routes with bends.** A region can be the union of several rectangles (`SurgeryRegion::more`, `SurgeryRect`). Each
rectangle has the boundary type of its outer edges: by orientation for a patch (top and bottom X, sides Z), or the
merge's type along every outer edge of a routing rectangle (Z for a ZZ merge, X for XX), whatever its direction.
`region_faces` takes every face next to the region and decides by how many of its four data are inside:

| Data inside | Face | Rule |
|---|---|---|
| 4 | bulk | kept |
| 2, side by side | on a straight edge | kept if it is of the edge's type |
| 1 | convex corner | dropped; refused when both edges are of one type T and the face is T, because the corner data qubit would then be in one T face and in no face of the other type, so that a single T error there is a logical |
| 3 | concave corner | kept with weight 3 when both edges are of the face's type, dropped when they are of the other; refused when the two edges differ |
| 2, diagonal | a pinch | refused |

A rectangle gets the faces it always had (the test compares 432 rectangles, any origin, sizes 1 to 6, with the rule of
PR #21). Some rules need the patches or the whole shape. `make_surgery_lattice` checks them for the regions it is given
and `build_surgery` for the regions of the phases:

- A merged region is one piece without holes. Separate pieces would merge nothing, and a hole would hold one logical
  qubit more.
- A route meets a patch only at its top or bottom for ZZ and only at its left or right for XX, where the new seam faces
  are of the merge's type. At the other sides they would be of the other type.
- In a region with route rectangles every patch is whole, and every piece of route joins two patches. A piece that ends
  nowhere, or runs on past a patch, would measure that patch's logical alone if its edges are of the merge's type, and
  only make the patch longer if they are by orientation. A route over a third patch is two pieces and measures the
  parity of each pair.
- In such a region the outer edges of a route are of the merge's type and those of a patch its own, except that the
  rest of a side that the route joins is of the merge's type too.

A region with route rectangles that keeps them measures the parity of the patches that each piece of route joins, and
nothing else. The test compares this with the GF(2) algebra of the faces for 47,250 regions of two patches and one
route rectangle (d = 3, B at seven places, every rectangle around them, every edge type): the 132 accepted all measure
the parity. A region of one rectangle has its edges by orientation and is checked for the first two rules only: a
straight strip measures the parity, and a patch grown into its gap passes and measures nothing. No origin and no size
may be above 2048 data qubits, no distance above 2047, and no two patches may share data qubits. A region that is no
merge has all its edges by orientation.

Two builders make bent routes:

- **S route.** `surgery_parity(d, type, a, b, rounds, gap, shift)` moves B sideways by `shift` (even) data columns for
  ZZ, rows for XX, so that the route bends twice: A's seam side opens into a band `gap` deep that spans both patches
  and enters B. `shift = 0` is the straight strip, circuit for circuit. A band can be 3 to 99 deep and a shift up to 98.
  The study uses shift d + 1: B one patch width and one column across.
- **U route.** `surgery_parity_bus(d, type, a, b, rounds, apart, depth)` places A and B side by side `apart` columns
  apart for ZZ (stacked for XX) and merges them through a bus `depth` deep along their bottom sides (right sides), up to
  99 deep and with patches up to 99 apart. With the straight strip between them as well, the same two patches have both
  parity measurements on one lattice.
- Corners that the rule refuses are notched: `notch_corners` leaves the corner data qubit out, which leaves two convex
  corners with faces of the other type and a concave corner with a weight-3 face. With even patch origins and odd
  sizes the ZZ S needs no notch and the XX S two. Each U needs one: its bus is 2d + `apart` wide, an odd number, so
  one of its two far corners always has the wrong parity.
- The conserved product (X_A X_B through a ZZ route, Z_A Z_B through XX) needs the route qubits that close the patches'
  logical strings. `route_path` finds the shortest path of route data qubits, through faces of the other type, between
  the two faces on which the patches' logicals end, and checks that the closed string commutes with every face.

At d = 3 with a band or bus 3 deep: the ZZ S has 39 data and 77 qubits, no weight-3 face and no notch; the XX S 37 data,
four weight-3 faces and two notches; the ZZ and XX U 38 data, two weight-3 faces and one notch. Every shape has
commuting faces and one logical qubit, and the product of its new faces of the merge's type is, as an operator, the
product of the two patch logicals next to the seam (tests at d = 3 and 5).

**CZ order in a route.** Every face keeps the patches' CZ order unless changed here (X faces NW NE SW SE, Z faces
NW SW NE SE). A hook error, an ancilla fault after the second CZ, spreads to the data of the last two: horizontal X
pairs and vertical Z pairs, which in a patch lie across its logical of the same type. In a horizontal ZZ band with B
moved d + 1 or more across (the study's S), some columns of the band have both its top and its bottom edge open, so the
merged region's Z logical can run straight down across the band and a Z hook covers two of its qubits at once. With
the patches' order the conserved product X_A X_B, which crosses the band, then has fault distance (g + 1)/2 for a band
g deep instead of d (see Results); an XX band is the same with X and Z exchanged. With a smaller shift no column
of the band has both its top and its bottom edge open, and the hook model's distance with the patches' order
(`hook_distance` below; study, section 5d(a); the study computes no circuit-level fault distance for these shifts) can
be larger (XX at d = 3, a band 3 deep shifted 2: 3), but not always: for a ZZ band with B moved d − 1 across it is
still (g + 1)/2 (d = 3, a band 3 deep shifted 2: 2; d = 5, bands 3, 5 and 7 deep shifted 4: 2, 3 and 4).

`orient_route_hooks` (`SurgerySchedule::hook_aware_routes`, on by default; a straight region is never changed) can
give the faces of the merge's type in a route the other order (Z faces of a ZZ route NW NE SW SE, X faces of an XX
route NW SW NE SE) where the CZ steps allow it:

- Every order used starts NW and ends SE. Two neighbouring faces of different types then meet both shared qubits in the
  same order and at different steps, so the stabilisers are measured as before.
- The one constraint left: two faces of one type on an anti-diagonal, (A+1, B) and (A, B+1), share the data qubit (A, B)
  and must have the same shape, or they reach it at the same step.
- Faces linked along anti-diagonals through data of the region form chains (`route_free_chains`). A chain can change
  only if none of its faces is a patch's own face, whose order is fixed.

Turning a chain's hooks lengthens the crossing of a band, but where the route is narrow the other way the turned hooks
shorten that crossing instead. Beside a patch, from the corner between the patches to the far side of a bus, the merged
region is only d wide, and with every free chain of an XX U bus 5 deep turned, the conserved product at d = 3 had
fault distance 2 instead of 3. So the free chains are turned only if that raises the merged region's distance in a
model with hooks (`hook_distance`), and otherwise every face keeps the patches' order:

- A fault of the model is an error of the merge's type on one data qubit of the merged region, or the hook of one
  weight-4 face of that type (errors on the data of its last two CZ steps; the hooks of smaller faces equal a single
  data error times the face). The faces of the other type see them.
- The distance is the fewest faults that flip a logical of the merged code and no face: the shortest odd cycle of
  `surgery_fault_distance`, against each logical in turn (a basis from the GF(2) kernel of the faces). Time plays no
  part: it is a model of the merged rounds only, and only errors of the merge's type have hooks that change.
- For the conserved product of every chip case in the tests (d = 3: straight strip, S and U, ZZ and XX, both orders)
  the model gives the circuit-level fault distance, and so it does for every route of the study's section 5d(b), which
  prints both (see Results).

Whether the free chains are turned depends on the route's shape and depth:

- In the study's S (B moved d + 1 across) a band d deep takes the turned orders, which raise the distance of the
  conserved product from (d + 1)/2 to d. A band 2d − 1 deep already reaches d with the patches' orders and keeps them.
- The study's U buses, d and 2d − 1 deep, keep the patches' orders: turning their free chains does not raise the model
  distance (equal with a bus d deep; with 2d − 1, equal for the ZZ U at d = 3 and lower in the other three cases). Their
  conserved product then has fault distance (g + 1)/2 for a bus g deep, and a bus 2d − 1 deep gives the full distance.
- Of the 28 U routes of the sweep below, turning raises the distance in one: an XX bus d + 1 = 6 deep at d = 5 goes
  from 3 to 4, and takes the turned orders.
- Over every subset of the free chains of 96 S and U routes at d = 3 and 5 (U every depth from 3 to 2d + 1 with the
  patches one apart, S every odd depth in that range and every even shift from 2 to 2d), none gives a larger model
  distance than the choice made (study, section 5d(a)).

An exhaustive search over every 4-step order of every route face, with the patches' faces fixed, finds no valid
assignment that turns the hooks of the U's bus between the patches (test `surgery_bends`, d = 3, a bus 3 deep); the
same search finds one for the S. `surgery_patch_orders` rebuilds an experiment with the patches' order everywhere, for comparison;
only the order of the CZ steps differs, so the classical record is the same.

## Schedules

A `SurgerySchedule` is a list of phases. Each phase cuts the lattice into regions (a patch on its own, or two patches
merged) and runs a number of syndrome rounds; the round circuit is the one of `memory_experiment` (H on the measure
qubits, four CZ steps with H on the data of X faces around each step, H, measurement, reset). Between phases, data
qubits that leave a region (gap qubits at a split) are read out in their basis and data qubits that join (gap qubits at
a merge) are reset and prepared. The first phase prepares each patch transversally in |0⟩ or |+⟩ (with an optional
logical X or Z for |1⟩ and |−⟩); after the last phase every data qubit is read out in its patch's final basis, and so
are the data of a patch that is in no region of the next phase. Ordering details follow `memory_experiment` exactly, so
a one-patch schedule produces the same circuit gate for gate.

`build_surgery` refuses two kinds of schedule whose circuit would run but can go wrong. No builder makes them.

- Route data that go straight from one merge into another. They are neither read out nor prepared again, and the
  product that the merge should keep (X_A X_B for ZZ) can be lost. Only the same merge may go on, with a deeper or
  shallower route: the same type, the same patches, and one region inside the other. The string that closes the
  product through the smaller region then lies in the larger one too. The same patches alone are not enough: a
  straight strip between A and B and a route that crosses it in a band of even depth lose X_A X_B. Any other merge
  over the same route data needs a phase before it in which they are read out, for example one with the patches apart.
  (Merges that share no route data may follow each other directly, as in the CNOT.) The rule is on the safe side: it
  also refuses schedules that would be right, such as a block of route cells and then a strip over one of its columns.
- A flipped input (|1⟩ or |−⟩) of a patch that is merged from the first phase on, if the string of the flip ends on a
  side that a route joins, at a face there that holds no data of the route. The edge there is of the merge's type, so
  the string is no logical operator of the merged region, and a detector would fire without noise. A phase before it
  in which the patch is on its own avoids this.

The protocols:

- `surgery_parity(d, 'Z' | 'X', a, b, rounds, gap)`: one separate round, d merged rounds, one round after the split.
- `surgery_cnot(d, c, t, readout, rounds, require_observable, gap)`: control C at (0, 0), ancilla A at (0, d+g) in |+⟩,
  target T at (d+g, d+g), with g = `gap` (1 by default). One separate round, d rounds of the ZZ merge of C and A, d
  rounds of the XX merge of A and T, one separate round, then C and T are read out in the chosen basis and A in Z. The
  ZZ split and the XX merge happen at the same phase boundary. With g > 1 there is a strip between C and A and one
  between A and T, both of length g.

**Just-in-time preparation** (`SurgerySchedule::just_in_time`, on by default). `compile()` schedules every qubit as soon
as possible. A qubit that joins a region at a merge (gap and strip data, the new faces of a seam) has nothing to wait
for, so it used to be reset at the start of the program and then wait, prepared, until the patches had finished the
phases before the merge, exposed meanwhile to T1, T2 and the residual ZZ of its couplers: in the study 0.8 µs for two
patches with Beta-1 physics (1.0 µs with Alpha-1 v1.1), and for the CNOT's A–T region, which waits for the whole ZZ
merge, 3.0 µs at d = 3 and 4.6 µs at d = 5 (3.8 and 5.8 µs). `prepare_surgery` now gives `compile()` a retime hook
(`CompileOptions::retime`, `surgery_detail::retime_joining`). The qubits that join one region at one phase boundary are
released only when the region's other qubits (patch data and faces that carry on) have finished every op before the
boundary, so that their resets end as the region finishes. The program is then scheduled as soon as possible again from
those release times. Boundaries are taken in program order, each against the schedule as retimed for the boundaries
before it, because the ZZ merge's releases delay what the A–T region finishes before the XX merge. Nothing moves
earlier, and durations and the order of the ops on each qubit are kept; `compile()` checks this. The circuits,
detectors and observables do not change (a test freezes a digest of the adjacent-patch circuits of PR #21), and every
circuit outside lattice surgery compiles exactly as before. The cost is time where a strip used to run ahead: in the
as-soon-as-possible schedule the faces inside a strip, whose data are all strip qubits, start their first merged
round before the patches have finished, and without that head start a long strip can set the pace of the merged rounds.
In the study the operations of the first table take at most 0.9 % longer than with every qubit prepared as soon as
possible (79 ns for the d = 5 CNOT), and those through strips at d = 3 up to 4.4 % (the ZZ measurement through a strip
of 7: 3.87 µs against 3.71 µs) or 210 ns (the CNOT with strips of 7: 6.09 µs against 5.88 µs); at d = 5 at most
0.9 %. `SurgerySetup::timing` reports the joining qubits, how far ahead they would be ready as soon as possible,
the ops delayed and the as-soon-as-possible length; `qpuforge surgery` prints the first two.

## Detectors

Detectors are derived from the schedule, not written out per protocol. When a face is measured, it is compared with its
previous measurement. Since then, data qubits may have left its support or joined it:

- a qubit that left must have been read out in the face's basis; its outcome joins the detector;
- a qubit that joined must have been prepared in the face's basis; it contributes nothing;
- otherwise the face's value is random and there is no detector.

A face measured for the first time gives a detector on its own if all its data were prepared in its basis just before
that round (the first round of a transversally prepared patch, and the faces of the other type inside a routing strip),
and none otherwise. The seam faces of a merge have a random first outcome, and so has a face of the other type that is
new over cells that a route keeps from the phase before: the earlier faces of the merge's type have randomised them.
A face that ends at a split closes there if its whole support is read out in its basis at that split: its last
measurement and those outcomes form a detector. These are the faces of the other type inside a routing strip; without
them a readout error on a strip qubit could flip a logical that crosses the strip without firing any detector (tested).
A face that ends is forgotten, so a face that returns in a later phase starts afresh.
At the final readout each face whose type matches its patch's readout basis closes with its last measurement and its
data outcomes. Each detector has a type; a run decodes the detectors of one type, as the memory experiments do.

The noiseless value of every classical bit (`reference`) follows from the same rules: 0 for a face that is
deterministic from preparation, carried along by the comparisons, and random (−1) otherwise. It sets the asymmetric
readout error of each measurement, as in the memory experiments.

## Observables and the Pauli frame

Each observable is a set of classical bits whose XOR is deterministic in the noiseless circuit, with an expected value.

**Parity measurement.** With both inputs in the measured basis, the observables are the merge outcome m (the product of
the new seam faces in the first merged round) and each patch's logical next to the seam. With both inputs in the other
basis the merge must preserve the product of the other logicals: X_A X_B through a ZZ merge is column 0 of A, column 0
of B and the gap qubits between them (one per strip row), read out at the split.

**CNOT.** Write a for the ZZ outcome, b for the XX outcome, c_A for the ancilla's final Z, g for the A–T gap qubits in the
logical Z row and h for the C–A gap qubits in the logical X column (one qubit each for adjacent patches, one per strip
row or column otherwise), all read out at the splits, and f for the product of A's X faces in the first XX round. The logical X of A is used on its left column at the C–A seam and on its right column
at the A–T seam; the two differ by the product of all of A's X faces, which f supplies. Then

- Z_T(out) = Z_T(final, row 0) + Z_A(final, row 0) + g + a, so the correction is X_T^(a + c_A + g);
- X_C(out) = X_C(final, column 0) + h + f + b, so the correction is Z_C^(b + h + f);
- Z_C(out) = Z_C(final) and X_T(out) = X_T(final).

The protocol is Clifford and the corrections are Paulis, so they are applied to the outcomes in software rather than
fed forward. The rows and columns are chosen next to each seam so that they match the seam products: C's bottom row, A's
top row (both at the C–A seam and in the A–T merged row), T's row 0; C's and A's column 0 (C–A seam), A's last and T's
first column (A–T seam). Each observable is the output logical with the correction applied: for Z-basis inputs Z_C = z_C
and Z_T = z_C + z_T; for X-basis inputs X_C = x_C + x_T and X_T = x_T; for a Bell-pair input (control in X, target in
Z) Z_C Z_T = z_T or X_C X_T = x_C.

## Decoding

`prepare_surgery` builds the frame program with `build_frame_program` (the memory experiments' noise model: Pauli-
twirled T1/T_phi with state-aware decoherence, coherent-ZZ windows, control errors, readout and reset errors, leakage)
and enumerates every single fault once with `enumerate_faults` (`surgery_faults`). To get everything from one
enumeration, each observable is appended to the detector list as an extra detector and split off again, so a fault
carries the decoded detectors it flips and a mask of the observables it flips. A run decodes the detectors of one Pauli
type, the type of its observables. There are six decoders (`SurgeryDecoder`, `qpuforge surgery --decoder`; its
`uf-stream` and `uf-parallel` cut the graph of joint union-find into windows, `windowed-surgery-decoding.md`):

- **Separate matching** (`Separate`, the default). One detector error model (`build_dem`) and one exact matching
  decoder (`MatchingDecoder`) per observable. The graphs have the same detectors; parallel edges merge differently
  depending on which observable they flip.
- **Joint matching** (`Joint`). One graph for all observables (`build_joint_dem`, `SurgerySetup::joint`). Each pair of
  detectors has one edge. Its probability is that of all mechanisms flipping exactly that pair, and it carries the
  observable mask of the most likely class among them. One exact matching returns the XOR of the masks along the
  correction, so all observables are read off the same correction and are consistent with each other. An edge whose
  mechanisms do not all flip the same observables is counted (`mixed_edges`, with `minority_p`, the probability of the
  mechanisms that disagree with the edge's mask): this is the error mass a single mask per edge cannot represent.
- **Union-find** (`SeparateUF`, `JointUF`). The weighted union-find decoder of `unionfind.hpp` on the same graphs.
  `JointUF` peels one correction and XORs the masks of its edges.
- **Correlated matching** (`Correlated`, needs `prepare_surgery(..., correlated = true)`). Two passes that use the
  detectors of both Pauli types. A mechanism that flips one or two detectors of each type (a Y error on a data qubit,
  most two-qubit errors of a CZ) is an edge e of the decoded graph and an edge o of the other type's graph at once.
  Pass 1 decodes the other type's detectors with union-find. For every edge o of that correction, the weight of each
  edge e that shares mechanisms with o is lowered to log((1 − p)/p) with p = p(e and o) / p(o), the probability of e
  given that o fired. Pass 2 is exact matching on the joint graph with those weights (`decode_scaled`, the routine
  that re-weights edges for heralds). Weights are only lowered, never raised, and the edge masks are not changed.
  Which of the edges that o names are lowered, and how far, is decided by three rules (`CorrelatedOptions`), added
  after the study below was run: the edges named by one o are alternatives, and with all of them lowered as above some
  single faults were decoded wrongly at d = 3 (`correlated-union-find.md`). `CorrelatedOptions::unfiltered()`, on the
  command line `qpuforge surgery --decoder correlated --hints unfiltered`, gives the earlier behaviour, which is what
  `surgery_study` runs and what the Results below describe.
- **Correlated union-find** (`CorrelatedUF`, the same setup). The same two passes with union-find in the second as well:
  the lowered weights become the edge lengths of that call (`decode_scaled` with `DecodeMethod::UnionFind`), each
  edge once with its smallest factor. No shortest paths or matching are left, so both passes are the algorithm of the
  real-time candidate (`union-find-decoder.md`).
  Both two-pass decoders now apply the rules by default; `--hints unfiltered` gives the one described here.

**Mechanisms that flip more than two decoded detectors** (hyperedges) are handled as before in every decoder: they are
left out of the graph and their total probability is reported (`hyperedge_p`). The correlated decoders do use
mechanisms that flip up to two detectors of each type, which the single-type graphs see only as two unrelated edges.

**Fault distance.** `surgery_fault_distance(faults, n_det, k)` is the smallest number of single-fault mechanisms of
the noise model that together flip observable k and no decoded detector. In the decoders' graph (detectors and one
boundary vertex, each mechanism its own edge, so that parallel edges with different masks stay apart) such a set is a
cycle with odd observable parity. The distance is the length of the shortest one, found by a breadth-first search over
(vertex, parity) from every vertex, and the function returns the mechanisms of one shortest cycle. Hyperedges are left
out and counted, as in every graph; with the qubits that join at a merge prepared just in time the study has none. An
observable that is not one of the mask's eight bits, and a mechanism that names a detector twice or one that does not
exist, are refused. A uniform-weight decoding test shows only that single faults are corrected; this gives the distance
itself.

## Monte Carlo

`run_surgery_decoders` samples the frame program with the same per-shot function as `run_memory_frame`
(`frame_detail::sample_shot` in `qec.hpp`; the surgery runner uses neither heralds nor impacts) and keeps its determinism contract (docs/design/deterministic-mc.md): each shot reseeds from
`frame_shot_seed(seed, shot)`, shots are grouped in blocks of `kFrameBlock`, and block tallies are added in block order.
The result depends only on the setup, the shot count and the seed. For a single-patch schedule it reproduces
`run_memory_frame` shot for shot (tested), so a change to the shared sampler changes both runners together.

`run_surgery_decoders` decodes every shot with each decoder in a list, so decoders are compared on the same syndromes.
For each it returns the error of every observable, the shots with any observable wrong, against the first decoder of
the list the shots whose prediction differs, the shots it fixes and the shots it breaks, and against every decoder of
the list the shots whose prediction differs (`differ_with`). It also returns the mean decode time per shot, which is
wall time and the only field that is not reproducible. `run_surgery_frame(M, shots,
seed, decoder)` is the same run with one decoder; its default is separate matching.

`run_surgery_uf_profile` decodes the shots of `run_surgery_decoders` again, with the operation counters of
`unionfind.hpp` on, for joint union-find and correlated union-find. It turns the counts into clock cycles with the two
hardware models of `streaming-union-find-fpga.md` (`UFCostModel`: serial block RAM, and parallel cluster growth, both at
250 MHz):

- Each shot is one window, decoded after its last round (the final data readout).
- A pass without defects costs the model's `empty` cycle.
- The re-weighting between the passes costs one cycle per correlation-table entry applied (one write of an edge
  length).
- Other costs (0 to 1,000,000 cycles) and clocks (above 0, up to 10^6 MHz) can be given.

The result holds histograms of the cycles per shot. With an idle decoder these are the reaction time of
`parallel-window-union-find.md`: from the arrival of the last round until the corrections are known. It also holds the
decision time of the final round when the shots of a block of `kFrameBlock` follow each other, one operation's duration
apart, with the decoder starting idle at each block. The counts and cycles are integers, and the stream of each block
runs in order on one thread from an idle decoder (its latencies rounded to whole cycles), so the result does not depend
on the thread count. It is a model of a design, not a measurement of one.

## Chips

`surgery_chip(lattice, preset)` lays out the lattice as `generate()` lays out a surface-code chip (frequency plan by
site colour, 45° placement, couplers in CZ order) and applies the physics of `alpha1_v11` or `beta1`. Both use Beta-1's
readout plan (at most 9 resonators per feedline): Alpha-1's three feedlines do not scale to 169 qubits. For one d = 3
patch with `beta1` the chip equals `beta1(3)` qubit for qubit (tested).

Strip qubits get their frequencies from the same colouring by site, so a lattice with strips uses the same eight
design frequencies and the same sixteen (measure, data) frequency pairs as one patch, and the CZ calibrations of
`results/cz_cache.json` cover it. The study's chip account (section 6, see Results) counts qubits, couplers, feedlines
and control lines for two and three patches with and without strips at d = 3 and 5, runs the collision rules on each
lattice and the fabrication Monte Carlo on each d = 5 lattice. It is an account of the lattice only: there is no
placement of control lines, no cell layout and no mask for these chips.

## Verification

- `check_surgery_noiseless` runs the logical circuit on a stabiliser tableau (Aaronson–Gottesman) with random
  measurement outcomes: no detector of either type fires, every observable takes its expected value and every bit marked
  deterministic is deterministic with that value. The tests cover ZZ and XX on |00⟩ |01⟩ |10⟩ |11⟩ |++⟩ |+−⟩ |−+⟩ |−−⟩
  at d = 3 and 5, and the CNOT on the Z- and X-basis inputs at d = 3 and 5 and on Bell-pair inputs at d = 3, each
  with its own seed; at d = 3 also with the merge starting in the first round (`pre = 0`). Two negative controls (an
  X_A X_B observable without the split's gap qubit, and an inserted X error) must be caught.
- Process check with reference qubits (`surgery_cnot_reference`): two extra qubits start in Bell pairs with C and T
  (a controlled logical X, or a controlled logical Z followed by H on the reference), so every patch logical is random.
  After the CNOT, Z_RC Z_C, Z_RT Z_C Z_T, X_RC X_C X_T and X_RT X_T must all be +1, with the corrected output logicals,
  for Z- and X-basis patches at d = 3 and 5. This sees frame-assembly errors that fixed logical inputs hide: adding
  the control's round-0 faces of the readout type to its corrected logical is caught.
- A single patch through the surgery engine gives the same logical errors and detection rate as
  `memory_experiment`/`run_memory_frame` in both bases, after every prefix of 1 to 120 shots (so shot by shot) and over
  6000 shots, with plain noise and with leakage on (CZ leakage, a plain or a leakage-removing reset, DQLR).
- The d = 3 detector error models of ZZ, XX and the CNOT have no undetectable logical faults, and `prepare_surgery`
  refuses an observable that a single fault can flip without a decoded detector (a mis-typed observable). Distance
  check with uniform edge weights, built from every mechanism (parallel edges keep the observable flag with the larger
  probability) and decoding every mechanism, hyperedges included: on the Beta-1 chip every single fault is corrected,
  and the d = 3 models have no hyperedge. With the joining qubits prepared as soon as possible, a few coherent-ZZ
  twirl terms were not corrected: 2 for the ZZ measurement's Z-type decoders (total p 6.7e-8), 3 for the CNOT's
  Z-type decoders (2.1e-7, one of them a hyperedge) and 1 for its X-type decoders (3.3e-8): a seam measure qubit could
  start the next round while a neighbouring gap qubit was still in the CZ steps of the previous one, so that a twirled
  conditional phase between them straddled two rounds and acted as a weight-2 error. The test still allows twirl
  terms, and only those, and bounds their total probability.
- The noiseless frame run of a ZZ measurement has no defects and no errors.
- Joint decoding (`surgery_joint` test group). A matching decoder built from a hand-made edge list returns the XOR of
  the masks along the matching, with matching and with union-find; on a hand-made graph where the two disagree,
  matching returns 0 and union-find 4, so a test can tell which one ran. `build_correlations` on a hand-made list of
  five mechanisms finds the two expected (other-type edge, joint edge) pairs with their factors log((1 − c)/c) / w0.
  For the d = 3 ZZ measurement and CNOT in both bases, the joint model has the same detector pairs as each
  per-observable model, each edge's probability is that of the pair's two classes combined, and the observable mask of
  every fault equals the one the per-observable fault enumeration gives. With uniform weights the joint decoder
  corrects every single fault. On 10,000 shots, `run_surgery_decoders` reproduces `run_surgery_frame` for the separate
  and the joint decoder, and its tallies (errors per observable, any wrong, differing, fixed and broken shots, and the
  differences between every pair of decoders) equal a shot-by-shot recount from the decoders' own predictions. Joint
  matching agrees with separate matching in every shot and joint union-find with separate union-find; union-find and
  matching differ in some shots, and so do the correlated decoder and joint matching, and the correlated union-find
  decoder and both joint union-find and correlated matching. Union-find stays within 1.3× of matching, and the
  correlated decoder fixes more shots than it breaks. In these four setups the two-pass decoders, with the default
  hint rules, decode every single fault that the one-pass decoder of the same kind decodes. Without noise every
  decoder is silent. The tests of the two-pass decoders themselves are listed in `correlated-union-find.md`.
- Routing strips (`surgery_routing` test group). Qubit and face counts of the strip at d = 3 and 5 for strips of 1, 3
  and 5, and one closing detector per strip face of the other type. A strip length that is even, below 1 or above 999
  is refused. A strip of length 1 gives the adjacent-patch circuit: a digest of the circuits, detectors and observables
  of 94 adjacent-patch experiments (ZZ and XX on every input at d = 3 and 5, the CNOT on every input, Bell-pair inputs,
  merges from the first round, the reference-qubit CNOT, one-patch memory) is frozen at its value before routing was
  added. The tableau check passes for ZZ and XX on the eight inputs (strips 3 and 5 at d = 3, strip 3 at d = 5; at
  d = 3 with a strip of 3 also merging from the first round), for the CNOT on Z- and X-basis inputs, on Bell-pair
  inputs (d = 3) and with reference qubits. Negative controls: dropping any strip qubit from X_A X_B, and an X error
  in the middle of the strip, are caught; with the strip's closing detectors removed, `prepare_surgery` refuses
  X_A X_B. The d = 3 detector error models with strips of 3 have no undetectable logical faults and no hyperedge,
  and uniform-weight decoding corrects every single fault, separate and joint (with the joining qubits prepared as
  soon as possible it left up to 4 coherent-ZZ twirl terms, total p 2.4e-7, for the CNOT's Z-type detectors). A strip
  of 5 raises the error of the ZZ outcome at d = 3 by more than 1.5×, at the same number of rounds.
- Just-in-time preparation (`surgery_routing`). 7 qubits join at the ZZ merge of two d = 3 patches, 14 in the CNOT (7
  at each merge), none when the merge starts in the first round. The as-soon-as-possible re-run with no release
  reproduces `compile()`'s schedule bit for bit. With the releases, for the ZZ measurement, the CNOT and a CNOT with two
  separate rounds: nothing starts earlier, every duration is kept, no op before the first release moves, and no joining
  qubit is prepared before the rest of its region has finished (counted again in the test from the compiled schedule),
  where as soon as possible they were ready 0.69 µs (ZZ), 2.67 µs (CNOT) and 3.32 µs ahead. The program is at most 2 %
  longer, and a hook that only measures changes nothing. `compile()` refuses eight hooks that break the retime contract
  (a removed op, a time that is not finite, a changed classical bit, angle or qubit, an op moved earlier, a changed
  duration, an overlap). On 100,000 shots of the d = 3 CNOT on |00⟩ through strips of 3 (Beta-1 chip, joint matching),
  Z_T is wrong in 5.80 % ± 0.07 of runs just in time against 6.44 % ± 0.08 as soon as possible.
- Chip account (`surgery_routing`): two adjacent d = 5 patches on Beta-1 physics have 109 qubits (55 data), 188
  couplers, 13 feedlines and 432 lines, 8 design frequencies and 16 CZ frequency pairs, and no collision.
- Correlated union-find and its cost profile (`surgery_joint`). In the shot-by-shot recount the decoder is called
  directly on the joint graph's union-find decoder, with the lowered weights merged there (each edge once, its smallest
  factor below 1); every tally of `run_surgery_decoders` matches. For the d = 3 ZZ measurement and CNOT in both bases it
  is wrong less often than joint union-find on the same 10,000 shots and differs from both joint union-find and
  correlated matching in some shots. `run_surgery_uf_profile` (unfiltered hints) on the same shots has as many shots wrong as the two
  union-find decoders of `run_surgery_decoders`, every histogram counts every shot once, and the correlated decoder
  costs more cycles than joint union-find on average. A second shot-by-shot recount, outside the profile, gives every
  cycle and stream histogram of both cost models, with a re-weighting charge of 3 cycles an entry (so that the charge
  shows), and in every shot its counted decodes predict what those decoders predict; the serial decoder falls behind
  on some shots, so the stream's queue is exercised.
  Without noise every pass costs the model's one `empty` cycle, nothing is re-weighted and the stream equals the
  cycles. Without the correlation tables the decoder and the profile refuse to run, and the profile refuses costs,
  clocks and a shot count outside their ranges (eleven cases; the ends of the ranges run).
- Fault distance (`surgery_joint`, `surgery_bends`). On hand-made graphs: a three-edge cycle through the boundary
  gives 3 and its three mechanisms; a parallel edge without the observable gives 2; a mechanism that flips the
  observable and no detector gives 1; no odd cycle gives −1; a hyperedge is left out and counted; an odd triangle away
  from the boundary gives 3, and a pentagon not connected to it 5 (2 with a parallel edge of the other parity). Twelve
  bad arguments are refused: a detector index out of range wherever it stands, a detector named twice, an observable
  bit outside 0 to 7, a number of detectors that is negative or overflows. On the Beta-1 chip every observable of the
  d = 3 ZZ measurement and CNOT, in both bases, has distance 3, and each path returned in the route cases is that many
  mechanisms that flip no decoded detector and the observable.
- Routes with bends (`surgery_bends`, 42 checks).
  - The faces of 432 rectangles (origins 0 to 3 and 0 to 2, sizes 1 to 6) equal those of the rule of PR #21, written
    out in the test. The straight XX region written as a union of A, strip and B has the faces of the rectangle.
  - Refused, each with its reason: a pinch; a convex corner between two Z boundaries with a Z face (notched, it is
    accepted, with the weight-3 Z face at the notch); a concave corner between a Z and an X boundary; a type change
    along a straight edge. For the whole region: two patches with nothing between them (or with a piece of route that
    touches neither); a ring with a hole; a ZZ route on the sides of two stacked patches; an XX route below a patch; a
    route past a patch, one that ends nowhere and one that ends inside a patch; boundaries of the wrong type; a size
    below 1 or above 2048 and origins near the largest int (of a region, a route rectangle and a patch); two patches on
    the same data; a part of a patch on its own with a Z edge at its bottom. A straight strip over a third patch is
    accepted. A cell of a patch cannot be notched.
  - In every accepted region of the sweep above (47,250 regions, 132 accepted) the faces commute, the region encodes
    one logical qubit, and the product of its new faces of the merge's type is Z_A Z_B (X_A X_B) up to the patches' own
    faces.
  - Schedules of one's own: two buses in consecutive phases, the second over the first's cells (ZZ and XX, both input
    bases), fire no detector without noise, and their three new faces of the other type get their first detector in
    the second round; with the patches apart in between they get it in the first. `build_surgery` refuses a phase
    whose region was not given to the lattice and has a face with no measure qubit, one that breaks the rules above,
    and two merges that share a data qubit.
  - Route data that go straight into another merge are refused, in both orders: a block of route cells and then a
    strip over one of its columns; ZZ and then XX across it; ZZ of A and B and then of C and B over the same cells; ZZ
    of A and B through a strip and then through a loop that crosses it 2 deep; A alone, grown into its gap, and then a
    bus over the same cells. With the patches apart in between each is built and fires nothing. By the GF(2) algebra of
    the faces the last two lose X_A X_B, and buses 3 and 5 deep in a row keep the product.
  - Flipped inputs of patches that are merged from the start through a route narrower than their side are refused where
    the flip ends at a face without route data (ZZ on |01⟩ and XX on |−+⟩), and so are a missing flip, one that is
    neither 0 nor 1 and a basis that is neither Z nor X. A patch that ends before the last phase is
    read out in its final basis (all four combinations with the basis of its preparation): its four faces of that type
    close with the outcomes and none of the other type, and its logical has the prepared value where the two agree.
  - For the S (ZZ and XX) and the U (ZZ and XX) at d = 3 and 5, including a bus 9 deep: X and Z faces commute, the
    merged region encodes one logical qubit (GF(2) rank), every data qubit is in a face of each type, the product of
    the new faces of the merge's type equals the two seam logicals as an operator, and the number of notches is the
    expected one (0, 2, 1, 1).
  - Tableau check: 104 experiments. At d = 3, every input of ZZ and XX through an S (band 3, shift 4; band 5, shift 2)
    and a U (bus 3 between adjacent-column patches; bus 4 between patches 3 apart), and through the first S and U
    merging from the first round; at d = 5, two inputs per shape. m_ZZ on |01⟩ through an S is 1 and X_A X_B on |+−⟩
    through a U is 1. Dropping any route qubit from X_A X_B through an S or a U is caught.
  - Hook-aware orders change only faces of the merge's type in a route (in the S band 3 deep at d = 3, none in the U
    bus 3 deep), keep each face's first and last CZ (NW, SE), change nothing in a straight region, keep the classical
    record (`surgery_patch_orders`), and the circuits pass the tableau check with and without them. For 36 routes (at
    d = 3 the U 3 to 7 deep and the S 3, 5 and 7 deep shifted 2, 4 and 6; at d = 5 the U 6 and 9 deep, the S 5 deep
    shifted 6 and 9 deep shifted 2; ZZ and XX) the orders used have the largest hook-model distance over every subset
    of the free chains, never below the patches' orders, and above them in 8 routes, one a U (XX, d = 5, a bus 6
    deep). The exhaustive search finds no valid hook-turning order for the U bus and one for the S band (d = 3).
  - Fault distance on the Beta-1 chip at d = 3: straight strip 3 for every observable; S with hook-aware orders 3
    (|00⟩: m_ZZ, Z_A, Z_B; |++⟩: X_A X_B; XX on |00⟩: Z_A Z_B); S with the patches' orders 2 for X_A X_B; U, bus 3 deep,
    2 and bus 5 deep 3, for ZZ and XX. For each conserved product the hook model gives the same number.
  - Shift and bus arguments that cannot be built are refused (odd or negative shift, a bent route through a band 1 deep,
    a bus 2 deep, an even distance between the patches, a shift or bus on the CNOT, both at once, sizes above the
    limits), and so is a code distance that is even or above 2047. Straight strips 3 and 5 deep (shift 0) give the
    circuits of `main` before routes with bends, bit for bit: a frozen digest of 112 circuits (ZZ and XX on every
    input, the CNOT on every input and the reference CNOT; d = 3 and 5). The by-name call builds the same bent route as
    `surgery_parity`.
- The thread-count determinism digest covers every decoder on the same shots and their pairwise differences, the
  two-pass decoders' options and fault sweeps, both union-find cost profiles (every histogram, value by value), a
  routed XX measurement, a ZZ measurement through a bus,
  and the setups (fault count, ops delayed just in time, the as-soon-as-possible margin, the compiled length and the
  joint graph).
- Command line (CTest): `qpuforge surgery --decoder` with each decoder (now with `correlated-uf`) and with `all`
  decodes shots and prints every decoder it ran; inputs it cannot run (`--input 0`, `--input 0+`, a CNOT on |++⟩ read
  out in Z) are usage errors (exit 1). `--shift 4 --gap 3` (ZZ) and `--bus 3` (XX on |00⟩) pass the tableau check;
  an odd shift, a bus 2 deep, a shift with a bus, either on the CNOT, and a bent route through a band 1 deep are usage
  errors.

## Results

From `results/surgery_study.txt` (CZ model v4; 100,000 shots per point; one separate round, d rounds per merge, one round after the
split, the qubits that join at a merge prepared just in time; ± is the 1σ Monte Carlo error). Logical error per
operation:

| Operation | Observable | Alpha-1 v1.1, d = 3 | d = 5 | Beta-1, d = 3 | d = 5 |
|---|---|---|---|---|---|
| ZZ on \|00⟩ | m_ZZ | 2.16 % ± 0.05 | 0.68 % ± 0.03 | 0.72 % ± 0.03 | 0.15 % ± 0.01 |
| | any observable wrong | 3.87 % | 1.32 % | 1.21 % | 0.27 % |
| XX on \|++⟩ | m_XX | 2.12 % ± 0.05 | 0.75 % ± 0.03 | 0.74 % ± 0.03 | 0.18 % ± 0.01 |
| | any observable wrong | 3.82 % | 1.36 % | 1.25 % | 0.28 % |
| CNOT on \|00⟩ (Z readout) | Z_C / Z_T | 2.50 % / 7.12 % | 1.15 % / 3.51 % | 0.66 % / 2.05 % | 0.16 % / 0.50 % |
| | any observable wrong | 8.89 % | 4.43 % | 2.54 % | 0.62 % |
| CNOT on \|++⟩ (X readout) | X_C / X_T | 7.54 % / 2.45 % | 4.07 % / 1.24 % | 2.26 % / 0.68 % | 0.59 % / 0.15 % |
| | any observable wrong | 8.36 % | 4.34 % | 2.50 % | 0.63 % |

- Going from d = 3 to d = 5 lowers every error: by 1.9–3.2× with Alpha-1 v1.1 physics and by 3.9–5.0× with Beta-1
  physics.
- In the CNOT, the observable that carries the corrections (Z_T in the Z basis, X_C in the X basis) fails 2.8–4.0 times
  as often as the other: it collects the merge outcome, the ancilla's readout and a split byproduct, each
  of which is decoded through the merged region and its time boundaries.
- The CNOT takes 2d + 2 rounds (6.03 µs at d = 3, 9.14 µs at d = 5 on Beta-1) and 169 qubits at d = 5.
- The 52 noiseless tableau checks in the study (d = 3 and 5) all pass.

### Decoders on the same shots

Section 4 of the study decodes the shots of the table above again with every decoder but the correlated union-find
one, which `results/correlated_uf_study.txt` measures on the same shots. The correlated matching decoder runs with
unfiltered hints here. Any observable wrong, and the mean decode time per shot on one thread (wall time, indicative
only; when this study ran, each shot was decoded by every decoder in turn, so a decoder's time depends on those before
it in the list. `run_surgery_decoders` now times each over blocks of shots on its own):

| Operation (d = 5) | Separate matching | Joint matching | Joint union-find | Correlated matching | Correlated union-find |
|---|---|---|---|---|---|
| Alpha-1 v1.1, ZZ on \|00⟩ | 1.32 % (32 µs) | 1.32 % (9 µs) | 1.47 % (8 µs) | 0.93 % (112 µs) | 1.00 % (16 µs) |
| Alpha-1 v1.1, CNOT on \|00⟩ | 4.43 % (119 µs) | 4.43 % (52 µs) | 4.77 % (28 µs) | 2.59 % (691 µs) | 2.80 % (61 µs) |
| Beta-1, ZZ on \|00⟩ | 0.27 % (16 µs) | 0.27 % (5 µs) | 0.29 % (5 µs) | 0.20 % (44 µs) | 0.21 % (9 µs) |
| Beta-1, XX on \|++⟩ | 0.28 % (16 µs) | 0.28 % (5 µs) | 0.30 % (5 µs) | 0.15 % (45 µs) | 0.17 % (9 µs) |
| Beta-1, CNOT on \|00⟩ | 0.62 % (50 µs) | 0.62 % (22 µs) | 0.66 % (18 µs) | 0.40 % (251 µs) | 0.41 % (32 µs) |
| Beta-1, CNOT on \|++⟩ | 0.63 % (48 µs) | 0.63 % (21 µs) | 0.69 % (19 µs) | 0.37 % (249 µs) | 0.39 % (32 µs) |

- **Joint matching gives the same prediction as the separate decoders in every one of the 1,600,000 shots** (16
  points, both chips, d = 3 and 5). The reason is in the model: no edge of these 16 joint graphs has mechanisms with
  different observable masks (with the joining qubits prepared as soon as possible, one or two edges at d = 3 had, with
  a total probability below 1e-7). The disagreement on ties that the PR #21 note expected does not occur at these
  sizes. What joint decoding buys here is consistency by construction and time: one matching instead of two or three,
  2.1–3.5× less decode time as timed here, and 1.4–2.3× with each decoder timed on its own
  (`results/correlated_uf_study.txt`, the same shots).
- Joint and separate union-find also agree shot for shot. Union-find gets some observable wrong 1.01–1.12 times as
  often as matching.
- **Correlated matching lowers "any observable wrong" to 0.54–0.86 of joint matching**: 0.79–0.86 at d = 3 and
  0.54–0.74 at d = 5. With Beta-1 physics at d = 5 a CNOT on |00⟩ goes from 0.62 % to 0.40 % (341 shots fixed, 120
  broken, of 100,000). The gain grows with distance, as expected when the decoder uses more of the information.
- **Its cost: 7–15 times the decode time of joint matching** (d = 5 CNOT with Beta-1 physics: 251 µs per shot against
  21.8 µs; with Alpha-1 v1.1 physics 691 µs against 52 µs). The second pass rebuilds shortest paths over the defects and
  the ends of every re-weighted edge for each shot. As it stands it is an offline reference, not a real-time
  candidate: a 12-round CNOT lasts 9 µs.
- **Correlated union-find keeps most of that gain with no matching at all.** It gets some observable wrong 0.56–0.86
  times as often as joint union-find, and 1.02–1.09 times as often as correlated matching (d = 5 CNOT on |00⟩ with
  Beta-1 physics: 0.41 %, against 0.66 % for joint union-find and 0.40 % for correlated matching). In software it
  takes 1.7–2.2 times the time of joint union-find and is 1.9–11.8 times faster than correlated matching (Beta-1,
  d = 5 CNOT: 32 µs against 251 µs). What it would cost in hardware is in the next subsection.

### Union-find decoders on a hardware cost model

Section 4b decodes the shots of section 2 again with joint union-find and correlated union-find, with the operation
counters on (`run_surgery_uf_profile`), and turns the counts into cycles at 250 MHz with the two models of
`streaming-union-find-fpga.md`: serial (block RAM, one operation at a time) and parallel growth (one cell per vertex
and edge). Each shot is one window, decoded after its last round; its cycles are the reaction time of
`parallel-window-union-find.md` (from the arrival of the final data readout until the corrections are known, with an
idle decoder). The stream is the decision time of the final round when the shots of a block of 1024 follow each other,
one operation per duration. Correlated union-find at d = 5, in cycles:

| d = 5 | Rounds | Operation | Parallel growth: mean / p99.9 / max | Serial: mean / p99.9 / max | Serial, stream mean | Table entries per shot |
|---|---|---|---|---|---|---|
| Alpha-1 v1.1, ZZ on \|00⟩ | 7 | 1701 | 184 / 507 / 789 | 2632 / 16,294 / 40,252 | 476,680 | 34.4 |
| Alpha-1 v1.1, CNOT on \|00⟩ | 12 | 2885 | 430 / 894 / 1211 | 10,877 / 38,107 / 84,796 | 4,089,830 | 78.8 |
| Beta-1, ZZ on \|00⟩ | 7 | 1351 | 114 / 385 / 621 | 1165 / 9485 / 41,344 | 3749 | 21.0 |
| Beta-1, XX on \|++⟩ | 7 | 1347 | 115 / 384 / 620 | 1170 / 9672 / 27,578 | 3844 | 21.1 |
| Beta-1, CNOT on \|00⟩ | 12 | 2285 | 256 / 647 / 1164 | 4028 / 21,160 / 72,705 | 893,990 | 48.0 |
| Beta-1, CNOT on \|++⟩ | 12 | 2285 | 256 / 633 / 1017 | 3998 / 20,039 / 62,467 | 874,769 | 48.5 |

- **On the parallel-growth model correlated union-find keeps up with room to spare.** Every shot of every point
  (d = 3 and 5, both chips, 1,600,000 shots) is decoded within 1211 cycles (4.84 µs), and the mean is at most 0.15 of
  the operation's duration. A d = 5 CNOT with Beta-1 physics (12 rounds, 9.14 µs) takes 256 cycles (1.02 µs) on
  average and 1164 (4.66 µs) at most. The stream adds nothing: the decoder is idle again before the next operation.
- It costs 2.0–2.5 times the cycles of joint union-find on that model (Beta-1, d = 5 CNOT: 256 against 108): two
  passes, and the re-weighting, 21–80 correlation-table entries per shot at d = 5 (one cycle each).
- **On the serial model it does not keep up at d = 5, except for the Beta-1 ZZ and XX.** Its mean is 0.18–3.77 of
  the operation's duration over the 16 points, above 1 for every Alpha-1 v1.1 point at d = 5 and for the Beta-1 CNOT
  at d = 5 (4028 cycles against 2285).
  In a stream the queue then grows through the block (mean decision time 894,000 cycles, 3.6 ms, for the Beta-1
  CNOT). The Beta-1 ZZ and XX at d = 5 keep up on average (1165 against 1351 cycles), but their tail makes the stream
  mean about three times the cycle mean (3749 and 3844 cycles).
- The whole operation is decoded at once after its last round. A windowed decoder that starts while the rounds
  arrive has less left to do at the end; `windowed-surgery-decoding.md` has that for joint union-find, on the same two
  models. The two passes of correlated union-find are not windowed. It is a model of a design: the counts are
  those of the software decoder, the cycle costs are the two models' stated assumptions, and nothing was synthesised.

### Routing strips

Section 5 of the study, Beta-1 physics, joint matching, 100,000 shots per point (strip 1 is the adjacent-patch row of
the first table). ZZ on |++⟩ and XX on |00⟩ decode the logical that crosses the strip: X_A X_B through a ZZ merge and
Z_A Z_B through an XX merge, each of which includes every strip qubit of its column or row at the split. Logical error
per operation, and the footprint:

| d | Operation | Observable | Strip 1 | Strip 3 | Strip 5 | Strip 7 |
|---|---|---|---|---|---|---|
| 3 | ZZ on \|00⟩ | m_ZZ | 0.72 % | 1.11 % | 1.56 % | 1.89 % |
| | | any observable wrong | 1.21 % | 1.65 % | 2.11 % | 2.40 % |
| | | qubits | 41 | 53 | 65 | 77 |
| 3 | ZZ on \|++⟩ | X_A X_B (crosses the strip) | 1.34 % | 1.68 % | 1.92 % | 2.18 % |
| 3 | XX on \|00⟩ | Z_A Z_B (crosses the strip) | 1.34 % | 1.66 % | 1.95 % | 2.25 % |
| 3 | CNOT on \|00⟩ | Z_C / Z_T | 0.66 % / 2.05 % | 0.65 % / 2.79 % | 0.66 % / 3.47 % | 0.68 % / 4.20 % |
| | | any observable wrong | 2.54 % | 3.27 % | 3.94 % | 4.70 % |
| | | qubits | 65 | 89 | 113 | 137 |
| 5 | ZZ on \|00⟩ | m_ZZ | 0.15 % ± 0.01 | 0.22 % ± 0.01 | 0.32 % ± 0.02 | 0.42 % ± 0.02 |
| | | any observable wrong | 0.27 % | 0.34 % | 0.45 % | 0.54 % |
| | | qubits | 109 | 129 | 149 | 169 |
| 5 | XX on \|++⟩ | m_XX | 0.18 % ± 0.01 | 0.25 % ± 0.02 | 0.34 % ± 0.02 | 0.39 % ± 0.02 |
| | | any observable wrong | 0.28 % | 0.36 % | 0.45 % | 0.50 % |
| 5 | ZZ on \|++⟩ | X_A X_B (crosses the strip) | 0.32 % ± 0.02 | 0.36 % ± 0.02 | 0.43 % ± 0.02 | 0.52 % ± 0.02 |
| 5 | XX on \|00⟩ | Z_A Z_B (crosses the strip) | 0.35 % ± 0.02 | 0.33 % ± 0.02 | 0.44 % ± 0.02 | 0.50 % ± 0.02 |
| 5 | CNOT on \|00⟩ | Z_C / Z_T | 0.16 % / 0.50 % | 0.18 % / 0.63 % | 0.17 % / 0.80 % | 0.18 % / 0.94 % |
| | | any observable wrong | 0.62 % | 0.79 % | 0.94 % | 1.09 % |
| | | any wrong, correlated matching | 0.40 % | 0.49 % | 0.57 % | 0.62 % |
| | | qubits | 169 | 209 | 249 | 289 |
| 5 | CNOT on \|++⟩ | X_C / X_T | 0.59 % / 0.15 % | 0.74 % / 0.15 % | 0.86 % / 0.14 % | 1.08 % / 0.17 % |
| | | any observable wrong | 0.63 % | 0.77 % | 0.90 % | 1.11 % |

- **The strip costs error in the merge outcome and in the logical that crosses it, about linearly in its length.** At
  d = 5 the ZZ outcome goes from 0.15 % to 0.42 % between strips of 1 and 7, about 0.045 % per strip row: it is the
  product of all seam faces of the first merged round, so each strip row adds faces whose measurement error can flip
  it, while the d merged rounds that protect it stay the same. The logical that crosses the strip carries the strip's
  data through every merged round, and pays for each row too: X_A X_B goes from 0.32 % to 0.52 % (ZZ on |++⟩) and
  Z_A Z_B from 0.35 % to 0.50 % (XX on |00⟩) at d = 5, and from 1.34 % to 2.18 % and 2.25 % at d = 3. The patch
  logicals that stay outside it (Z_A, Z_B, X_A, X_B, and Z_C or X_T in the CNOT) do not change with the strip beyond
  the Monte Carlo error: the largest difference from adjacent patches is 2.5 standard errors of the difference, among 36,
  with no trend in the length.
- Any observable wrong rises by 1.22–1.37× for a strip of 3 and 1.76–2.02× for a strip of 7 for the four operations of
  the first table, at d = 3 and at d = 5; the crossing logicals rise less, by 0.96–1.25× and 1.43–1.68×. Going from
  d = 3 to d = 5 lowers the error by about the same factor at every strip length (CNOT on |00⟩: 4.1× adjacent, 4.3×
  with strips of 7).
- **Time: none in rounds.** The operations take the same number of rounds whatever the strip (5 and 7 rounds for a
  parity measurement at d = 3 and 5, 8 and 12 for the CNOT), and the same duration within 1.5 % (d = 3 CNOT: 6.03 µs
  adjacent, 6.09 µs with strips of 7; d = 5 CNOT: 9.14 µs and 9.18 µs). The small differences come from the schedule,
  where a long strip can set the pace of the merged rounds (see Schedules), and from the readout plan.
- **Footprint:** 2d qubits per strip row. A d = 5 ZZ or XX measurement needs 109 qubits with adjacent patches and
  169 with a strip of 7; the three-patch CNOT needs 169 and 289.
- The 108 noiseless tableau checks with strips of 3, 5 and 7 (d = 3 and 5) all pass.
- The correlated decoder keeps its gain through strips: on every strip point it gets some observable wrong 0.47–0.74
  times as often as joint matching at d = 5 and 0.78–0.86 times at d = 3, as on adjacent patches (d = 5 CNOT on |00⟩
  with strips of 7: 1.09 % to 0.62 %).

### Merged rounds through a strip

Section 5c runs the ZZ measurement through a strip of 5 with d, d + 2 and d + 4 merged rounds (Beta-1 physics, joint
matching, 100,000 shots per point; the d-round points are those of the table above):

| d | Merged rounds | Duration | m_ZZ (ZZ on \|00⟩) | any observable wrong (ZZ on \|00⟩) | X_A X_B (ZZ on \|++⟩) |
|---|---|---|---|---|---|
| 3 | 3 | 3.87 µs | 1.56 % | 2.11 % | 1.92 % |
| | 5 | 5.37 µs | 0.48 % | 1.03 % | 2.77 % |
| | 7 | 6.82 µs | 0.47 % | 1.03 % | 3.45 % |
| 5 | 5 | 5.44 µs | 0.32 % ± 0.02 | 0.45 % | 0.43 % ± 0.02 |
| | 7 | 6.95 µs | 0.11 % ± 0.01 | 0.22 % | 0.56 % ± 0.02 |
| | 9 | 8.41 µs | 0.09 % ± 0.01 | 0.19 % | 0.70 % ± 0.03 |

- **More merged rounds trade the merge outcome against the logical that crosses the strip.** The outcome is decided
  over more rounds of seam faces, so two more rounds lower its error 3× at d = 3 and d = 5, after which the patch
  logicals dominate "any observable wrong". The crossing logical is exposed for every merged round, and its error grows
  by about 0.4 % per extra round at d = 3 and 0.07 % at d = 5. Each round costs about 0.75 µs.

### Routes with bends

Section 5d of the study, Beta-1 physics, joint matching, 100,000 shots per point. The S moves B d + 1 across, with a
band d deep; the U puts the patches one column (ZZ) or one row (XX) apart and merges them through a bus d, d + 1 or
2d − 1 deep; the straight strips 3 and 5 long are the points of section 5b, and the strip 9 long at d = 5 is run only
here. The conserved product that crosses the route (X_A X_B for a ZZ on |++⟩, Z_A Z_B for an XX on |00⟩): circuit-level
fault distance, with the hook model's in brackets, and the logical error per operation (± 0.04–0.05 % at d = 3,
± 0.02–0.03 % at d = 5):

| d | Route | Qubits (ZZ / XX) | X_A X_B through a ZZ | Z_A Z_B through an XX |
|---|---|---|---|---|
| 3 | strip 3 | 53 | 3 (3): 1.68 % | 3 (3): 1.66 % |
| 3 | S, band 3 | 77 / 73 | 3 (3): 2.17 % | 3 (3): 1.89 % |
| 3 | S, band 3, the patches' orders | 77 / 73 | 2 (2): 2.66 % | 2 (2): 2.12 % |
| 3 | U, bus 3 | 75 | 2 (2): 2.50 % | 2 (2): 2.35 % |
| 3 | U, bus 4 | 89 | 2 (2): 1.95 % | 2 (2): 1.86 % |
| 3 | U, bus 5 | 103 | 3 (3): 1.78 % | 3 (3): 1.70 % |
| 3 | strip 5 | 65 | 3 (3): 1.92 % | 3 (3): 1.95 % |
| 5 | strip 5 | 149 | 5 (5): 0.43 % | 5 (5): 0.44 % |
| 5 | S, band 5 | 209 / 205 | 5 (5): 0.50 % | 5 (5): 0.47 % |
| 5 | S, band 5, the patches' orders | 209 / 205 | 3 (3): 0.66 % | 3 (3): 0.53 % |
| 5 | U, bus 5 | 207 | 3 (3): 0.62 % | 3 (3): 0.59 % |
| 5 | U, bus 6 | 229 | 3 (3): 0.48 % | 4 (4): 0.48 % |
| 5 | U, bus 6, the patches' orders | 229 | (the orders used) | 3 (3): 0.47 % |
| 5 | U, bus 9 | 295 | 5 (5): 0.39 % | 5 (5): 0.39 % |
| 5 | strip 9 | 189 | 5 (5): 0.54 % | 5 (5): 0.52 % |

- **The hook-aware orders give the S its full distance and lower its error.** With the patches' orders the conserved
  product through the S band d deep has fault distance 2 at d = 3 and 3 at d = 5; with the orders used, 3 and 5. Its
  error falls from 2.66 % to 2.17 % (ZZ, d = 3) and from 0.66 % to 0.50 % (ZZ, d = 5; XX 0.53 % to 0.47 %). The merge
  outcome and the patch logicals keep distance d either way (m_ZZ wrong in 0.60 % of measurements through the S at
  d = 5, both ways).
- **A U bus must be 2d − 1 deep for the full distance.** With the patches' orders its conserved product has fault
  distance (g + 1)/2 for a bus g deep (2 and 3 with buses 3 and 5 at d = 3; 3 and 5 with buses 5 and 9 at d = 5), and
  its error falls as the bus deepens (d = 5: 0.62 %, 0.48 % and 0.39 % for buses 5, 6 and 9). At d = 5 the bus 2d − 1
  deep gives the lowest error of the conserved product of any route here, 0.39 %, but less than 2 standard errors
  below the 0.43–0.44 % of a straight strip 5 long (and 4–5 below the 0.52–0.54 % of one 9 long); at d = 3 the
  straight strip 3 long (1.66–1.68 %) and the bus 5 deep (1.70–1.78 %) agree within 2 standard errors.
- **The one turned U (XX, d = 5, a bus 6 deep) has fault distance 4 instead of 3, and the same error**: 0.48 % ± 0.02
  with the orders used against 0.47 % ± 0.02 with the patches' orders. The higher distance does not show at this
  error rate; the ZZ U with a bus 6 deep keeps the patches' orders and has 0.48 % too.
- **The merge outcome pays for the route's area.** The product of the seam faces of the first merged round covers more
  faces, each of which can flip it, while the d merged rounds stay the same: at d = 5 the ZZ outcome is wrong in 0.32 %
  of measurements through a straight strip 5 long, 0.60 % through the S, 0.55 % through a U bus 5 deep and 0.99 %
  through a bus 9 deep (strip 9: 0.57 %). Every observable of a ZZ on |00⟩ keeps fault distance d on every route.
- The hook model's distance equals the circuit-level fault distance of the conserved product in every row. Over every
  subset of the free chains of 96 routes (d = 3 and 5, ZZ and XX; U every depth from 3 to 2d + 1, S every odd depth
  and every even shift from 2 to 2d; 3677 subsets) the orders used are the best; they raise the distance over the
  patches' orders in 29 routes (one of them a U, the XX bus 6 deep at d = 5), and turning every free chain would lower
  it in 14.
- Correlated union-find on the same shots is wrong less often than joint matching in every row (the S at d = 5, ZZ on
  |++⟩: 0.32 % against 0.50 %).
- The 64 tableau experiments of section 5d(a) (S and U at depth d and 2d − 1, d = 3 and 5, four inputs each) pass.
  Footprint at d = 5: the S needs 209 qubits, a U with a bus 5 deep 207 and with a bus 9 deep 295, against 149 and
  189 for straight strips 5 and 9 long.

### Chip account for two and three d = 5 patches

Section 6 of the study: `surgery_chip` with Beta-1 physics for each lattice. Lines are counted as in the design
reviews (one XY and one flux line per qubit, one flux line per coupler, two per feedline).

| Lattice (d = 5) | Qubits (data + measure) | Couplers | Feedlines | Lines |
|---|---|---|---|---|
| Beta-1, one patch (reference) | 49 (25 + 24) | 80 | 6 | 190 |
| Gamma-1, d = 7 memory (reference) | 97 (49 + 48) | 168 | 11 | 384 |
| 2 patches, adjacent (ZZ or XX) | 109 (55 + 54) | 188 | 13 | 432 |
| 2 patches, strip 3 | 129 (65 + 64) | 224 | 15 | 512 |
| 2 patches, strip 5 | 149 (75 + 74) | 260 | 17 | 592 |
| 2 patches, strip 7 | 169 (85 + 84) | 296 | 19 | 672 |
| 3 patches, CNOT, adjacent | 169 (85 + 84) | 296 | 19 | 672 |
| 3 patches, CNOT, strips 3 | 209 (105 + 104) | 368 | 24 | 834 |
| 3 patches, CNOT, strips 5 | 249 (125 + 124) | 440 | 28 | 994 |
| 3 patches, CNOT, strips 7 | 289 (145 + 144) | 512 | 33 | 1156 |
| 2 patches, ZZ through a U bus 5 deep | 207 (104 + 103) | 366 | 23 | 826 |
| 2 patches, XX through the strip and ZZ through a U bus 5 deep | 218 (109 + 109) | 394 | 25 | 880 |
| 2 patches, ZZ through an S band 5 deep | 209 (105 + 104) | 368 | 24 | 834 |

- **The 8-frequency plan fits.** Every lattice uses the same 8 design frequencies and the same 16 (measure, data)
  frequency pairs as Beta-1 and Gamma-1, so no new CZ calibration is needed; the collision rules flag no pair, and the
  largest idle ZZ after the CZ calibration is 4.5 kHz, as on Beta-1 (the couplers' typed residual is 5 kHz).
- Fabrication Monte Carlo on each of the fifteen two- and three-patch lattices (100 samples each, static collision
  rules): with 0.5 % junction spread (after trimming) 96–100 of 100 chips are collision-free (99 for two adjacent ZZ
  patches, 98 with a strip of 3, 99 for the three adjacent patches of the CNOT, 96 for the CNOT with strips of 7, for
  two XX patches with a strip of 7 and for the U bus), against the 80 % of the Gamma gate. At 2 % spread (as
  fabricated) 58–91 are: 91, 86 and 82 for the first three of those lattices, 75 and 78 for two patches with a strip
  of 7 (ZZ, XX), 66 for the CNOT with strips of 7, 75 for the U bus and for the S band, and 58 for the XX strip with
  the ZZ bus. With 100 samples the binomial standard error of a count is at most 5: 2 or less at 0.5 % spread, 3–5
  at 2 %.
- **The smallest "2 × d5 + routing" chip is larger than Gamma-1.** Two adjacent patches (one ZZ or one XX
  measurement, no CNOT) need 109 qubits and 432 lines, against 97 and 384 for Gamma-1. A CNOT needs the third patch:
  169 qubits and 672 lines at least. Wiring, already the open item for Gamma-1, is the constraint here too.
- This is a count on the lattice. No design file, cell layout or mask is made for these chips, and every lattice but
  one serves one operation: with straight strips a ZZ and an XX measurement between the same two patches need
  different lattices (stacked or side by side), or the L of the CNOT; side by side, with the straight strip between
  them and a U bus 5 deep below them, the same two patches have both on one lattice (218 qubits and 880 lines, against
  109 and 432 for two adjacent patches).

## Limitations

- The patches are placed on a fixed lattice per protocol (stacked for ZZ, side by side for XX, an L for the CNOT, and
  for a bent route an S or a U of two patches). Routes are as wide as the patches. The two strips of the CNOT are
  straight and have the same length; the CNOT has no bent route. There is no route around other patches, no route
  with more than two bends and no general router.
- A U bus of odd depth keeps the patches' CZ orders, and no 4-step CZ order turns the hooks of its bus between the
  patches (exhaustive search at d = 3, a bus 3 deep), so its conserved product has fault distance (g + 1)/2 for a bus
  g deep: the full distance needs a bus 2d − 1 deep. A schedule with more CZ steps per round, or a different order
  inside the patches during the merge, was not tried. The choice of orders rests on a model of the merged rounds with single data errors
  and hooks; the circuit-level fault distance agreed with it wherever both were computed, and the orders are checked by
  the tableau and in the Monte Carlo, not on hardware.
- The rules for bent regions are those that the protocol builders need. A region with more than two patches, a route
  along a patch's whole side and beyond in both directions, or a route of rectangles that overlap with different edge
  types is not covered by a test.
- Corrections are applied in post-processing; real-time feed-forward is not modelled. Section 4b gives, for one
  decoder unit on a cost model, the time after the last round until a whole operation's corrections are known (its
  reaction time); the operation is decoded there as one batch, not in windows (for those see
  `windowed-surgery-decoding.md`), and the time from that decision to a gate that uses it is not modelled.
- The merge runs for d rounds by default whatever the strip length, so the error of the merge outcome grows with the
  strip (see Results). More merged rounds protect the outcome but expose the logical that crosses the strip for longer
  (5c: at d = 5 through a strip of 5, 9 merged rounds lower the ZZ outcome's error from 0.32 % to 0.09 % and raise
  X_A X_B's from 0.43 % to 0.70 %). Which number of rounds is best depends on the logical the computation needs most;
  the study does not choose one.
- The joint decoder gives each edge one observable mask. Where mechanisms of one detector pair flip different
  observables it keeps the most likely class. No edge of the graphs of sections 4 and 5b has mixed masks (d = 3 and 5,
  every strip; with the joining qubits prepared as soon as possible at most 3 edges per graph did, with a probability
  below 1e-7). Each route of 5d whose conserved product has fault distance 2 (d = 3, ZZ on |++⟩ and XX on |00⟩: the S
  with the patches' orders and the U buses 3 and 4 deep) has at least one, since the two faults of a cycle of length 2
  flip the same detectors and different observables; the study does not count mixed edges in 5c and 5d.
- The correlated decoders' first pass is union-find, not matching; weights are lowered and never raised; the edge
  masks are not updated. Correlated matching is 7–15 times slower than joint matching (see Results). The cycle counts
  of correlated union-find are those of the software decoder under the two stated cost models: nothing was synthesised,
  and the re-weighting cost (one cycle per table entry) is an assumption.
- The correlated figures in Results are for unfiltered hints, with which some single faults are decoded wrongly at d = 3.
  `correlated-union-find.md` has the rules that mend that, and what they do not fix.
- Mechanisms that flip more than two decoded detectors stay out of every graph. With the joining qubits prepared just
  in time the study has none (`hyperedge_p` and `routing[].hyperedge_p` in its JSON are 0); prepared as soon as
  possible, the CNOT's coherent-ZZ twirls left a few in the Z-basis model, of total probability 1.2e-6 at d = 3 and
  2.4e-6 at d = 5 with adjacent patches and 4.3e-6 at d = 5 with strips.
- Rounds are scheduled as soon as possible, not in lockstep. With the joining qubits prepared ahead, a few coherent-ZZ
  twirl terms straddled two rounds (see Verification); just in time none remains at d = 3, but nothing keeps the
  rounds in step, and preparing just in time lengthens an operation where a strip used to run ahead (up to 4.4 %, see
  Schedules).
- The chip account counts qubits, couplers and lines and checks frequencies. It has no layout, no control-line routing
  and no mask.
- Every decoder here takes the whole operation at once. The same joint graph in sliding and parallel windows, the round
  after which each outcome is final, and the price of waiting for one are in `windowed-surgery-decoding.md`.
