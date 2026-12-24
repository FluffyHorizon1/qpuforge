# Top chip: the five requirements

Status: **approved by Finnian Bond on 24 December 2026.** This is the specification of the chip that is bonded above
the qubit chip. The control-line check models the gap (`layout.hpp`, `FluxGrid::gap_um`). It does not draw the openings.

Whoever makes and bonds the top chip gets these five requirements:

1. **Ground.** Open above qubits, couplers and buses, with a 40 µm margin, and above readout lines, with a 20 µm
   margin. Closed elsewhere, except for a hole round each control pad, and with one closed ground strip, 100 µm wide,
   per coupler.
2. **Gap.** The distance between the chips is 10 ± 2 µm.
3. **Alignment.** The chips are aligned to within ± 5 µm.
4. **Bumps.** Every bump joint is superconducting, and none is missing next to a flux line.
5. **Wiring.** Control signals come straight down onto their pads. They do not run along the face of the chip across
   an opening. A control wire that crosses an opening cuts the T1 of its own qubit to 0.05 times the design value
   (`docs/design/af17-1050-decisions.md`).

The constants in the library are `kTopChipGap_um` (10), `kTopChipGapTol_um` (2), `kTopChipAlign_um` (5),
`kTopChipOpen_um` (40), `kTopChipReadoutOpen_um` (20) and `kTopChipStrip_um` (100).

## What the check models

A cell file with `"two_chip": true` runs the control-line grid solves with both chips: a superconducting ground plane
parallel to the qubit film at `chip_gap_um` (10 µm when the file does not name another). The film's kernel is then

    K(|k|) = |k| (1 - exp(-2 |k| h))

with h the gap, which is the one-film kernel |k| with the image that cancels the normal field on the plane. The
corners of the tolerance are h = 8 µm and h = 12 µm; the same kernel is used at each. One film is `gap_um <= 0`, and
it is what a cell file without `two_chip` still solves, including the committed masks.

The openings in requirement 1 are not in that kernel. The two solvers that include them, and the raw results behind
the table in `af17-1050-decisions.md`, are not in this repository. A figure from that table is the owner's result. It
is not a result of this kernel.
