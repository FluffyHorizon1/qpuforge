# AF-17 at a 1050 µm pitch: decisions and remaining steps

Status: **approved by Finnian Bond on 24 December 2026** (the four decisions below). The working geometry is the cell
file `designs/alpha1-v11/layout_cells_1050.json`. The committed masks, reviews and results are still the previous cells:
replacing them would need a re-synthesis and a regeneration of those files, and the parked coupling of the 1050 µm cells
is already past its limit (below). The two external solvers, their inputs and their raw results are not in this
repository; the table under "What the design reaches" is the owner's, and this library does not reproduce it.

The design replaces the 1150 µm pitch chosen on 17 December, whose case rested on withdrawn figures
(`af17-control-line-levers.md`).

## Decisions

1. **Layout.** The working design is a 1050 µm pitch with seven changes:
   - SQUID loops of 24 µm;
   - a ground bridge over each readout line;
   - no lattice bump within 110 µm of a SQUID;
   - the full 50 µm bump lattice within 400 µm of each flux-line end;
   - flux-pad slots of 32 / 28 / 25 / 20 µm for the qubits (measure A / measure B / data A / data B);
   - coupler slots of 67 µm on border metal (8 couplers) and 65 µm on enclosed ground (16), pad bumps behind the pad;
   - one closed ground strip, 100 µm wide, per coupler on the top chip.
2. **Check.** The control-line gates are to model both chips. Today they use one metal film.
3. **Top chip.** Whoever makes and bonds it gets these five requirements as the specification:
   - ground open above qubits, couplers and buses (40 µm margin) and readout lines (20 µm), closed elsewhere except
     for a hole round each control pad, with one closed strip per coupler;
   - distance between the chips 10 ± 2 µm;
   - alignment within ± 5 µm;
   - every bump joint superconducting, and none missing next to a flux line;
   - control signals come straight down onto their pads, not along the face of the chip across an opening.
4. **Couplers.** A coupler's T1 limit counts its own flux line only, as the gate does now. With the qubit lines beside
   it counted as well, C5-8 would have 4.7 times the longest design T1 and miss the limit of 10; C5-1 would have 10.2
   (about 9 at 8 or 12 µm), C6-3 44.5 and C5-7 55.3.

## What the design reaches

Both chips modelled, 10 µm apart and aligned. T1 is in units of the design T1, the current is for half a flux quantum.

| quantity | result | limit |
|---|---|---|
| T1 through the own line, 17 qubits | 16.0 (Q9) to 19.3 (Q15) | at least 10 |
| current, 17 qubits | 1.38 (Q2, Q13) to 1.70 mA (Q12) | at most 2 mA |
| drive on a coupled neighbour, 48 pairs | 0.1 to 2.5 %, worst FQ2 on Q6 (2.7 % by the strictest count) | at most 10 % |
| T1 of the couplers, one of each of the four kinds | C5-1 275, C5-7 212, C5-8 188, C6-3 162; 1.29 to 1.37 mA | at least 10, at most 2 mA |

- **Tolerances.** At 12 µm the qubits have at least 12.6 (Q9), with 5 µm of shift on top at least 10.6 (Q9), and the
  couplers at least 12.8 (C6-3). At 8 µm with 5 µm of shift the current is at most 1.97 mA (Q12; the five qubits with
  the highest current were run). The margin at these corners is 6 %, no more than single entries of the error budget.
- **A missing bump.** One ground bump per qubit carries a third to a half of the return current. Without it T1 is at
  least 12.4 at 10 µm. At 12 µm four qubits fall just below the limit: Q4 9.71, Q8 9.87, Q7 9.98, Q5 9.998. Without a pad
  bump of a coupler it is at least 14.9 at 10 µm (C6-3); 12 µm was not run.
- **Second solver.** A separate one covers six qubits and two pairs at 10 µm without shift: T1 within 7 %, and 3.7 and
  3.6 % for the two pairs. The tolerance corners, the couplers' T1 and the missing bumps rest on one solver.
- **Today's gates.** With one film they read 10.5 % for FQ8 on Q6 and reject the design; both chips give 0.9 % for
  that pair. A measure-A slot of 31 µm brings the reading to 9.6 %, but the gates look at two lines only: over all 48
  pairs three stay above 10 % with one film (up to 18.3 %). Their coupler readings say nothing about the real chip,
  because the model takes a bridge over a coupler as solid metal.

The solvers, inputs and raw results are not in the repository; the owner has them as two archives.

## Remaining steps

1. **Two-film model in the library** (decision 2). The image kernel is in `flux_coupling`'s grid solve, and a cell file
   with `two_chip` makes the control-line gates use it (`control_line_grid`). A check against both external solvers is
   blocked: those solvers are not in the repository. The openings in the top chip are the specification
   (`topchip-spec.md`), not part of the kernel.
2. **New cells for the 1050 µm pitch.** With the cells as they are the parked qubit–qubit coupling is 0.36 MHz; the
   limit is 0.05. The slots of decision 1 will probably have to be longer after that, so they are tuned again.
3. **Layout generator.** A cell file that sets the seven changes is drawn that way: slot lengths per launcher class,
   the 110 µm SQUID keep-out and the 400 µm full lattice, the readout bridges, the pad bumps behind the pad, and the
   top-chip strips. The committed cells leave those fields off, and they omit `corner_relief_gap_um`, so the corner
   relief stays off. A lattice bump whose metal was etched away is dropped.
4. **Mask files and reviews.** The committed AF-17 GDS is this assembler run on the committed cells. Reviews and the
   other masks are not regenerated: the full review tier depends on shot noise and on cells that still miss the
   extraction limits. `layout_presets` keeps placement, DRC, nets, straps and the parked gap as hard checks. It prints
   the remaining misses (ground quality, bump count, extraction, and on AF-17 the drive and coupler-T1 limits) and
   does not fail on them. Those limits stay on `gate_drive_crosstalk` and `gate_coupler_t1`, which are expected
   failures. A re-synthesis on 24 December 2026, warm-started from the committed AF-17 cells, stopped on the
   arm-length floor (116 µm, the 4 µm neck at the SQUID corner). Fine-mesh E_C was still 4.1% low and the parked gap
   was 1.35 MHz, so those cells were not committed.
5. **Wiring on the top chip.** This is the largest open risk. A control wire that crosses an opening in the top chip's
   ground cuts the T1 of its own qubit to 0.05 times the design value.
6. **BF-49 and GF-97** were not simulated. On both committed masks the flux line of every measure qubit runs into the
   qubit's own cut-out (the cell has an arm of 113 µm and a T-bar of 120 µm; the clean-up removes the ground strip
   between them). They need new cells and the same rules.
