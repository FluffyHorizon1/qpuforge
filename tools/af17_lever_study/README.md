# AF-17 control-line lever study: probes, patches, inputs and logs

> The logs here, and every number taken from them, were made with a common-mode mutual M_cm that is wrong
> (`docs/design/mask-connectivity.md`, "Flux model", corrected 24 December 2026). Built from the corrected `layout.hpp` the
> probes give other values. To reproduce the logs, build from `bf946a4`.

Study material of December 2026, kept so that the numbers in `docs/design/af17-control-line-levers.md` can be
reproduced. **Nothing here is built by CMake, run by CI or used by the committed mask, cells or results.** The probes
need a patched `layout.hpp`; the patches are study code and must not be applied on a shared branch.

## Files

| file | what it is |
|---|---|
| `patches/01-split-slots.patch` | `layout.hpp`: the flux-pad collar slot per qubit class (`flux_slot_down_open_um`, `launcher_arm_coupled`), the coupler pad's ground bumps moved onto ground metal, the line budget's open-launcher cells. Applies to this branch since the line budget solves two couplers; the version of this file in `bf946a4`, with the same changes, applies there (`layout.hpp` unchanged since `13dcdaa`). Work in progress: no tests, not reviewed. |
| `patches/02-study-route-and-bump-parameters.patch` | Applies after 01. Study-only cell parameters: `flux_slot_squares` (length of the single-slot feed stretch, default 10 squares of 5 µm) and `flux_bump_side` (where the pad's ground bumps sit: 0 default, 1 qubit side, 2 the −x bump alone, 3 the −y bump alone, 4 none). |
| `patches/series-line-abandoned.patch` | The on-chip series line (meander, fold-back, hairpin), abandoned on 3 Dec 2026: every variant raised the neighbours' pick-up. Reference only; it applies to `3a600dd`, not to this branch's head. |
| `lever_probe.cpp` | Own couplings and pick-ups with the grid cell, window margin, slots, route and bump parameters as arguments; prints full precision, both crosstalk normalisations, and both with the asymmetry term in the drive coupling. The probe behind every convergence and sensitivity number. |
| `full_check.cpp` | One full check of a cell file: 17 own couplings, 48 pick-ups, flux reach, DRC, connectivity, LVS plane-ground and strap gates. About 12 minutes alone on 4 threads. |
| `coupler_lines_t1.cpp` | A coupler's T1 limit through its own flux line and through the combined lines near it. |
| `qubit_values.cpp`, `data/qubit_values.txt` | Each qubit's E_J, E_C, f01 and design T1, and the coupler pairs (no solve). |
| `recalc.py` | Recomputes T1 (common mode, loop, amplitude sum) and the crosstalk ratios of a probe log from its mutuals, with the formulas of `layout.hpp` written out again in Python, and the largest asymmetry at which both gates hold. |
| `checks/` | Independent checks of the amplitude rule, formulas only: `circuit_check.py` (a linear circuit solved exactly, and the junction-capacitance question), `bias_check.py` and `transmon.py` (exact diagonalisation), `d_check.py` (the two code formulas against each other and against the exact matrix element), `cap_check.py` (the capacitive amplitude of the same line), `efh_numbers.py` (what \|d\| ≤ 0.1 means, the drive coupling), `budget.py qubit_values.txt <log>` (T1 and crosstalk of a log with exact matrix elements; run it from inside `checks/`). `transmon.py` takes `qubit_values.txt` as its argument; the others take none. They need numpy. |
| `data/cells_p1050.json` | The cell file of the study: synthesised on 3 Dec 2026 at a 1050 µm pitch from `data/start_p1050.json`. Not the committed `designs/alpha1-v11/layout_cells.json`. |
| `data/cells_p1150_resynthesised.json` | The same synthesis started from `cells_p1050.json` with the pitch set to 1150 µm. It misses its targets (see the note). |
| `data/alpha1_v11_positions_1050.json` | The committed design JSON with its positions scaled by 1050 / 900: the chip argument of the synthesis runs. The lattice follows the cell file's pitch either way. |
| `logs/` | The probe outputs the note's numbers come from; `logs/tuning/` the short runs that set the slots of the route variants. In the `lever_probe` logs the cell file's machine path was shortened to its name, and a shell marker line was dropped from one coupler log; nothing else was edited. Two headers print the slot as typed (23.2, 22.6): they were solved as 23 and 22.5. The five full logs without a "study route" line (`full_1050_m24`, `_m23`, `_m22p5`, `full_1100`, `full_1150`) came from the build of `full_check` before the route switches; `full_1050_m24` also predates `SLOT_LO` (collar 38 µm) and `full_1050_m22p5` used 42 µm. The qubit lines of a full log do not depend on the collar. In the logs, `cells_p1150_nosyn.json` is `data/cells_p1050.json` with the pitch set to 1150 µm (what the `sed` line below makes) and `cells_p1150_syn.json` is `data/cells_p1150_resynthesised.json`. |

## Build

In a scratch checkout of this branch (not on the branch itself):

```
git worktree add ../af17-study HEAD && cd ../af17-study
git apply tools/af17_lever_study/patches/01-split-slots.patch tools/af17_lever_study/patches/02-study-route-and-bump-parameters.patch
for n in lever_probe full_check coupler_lines_t1 qubit_values; do
  g++ -std=c++17 -O3 -ffp-contract=off -fopenmp -Iinclude -o $n tools/af17_lever_study/$n.cpp
done
```

## Run

Slots are in µm, in the order measure A, measure B, data A, data B. Class B are the qubits with no coupler on the
launcher's −y arm (Q0, Q12 measure; Q1, Q3, Q9 data); class A the rest. Use multiples of 0.5 µm, the own-line solve's
cell: other widths snap to it, and on the 1 µm cells of the pick-up solve a half-integer width was drawn as the next
integer in the cases checked.

```
D=tools/af17_lever_study/data
# a pitch other than 1050 um: the same cells with "pitch_um" changed (the lattice follows the cell file's pitch)
sed 's/"pitch_um": 1050/"pitch_um": 1150/' $D/cells_p1050.json > cells_p1150.json

# full table of one case (17 own, 48 pick-ups, both normalisations)
./lever_probe cells=cells_p1150.json slots=24.5,16.5,20,13.5 slot_lo=44.5 own=all pairs=all > run.log
python3 tools/af17_lever_study/recalc.py $D/qubit_values.txt run.log            # --d 0.042 for another asymmetry, --pairs for every pair

# convergence: grid cell and window margin of the own line and of a pick-up
./lever_probe cells=cells_p1150.json slots=24.5,16.5,20,13.5 own=12 grid=0.25
./lever_probe cells=cells_p1150.json slots=24.5,16.5,20,13.5 pairs="7:10" xgrid=0.5
./lever_probe cells=cells_p1150.json slots=24.5,16.5,20,13.5 pairs="7:10" xmargin=1000

# route and bump variants (patch 02)
./lever_probe cells=$D/cells_p1050.json slots=24.5,16.5,29.5,23 data_nslot=5 own=all pairs=all
./lever_probe cells=$D/cells_p1050.json slots=6,4,6,4 data_bump=1 meas_bump=1 own=all pairs=all
./lever_probe cells=cells_p1150.json slots=24.5,16.5,20,13.5 data_bump=2 own=7,10 pairs="7:10"

# gates and the coupler
SLOT_LO=44.5 ./full_check $D/cells_p1050.json 24 16.5 20 13.5
./coupler_lines_t1 cells_p1150.json 24.5 16.5 20 13.5 44.5 5-1

# re-synthesis at another pitch (about 6 minutes alone; nothing is printed for the first minutes)
./build/qpuforge gds $D/alpha1_v11_positions_1050.json out.gds --cells cells_out.json --synthesize --from start.json
```

`start.json` for the last command is a cell file with the new `pitch_um` and without its `achieved_fine_mesh`,
`targets`, `synthesis_log` and `max_rel_err` entries. `./build/qpuforge` must be built from the patched checkout.
