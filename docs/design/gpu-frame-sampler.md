# Design note: opt-in GPU frame sampler

Status: **prototype, opt-in** (`-DQPUFORGE_GPU=ON`). The CPU build is the default and is unchanged; CI builds it
without CUDA.

## Why the frame sampler

Profile of `run_memory_frame` (single thread, g++ `-O3 -ffp-contract=off`, the reviews' noise models):

| chip | qubits | rounds | sampling per shot | share of the run spent sampling |
|---|---|---|---|---|
| Alpha-1 v1.1, d = 3 | 17 | 25 | 117 us | 92.6 % |
| Beta-1, d = 5 | 49 | 20 | 709 us | 91.3 % |
| Gamma-1, d = 7 | 97 | 9 | 1019 us | 91.4 % |

Decoding is the remaining 7-9 %. The sampler works on bytes (Pauli frames, leakage flags) and draws from a
per-shot counter-keyed xoshiro256 stream (`frame_shot_seed`, docs/design/deterministic-mc.md), so every shot is
independent: one GPU thread per shot. The decoder stays on the CPU. `run_surgery_frame` shares `sample_shot` and uses
the same device path.

## Design

- `gpu/frame_sampler.cu`: `frame_detail::sample_shot` transcribed line by line (same draws in the same order, same
  short-circuits, same left-to-right sums), including the herald and impact hooks. Built with `-fmad=false`, the device
  counterpart of `-ffp-contract=off`. Every remaining floating-point operation is an IEEE add, multiply, compare or exact
  integer-to-double conversion, which the device rounds as the host does.
- The device never calls `exp`. The seepage probability `1 - exp(-duration * rate)` does not depend on the shot; the
  host evaluates it once and passes the table in.
- Heralds (`FrameRunOptions::herald`): one draw from the shot's stream after each measure-qubit measurement, as on the
  host. The device returns, per shot, one flag per classical bit and the count of heralds whose qubit was leaked; the
  host rebuilds the heralded list in program order (the order `sample_shot` appends it in, which the decoder's weight
  rules see). `build_frame_program` gives every measurement a classical bit of its own. A frame program built by hand
  that measures a bit twice would need more than a flag and samples on the CPU.
- Impact injection (`FrameRunOptions::impact`): the impact's draws come from a second per-shot generator
  (`impact_shot_seed`) and its channel probabilities need `exp` of shot-dependent arguments. The host draws each shot's
  onset (`frame_detail::impact_onset`, the same code `run_memory_frame` uses), and for every impacted shot evaluates
  the channel of every qubit in every slice from the onset on (`impact_active`, `impact_decay`, `impact_channel`, also
  shared with `sample_shot`, OpenMP-parallel over shots). The device gets the table and the impact generator's state
  after the onset draws, and makes the same draws against the same probabilities. Tables are built for groups of shots
  of at most 2^23 entries (about 140 MB), one `qf_gpu_sample` call per group.
- `include/qpuforge/frame_gpu_abi.h`: a plain C interface with fixed-width types, because on Windows nvcc needs MSVC
  while the project is built with g++ (or any other compiler). The library links the CUDA runtime statically and
  needs only the NVIDIA driver at run time.
- Host side (`qec.hpp`, `frame_gpu`, all under `#ifdef QPUFORGE_GPU`): flattens `FrameProgram`, samples every shot on
  the device up front, then folds each shot in at the place where `sample_shot` would have run. The leaked-time sums
  (`leak_d`, `leak_m`) are not associative and are summed across the shots of a block, so the device returns a short
  run list of (moment, leaked data, leaked measure) changes per shot and the host replays the additions in the CPU's
  order. A shot whose run list does not fit (32 entries) is sampled again on the CPU with `sample_shot`, which gives
  the same result because its stream depends only on (seed, shot).
- Users: `run_memory_frame` (every option: heralds with any weight rule, impact injection, veto, streaming decoder,
  per-shot records) and `run_surgery_decoders` / `run_surgery_frame`. `run_stream_profile` and `run_correlated_profile`
  still sample on the CPU.
- Selection: `FrameRunOptions::gpu`, and the `gpu` argument of `run_surgery_frame` / `run_surgery_decoders` (1 on, 0
  off, -1: on if `QPUFORGE_FRAME_GPU=1`). If the device cannot be used the run samples on the CPU and says so on stderr.

## Exactness

The GPU path gives the same result **bit for bit**:

- `gpu_frame_equivalence` (CTest, GPU builds), 243 checks:
  - eight memory setups without hooks (Alpha-1 v1.1 leakage variants incl. DQLR with transfer, memory X, 50 rounds
    without leakage removal, Beta-1 d = 5, Gamma-1 d = 7);
  - ten memory setups with hooks: heralds with footprint, detector-rule and derived weights, a low-fidelity herald not
    used by the decoder, derived heralds with DQLR transfer; impact injection local (p_shot 0.1, radius 1.5), chip-wide
    with decay and dephasing (p_shot 0.5, a burst that ends within the shot), with a calibrated veto; heralds + impacts
    + veto on Alpha-1 v1.1 d = 3, heralds + impacts on Beta-1 d = 5 (5k-20k shots each, up to 9929 impacted shots);
  - three surgery operations with leakage on (d = 3 ZZ measurement, d = 3 CNOT, XX through a routing strip of 3),
    5000 shots each, every surgery decoder (the two-pass ones on the ZZ measurement).

  Shot by shot: flips, leakage-injection counts, leaked-time sums, the heralded bits in order and the herald counts,
  against `sample_shot` with the same hooks. End to end: every `MemoryResult` field except the wall-clock times (herald,
  impact and veto tallies and the veto histogram included) and the per-shot `ShotRecord`; every `SurgeryResult` field
  except `decode_ns`.
- `gpu_frame_fallback`: the same with a one-entry run list (`QPUFORGE_FRAME_GPU_RUN_CAP=1`), so every shot with
  leakage takes the CPU fallback (with its herald and impact hooks); still identical.
- `gpu_frame_digest`: the `test_determinism` digest (memory with fixed and derived heralds, DQLR transfer, streaming
  decoder, impact injection with a calibrated veto; surgery ZZ, CNOT and routing strip with every decoder) with
  `QPUFORGE_FRAME_GPU=0` and `=1`: identical. The CPU build's digest is also byte-identical to that of the CPU build
  before this change.
- Added since: the correlated union-find decoder in the surgery cases of the first two entries (three checks more) and
  in the digest, with more runs of the two-pass decoders, and the tally `SurgeryResult::worse_than`. None of the three
  entries has run on a device with these yet.
- Before heralds, impacts and surgery moved over (#55): the whole suite with `QPUFORGE_FRAME_GPU=1`, and soaks of more
  than 400 million GPU-sampled shots without hooks, 0 differences. No soak was run for the hook paths; their coverage
  is the tests above.

## Measured speed (GTX 1080, i7-7820X, 16 OpenMP threads)

| case | shots | CPU sampler | GPU sampler | speed-up |
|---|---|---|---|---|
| Alpha-1 v1.1 d = 3, 25 rounds | 200000 | 3.34 s | 0.47 s | 7.1x |
| Beta-1 d = 5, 20 rounds | 100000 | 10.29 s | 1.37 s | 7.5x |
| Gamma-1 d = 7, 9 rounds | 100000 | 14.75 s | 1.81 s | 8.2x |

With the sampler on the GPU, CPU-side decoding and host work dominate again, so a faster card (or an overclock:
+16-20 % sampler throughput measured) changes the end-to-end time little.

Sampling only, as printed by `gpu_frame_equivalence` (CPU: `sample_shot` on one thread; GPU: `frame_gpu::sample`
including transfers and, for impacts, the host-side tables built with 16 OpenMP threads):

| case | shots | CPU, 1 thread | GPU |
|---|---|---|---|
| Alpha-1 v1.1 d = 3, 25 rounds, heralds | 20000 | 3.13 s | 0.05 s |
| Alpha-1 v1.1 d = 3, 25 rounds, impacts p_shot 0.1, local | 20000 | 3.81 s | 0.58 s |
| Alpha-1 v1.1 d = 3, 25 rounds, impacts p_shot 0.5, chip-wide | 20000 | 5.93 s | 2.30 s |
| surgery d = 3 ZZ | 5000 | 0.25 s | 0.02 s |
| surgery d = 3 CNOT | 5000 | 0.73 s | 0.05 s |

Heralds cost the device almost nothing. With impacts, the host's tables (two `exp` per qubit and slice of every
impacted shot, the same evaluations the CPU sampler makes) dominate, so the gain shrinks as p_shot grows.

## Limits

- The decoder, detectors and tallies stay on the CPU, and so does the sampling of `run_stream_profile` and
  `run_correlated_profile`.
- Impact injection: the channel probabilities are evaluated on the host, so runs with a large p_shot gain much less
  than quiet runs (table above).
- The device code is a transcription: a change to `sample_shot` (including its herald or impact hooks) has to be made
  in `frame_sampler.cu` as well; the CTest entries above fail if the two disagree.
- Built and tested for compute capability 6.1 (Pascal) with CUDA 12.6 on Windows only. Other GPUs need
  `-DQPUFORGE_CUDA_ARCH=<cc>`. CUDA 13 drops Pascal.
- CI (`.github/workflows/gpu.yml`) uses a free `ubuntu-24.04` runner, never a paid GPU runner and never a
  self-hosted runner. If installing `nvidia-cuda-toolkit` fails, the job fails and emits a warning; that is not
  a missing-device skip. If the package installs but does not provide `nvcc`, the job fails with an error too (a
  broken toolkit install); the only skip is the missing device.
  When `nvcc` is present it configures `-DQPUFORGE_GPU=ON` with `-DQPUFORGE_CUDA_ARCH=75` (a
  compile target, not a device measurement) and uses the toolkit's g++ 12 as the host compiler. That `nvcc` is
  CUDA 12.0, which refuses g++ 13. `gpu_frame_equivalence` and
  `gpu_frame_fallback` print `gpu_frame_equivalence: skipped (no usable CUDA device)` and CTest marks them
  skipped when no device is present. `gpu_frame_digest` is not run in that case, because
  `QPUFORGE_FRAME_GPU=1` then falls back to the CPU.
- A GPU without ECC can corrupt results silently when run beyond its limits; on the test card an overclock that did not
  crash produced wrong samples, which the equivalence tests caught. Run `gpu_frame_equivalence` after any change to
  clocks or drivers.
