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
independent: one GPU thread per shot. The decoder stays on the CPU.

## Design

- `gpu/frame_sampler.cu`: `frame_detail::sample_shot` transcribed line by line (same draws in the same order, same
  short-circuits, same left-to-right sums), without the herald and impact hooks. Built with `-fmad=false`, the device
  counterpart of `-ffp-contract=off`. Every remaining floating-point operation is an IEEE add, multiply, compare or exact
  integer-to-double conversion, which the device rounds as the host does.
- The one transcendental of `sample_shot`, the seepage probability `1 - exp(-duration * rate)`, does not depend on the
  shot; the host evaluates it and passes the table in, so the device never calls `exp`.
- `include/qpuforge/frame_gpu_abi.h`: a plain C interface with fixed-width types, because on Windows nvcc needs MSVC
  while the project is built with g++ (or any other compiler). The library links the CUDA runtime statically and
  needs only the NVIDIA driver at run time.
- Host side (`qec.hpp`, `frame_gpu`, all under `#ifdef QPUFORGE_GPU`): flattens `FrameProgram`, samples every shot on
  the device up front, then folds each shot in at the place where `sample_shot` would have run. The leaked-time sums
  (`leak_d`, `leak_m`) are not associative and are summed across the shots of a block, so the device returns a short
  run list of (moment, leaked data, leaked measure) changes per shot and the host replays the additions in the CPU's
  order. A shot whose run list does not fit (32 entries) is sampled again on the CPU with `sample_shot`, which gives
  the same result because its stream depends only on (seed, shot).
- Selection: `FrameRunOptions::gpu` (1 on, 0 off, -1: on if `QPUFORGE_FRAME_GPU=1`). Runs with heralds or impact
  injection always sample on the CPU and say so on stderr.

## Exactness

The GPU path gives the same result **bit for bit**:

- `gpu_frame_equivalence` (CTest, GPU builds): eight setups (Alpha-1 v1.1 leakage variants incl. DQLR with transfer,
  memory X, 50 rounds without leakage removal, Beta-1 d = 5, Gamma-1 d = 7). Shot by shot: flips, leakage-injection
  counts and leaked-time sums; end to end: every `MemoryResult` field except the wall-clock decode time. 64 checks.
- `gpu_frame_fallback`: the same with a one-entry run list (`QPUFORGE_FRAME_GPU_RUN_CAP=1`), so every shot with
  leakage takes the CPU fallback (304-1064 shots per case); still identical.
- The whole suite with `QPUFORGE_FRAME_GPU=1` (every `run_memory_frame` on the GPU), `determinism` and
  `determinism_env` included: the same results as the CPU build.
- Soaks: more than 400 million GPU-sampled shots compared with the CPU sampler, 0 differences.

## Measured speed (GTX 1080, i7-7820X, 16 OpenMP threads)

| case | shots | CPU sampler | GPU sampler | speed-up |
|---|---|---|---|---|
| Alpha-1 v1.1 d = 3, 25 rounds | 200000 | 3.34 s | 0.47 s | 7.1x |
| Beta-1 d = 5, 20 rounds | 100000 | 10.29 s | 1.37 s | 7.5x |
| Gamma-1 d = 7, 9 rounds | 100000 | 14.75 s | 1.81 s | 8.2x |

With the sampler on the GPU, CPU-side decoding and host work dominate again, so a faster card (or an overclock:
+16-20 % sampler throughput measured) changes the end-to-end time little.

## Limits

- Heralds and impact injection are CPU-only; so is `run_surgery_frame` (it shares `sample_shot` and is the natural
  next user).
- The device code is a transcription: a change to `sample_shot` has to be made in `frame_sampler.cu` as well; the
  CTest entries above fail if the two disagree.
- Built and tested for compute capability 6.1 (Pascal) with CUDA 12.6 on Windows; other GPUs need
  `-DQPUFORGE_CUDA_ARCH=<cc>`. CUDA 13 drops Pascal.
- A GPU without ECC can corrupt results silently when run beyond its limits; on the test card an overclock that did not
  crash produced wrong samples, which the equivalence tests caught. Run `gpu_frame_equivalence` after any change to
  clocks or drivers.
