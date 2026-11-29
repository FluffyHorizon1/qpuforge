/* qpuforge -- C interface of the opt-in GPU frame sampler (QPUFORGE_GPU; docs/design/gpu-frame-sampler.md).
 *
 * Shared by gpu/frame_sampler.cu (built by nvcc) and namespace frame_gpu in include/qpuforge/qec.hpp (the host side, built by the
 * project's own C++ compiler). The two may come from different compilers (on Windows nvcc needs MSVC while the rest of
 * the project is built with g++), so everything here is plain C with fixed-width types: no long, no bool, no C++.
 *
 * The program is FrameProgram (qec.hpp) flattened into arrays. Lists that belong to a moment are stored in CSR form:
 * the entries of moment m are [x_begin[m], x_begin[m + 1]). Op codes are the values of qpuforge::Op.
 */
#ifndef QPUFORGE_FRAME_GPU_ABI_H
#define QPUFORGE_FRAME_GPU_ABI_H
#include <stdint.h>

#ifdef _WIN32
#  ifdef QPUFORGE_GPU_BUILDING
#    define QF_GPU_API __declspec(dllexport)
#  else
#    define QF_GPU_API __declspec(dllimport)
#  endif
#else
#  define QF_GPU_API __attribute__((visibility("default")))
#endif

#define QF_GPU_ABI_VERSION 2   /* 2: heralds and impact injection */

#ifdef __cplusplus
extern "C" {
#endif

typedef struct qf_gpu_program {
    int32_t abi_version;                /* QF_GPU_ABI_VERSION */
    int32_t n, nclbits, nmoments;
    /* flags and rates of FrameProgram */
    int32_t leakage, reset_removes_leakage, dqlr_transfer;
    double p1, leak_1q, transport, dqlr_eff, dqlr_err;
    /* ops, CSR by moment: op_begin has nmoments + 1 entries */
    const int32_t* op_begin;
    const int32_t* op_code; const int32_t* op_a; const int32_t* op_b; const int32_t* op_quarter;
    const int32_t* op_cbit; const int32_t* op_ref; const int32_t* op_mover;
    const double* op_p; const double* op_pleak;
    const int32_t* ctrl1_begin; const int32_t* ctrl1_q;
    const int32_t* ctrl2_begin; const int32_t* ctrl2_a; const int32_t* ctrl2_b; const double* ctrl2_p;
    const int32_t* zz_begin; const int32_t* zz_a; const int32_t* zz_b; const double* zz_pa; const double* zz_pb; const double* zz_pab;
    const int32_t* deco_begin; const int32_t* deco_q; const double* deco_px; const double* deco_py; const double* deco_pz;
    const int32_t* dqlr_begin; const int32_t* dqlr_q; const int32_t* dqlr_to;
    /* seepage probability 1 - exp(-duration_ns * seep_rate[q]) per (moment, qubit), row-major nmoments x n; computed
     * on the host so that the device never evaluates exp (its exp is not the host's, bit for bit). NULL without leakage. */
    const double* seep_p;
    const uint8_t* is_data;             /* per qubit */
    /* heralded leakage (HeraldSpec): after every measurement of a measure qubit (is_data 0), one draw against
     * herald_fidelity if the qubit is leaked, herald_false_rate otherwise; herald 0: no draws */
    int32_t herald;
    double herald_fidelity, herald_false_rate;
} qf_gpu_program;

/* Impact injection (ImpactSpec) for the shots of one qf_gpu_sample call. The host draws each shot's onset and
 * evaluates the impact's channel on every qubit of every slice from the onset on (that needs exp, which the device
 * does not evaluate as the host does); the device draws against those probabilities from the shot's impact generator,
 * continued from `state`. Per impact k, entry (m - m0[k]) * n + q of its table, at offset off[k], is slice m, qubit q:
 *   kind 0  no draw;  1  X with probability pa;  2  one draw u: X if u < pa, Y if u < 2 pa, Z if u < 2 pa + pb. */
typedef struct qf_gpu_impact {
    const int32_t* hit;                 /* per shot of the call: impact index, or -1 if the shot has none */
    const int32_t* m0;                  /* per impact: first slice of its table (the table runs to the last slice) */
    const int64_t* off;                 /* per impact: offset of its table in kind / pa / pb */
    const uint64_t* state;              /* per impact: 4 words, the impact generator (xoshiro256) after the onset draws */
    const uint8_t* kind;
    const double* pa; const double* pb;
    int32_t nimpacts;
    int64_t nentries;
} qf_gpu_impact;

/* Per-shot output of qf_gpu_sample, shot-major, for shots [shot0, shot0 + nshots):
 *   flips    nshots x words 32-bit words; bit c of the shot's record is word c / 32, bit c % 32 (words = ceil(nclbits/32))
 *   leak_ev  leakage injections of the shot
 *   nrun     number of entries in the shot's leaked-count run list, or -1 if it did not fit in run_cap entries (the
 *            host then samples that shot itself)
 *   runs     run_cap entries per shot: (moment << 16 | n_data_leaked << 8 | n_meas_leaked) at every moment where the
 *            pair of leaked counts the host must add for that moment changes; the pair holds until the next entry.
 *            Counts above 255 are reported as overflow (nrun = -1).
 *   heralded     (program herald 1 only, else NULL) nshots x words: bit c set if classical bit c was heralded
 *   herald_true  (likewise) heralds of the shot whose qubit was leaked
 * Returns 0 on success, otherwise a negative code with a message in err (NUL-terminated, at most err_len bytes). */
typedef struct qf_gpu_output {
    uint32_t* flips;
    int32_t words;
    int32_t* leak_ev;
    int32_t* nrun;
    uint32_t* runs;
    int32_t run_cap;
    uint32_t* heralded;
    int32_t* herald_true;
} qf_gpu_output;

QF_GPU_API int32_t qf_gpu_abi_version(void);
/* name, compute capability and memory of the device the sampler uses; returns 0 if a usable device is present */
QF_GPU_API int32_t qf_gpu_device_info(char* buf, int32_t len);
/* frame_key: splitmix64_mix(seed ^ 0x6A09E667F3BCC909) (qec.hpp frame_shot_seed); shot s is seeded with
 * frame_key + s * (4 * 0x9E3779B97F4A7C15), exactly as on the host. impact: NULL without impact injection. */
QF_GPU_API int32_t qf_gpu_sample(const qf_gpu_program* prog, uint64_t frame_key, int64_t shot0, int64_t nshots,
                                 const qf_gpu_output* out, const qf_gpu_impact* impact, char* err, int32_t err_len);

#ifdef __cplusplus
}
#endif
#endif
