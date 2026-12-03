// qpuforge -- opt-in GPU frame sampler (QPUFORGE_GPU). See docs/design/gpu-frame-sampler.md.
//
// One thread per shot. The kernel is a transcription of frame_detail::sample_shot (include/qpuforge/qec.hpp) with its
// herald and impact hooks: the same draws in the same order from the same per-shot xoshiro256 streams, the same
// comparisons, the same left-to-right sums. It must be built with -fmad=false (the counterpart of the host's
// -ffp-contract=off) so that sums such as pa + pb + pab round exactly as on the host. Every floating-point operation
// left on the device is an IEEE add, multiply, compare or an exact integer-to-double conversion, which CUDA rounds as
// the host does; the transcendentals of sample_shot (exp in the seepage probability and in the impact's channels) are
// computed on the host and passed in. If sample_shot changes, this file has to change with it; the CTest entry
// gpu_frame_equivalence compares the two shot by shot.
#define QPUFORGE_GPU_BUILDING 1
#include "qpuforge/frame_gpu_abi.h"
#include <cuda_runtime.h>
#include <cstdio>
#include <cstring>
#include <vector>

namespace {

// qpuforge::Op values (circuit.hpp)
constexpr int kCZ = 2, kMEASURE = 6, kRZ = 8, kSX = 9, kX = 10, kRESET = 11;

struct Rng {
    uint64_t s[4];
    __device__ Rng() : s{0, 0, 0, 0} {}
    __device__ explicit Rng(uint64_t seed) {
        for (int i = 0; i < 4; ++i) {
            seed += 0x9E3779B97F4A7C15ULL; uint64_t z = seed;
            z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; s[i] = z ^ (z >> 31);
        }
    }
    __device__ static uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    __device__ uint64_t next() {
        const uint64_t r = rotl(s[1] * 5, 7) * 9, t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45);
        return r;
    }
    // double(next() >> 11) * 2^-53: the conversion is exact (< 2^53) and the product is a power-of-two scaling
    __device__ double uniform() { return __dmul_rn(__ull2double_rn(next() >> 11), 0x1.0p-53); }
};

// device copy of qf_gpu_program (pointers into device memory)
struct Prog {
    int n, nclbits, nmoments, leakage, reset_removes_leakage, dqlr_transfer;
    double p1, leak_1q, transport, dqlr_eff, dqlr_err;
    const int32_t *op_begin, *op_code, *op_a, *op_b, *op_quarter, *op_cbit, *op_ref, *op_mover;
    const double *op_p, *op_pleak;
    const int32_t *ctrl1_begin, *ctrl1_q, *ctrl2_begin, *ctrl2_a, *ctrl2_b;
    const double* ctrl2_p;
    const int32_t *zz_begin, *zz_a, *zz_b;
    const double *zz_pa, *zz_pb, *zz_pab;
    const int32_t *deco_begin, *deco_q;
    const double *deco_px, *deco_py, *deco_pz;
    const int32_t *dqlr_begin, *dqlr_q, *dqlr_to;
    const double* seep_p;
    const uint8_t* is_data;
    int herald;
    double herald_fidelity, herald_false_rate;
};

// device copy of qf_gpu_impact (pointers into device memory); hit == nullptr: no impact injection
struct Impact {
    const int32_t *hit, *m0;
    const int64_t* off;
    const uint64_t* state;
    const uint8_t* kind;
    const double *pa, *pb;
};

// per-shot state, interleaved: element q of shot i is at [q * stride + i]
struct State {
    uint8_t *x, *z, *L, *flips;
    int64_t stride;
};

// per-shot outputs of one launch (shot-major rows)
struct Out {
    uint32_t* flips; int words;
    int32_t* leak_ev; int32_t* nrun;
    uint32_t* runs; int run_cap;
    uint32_t* heralded; int32_t* herald_true;   // nullptr without heralds
};

// base: index of the launch's first shot within the call (for the per-shot impact index)
__global__ void sample_kernel(Prog P, Impact I, State S, uint64_t frame_key, int64_t shot0, int64_t base, int64_t nshots, Out O) {
    const int64_t i = int64_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= nshots) return;
    const int words = O.words, run_cap = O.run_cap;
    const int64_t st = S.stride;
    uint8_t* x = S.x + i; uint8_t* z = S.z + i; uint8_t* L = S.L + i; uint8_t* fl = S.flips + i;
#define X_(q) x[int64_t(q) * st]
#define Z_(q) z[int64_t(q) * st]
#define L_(q) L[int64_t(q) * st]
#define F_(c) fl[int64_t(c) * st]
    for (int q = 0; q < P.n; ++q) { X_(q) = 0; Z_(q) = 0; L_(q) = 0; }
    for (int c = 0; c < P.nclbits; ++c) F_(c) = 0;
    Rng rng(frame_key + uint64_t(shot0 + i) * (4 * 0x9E3779B97F4A7C15ULL));
    auto apply_op = [&](int k) {
        const int a = P.op_a[k];
        switch (P.op_code[k]) {
        case kRZ: if (P.op_quarter[k] & 1) Z_(a) ^= X_(a); break;
        case kSX: X_(a) ^= Z_(a); break;
        case kCZ: { const int b = P.op_b[k]; const uint8_t xa = X_(a), xb = X_(b); Z_(a) ^= xb; Z_(b) ^= xa; break; }
        case kMEASURE: F_(P.op_cbit[k]) ^= X_(a); Z_(a) = 0; break;
        case kRESET: X_(a) = 0; Z_(a) = 0; break;
        default: break;
        }
    };
    auto apply_pauli = [&](int Pp, int q) { if (Pp == 1 || Pp == 2) X_(q) ^= 1; if (Pp == 2 || Pp == 3) Z_(q) ^= 1; };
    auto randomize = [&](int q) { X_(q) = rng.uniform() < 0.5; Z_(q) = rng.uniform() < 0.5; };

    int nleaked = 0, leak_ev = 0, nrun = 0, htrue = 0;
    int cur_d = 0, cur_m = 0;                 // leaked counts the host adds for the current moment
    uint32_t* runs = O.runs + i * run_cap;
    uint32_t* hrow = O.heralded ? O.heralded + i * words : nullptr;
    if (P.herald) for (int w = 0; w < words; ++w) hrow[w] = 0;
    // impact: this shot's table and generator (continued from the host's onset draws)
    const int k_imp = I.hit ? I.hit[base + i] : -1;
    Rng irng;
    int im0 = P.nmoments;
    const uint8_t* ikind = nullptr; const double* ipa = nullptr; const double* ipb = nullptr;
    if (k_imp >= 0) {
        for (int w = 0; w < 4; ++w) irng.s[w] = I.state[int64_t(k_imp) * 4 + w];
        im0 = I.m0[k_imp];
        ikind = I.kind + I.off[k_imp]; ipa = I.pa + I.off[k_imp]; ipb = I.pb + I.off[k_imp];
    }
    for (int mi = 0; mi < P.nmoments; ++mi) {
        for (int k = P.op_begin[mi]; k < P.op_begin[mi + 1]; ++k) {
            const int op = P.op_code[k], a = P.op_a[k];
            if (nleaked == 0 || !P.leakage) apply_op(k);
            else {
                const bool la = L_(a) != 0;
                if (op == kCZ) {
                    const int b = P.op_b[k];
                    const bool lb = L_(b) != 0;
                    if (!la && !lb) apply_op(k);
                    else if (la != lb) {
                        const int leaked = la ? a : b, other = la ? b : a;
                        if (rng.uniform() < 0.5) Z_(other) ^= 1;
                        if (P.transport > 0 && rng.uniform() < P.transport) { L_(leaked) = 0; randomize(leaked); L_(other) = 1; }
                    }
                } else if (op == kMEASURE) {
                    const int ref = P.op_ref[k];
                    if (la) F_(P.op_cbit[k]) = ref >= 0 ? uint8_t(1 ^ ref) : uint8_t(rng.uniform() < 0.5);
                    else apply_op(k);
                } else if (op == kRESET) {
                    if (!la) apply_op(k);
                    else if (P.reset_removes_leakage) { L_(a) = 0; --nleaked; apply_op(k); }
                } else if (!la) apply_op(k);
            }
            const double p = P.op_p[k];
            if (p > 0 && rng.uniform() < p) {
                if (op == kMEASURE) F_(P.op_cbit[k]) ^= 1;
                else if (op == kRESET) X_(a) ^= 1;
            }
            if (P.herald && op == kMEASURE && !P.is_data[a]) {
                const bool leaked = L_(a) != 0;
                if (rng.uniform() < (leaked ? P.herald_fidelity : P.herald_false_rate)) {
                    const int c = P.op_cbit[k];
                    hrow[c >> 5] |= 1u << (c & 31);
                    htrue += leaked;
                }
            }
            if (P.leakage) {
                const int mover = P.op_mover[k];
                const double pleak = P.op_pleak[k];
                if (op == kCZ && pleak > 0 && !L_(mover) && rng.uniform() < pleak) {
                    const int other = mover == a ? P.op_b[k] : a;
                    L_(mover) = 1; ++nleaked; leak_ev += 1;
                    if (!L_(other)) randomize(other);
                } else if ((op == kSX || op == kX) && P.leak_1q > 0 && !L_(a) && rng.uniform() < P.leak_1q) {
                    L_(a) = 1; ++nleaked; leak_ev += 1;
                }
            }
        }
        if (P.p1 > 0)
            for (int k = P.ctrl1_begin[mi]; k < P.ctrl1_begin[mi + 1]; ++k) {
                const int q = P.ctrl1_q[k];
                if (rng.uniform() < P.p1) apply_pauli(1 + int(__dmul_rn(rng.uniform(), 3.0)), q);
            }
        for (int k = P.ctrl2_begin[mi]; k < P.ctrl2_begin[mi + 1]; ++k) {
            const double p = P.ctrl2_p[k];
            if (p > 0 && rng.uniform() < p) {
                const int kk = 1 + int(__dmul_rn(rng.uniform(), 15.0));
                if (kk % 4) apply_pauli(kk % 4, P.ctrl2_a[k]);
                if (kk / 4) apply_pauli(kk / 4, P.ctrl2_b[k]);
            }
        }
        for (int k = P.zz_begin[mi]; k < P.zz_begin[mi + 1]; ++k) {
            const double r = rng.uniform(), pa = P.zz_pa[k], pb = P.zz_pb[k], pab = P.zz_pab[k];
            const int qa = P.zz_a[k], qb = P.zz_b[k];
            if (r < pa) Z_(qa) ^= 1;
            else if (r < __dadd_rn(pa, pb)) Z_(qb) ^= 1;
            else if (r < __dadd_rn(__dadd_rn(pa, pb), pab)) { Z_(qa) ^= 1; Z_(qb) ^= 1; }
        }
        for (int k = P.deco_begin[mi]; k < P.deco_begin[mi + 1]; ++k) {
            const double r = rng.uniform(), px = P.deco_px[k], py = P.deco_py[k], pz = P.deco_pz[k];
            const int q = P.deco_q[k];
            if (r < px) X_(q) ^= 1;
            else if (r < __dadd_rn(px, py)) { X_(q) ^= 1; Z_(q) ^= 1; }
            else if (r < __dadd_rn(__dadd_rn(px, py), pz)) Z_(q) ^= 1;
        }
        if (mi >= im0) {
            // the impact's excess decay / dephasing (kind 0 entries: slice not yet hit, or no channel on that qubit)
            const int64_t e0 = int64_t(mi - im0) * P.n;
            for (int q = 0; q < P.n; ++q) {
                const int kd = ikind[e0 + q];
                if (kd == 1) { if (irng.uniform() < ipa[e0 + q]) X_(q) ^= 1; }
                else if (kd == 2) {
                    const double px = ipa[e0 + q], pz = ipb[e0 + q], u = irng.uniform();
                    const double px2 = __dmul_rn(2.0, px);
                    if (u < px) X_(q) ^= 1;
                    else if (u < px2) { X_(q) ^= 1; Z_(q) ^= 1; }
                    else if (u < __dadd_rn(px2, pz)) Z_(q) ^= 1;
                }
            }
        }
        if (P.leakage) {
            for (int k = P.dqlr_begin[mi]; k < P.dqlr_begin[mi + 1]; ++k) {
                const int q = P.dqlr_q[k];
                const int to = P.dqlr_transfer ? P.dqlr_to[k] : -1;
                if (L_(q) && !(to >= 0 && L_(to)) && rng.uniform() < P.dqlr_eff) {
                    L_(q) = 0; randomize(q);
                    if (to >= 0) L_(to) = 1; else --nleaked;
                }
                if (P.dqlr_err > 0 && rng.uniform() < P.dqlr_err) apply_pauli(1 + int(__dmul_rn(rng.uniform(), 3.0)), q);
            }
            int nd = 0, nmq = 0;
            if (nleaked > 0) {
                for (int q = 0; q < P.n; ++q) if (L_(q)) { if (P.is_data[q]) ++nd; else ++nmq; }
                const double* sp = P.seep_p + int64_t(mi) * P.n;
                for (int q = 0; q < P.n; ++q)
                    if (L_(q) && rng.uniform() < sp[q]) { L_(q) = 0; --nleaked; randomize(q); }
            }
            // the host adds duration_ns * nd (and * nmq) for this moment; record the pair where it changes
            if (nd != cur_d || nmq != cur_m) {
                if (nrun >= 0) {
                    if (nrun < run_cap && nd < 256 && nmq < 256)
                        runs[nrun++] = (uint32_t(mi) << 16) | (uint32_t(nd) << 8) | uint32_t(nmq);
                    else nrun = -1;
                }
                cur_d = nd; cur_m = nmq;
            }
        }
    }
    // pack this shot's flips into its row of the output
    uint32_t* row = O.flips + i * words;
    for (int w = 0; w < words; ++w) {
        uint32_t v = 0;
        for (int b = 0; b < 32; ++b) { const int c = w * 32 + b; if (c < P.nclbits && F_(c)) v |= 1u << b; }
        row[w] = v;
    }
    O.leak_ev[i] = leak_ev;
    O.nrun[i] = nrun;
    if (P.herald) O.herald_true[i] = htrue;
#undef X_
#undef Z_
#undef L_
#undef F_
}

void set_err(char* err, int32_t len, const char* what, cudaError_t e) {
    if (err && len > 0) std::snprintf(err, size_t(len), "%s: %s", what, e == cudaSuccess ? "error" : cudaGetErrorString(e));
}

// device buffers for one call; freed on scope exit
struct DeviceArena {
    std::vector<void*> blocks;
    ~DeviceArena() { for (void* p : blocks) cudaFree(p); }
    template <class T> cudaError_t upload(const T* host, size_t count, const T** dev) {
        *dev = nullptr;
        if (count == 0 || host == nullptr) return cudaSuccess;
        void* p = nullptr;
        cudaError_t e = cudaMalloc(&p, count * sizeof(T));
        if (e != cudaSuccess) return e;
        blocks.push_back(p);
        *dev = static_cast<const T*>(p);
        return cudaMemcpy(p, host, count * sizeof(T), cudaMemcpyHostToDevice);
    }
    template <class T> cudaError_t alloc(size_t count, T** dev) {
        void* p = nullptr;
        cudaError_t e = cudaMalloc(&p, count * sizeof(T) + 1);
        if (e == cudaSuccess) { blocks.push_back(p); *dev = static_cast<T*>(p); }
        return e;
    }
};

} // namespace

extern "C" {

QF_GPU_API int32_t qf_gpu_abi_version(void) { return QF_GPU_ABI_VERSION; }

QF_GPU_API int32_t qf_gpu_device_info(char* buf, int32_t len) {
    int count = 0;
    const cudaError_t e = cudaGetDeviceCount(&count);
    if (e != cudaSuccess || count == 0) {
        if (buf && len > 0) std::snprintf(buf, size_t(len), "no CUDA device (%s)", e == cudaSuccess ? "none found" : cudaGetErrorString(e));
        return -1;
    }
    cudaDeviceProp p;
    cudaGetDeviceProperties(&p, 0);
    int driver = 0, runtime = 0;
    cudaDriverGetVersion(&driver); cudaRuntimeGetVersion(&runtime);
    if (buf && len > 0)
        std::snprintf(buf, size_t(len), "%s, compute capability %d.%d, %.0f MiB, %d SMs, CUDA driver %d.%d, runtime %d.%d", p.name,
                      p.major, p.minor, double(p.totalGlobalMem) / 1048576.0, p.multiProcessorCount, driver / 1000,
                      (driver % 1000) / 10, runtime / 1000, (runtime % 1000) / 10);
    return 0;
}

QF_GPU_API int32_t qf_gpu_sample(const qf_gpu_program* hp, uint64_t frame_key, int64_t shot0, int64_t nshots,
                                 const qf_gpu_output* out, const qf_gpu_impact* imp, char* err, int32_t err_len) {
    if (!hp || !out || hp->abi_version != QF_GPU_ABI_VERSION) { set_err(err, err_len, "qf_gpu_sample: ABI version mismatch", cudaSuccess); return -1; }
    if (nshots <= 0) return 0;
    const int nm = hp->nmoments, n = hp->n;
    const int nops = hp->op_begin[nm], n1 = hp->ctrl1_begin[nm], n2 = hp->ctrl2_begin[nm], nzz = hp->zz_begin[nm];
    const int ndeco = hp->deco_begin[nm], ndq = hp->dqlr_begin[nm];
    DeviceArena A;
    Prog P{};
    P.n = n; P.nclbits = hp->nclbits; P.nmoments = nm; P.leakage = hp->leakage; P.reset_removes_leakage = hp->reset_removes_leakage;
    P.dqlr_transfer = hp->dqlr_transfer; P.p1 = hp->p1; P.leak_1q = hp->leak_1q; P.transport = hp->transport;
    P.dqlr_eff = hp->dqlr_eff; P.dqlr_err = hp->dqlr_err;
    P.herald = hp->herald; P.herald_fidelity = hp->herald_fidelity; P.herald_false_rate = hp->herald_false_rate;
    if (P.herald && (!out->heralded || !out->herald_true)) { set_err(err, err_len, "qf_gpu_sample: heralds need herald outputs", cudaSuccess); return -1; }
    cudaError_t e = cudaSuccess;
#define UP(field, count) if (e == cudaSuccess) e = A.upload(hp->field, size_t(count), &P.field)
    UP(op_begin, nm + 1); UP(op_code, nops); UP(op_a, nops); UP(op_b, nops); UP(op_quarter, nops); UP(op_cbit, nops);
    UP(op_ref, nops); UP(op_mover, nops); UP(op_p, nops); UP(op_pleak, nops);
    UP(ctrl1_begin, nm + 1); UP(ctrl1_q, n1);
    UP(ctrl2_begin, nm + 1); UP(ctrl2_a, n2); UP(ctrl2_b, n2); UP(ctrl2_p, n2);
    UP(zz_begin, nm + 1); UP(zz_a, nzz); UP(zz_b, nzz); UP(zz_pa, nzz); UP(zz_pb, nzz); UP(zz_pab, nzz);
    UP(deco_begin, nm + 1); UP(deco_q, ndeco); UP(deco_px, ndeco); UP(deco_py, ndeco); UP(deco_pz, ndeco);
    UP(dqlr_begin, nm + 1); UP(dqlr_q, ndq); UP(dqlr_to, ndq);
    UP(seep_p, hp->leakage ? int64_t(nm) * n : 0); UP(is_data, n);
#undef UP
    Impact I{};
    if (imp && imp->nimpacts > 0) {
        const size_t ni = size_t(imp->nimpacts), ne = size_t(imp->nentries);
        if (e == cudaSuccess) e = A.upload(imp->hit, size_t(nshots), &I.hit);
        if (e == cudaSuccess) e = A.upload(imp->m0, ni, &I.m0);
        if (e == cudaSuccess) e = A.upload(imp->off, ni, &I.off);
        if (e == cudaSuccess) e = A.upload(imp->state, 4 * ni, &I.state);
        if (e == cudaSuccess) e = A.upload(imp->kind, ne, &I.kind);
        if (e == cudaSuccess) e = A.upload(imp->pa, ne, &I.pa);
        if (e == cudaSuccess) e = A.upload(imp->pb, ne, &I.pb);
    }
    if (e != cudaSuccess) { set_err(err, err_len, "qf_gpu_sample: upload", e); return -2; }

    // shots in chunks that fit comfortably in device memory
    size_t free_b = 0, total_b = 0;
    cudaMemGetInfo(&free_b, &total_b);
    const size_t per_shot = size_t(3 * n + hp->nclbits) + size_t(out->words) * 4 * (P.herald ? 2 : 1) + 12 + size_t(out->run_cap) * 4;
    int64_t chunk = int64_t((free_b / 2) / (per_shot ? per_shot : 1));
    if (chunk > (int64_t(1) << 20)) chunk = int64_t(1) << 20;
    if (chunk > nshots) chunk = nshots;
    if (chunk < 1) { set_err(err, err_len, "qf_gpu_sample: not enough device memory", cudaSuccess); return -3; }
    State S{};
    uint8_t* scratch = nullptr; uint32_t* d_flips = nullptr; int32_t* d_ev = nullptr; int32_t* d_nrun = nullptr; uint32_t* d_runs = nullptr;
    S.stride = chunk;
    e = A.alloc(size_t(chunk) * size_t(3 * n + hp->nclbits), &scratch);
    if (e == cudaSuccess) e = A.alloc(size_t(chunk) * size_t(out->words), &d_flips);
    if (e == cudaSuccess) e = A.alloc(size_t(chunk), &d_ev);
    if (e == cudaSuccess) e = A.alloc(size_t(chunk), &d_nrun);
    if (e == cudaSuccess) e = A.alloc(size_t(chunk) * size_t(out->run_cap), &d_runs);
    uint32_t* d_hflags = nullptr; int32_t* d_htrue = nullptr;
    if (P.herald) {
        if (e == cudaSuccess) e = A.alloc(size_t(chunk) * size_t(out->words), &d_hflags);
        if (e == cudaSuccess) e = A.alloc(size_t(chunk), &d_htrue);
    }
    if (e != cudaSuccess) { set_err(err, err_len, "qf_gpu_sample: allocation", e); return -3; }
    S.x = scratch; S.z = scratch + size_t(chunk) * n; S.L = scratch + size_t(chunk) * 2 * n; S.flips = scratch + size_t(chunk) * 3 * n;
    const Out O{d_flips, out->words, d_ev, d_nrun, d_runs, out->run_cap, d_hflags, d_htrue};
    for (int64_t done = 0; done < nshots; done += chunk) {
        const int64_t m = (nshots - done) < chunk ? (nshots - done) : chunk;
        const int threads = 128;
        const int blocks = int((m + threads - 1) / threads);
        sample_kernel<<<blocks, threads>>>(P, I, S, frame_key, shot0 + done, done, m, O);
        e = cudaGetLastError();
        if (e == cudaSuccess) e = cudaDeviceSynchronize();
        if (e != cudaSuccess) { set_err(err, err_len, "qf_gpu_sample: kernel", e); return -4; }
        e = cudaMemcpy(out->flips + done * out->words, d_flips, size_t(m) * size_t(out->words) * 4, cudaMemcpyDeviceToHost);
        if (e == cudaSuccess) e = cudaMemcpy(out->leak_ev + done, d_ev, size_t(m) * 4, cudaMemcpyDeviceToHost);
        if (e == cudaSuccess) e = cudaMemcpy(out->nrun + done, d_nrun, size_t(m) * 4, cudaMemcpyDeviceToHost);
        if (e == cudaSuccess) e = cudaMemcpy(out->runs + done * out->run_cap, d_runs, size_t(m) * size_t(out->run_cap) * 4, cudaMemcpyDeviceToHost);
        if (P.herald) {
            if (e == cudaSuccess) e = cudaMemcpy(out->heralded + done * out->words, d_hflags, size_t(m) * size_t(out->words) * 4, cudaMemcpyDeviceToHost);
            if (e == cudaSuccess) e = cudaMemcpy(out->herald_true + done, d_htrue, size_t(m) * 4, cudaMemcpyDeviceToHost);
        }
        if (e != cudaSuccess) { set_err(err, err_len, "qf_gpu_sample: download", e); return -5; }
    }
    return 0;
}

} // extern "C"
