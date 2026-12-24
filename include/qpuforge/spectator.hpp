// qpuforge — the tunable-coupler CZ with its spectator qubits (issue #36, docs/design/cz-spectators.md)
//
// simulate_cz (pulse.hpp) simulates one pair and its coupler. On the chip the mover and the target have further
// neighbours, each behind its own coupler, which stays parked during the gate. This header adds k such spectators to
// the pair's Hamiltonian and runs a CALIBRATED pair pulse through the larger model; nothing here calibrates a pulse.
//
//   elements:  0 mover (CZSystem::q1), 1 CZ coupler, 2 target (q2), then per spectator j: 3+2j its coupler, 4+2j the
//              spectator qubit. Mover and CZ coupler follow the pulse; every other element keeps its idle bias.
//   coupling:  the pair's G1c, G2c, G12, and per spectator the charge couplings of the (anchor, spectator) pair system
//              exactly as design_pair_system builds it for the chip: anchor-coupler, spectator-coupler and the direct
//              anchor-spectator coupling g12 that nulls that pair's parked |11>-|20> exchange.
//   truncation: the pair as in CZSystem (L1/Lc/L2 = 4/4/4), Lsc levels per spectator coupler, Ls per spectator qubit.
//
// The Hamiltonian conserves the parity of the total level number (every term is a product of two charge operators, and
// the charge operator of a symmetric transmon only connects levels of opposite parity), so it is built and
// diagonalised as two blocks of dim/2. The return ramp is the transpose of the forward ramp (each step exp(-i H tau) is
// symmetric), so only the forward ramp is propagated: M = (U_up C)^T U_flat (U_up C). Both are exact rewrites of what
// simulate_cz does; with the spectators decoupled the result is simulate_cz's to rounding.
#pragma once
#include <exception>
#include "pulse.hpp"

namespace qpuforge {

// A spectator qubit, attached through its own parked coupler to the mover (anchor 0), to the target (anchor 1), or to an
// earlier spectator i (anchor 2 + i, i < this spectator's index; a chain, used for a neighbouring pair, item 5 below).
struct SpectatorQubit {
    int id{-1};                          // chip qubit id (informational)
    int anchor{0};                       // 0: the mover (CZSystem::q1), 1: the target (CZSystem::q2), 2 + i: spectator i
    FluxTransmon q, c;                   // the spectator qubit and its coupler
    double G_ac{0}, G_sc{0}, G_as{0};    // GHz per (n n): anchor-coupler, spectator-coupler, direct anchor-spectator
    double flux_q{0}, flux_c{0};         // idle biases: spectator at its sweet spot, coupler parked at its sweet spot
    double flux_q_move{0};               // extra flux of the spectator qubit at the flat top, following the pair pulse's ramps (0: parked,
                                         // the default). Nonzero models a simultaneous CZ on the spectator's own pair: only its qubit
                                         // moves, its partner and CZ coupler are not simulated (same timing as the pair pulse).
                                         // simulate_simultaneous_cz below simulates the whole neighbouring gate instead.
    int Lq{0}, Lc{0};                    // levels of this qubit / its coupler; 0: SpectatorCZSystem::Ls / Lsc
};

// The direct coupling design_pair_system chooses for a pair (GHz): the parked |11>-|20> exchange nulled.
inline double designed_g12(double f_hi, double a_hi, double f_lo, double a_lo, const CouplerElement& ce) {
    double g12 = 0;
    (void)design_pair_system(f_hi, a_hi, f_lo, a_lo, ce, &g12);
    return g12;
}

// Spectator s next to anchor a, built from the (a, s) pair system with direct coupling g12 (GHz), i.e. the chip's own
// pair model for that coupler: the higher-frequency qubit is that system's q1, as in calibrate_chip_cz.
inline SpectatorQubit make_spectator(int id, int anchor, double f_a, double a_a, double f_s, double a_s, const CouplerElement& ce, double g12) {
    const bool a_hi = f_a >= f_s;
    const CZSystem P = a_hi ? pair_system(f_a, a_a, f_s, a_s, ce, g12) : pair_system(f_s, a_s, f_a, a_a, ce, g12);
    SpectatorQubit s;
    s.id = id; s.anchor = anchor;
    s.q = a_hi ? P.q2 : P.q1;
    s.c = P.c;
    s.G_ac = a_hi ? P.G1c : P.G2c;
    s.G_sc = a_hi ? P.G2c : P.G1c;
    s.G_as = P.G12;
    s.flux_c = P.fluxc_idle;
    return s;
}

// Time stepping: exact exponentials from a dense diagonalisation of each parity block (simulate_cz's method), or a
// Chebyshev expansion on the sparse blocks (for k = 2, where a dense diagonalisation per ramp step is too slow).
// automatic: dense up to 300 kept states, Chebyshev above (the two agree to ~1e-11 in the gate matrix; see tests).
enum class SpectatorPropagator { automatic, dense, chebyshev };

struct SpectatorCZSystem {
    CZSystem pair;                       // the calibrated pair (its truncation is kept)
    std::vector<SpectatorQubit> spec;
    int Ls{3}, Lsc{2};                   // levels per spectator qubit / per spectator coupler
    double spectator_coupling{1};        // lambda: spectator couplings to the coupler x sqrt(lambda), direct coupling x lambda, so the
                                         // designed cancellation of the exchange is kept while every spectator effect goes to 0 with
                                         // lambda (0: decoupled, the infinitely detuned limit)
    int max_excitations{0};              // > 0: keep only states whose levels sum to at most this (0 or less: the full product basis)
    SpectatorPropagator propagator{SpectatorPropagator::automatic};

    int n_spec() const { return int(spec.size()); }
    int n_el() const { return 3 + 2 * n_spec(); }
    std::vector<int> levels() const {
        std::vector<int> L = {pair.L1, pair.Lc, pair.L2}, ncut = {pair.q1.ncut, pair.c.ncut, pair.q2.ncut};
        for (const auto& s : spec) {
            L.push_back(s.Lc != 0 ? s.Lc : Lsc); L.push_back(s.Lq != 0 ? s.Lq : Ls);
            ncut.push_back(s.c.ncut); ncut.push_back(s.q.ncut);
        }
        for (std::size_t e = 0; e < L.size(); ++e) {     // even elements are qubits (|0> and |1> at least), odd ones couplers
            const int least = e % 2 == 0 ? 2 : 1, most = 2 * ncut[e] + 1;                 // most: the charge states of its transmon
            if (L[e] < least || L[e] > most) throw std::invalid_argument("SpectatorCZSystem: element " + std::to_string(e) + " has " + std::to_string(L[e]) +
                                                                         " levels (allowed: " + std::to_string(least) + " to " + std::to_string(most) + ")");
        }
        return L;
    }
    // element index of an anchor (0 mover, 1 target, 2 + i spectator i)
    int anchor_element(int anchor) const { return anchor == 0 ? 0 : (anchor == 1 ? 2 : 4 + 2 * (anchor - 2)); }
    int product_dim() const { int d = 1; for (int l : levels()) d *= l; return d; }
    int dim() const;                     // states kept (both parity blocks)
};

namespace spectator_detail {

struct Coupling { int a, b; double G; };

// Mixed-radix basis (element 0 most significant, as CZSystem::index) split into the two parity blocks; with nmax > 0
// only the states whose levels sum to at most nmax (pos = -1 for the others).
struct Basis {
    std::vector<int> L, stride;
    int D{0};
    std::array<std::vector<int>, 2> states;   // full indices of each block
    std::vector<int> pos, par;                // full index -> position in its block, block
    explicit Basis(const std::vector<int>& levels, int nmax = 0) : L(levels) {
        const int n = int(L.size());
        stride.assign(std::size_t(n), 1);
        for (int e = n - 2; e >= 0; --e) stride[std::size_t(e)] = stride[std::size_t(e) + 1] * L[std::size_t(e) + 1];
        D = stride[0] * L[0];
        pos.resize(std::size_t(D)); par.resize(std::size_t(D));
        for (int x = 0; x < D; ++x) {
            int p = 0;
            for (int e = 0; e < n; ++e) p += digit(x, e);
            par[std::size_t(x)] = p & 1;
            if (nmax > 0 && p > nmax) { pos[std::size_t(x)] = -1; continue; }
            pos[std::size_t(x)] = int(states[std::size_t(p & 1)].size());
            states[std::size_t(p & 1)].push_back(x);
        }
    }
    int digit(int x, int e) const { return (x / stride[std::size_t(e)]) % L[std::size_t(e)]; }
};

// A coupling scale, a flat top or a padding (ns) this little below 0 is a 0 that rounding missed: the end of a scan down to 0,
// the difference of two equal durations. It counts as 0.
constexpr double rounded_zero = -1e-9;

inline std::vector<Coupling> couplings(const SpectatorCZSystem& S) {
    if (!(S.spectator_coupling >= rounded_zero) || !std::isfinite(S.spectator_coupling)) throw std::invalid_argument("SpectatorCZSystem: spectator_coupling must be finite and not negative");
    std::vector<Coupling> c = {{0, 1, S.pair.G1c}, {2, 1, S.pair.G2c}, {0, 2, S.pair.G12}};
    for (int j = 0; j < S.n_spec(); ++j) {
        const auto& s = S.spec[std::size_t(j)];
        if (s.anchor < 0 || s.anchor >= 2 + j) throw std::invalid_argument("SpectatorCZSystem: spectator " + std::to_string(j) + " has anchor " + std::to_string(s.anchor) +
                                                                          " (0 mover, 1 target, 2 + i an earlier spectator i)");
        const int a = S.anchor_element(s.anchor), cj = 3 + 2 * j, sj = 4 + 2 * j;
        const double l = S.spectator_coupling, r = std::sqrt(std::max(0.0, l));
        c.push_back({a, cj, r * s.G_ac}); c.push_back({sj, cj, r * s.G_sc}); c.push_back({a, sj, l * s.G_as});
    }
    std::vector<Coupling> out;
    for (const auto& x : c) if (x.G != 0) out.push_back(x);
    return out;
}

// ramp: the pulse's ramp fraction s in [0, 1] (sin^2 ramps, 1 on the flat top); only a spectator with flux_q_move != 0 follows it.
inline std::vector<ElementSpectrum> spectra(const SpectatorCZSystem& S, double f1, double fc, double ramp = 0) {
    const auto L = S.levels();
    std::vector<ElementSpectrum> sp = {element_spectrum(S.pair.q1, f1, L[0]), element_spectrum(S.pair.c, fc, L[1]),
                                       element_spectrum(S.pair.q2, S.pair.flux2_idle, L[2])};
    for (std::size_t j = 0; j < S.spec.size(); ++j) {
        const auto& s = S.spec[j];
        sp.push_back(element_spectrum(s.c, s.flux_c, L[3 + 2 * j])); sp.push_back(element_spectrum(s.q, s.flux_q + ramp * s.flux_q_move, L[4 + 2 * j]));
    }
    return sp;
}
// The same with every element's flux given (mover, CZ coupler, target, then per spectator its coupler and its qubit).
inline std::vector<ElementSpectrum> spectra_at(const SpectatorCZSystem& S, const std::vector<double>& flux) {
    const auto L = S.levels();
    std::vector<ElementSpectrum> sp = {element_spectrum(S.pair.q1, flux[0], L[0]), element_spectrum(S.pair.c, flux[1], L[1]),
                                       element_spectrum(S.pair.q2, flux[2], L[2])};
    for (std::size_t j = 0; j < S.spec.size(); ++j) {
        sp.push_back(element_spectrum(S.spec[j].c, flux[3 + 2 * j], L[3 + 2 * j])); sp.push_back(element_spectrum(S.spec[j].q, flux[4 + 2 * j], L[4 + 2 * j]));
    }
    return sp;
}

// One parity block of H. Matrix elements between levels of equal parity vanish by symmetry and are left out.
inline std::vector<double> block_hamiltonian(const Basis& B, const std::vector<ElementSpectrum>& sp, const std::vector<Coupling>& cpl, int parity) {
    const auto& st = B.states[std::size_t(parity)];
    const int n = int(st.size()), ne = int(B.L.size());
    std::vector<double> H(std::size_t(n) * n, 0.0);
    for (int r = 0; r < n; ++r) {
        const int x = st[std::size_t(r)];
        double e = 0;
        for (int el = 0; el < ne; ++el) e += sp[std::size_t(el)].E[std::size_t(B.digit(x, el))];
        H[std::size_t(r) * n + r] += e;
        for (const auto& c : cpl) {
            const int xa = B.digit(x, c.a), xb = B.digit(x, c.b);
            const int base = x - xa * B.stride[std::size_t(c.a)] - xb * B.stride[std::size_t(c.b)];
            for (int ia = 1 - (xa & 1); ia < B.L[std::size_t(c.a)]; ia += 2) {
                const double na = c.G * sp[std::size_t(c.a)].n(xa, ia);
                for (int ib = 1 - (xb & 1); ib < B.L[std::size_t(c.b)]; ib += 2) {
                    const int y = base + ia * B.stride[std::size_t(c.a)] + ib * B.stride[std::size_t(c.b)], py = B.pos[std::size_t(y)];
                    if (py >= 0) H[std::size_t(r) * n + std::size_t(py)] += na * sp[std::size_t(c.b)].n(xb, ib);
                }
            }
        }
    }
    return H;
}

struct Eig { std::vector<double> ev, V; int n{0}; };
inline std::array<Eig, 2> diagonalise(const SpectatorCZSystem& S, const Basis& B, const std::vector<Coupling>& cpl, double f1, double fc, double ramp = 0) {
    const auto sp = spectra(S, f1, fc, ramp);
    std::array<Eig, 2> out;
    for (int p = 0; p < 2; ++p) {
        auto& e = out[std::size_t(p)];
        e.n = int(B.states[std::size_t(p)].size());
        e.ev = sym_eigen_tri(block_hamiltonian(B, sp, cpl, p), e.n, e.V);
    }
    return out;
}

// Sparse block of H (rows of the dense block_hamiltonian, zeros left out) for the Chebyshev propagator.
struct Sparse { int n{0}; std::vector<int> row, col; std::vector<double> val; double lo{0}, hi{0}; };
inline Sparse sparse_block(const Basis& B, const std::vector<ElementSpectrum>& sp, const std::vector<Coupling>& cpl, int parity) {
    const auto& st = B.states[std::size_t(parity)];
    const int ne = int(B.L.size());
    Sparse M; M.n = int(st.size());
    M.row.push_back(0);
    M.lo = 1e300; M.hi = -1e300;
    for (int r = 0; r < M.n; ++r) {
        const int x = st[std::size_t(r)];
        double e = 0, rad = 0;
        for (int el = 0; el < ne; ++el) e += sp[std::size_t(el)].E[std::size_t(B.digit(x, el))];
        M.col.push_back(r); M.val.push_back(e);
        for (const auto& c : cpl) {
            const int xa = B.digit(x, c.a), xb = B.digit(x, c.b);
            const int base = x - xa * B.stride[std::size_t(c.a)] - xb * B.stride[std::size_t(c.b)];
            for (int ia = 1 - (xa & 1); ia < B.L[std::size_t(c.a)]; ia += 2) {
                const double na = c.G * sp[std::size_t(c.a)].n(xa, ia);
                for (int ib = 1 - (xb & 1); ib < B.L[std::size_t(c.b)]; ib += 2) {
                    const int y = base + ia * B.stride[std::size_t(c.a)] + ib * B.stride[std::size_t(c.b)], py = B.pos[std::size_t(y)];
                    if (py < 0) continue;
                    const double v = na * sp[std::size_t(c.b)].n(xb, ib);
                    M.col.push_back(py); M.val.push_back(v); rad += std::abs(v);
                }
            }
        }
        M.row.push_back(int(M.col.size()));
        M.lo = std::min(M.lo, e - rad); M.hi = std::max(M.hi, e + rad);     // Gershgorin bounds of the spectrum
    }
    return M;
}

// J_0..J_K(x) by Miller's backward recurrence, normalised with J_0 + 2 sum J_2m = 1.
inline std::vector<double> bessel_j_all(int K, double x) {
    std::vector<double> J(std::size_t(K) + 1, 0.0);
    if (x == 0) { J[0] = 1; return J; }
    const int M = 2 * ((std::max(K, int(x)) + 30 + int(std::sqrt(40.0 * std::max(K, int(x))))) / 2);
    double jp = 0, j = 1e-300, norm = 0;
    for (int m = M; m > 0; --m) {
        const double jm = 2.0 * m / x * j - jp;
        jp = j; j = jm;
        if (m - 1 <= K) J[std::size_t(m) - 1] = j;
        if ((m - 1) % 2 == 0) norm += (m - 1 == 0 ? 1.0 : 2.0) * j;
        if (std::abs(j) > 1e250) {             // rescale everything kept so far
            jp *= 1e-250; j *= 1e-250; norm *= 1e-250;
            for (int i = m - 1; i <= K; ++i) J[std::size_t(i)] *= 1e-250;
        }
    }
    for (auto& v : J) v /= norm;
    return J;
}

// p <- exp(-i 2 pi H tau) p by a Chebyshev expansion on the Gershgorin interval, in pieces of at most 40 rad of
// expansion argument; the series is cut where the Bessel coefficients are below 1e-17 of the leading one.
inline void chebyshev_evolve(const Sparse& H, std::vector<cplx>& p, double tau) {
    const double c = 0.5 * (H.hi + H.lo), r = 0.5 * (H.hi - H.lo) * 1.001 + 1e-9;
    const double xtot = 2 * PI * tau * r;
    const int pieces = std::max(1, int(std::ceil(xtot / 40.0)));
    const double x = xtot / pieces, phase = 2 * PI * tau * c / pieces;
    int K = int(std::ceil(x + 10 * std::cbrt(x) + 20));
    const auto J = bessel_j_all(K, x);
    while (K > 1 && std::abs(J[std::size_t(K)]) < 1e-17) --K;
    const int n = H.n;
    std::vector<cplx> t0(static_cast<std::size_t>(n)), t1(static_cast<std::size_t>(n)), t2(static_cast<std::size_t>(n)), acc(static_cast<std::size_t>(n));
    auto apply = [&](const std::vector<cplx>& in, std::vector<cplx>& out) {   // out = (H - c) / r in
        for (int i = 0; i < n; ++i) {
            cplx s = -c * in[std::size_t(i)];
            for (int q = H.row[std::size_t(i)]; q < H.row[std::size_t(i) + 1]; ++q) s += H.val[std::size_t(q)] * in[std::size_t(H.col[std::size_t(q)])];
            out[std::size_t(i)] = s / r;
        }
    };
    const cplx mi(0, -1);
    for (int piece = 0; piece < pieces; ++piece) {
        t0 = p;
        apply(t0, t1);
        cplx ik = mi;                                       // (-i)^k
        for (int i = 0; i < n; ++i) acc[std::size_t(i)] = J[0] * t0[std::size_t(i)] + 2.0 * J[1] * ik * t1[std::size_t(i)];
        for (int kk = 2; kk <= K; ++kk) {
            apply(t1, t2);
            ik *= mi;
            const cplx w = 2.0 * J[std::size_t(kk)] * ik;
            for (int i = 0; i < n; ++i) { t2[std::size_t(i)] = 2.0 * t2[std::size_t(i)] - t0[std::size_t(i)]; acc[std::size_t(i)] += w * t2[std::size_t(i)]; }
            t0.swap(t1); t1.swap(t2);
        }
        const cplx ph = std::exp(cplx(0, -phase));
        for (int i = 0; i < n; ++i) p[std::size_t(i)] = acc[std::size_t(i)] * ph;
    }
}

// Computational index c of the 2+k qubits: bit k+1 the mover, bit k the target, bit k-1-j spectator j.
inline int bare_index(const SpectatorCZSystem& S, const Basis& B, int c) {
    const int k = S.n_spec();
    int x = ((c >> (k + 1)) & 1) * B.stride[0] + ((c >> k) & 1) * B.stride[2];
    for (int j = 0; j < k; ++j) x += ((c >> (k - 1 - j)) & 1) * B.stride[std::size_t(4 + 2 * j)];
    return x;
}

}   // namespace spectator_detail

inline int SpectatorCZSystem::dim() const {
    const spectator_detail::Basis B(levels(), max_excitations);
    return int(B.states[0].size() + B.states[1].size());
}

// Dressed computational states of the 2+k qubits (couplers in 0) at the given fluxes of mover and CZ coupler.
struct SpectatorDressed {
    int nq{0};
    std::vector<int> block;                   // parity block of each computational state
    std::vector<double> E, weight;            // energy (GHz), weight of the bare state in the dressed one
    std::vector<std::vector<double>> vec;     // dressed vector within its block
};
inline SpectatorDressed spectator_dressed(const SpectatorCZSystem& S, double f1, double fc) {
    using namespace spectator_detail;
    if (S.max_excitations > 0 && S.max_excitations < 4 + S.n_spec())
        throw std::invalid_argument("spectator_dressed: max_excitations must be 0 or at least 4 + k (computational states + 2)");
    const Basis B(S.levels(), S.max_excitations);
    const auto eig = diagonalise(S, B, couplings(S), f1, fc);
    SpectatorDressed d;
    d.nq = 2 + S.n_spec();
    const int nc = 1 << d.nq;
    std::array<std::vector<int>, 2> rows;     // of the computational states in each parity block
    for (int c = 0; c < nc; ++c) {
        const std::size_t x = std::size_t(bare_index(S, B, c));
        rows[std::size_t(B.par[x])].push_back(B.pos[x]);
    }
    const std::array<std::vector<int>, 2> columns = {dressed_columns(eig[0].V, eig[0].n, rows[0]), dressed_columns(eig[1].V, eig[1].n, rows[1])};
    std::array<std::size_t, 2> next{0, 0};
    for (int c = 0; c < nc; ++c) {
        const int p = B.par[std::size_t(bare_index(S, B, c))];
        const auto& e = eig[std::size_t(p)];
        const int r0 = rows[std::size_t(p)][next[std::size_t(p)]], best = columns[std::size_t(p)][next[std::size_t(p)]++];
        const double a0 = e.V[std::size_t(r0) * e.n + best];
        d.block.push_back(p); d.E.push_back(e.ev[std::size_t(best)]); d.weight.push_back(a0 * a0);
        std::vector<double> v(std::size_t(e.n));
        for (int r = 0; r < e.n; ++r) v[std::size_t(r)] = e.V[std::size_t(r) * e.n + best];
        d.vec.push_back(std::move(v));
    }
    return d;
}

namespace spectator_detail {
// What the search for the |11> <-> |20> crossing needs: anchors that exist, the mover's |2>, and the states that dress both.
inline void check_crossing(const SpectatorCZSystem& S, double fluxc_on) {
    (void)couplings(S);
    if (S.levels()[0] < 3) throw std::invalid_argument("spectator_cz_crossing: the |11>-|20> crossing needs 3 levels of the mover");
    if (S.max_excitations > 0 && S.max_excitations < 4)      // with 2 or 3 the shift by a spectator is about 20 % too small
        throw std::invalid_argument("spectator_cz_crossing: max_excitations must be 0 or at least 4 (|11> and |20> + 2)");
    if (!std::isfinite(fluxc_on)) throw std::invalid_argument("spectator_cz_crossing: fluxc_on must be finite");
}
}   // namespace spectator_detail

// The |11> <-> |20> avoided crossing of the pair (spectators in 0) with the CZ coupler at fluxc_on: mover flux at the
// minimum gap, and the gap (GHz). The search brackets the pair-only crossing (cz_avoided_crossing) by +-0.015 Phi0.
inline std::pair<double, double> spectator_cz_crossing(const SpectatorCZSystem& S, double fluxc_on) {
    using namespace spectator_detail;
    check_crossing(S, fluxc_on);
    const Basis B(S.levels(), S.max_excitations);
    const auto cpl = couplings(S);
    const int b11 = B.pos[std::size_t(B.stride[0] + B.stride[2])], b20 = B.pos[std::size_t(2 * B.stride[0])];   // both in the even block
    auto gap = [&](double f1) {
        const auto sp = spectra(S, f1, fluxc_on);
        const int n = int(B.states[0].size());
        std::vector<double> V;
        const auto ev = sym_eigen_tri(block_hamiltonian(B, sp, cpl, 0), n, V);
        std::vector<std::pair<double, int>> w;
        for (int m = 0; m < n; ++m) w.push_back({V[std::size_t(b11) * n + m] * V[std::size_t(b11) * n + m] + V[std::size_t(b20) * n + m] * V[std::size_t(b20) * n + m], m});
        std::partial_sort(w.begin(), w.begin() + 2, w.end(), [](const auto& u, const auto& v) { return u > v; });
        return std::abs(ev[std::size_t(w[0].second)] - ev[std::size_t(w[1].second)]);
    };
    const double x0 = cz_avoided_crossing(S.pair, fluxc_on).first;
    double a = std::max(0.0, x0 - 0.015), b = std::min(0.49, x0 + 0.015);
    const double gr = (std::sqrt(5.0) - 1) / 2;
    double x1 = b - gr * (b - a), x2 = a + gr * (b - a), g1 = gap(x1), g2 = gap(x2);
    for (int it = 0; it < 45; ++it) {
        if (g1 < g2) { b = x2; x2 = x1; g2 = g1; x1 = b - gr * (b - a); g1 = gap(x1); }
        else { a = x1; x1 = x2; g1 = g2; x2 = a + gr * (b - a); g2 = gap(x2); }
    }
    const double xm = 0.5 * (a + b);
    return {xm, gap(xm)};
}

// The calibrated pair pulse carried over to the spectator model. The extra parked couplers pull the mover's levels down
// by ~g_qc^2/Delta (~10 MHz each), so a pulse defined in flux would miss the |11>-|20> interaction point by that much: a
// static offset that any calibration on the chip removes. The mover's interaction flux is therefore moved by the shift
// of the |11>-|20> crossing (spectators in 0, CZ coupler at its "on" flux): an eigenvalue landmark, no time evolution,
// no spectator states and no optimiser. Ramps, flat top and coupler flux are left as calibrated.
// additive: the sum of the shifts with one spectator at a time (second-order dressing shifts add; for k = 2, where the
// crossing search on the full model would need ~50 dense diagonalisations of the largest block). A spectator chained behind
// another one is left out of that sum: it shifts the crossing at higher order only. The search runs between 0 and half a flux
// quantum; a pulse to a negative flux is its mirror image and moves the other way (the spectrum repeats every flux quantum).
inline CZPulse carry_pulse(const SpectatorCZSystem& S, const CZPulse& P, double* shift = nullptr, bool additive = false) {
    spectator_detail::check_crossing(S, P.fluxc_on);
    const double x_pair = cz_avoided_crossing(S.pair, P.fluxc_on).first;
    double d = 0;
    if (!additive) d = spectator_cz_crossing(S, P.fluxc_on).first - x_pair;
    else for (const auto& s : S.spec) if (s.anchor < 2) { SpectatorCZSystem one = S; one.spec = {s}; d += spectator_cz_crossing(one, P.fluxc_on).first - x_pair; }
    if (std::remainder(P.flux1_int, 1.0) < 0) d = -d;
    if (shift) *shift = d;
    CZPulse q = P;
    q.flux1_int += d;
    return q;
}

struct SpectatorCZResult {
    int k{0};
    double duration_ns{0};
    std::vector<cplx> M;                       // 2^(2+k) square computational block, rows = output, single-qubit rotating frame
    std::vector<double> E;                     // idle dressed energies of the computational states (GHz)
    double min_weight{1};                      // smallest bare weight of an idle dressed computational state
    // pair block for each spectator computational state sigma (index 0..2^k-1, bit k-1-j = spectator j), with
    // simulate_cz's convention (free Z on mover and target nulling the |00>, |01>, |10> phases):
    std::vector<double> fid_sigma, leak_sigma, cphase_sigma;   // Z corrections fitted for that sigma
    std::vector<double> fid_sigma_common;      // Z corrections fitted with the spectators in 0 (what a calibration sets)
    std::vector<double> err_2q_sigma;          // that block alone, free Z chosen to maximise the overlap: (4 (1 - F_pro) + leakage) / 5
    double fid_pair{0};                        // mean of fid_sigma_common: spectators traced out over their computational states
    // the whole register (2+k qubits) against CZ x identity, free Z on every qubit (chosen to maximise the overlap):
    double fid_full{0}, fpro_full{0}, leak_full{0};
    double err_2q_equiv{0};                    // (4 (1 - F_pro) + leakage) / 5: the same error expressed as a 2q average infidelity
    std::vector<double> zz_phase, zz_idle_GHz; // per spectator: mover-spectator conditional phase of the gate (target, others in 0), idle ZZ
    std::vector<double> zz_phase_excess;       // zz_phase + 2 pi ZZ_idle T: what the gate adds to the idle ZZ phase
};

// Pair-block metrics with simulate_cz's convention, given the free-Z phases (th0 global, th1 mover, th2 target).
struct CZBlockMetrics { double fidelity{0}, leakage{0}, cphase{0}; };
inline std::array<double, 3> cz_block_z_phases(const std::array<std::array<cplx, 4>, 4>& M) {
    const double th0 = std::arg(M[0][0]);
    return {th0, std::arg(M[2][2]) - th0, std::arg(M[1][1]) - th0};
}
inline CZBlockMetrics cz_block_metrics(const std::array<std::array<cplx, 4>, 4>& M, const std::array<double, 3>& th) {
    const int x1[4] = {0, 0, 1, 1}, x2[4] = {0, 1, 0, 1};
    std::array<std::array<cplx, 4>, 4> Mc = M;
    for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) Mc[std::size_t(i)][std::size_t(j)] *= std::exp(cplx(0, -(th[0] + x1[i] * th[1] + x2[i] * th[2])));
    double tr_mm = 0;
    for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) tr_mm += std::norm(Mc[std::size_t(i)][std::size_t(j)]);
    const cplx tr = Mc[0][0] + Mc[1][1] + Mc[2][2] - Mc[3][3];
    CZBlockMetrics r;
    r.fidelity = (std::norm(tr) + tr_mm) / 20.0;
    r.leakage = 1 - tr_mm / 4;
    double ph = std::arg(Mc[3][3]);
    if (ph < 0) ph += 2 * PI;
    r.cphase = ph;
    return r;
}

// |Tr(T^dag Z(theta) M)| maximised over free single-qubit Z rotations on all nq qubits, for a diagonal target with
// phases target_phase (coordinate ascent: each theta_q in closed form given the others, until nothing moves).
// Returns the process fidelity |Tr|^2 / d^2; leakage = 1 - Tr(M M^dag) / d.
inline double process_fidelity_free_z(const std::vector<cplx>& M, int nq, const std::vector<double>& target_phase, double* leakage = nullptr) {
    const int d = 1 << nq;
    std::vector<cplx> a(static_cast<std::size_t>(d));
    double tr_mm = 0;
    for (int c = 0; c < d; ++c) a[std::size_t(c)] = M[std::size_t(c) * d + c] * std::exp(cplx(0, -target_phase[std::size_t(c)]));
    for (const auto& z : M) tr_mm += std::norm(z);
    std::vector<double> th(static_cast<std::size_t>(nq), 0.0);
    for (int q = 0; q < nq; ++q) th[std::size_t(q)] = std::arg(a[std::size_t(1) << q]) - std::arg(a[0]);   // null the single excitations
    auto rot = [&](int c, int skip) { double s = 0; for (int q = 0; q < nq; ++q) if (q != skip && ((c >> q) & 1)) s += th[std::size_t(q)]; return std::exp(cplx(0, -s)); };
    for (int sweep = 0; sweep < 200; ++sweep) {
        double moved = 0;
        for (int q = 0; q < nq; ++q) {
            cplx A0 = 0, A1 = 0;
            for (int c = 0; c < d; ++c) ((c >> q) & 1 ? A1 : A0) += a[std::size_t(c)] * rot(c, q);
            if (std::abs(A1) == 0 || std::abs(A0) == 0) continue;
            const double t = std::arg(A1) - std::arg(A0);
            moved = std::max(moved, std::abs(std::remainder(t - th[std::size_t(q)], 2 * PI)));
            th[std::size_t(q)] = t;
        }
        if (moved < 1e-14) break;
    }
    cplx tr = 0;
    for (int c = 0; c < d; ++c) tr += a[std::size_t(c)] * rot(c, -1);
    if (leakage) *leakage = 1 - tr_mm / d;
    return std::norm(tr) / (double(d) * d);
}

namespace spectator_detail {
// The metrics of SpectatorCZResult from R.M (and R.k, R.duration_ns): pair blocks per spectator state, the whole register
// against the diagonal target with phases tph, and the mover-spectator conditional phases.
inline void finish_result(SpectatorCZResult& R, const SpectatorDressed& d0, const std::vector<double>& tph) {
    const int k = R.k, nq = 2 + k, nc = 1 << nq;
    // pair blocks per spectator state
    const int ns = 1 << k;
    auto block = [&](int sigma) {
        std::array<std::array<cplx, 4>, 4> m{};
        for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) m[std::size_t(i)][std::size_t(j)] = R.M[std::size_t((i << k) | sigma) * nc + std::size_t((j << k) | sigma)];
        return m;
    };
    const auto th0 = cz_block_z_phases(block(0));
    for (int sg = 0; sg < ns; ++sg) {
        const auto m = block(sg);
        const auto own = cz_block_metrics(m, cz_block_z_phases(m));
        R.fid_sigma.push_back(own.fidelity); R.leak_sigma.push_back(own.leakage); R.cphase_sigma.push_back(own.cphase);
        R.fid_sigma_common.push_back(cz_block_metrics(m, th0).fidelity);
        std::vector<cplx> m4(16);
        for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) m4[std::size_t(i) * 4 + j] = m[std::size_t(i)][std::size_t(j)];
        double l4 = 0;
        const double fp4 = process_fidelity_free_z(m4, 2, {0, 0, 0, PI}, &l4);
        R.err_2q_sigma.push_back((4 * (1 - fp4) + l4) / 5);
        R.fid_pair += R.fid_sigma_common.back() / ns;
    }
    // whole register
    R.fpro_full = process_fidelity_free_z(R.M, nq, tph, &R.leak_full);
    const double dd = double(nc);
    R.fid_full = (dd * R.fpro_full + (1 - R.leak_full)) / (dd + 1);
    R.err_2q_equiv = (4 * (1 - R.fpro_full) + R.leak_full) / 5;
    // mover-spectator conditional phase (target and the other spectators in 0)
    for (int j = 0; j < k; ++j) {
        const int bm = 1 << (k + 1), bs = 1 << (k - 1 - j);
        auto ph = [&](int c) { return std::arg(R.M[std::size_t(c) * nc + c]); };
        const double z = std::remainder(ph(bm | bs) - ph(bm) - ph(bs) + ph(0), 2 * PI);
        const double zeta = d0.E[std::size_t(bm | bs)] - d0.E[std::size_t(bm)] - d0.E[std::size_t(bs)] + d0.E[0];
        R.zz_phase.push_back(z); R.zz_idle_GHz.push_back(zeta);
        R.zz_phase_excess.push_back(std::remainder(z + 2 * PI * zeta * R.duration_ns, 2 * PI));
    }
}
}   // namespace spectator_detail

// Run a pulse (already carried over, see carry_pulse) through the spectator model. dt: ramp step, as simulate_cz.
inline SpectatorCZResult simulate_cz_spectators(const SpectatorCZSystem& S, const CZPulse& P, double dt = 0.1) {
    using namespace spectator_detail;
    const Basis B(S.levels(), S.max_excitations);
    const auto cpl = couplings(S);
    const int k = S.n_spec(), nq = 2 + k, nc = 1 << nq;
    const auto d0 = spectator_dressed(S, S.pair.flux1_idle, S.pair.fluxc_idle);
    std::vector<std::vector<cplx>> phi(static_cast<std::size_t>(nc));
    for (int c = 0; c < nc; ++c) phi[std::size_t(c)].assign(d0.vec[std::size_t(c)].begin(), d0.vec[std::size_t(c)].end());
    std::vector<cplx> tmp, work;
    auto evolve = [&](const Eig& e, std::vector<cplx>& p, double tau) {
        const int n = e.n;
        tmp.assign(std::size_t(n), 0.0); work.assign(std::size_t(n), 0.0);
        for (int m = 0; m < n; ++m) {                // tmp = V^T p
            cplx acc = 0;
            for (int r = 0; r < n; ++r) acc += e.V[std::size_t(r) * n + m] * p[std::size_t(r)];
            tmp[std::size_t(m)] = acc * std::exp(cplx(0, -2 * PI * e.ev[std::size_t(m)] * tau));
        }
        for (int r = 0; r < n; ++r) {                // p = V tmp
            cplx acc = 0;
            for (int m = 0; m < n; ++m) acc += e.V[std::size_t(r) * n + m] * tmp[std::size_t(m)];
            work[std::size_t(r)] = acc;
        }
        p.swap(work);
    };
    auto f1_at = [&](double s) { return S.pair.flux1_idle + s * (P.flux1_int - S.pair.flux1_idle); };
    auto fc_at = [&](double s) { return S.pair.fluxc_idle + s * (P.fluxc_on - S.pair.fluxc_idle); };
    const bool cheb = S.propagator == SpectatorPropagator::chebyshev || (S.propagator == SpectatorPropagator::automatic && int(B.states[0].size() + B.states[1].size()) > 300);
    auto step = [&](double s, double tau, std::vector<std::vector<cplx>>& vs) {
        if (cheb) {
            const auto sp = spectra(S, f1_at(s), fc_at(s), s);
            const std::array<Sparse, 2> H = {sparse_block(B, sp, cpl, 0), sparse_block(B, sp, cpl, 1)};
            for (int c = 0; c < nc; ++c) chebyshev_evolve(H[std::size_t(d0.block[std::size_t(c)])], vs[std::size_t(c)], tau);
        } else {
            const auto eig = diagonalise(S, B, cpl, f1_at(s), fc_at(s), s);
            for (int c = 0; c < nc; ++c) evolve(eig[std::size_t(d0.block[std::size_t(c)])], vs[std::size_t(c)], tau);
        }
    };
    const int nr = std::max(1, int(std::ceil(P.t_rise / dt)));
    const double h = P.t_rise / nr;
    for (int kk = 0; kk < nr; ++kk) {
        const double x = (kk + 0.5) * h / P.t_rise;
        step(std::pow(std::sin(PI * x / 2), 2), h, phi);
    }
    std::vector<std::vector<cplx>> w = phi;          // U_flat (U_up C)
    if (P.t_flat > 0) step(1.0, P.t_flat, w);
    SpectatorCZResult R;
    R.k = k; R.duration_ns = P.duration(); R.E = d0.E;
    R.min_weight = *std::min_element(d0.weight.begin(), d0.weight.end());
    // single-qubit rotating frame of the dressed idle frequencies (no ZZ absorbed, as simulate_cz)
    std::vector<double> Ef(static_cast<std::size_t>(nc));
    for (int c = 0; c < nc; ++c) {
        double e = d0.E[0];
        for (int q = 0; q < nq; ++q) if ((c >> q) & 1) e += d0.E[std::size_t(1) << q] - d0.E[0];
        Ef[std::size_t(c)] = e;
    }
    R.M.assign(std::size_t(nc) * nc, 0.0);
    for (int i = 0; i < nc; ++i) for (int j = 0; j < nc; ++j) {
        if (d0.block[std::size_t(i)] != d0.block[std::size_t(j)]) continue;
        cplx acc = 0;                                // (U_up c_i)^T U_flat (U_up c_j): no conjugation
        for (std::size_t r = 0; r < phi[std::size_t(i)].size(); ++r) acc += phi[std::size_t(i)][r] * w[std::size_t(j)][r];
        R.M[std::size_t(i) * nc + j] = acc * std::exp(cplx(0, 2 * PI * Ef[std::size_t(i)] * R.duration_ns));
    }
    std::vector<double> tph(static_cast<std::size_t>(nc), 0.0);
    for (int c = 0; c < nc; ++c) if (((c >> (k + 1)) & 1) && ((c >> k) & 1)) tph[std::size_t(c)] = PI;
    finish_result(R, d0, tph);
    return R;
}

// The pair-only gate in the same whole-register metric: simulate_cz's computational block with free Z chosen to
// maximise the overlap (simulate_cz's own fidelity nulls three phases instead, which can only be lower).
inline double cz_err_2q_free_z(const CZResult& r) {
    std::vector<cplx> M(16);
    for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) M[std::size_t(i) * 4 + j] = r.M[std::size_t(i)][std::size_t(j)];
    double leak = 0;
    const double fpro = process_fidelity_free_z(M, 2, {0, 0, 0, PI}, &leak);
    return (4 * (1 - fpro) + leak) / 5;
}

// Single passage through a mover-spectator |1_m 1_s> <-> |2_m 0_s> crossing on the forward ramp (target and the other
// spectators in 0): the simulated transfer, and the Landau-Zener prediction from the minimum gap along the ramp and the
// sweep rate of the diabatic detuning there (mover f12 slope times the flux speed of the sin^2 ramp).
struct SpectatorCrossing {
    bool found{false};
    double s{0}, flux{0}, gap_GHz{0}, rate_GHz_per_ns{0};
    double p_lz{0};          // 1 - exp(-pi^2 gap^2 / v): transfer of one passage (pi^2 gap^2 / v for a small gap)
    double p_sim{0};         // simulated population that reached |2_m 0_t 0_s> by the end of the forward ramp, where the
                             // mover sits on the CZ resonance: the two dressed states spanning {|2_m 0_t>, |1_m 1_t>} (spectators in 0)
};
inline SpectatorCrossing spectator_crossing(const SpectatorCZSystem& S, const CZPulse& P, int j, double dt = 0.1) {
    using namespace spectator_detail;
    SpectatorCrossing X;
    const Basis B(S.levels(), S.max_excitations);
    const auto cpl = couplings(S);
    const int k = S.n_spec();
    const int xa = B.stride[0] + B.stride[std::size_t(4 + 2 * j)];     // |1_m 0_t 1_s>   (even block)
    const int xb = 2 * B.stride[0];                                     // |2_m 0_t 0_s>
    const int ra = B.pos[std::size_t(xa)], rb = B.pos[std::size_t(xb)], n = int(B.states[0].size());
    auto fl = [&](double s) { return std::make_pair(S.pair.flux1_idle + s * (P.flux1_int - S.pair.flux1_idle), S.pair.fluxc_idle + s * (P.fluxc_on - S.pair.fluxc_idle)); };
    auto gap = [&](double s, std::vector<double>* Vout = nullptr, std::vector<double>* evout = nullptr) {
        const auto f = fl(s);
        std::vector<double> V;
        const auto ev = sym_eigen_tri(block_hamiltonian(B, spectra(S, f.first, f.second), cpl, 0), n, V);
        std::vector<std::pair<double, int>> w;
        for (int m = 0; m < n; ++m) w.push_back({V[std::size_t(ra) * n + m] * V[std::size_t(ra) * n + m] + V[std::size_t(rb) * n + m] * V[std::size_t(rb) * n + m], m});
        std::partial_sort(w.begin(), w.begin() + 2, w.end(), [](const auto& u, const auto& v) { return u > v; });
        if (Vout) *Vout = V;
        if (evout) *evout = ev;
        return std::abs(ev[std::size_t(w[0].second)] - ev[std::size_t(w[1].second)]);
    };
    // bare resonance on the ramp: mover f12(flux) = spectator f01, then the minimum gap around it
    const auto& sq = S.spec[std::size_t(j)];
    const double fs = sq.q.f01(sq.flux_q);
    auto f12 = [&](double s) { const auto e = element_spectrum(S.pair.q1, fl(s).first, 3); return e.E[2] - e.E[1]; };
    if ((f12(0) - fs) * (f12(1) - fs) > 0) return X;
    double lo = 0, hi = 1;
    for (int it = 0; it < 60; ++it) { const double mid = 0.5 * (lo + hi); ((f12(mid) - fs) * (f12(0) - fs) > 0 ? lo : hi) = mid; }
    double a = std::max(0.0, 0.5 * (lo + hi) - 0.05), b = std::min(1.0, 0.5 * (lo + hi) + 0.05);
    const double gr = (std::sqrt(5.0) - 1) / 2;
    double x1 = b - gr * (b - a), x2 = a + gr * (b - a), g1 = gap(x1), g2 = gap(x2);
    for (int it = 0; it < 50; ++it) {
        if (g1 < g2) { b = x2; x2 = x1; g2 = g1; x1 = b - gr * (b - a); g1 = gap(x1); }
        else { a = x1; x1 = x2; g1 = g2; x2 = a + gr * (b - a); g2 = gap(x2); }
    }
    X.found = true;
    X.s = 0.5 * (a + b); X.flux = fl(X.s).first; X.gap_GHz = gap(X.s);
    const double hs = 1e-5, dsdt = PI / P.t_rise * std::sqrt(X.s * (1 - X.s));
    X.rate_GHz_per_ns = std::abs(f12(X.s + hs) - f12(X.s - hs)) / (2 * hs) * dsdt;
    X.p_lz = 1 - std::exp(-PI * PI * X.gap_GHz * X.gap_GHz / X.rate_GHz_per_ns);
    // simulated forward ramp from the dressed |1_m 0_t 1_s>
    const auto d0 = spectator_dressed(S, S.pair.flux1_idle, S.pair.fluxc_idle);
    const int c0 = (1 << (k + 1)) | (1 << (k - 1 - j));
    std::vector<cplx> p(d0.vec[std::size_t(c0)].begin(), d0.vec[std::size_t(c0)].end()), tmp(static_cast<std::size_t>(n)), work(static_cast<std::size_t>(n));
    const int nr = std::max(1, int(std::ceil(P.t_rise / dt)));
    const double h = P.t_rise / nr;
    for (int kk = 0; kk < nr; ++kk) {
        const double x = (kk + 0.5) * h / P.t_rise;
        const auto f = fl(std::pow(std::sin(PI * x / 2), 2));
        std::vector<double> V;
        const auto ev = sym_eigen_tri(block_hamiltonian(B, spectra(S, f.first, f.second), cpl, 0), n, V);
        for (int m = 0; m < n; ++m) {
            cplx acc = 0;
            for (int r = 0; r < n; ++r) acc += V[std::size_t(r) * n + m] * p[std::size_t(r)];
            tmp[std::size_t(m)] = acc * std::exp(cplx(0, -2 * PI * ev[std::size_t(m)] * h));
        }
        for (int r = 0; r < n; ++r) { cplx acc = 0; for (int m = 0; m < n; ++m) acc += V[std::size_t(r) * n + m] * tmp[std::size_t(m)]; work[std::size_t(r)] = acc; }
        p.swap(work);
    }
    std::vector<double> V, ev;
    (void)gap(1.0, &V, &ev);
    const int rc = B.pos[std::size_t(B.stride[0] + B.stride[2])];       // |1_m 1_t 0_s>
    std::vector<std::pair<double, int>> w;
    for (int m = 0; m < n; ++m) w.push_back({V[std::size_t(rb) * n + m] * V[std::size_t(rb) * n + m] + V[std::size_t(rc) * n + m] * V[std::size_t(rc) * n + m], m});
    std::partial_sort(w.begin(), w.begin() + 2, w.end(), [](const auto& u, const auto& v) { return u > v; });
    for (int t = 0; t < 2; ++t) {
        cplx acc = 0;
        for (int r = 0; r < n; ++r) acc += V[std::size_t(r) * n + w[std::size_t(t)].second] * p[std::size_t(r)];
        X.p_sim += std::norm(acc);
    }
    return X;
}

}   // namespace qpuforge

namespace qpuforge {

// q36 budget term (declared in pulse.hpp; calibrate_chip_cz uses it when ChipDesign::spectators is on). The calibrated
// pair pulse with ONE spectator (k = 1; Ls = 3, Lsc = 4, levels summing to at most 7), carried over by the crossing
// shift (carry_pulse). Everything is relative to the same model with the spectator in |0>, which is what a calibration
// on the chip sees, so the static dressing the carry-over leaves is not counted:
//   leak     = leakage averaged over the 8 register states - leakage of the pair block with the spectator in 0
//   err_2q   = register error (4 (1 - F_pro) + leakage) / 5, free Z on all three qubits - the same for that pair block
//   err_ctrl = err_2q - leak, the non-leakage part (as err_coherent - leakage in calibrate_chip_cz)
// each floored at 0.
inline CZSpectatorTerm cz_spectator_term(const CZSystem& pair, const CZPulse& P, int anchor, double f_anchor, double a_anchor, double f_s,
                                         double a_s, const CouplerElement& ce, double g12) {
    SpectatorCZSystem S;
    S.pair = pair; S.Ls = 3; S.Lsc = 4; S.max_excitations = 7;
    S.spec.push_back(make_spectator(-1, anchor, f_anchor, a_anchor, f_s, a_s, ce, g12));
    CZSpectatorTerm t;
    const CZPulse Pc = carry_pulse(S, P, &t.flux_shift);
    const auto r = simulate_cz_spectators(S, Pc, CZModel::dt_ns);
    t.leak = std::max(0.0, r.leak_full - r.leak_sigma[0]);
    t.err_2q = std::max(0.0, r.err_2q_equiv - r.err_2q_sigma[0]);
    t.err_ctrl = std::max(0.0, t.err_2q - t.leak);
    return t;
}

// ====================================================================================================================
// Issue #36 item 5: simultaneous CZs on neighbouring pairs, and the spectator effect of flux-line distortion tails.
// Both need more than one pulse shape, so the gate is run as a piecewise-constant DRIVE of every element and propagated
// forward (no transpose trick): M = <c_i| U |c_j> with the same idle dressed states, rotating frame and metrics as
// simulate_cz_spectators, which a drive built from one pulse reproduces to rounding (tests: cz_simultaneous).
// ====================================================================================================================

struct SpectatorDrive {
    std::vector<double> h;                       // step lengths (ns)
    std::vector<std::vector<double>> flux;       // per step: the flux of every element, in SpectatorCZSystem element order
    double duration() const { double t = 0; for (double x : h) t += x; return t; }
};

// Every element at its idle bias.
inline std::vector<double> spectator_idle_flux(const SpectatorCZSystem& S) {
    std::vector<double> f = {S.pair.flux1_idle, S.pair.fluxc_idle, S.pair.flux2_idle};
    for (const auto& s : S.spec) { f.push_back(s.flux_c); f.push_back(s.flux_q); }
    return f;
}

namespace spectator_detail {
constexpr double max_drive_ns = 1e7;             // 10 ms, far above any gate: keeps every count of steps or of Chebyshev pieces an int
// The number of steps of at most dt that cover a length t > 0 (an infinite dt: one step). A count that is not a number or
// far too large is refused: converting it to int would be undefined.
inline int step_count(double t, double dt, const char* what) {
    const double n = std::ceil(t / dt);
    if (!(t > 0 && t <= max_drive_ns) || !(dt > 0) || !(n <= 1e7))
        throw std::invalid_argument(std::string(what) + ": the length and the step must be positive, with at most 1e7 ns and 1e7 steps");
    return std::max(1, int(n));
}
inline void check_pad(double pad_ns, const char* what) {
    if (!(pad_ns >= rounded_zero && pad_ns <= max_drive_ns)) throw std::invalid_argument(std::string(what) + ": pad_ns must be between 0 and 1e7 ns");
}
inline void check_fluxes(const std::vector<double>& f, const char* what) {
    for (double x : f) if (!std::isfinite(x)) throw std::invalid_argument(std::string(what) + ": fluxes must be finite");
}
}   // namespace spectator_detail

// simulate_cz's discretisation of a pulse, as (step length, ramp fraction s): nr midpoint steps of the sin^2 ramp up,
// one flat step, the same steps in reverse. Refuses a ramp or a dt that is not positive and a negative or far too long t_flat.
inline std::vector<std::pair<double, double>> cz_pulse_steps(const CZPulse& P, double dt = CZModel::dt_ns) {
    if (!(P.t_flat >= spectator_detail::rounded_zero && P.t_flat <= spectator_detail::max_drive_ns)) throw std::invalid_argument("cz_pulse_steps: t_flat must be between 0 and 1e7 ns");
    std::vector<std::pair<double, double>> st;
    const int nr = spectator_detail::step_count(P.t_rise, dt, "cz_pulse_steps (t_rise, dt)");
    const double h = P.t_rise / nr;
    for (int k = 0; k < nr; ++k) { const double x = (k + 0.5) * h / P.t_rise; st.push_back({h, std::pow(std::sin(PI * x / 2), 2)}); }
    if (P.t_flat > 0) st.push_back({P.t_flat, 1.0});
    for (int k = nr - 1; k >= 0; --k) st.push_back(st[std::size_t(k)]);
    return st;
}

// A calibrated pulse applied to one qubit element (el_q, ramped from its idle flux to P.flux1_int) and one coupler
// element next to it (el_c, from its idle flux to P.fluxc_on). All pulses of a drive start at t = 0; an element follows one.
struct ElementPulse { int el_q{0}, el_c{1}; CZPulse P; };

// The drive of several simultaneous pulses: the union of their step edges (a step cut in two is the same propagator),
// each element holding its pulse's value on every piece and its idle bias after its pulse ends; pad_ns of idle after
// the longest pulse. One pulse on (0, 1) is simulate_cz_spectators' drive.
inline SpectatorDrive spectator_pulse_drive(const SpectatorCZSystem& S, const std::vector<ElementPulse>& pulses, double dt = CZModel::dt_ns, double pad_ns = 0) {
    spectator_detail::check_pad(pad_ns, "spectator_pulse_drive");
    (void)spectator_detail::couplings(S);          // refuses an anchor that does not exist
    const auto idle = spectator_idle_flux(S);
    struct Track { std::vector<double> t; std::vector<double> s; };
    std::vector<Track> tr;
    std::vector<double> edges = {0.0};
    std::vector<int> driven;
    for (const auto& p : pulses) {
        // coupler 1 joins the mover (0) and the target (2), coupler 3 + 2j spectator j (4 + 2j) and its anchor
        const bool coupler = p.el_c > 0 && p.el_c < S.n_el() && p.el_c % 2 == 1;
        if (!coupler || (p.el_q != p.el_c + 1 && p.el_q != (p.el_c == 1 ? 0 : S.anchor_element(S.spec[std::size_t(p.el_c - 3) / 2].anchor))))
            throw std::invalid_argument("spectator_pulse_drive: a pulse needs a qubit (el_q) and a coupler of that qubit (el_c)");
        for (int el : {p.el_q, p.el_c}) {
            if (std::find(driven.begin(), driven.end(), el) != driven.end()) throw std::invalid_argument("spectator_pulse_drive: two pulses on element " + std::to_string(el));
            driven.push_back(el);
        }
        Track k; k.t.push_back(0.0);
        for (const auto& [h, s] : cz_pulse_steps(p.P, dt)) { k.t.push_back(k.t.back() + h); k.s.push_back(s); }
        edges.insert(edges.end(), k.t.begin() + 1, k.t.end());
        tr.push_back(std::move(k));
    }
    std::sort(edges.begin(), edges.end());
    std::vector<double> e;
    for (double x : edges) if (e.empty() || x - e.back() > 1e-9) e.push_back(x); else e.back() = std::max(e.back(), x);
    if (pad_ns > 0) e.push_back(e.back() + pad_ns);
    SpectatorDrive W;
    std::vector<std::size_t> at(tr.size(), 0);
    for (std::size_t i = 0; i + 1 < e.size(); ++i) {
        const double mid = 0.5 * (e[i] + e[i + 1]);
        std::vector<double> f = idle;
        for (std::size_t q = 0; q < tr.size(); ++q) {
            auto& k = tr[q];
            while (at[q] < k.s.size() && k.t[at[q] + 1] <= mid) ++at[q];
            if (at[q] >= k.s.size()) continue;
            const double s = k.s[at[q]];
            const auto& P = pulses[q].P;
            f[std::size_t(pulses[q].el_q)] = idle[std::size_t(pulses[q].el_q)] + s * (P.flux1_int - idle[std::size_t(pulses[q].el_q)]);
            f[std::size_t(pulses[q].el_c)] = idle[std::size_t(pulses[q].el_c)] + s * (P.fluxc_on - idle[std::size_t(pulses[q].el_c)]);
        }
        W.h.push_back(e[i + 1] - e[i]);
        W.flux.push_back(std::move(f));
    }
    return W;
}

// The pair's pulse as delivered by flux lines with the residual step response of FluxLineSpec (q18,
// docs/design/flux-line-distortion.md), s(t) = 1 + static_offset + sum_k a_k exp(-t / tau_k), on both the mover and the
// CZ coupler line:  y(t) = (1 + static_offset) u(t) + sum_k a_k int_0^t u'(t') exp(-(t - t') / tau_k) dt',
// u the programmed sin^2 pulse. The ramps keep simulate_cz's midpoint steps (y taken at each midpoint); with tails the
// flat top is cut into steps of at most flat_dt. pad_ns is appended after the pulse: idle time in one step without tails,
// and with them the decaying tail in steps of at most pad_dt (so its effect on the spectators after the gate is counted).
// The convolution is integrated on a 0.005 ns grid with u linear in each sub-step (exact exponential weights). No offset
// and no tails: spectator_pulse_drive's drive of this pulse, with the same padding.
inline SpectatorDrive spectator_flux_line_drive(const SpectatorCZSystem& S, const CZPulse& P, const FluxLineSpec& L, double dt = CZModel::dt_ns,
                                                double flat_dt = 0.5, double pad_ns = 0, double pad_dt = 0.5) {
    for (const auto& x : L.tails) if (!(x.tau_ns > 0) || !std::isfinite(x.tau_ns) || !std::isfinite(x.amplitude)) throw std::invalid_argument("spectator_flux_line_drive: a tail needs a finite tau_ns > 0 and a finite amplitude");
    if (!(flat_dt > 0) || !(pad_dt > 0)) throw std::invalid_argument("spectator_flux_line_drive: flat_dt and pad_dt must be positive");
    spectator_detail::check_pad(pad_ns, "spectator_flux_line_drive");
    const double tr = P.t_rise, T = P.duration();
    auto u = [&](double t) {
        if (t <= 0 || t >= T) return 0.0;
        if (t < tr) return std::pow(std::sin(PI * t / (2 * tr)), 2);
        if (t > tr + P.t_flat) return std::pow(std::sin(PI * (T - t) / (2 * tr)), 2);
        return 1.0;
    };
    std::vector<double> z(L.tails.size(), 0.0);
    double tz = 0;
    auto advance = [&](double t) {                     // z_k(tz) -> z_k(t)
        while (tz < t - 1e-15) {
            const double d = std::min(0.005, t - tz), du = u(tz + d) - u(tz);
            for (std::size_t k = 0; k < z.size(); ++k) {
                const double tau = L.tails[k].tau_ns;
                z[k] = z[k] * std::exp(-d / tau) - du * (tau / d) * std::expm1(-d / tau);
            }
            tz += d;
        }
    };
    const bool tails = !L.tails.empty();
    std::vector<std::pair<double, double>> st;         // (step, ramp value s) before distortion
    for (const auto& x : cz_pulse_steps(P, dt)) {
        if (x.second == 1.0 && tails && x.first > flat_dt) {
            const int n = spectator_detail::step_count(x.first, flat_dt, "spectator_flux_line_drive (t_flat, flat_dt)");
            for (int i = 0; i < n; ++i) st.push_back({x.first / n, 1.0});
        } else st.push_back(x);
    }
    if (pad_ns > 0) {
        const int n = tails ? spectator_detail::step_count(pad_ns, pad_dt, "spectator_flux_line_drive (pad_ns, pad_dt)") : 1;
        for (int i = 0; i < n; ++i) st.push_back({pad_ns / n, 0.0});
    }
    const auto idle = spectator_idle_flux(S);
    const double dm = P.flux1_int - idle[0], dc = P.fluxc_on - idle[1];
    SpectatorDrive W;
    double t = 0;
    for (const auto& [h, s] : st) {
        const double mid = t + 0.5 * h;
        double y = (1 + L.static_offset) * s;
        if (tails) { advance(mid); for (std::size_t k = 0; k < z.size(); ++k) y += L.tails[k].amplitude * z[k]; }
        std::vector<double> f = idle;
        f[0] = idle[0] + y * dm; f[1] = idle[1] + y * dc;
        W.h.push_back(h); W.flux.push_back(std::move(f));
        t += h;
    }
    return W;
}

// The target of a register gate: CZ on the pair (bits k+1, k) if pair_cz, and CZ on every listed spectator pair
// (spectator indices j1, j2; bit k-1-j), as the phases of the diagonal target.
inline std::vector<double> spectator_target_phases(int k, bool pair_cz, const std::vector<std::pair<int, int>>& spec_cz = {}) {
    if (k < 0 || k > 28) throw std::invalid_argument("spectator_target_phases: k is the number of spectators (0 to 28)");
    for (const auto& [a, b] : spec_cz) if (a < 0 || a >= k || b < 0 || b >= k || a == b) throw std::invalid_argument("spectator_target_phases: a CZ needs two different spectators in [0, k)");
    const int nc = 1 << (2 + k);
    std::vector<double> ph(static_cast<std::size_t>(nc), 0.0);
    for (int c = 0; c < nc; ++c) {
        double p = 0;
        if (pair_cz && ((c >> (k + 1)) & 1) && ((c >> k) & 1)) p += PI;
        for (const auto& [a, b] : spec_cz) if (((c >> (k - 1 - a)) & 1) && ((c >> (k - 1 - b)) & 1)) p += PI;
        ph[std::size_t(c)] = std::remainder(p, 2 * PI);
    }
    return ph;
}

namespace spectator_detail {

// chebyshev_evolve for m vectors at once (same interval, pieces and cut-off; one pass over the matrix per order serves
// all of them). X: n rows of m complex numbers stored as (re, im) pairs.
inline void chebyshev_evolve_block(const Sparse& H, std::vector<double>& X, int m, double tau) {
    const double c = 0.5 * (H.hi + H.lo), r = 0.5 * (H.hi - H.lo) * 1.001 + 1e-9;
    const double xtot = 2 * PI * tau * r;
    if (!(xtot < 1e10)) throw std::invalid_argument("chebyshev_evolve_block: energies or couplings far too large for this step");
    const int pieces = std::max(1, int(std::ceil(xtot / 40.0)));
    const double x = xtot / pieces, phase = 2 * PI * tau * c / pieces;
    int K = int(std::ceil(x + 10 * std::cbrt(x) + 20));
    const auto J = bessel_j_all(K, x);
    while (K > 1 && std::abs(J[std::size_t(K)]) < 1e-17) --K;
    const std::size_t w = 2 * std::size_t(m), n = std::size_t(H.n);
    std::vector<double> t0, t1(n * w, 0.0), acc(n * w), sum(w);
    auto apply = [&](const std::vector<double>& in, std::vector<double>& to, double a, double b) {   // to = a (H - c) / r in - b to
        const double f = a / r;
        double* s = sum.data();
        for (std::size_t i = 0; i < n; ++i) {
            const double* self = in.data() + i * w;
            for (std::size_t d = 0; d < w; ++d) s[d] = -c * self[d];
            for (int q = H.row[i]; q < H.row[i + 1]; ++q) {
                const double v = H.val[std::size_t(q)];
                const double* y = in.data() + std::size_t(H.col[std::size_t(q)]) * w;
                for (std::size_t d = 0; d < w; ++d) s[d] += v * y[d];
            }
            double* o = to.data() + i * w;
            for (std::size_t d = 0; d < w; ++d) o[d] = f * s[d] - b * o[d];
        }
    };
    auto add = [&](const std::vector<double>& u, double j, int k) {                                    // acc += j (-i)^k u
        const double g = (k & 3) == 0 || (k & 3) == 1 ? j : -j;
        if (k & 1) for (std::size_t d = 0; d < n * w; d += 2) { acc[d] += g * u[d + 1]; acc[d + 1] -= g * u[d]; }
        else for (std::size_t d = 0; d < n * w; ++d) acc[d] += g * u[d];
    };
    for (int piece = 0; piece < pieces; ++piece) {
        t0 = X;
        std::fill(t1.begin(), t1.end(), 0.0);
        apply(t0, t1, 1, 0);
        for (std::size_t d = 0; d < n * w; ++d) acc[d] = J[0] * t0[d];
        add(t1, 2 * J[1], 1);
        for (int k = 2; k <= K; ++k) { apply(t1, t0, 2, 1); t0.swap(t1); add(t1, 2 * J[std::size_t(k)], k); }
        const double cp = std::cos(phase), sp = -std::sin(phase);
        for (std::size_t d = 0; d < n * w; d += 2) { X[d] = cp * acc[d] - sp * acc[d + 1]; X[d + 1] = cp * acc[d + 1] + sp * acc[d]; }
    }
}

// The eigenvector of a sparse block with the largest weight on the basis state r0 (Davidson: Ritz vector of largest
// weight on r0, diagonal preconditioner, residual below 1e-11 GHz). False if it did not converge or if that weight is
// not above 1/2; above 1/2 no other eigenvector can have more, so it is the one spectator_dressed picks.
inline bool dressed_vector(const Sparse& H, int r0, double& E, double& weight, std::vector<double>& v) {
    const std::size_t n = std::size_t(H.n);
    auto dot = [&](const std::vector<double>& a, const std::vector<double>& b) { double s = 0; for (std::size_t i = 0; i < n; ++i) s += a[i] * b[i]; return s; };
    auto apply = [&](const std::vector<double>& in) {
        std::vector<double> o(n);
        for (std::size_t i = 0; i < n; ++i) { double s = 0; for (int q = H.row[i]; q < H.row[i + 1]; ++q) s += H.val[std::size_t(q)] * in[std::size_t(H.col[std::size_t(q)])]; o[i] = s; }
        return o;
    };
    std::vector<std::vector<double>> V, W;
    std::vector<double> t(n, 0.0);
    t[std::size_t(r0)] = 1;
    for (int it = 0; it < 400; ++it) {
        for (int pass = 0; pass < 3; ++pass) {
            const double nt = std::sqrt(dot(t, t));
            if (!(nt > 1e-200)) return false;
            for (auto& x : t) x /= nt;
            if (pass < 2) for (const auto& u : V) { const double d = dot(u, t); for (std::size_t i = 0; i < n; ++i) t[i] -= d * u[i]; }
        }
        V.push_back(t); W.push_back(apply(t));
        const int m = int(V.size());
        std::vector<double> T(std::size_t(m) * m), U;
        for (int a = 0; a < m; ++a) for (int b = 0; b <= a; ++b) T[std::size_t(a) * m + b] = T[std::size_t(b) * m + a] = dot(V[std::size_t(a)], W[std::size_t(b)]);
        const auto ev = sym_eigen_tri(T, m, U);
        std::vector<std::pair<double, int>> w;
        for (int j = 0; j < m; ++j) { double s = 0; for (int a = 0; a < m; ++a) s += U[std::size_t(a) * m + j] * V[std::size_t(a)][std::size_t(r0)]; w.push_back({s * s, j}); }
        std::sort(w.begin(), w.end(), [](const auto& a, const auto& b) { return a > b; });
        auto combine = [&](const std::vector<std::vector<double>>& Q, int j) {
            std::vector<double> o(n, 0.0);
            for (int a = 0; a < m; ++a) { const double u = U[std::size_t(a) * m + j]; for (std::size_t i = 0; i < n; ++i) o[i] += u * Q[std::size_t(a)][i]; }
            return o;
        };
        const double th = ev[std::size_t(w[0].second)];
        auto y = combine(V, w[0].second), res = combine(W, w[0].second);
        for (std::size_t i = 0; i < n; ++i) res[i] -= th * y[i];
        if (std::sqrt(dot(res, res)) < 1e-11) { E = th; weight = w[0].first; v = std::move(y); return weight > 0.5; }
        if (m >= 40) {                                 // restart from the eight Ritz vectors closest to the bare state
            std::vector<std::vector<double>> V2, W2;
            for (int q = 0; q < 8; ++q) { V2.push_back(combine(V, w[std::size_t(q)].second)); W2.push_back(combine(W, w[std::size_t(q)].second)); }
            V.swap(V2); W.swap(W2);
        }
        for (std::size_t i = 0; i < n; ++i) {
            double d = th - H.val[std::size_t(H.row[i])];   // sparse_block puts the diagonal first in every row
            if (std::abs(d) < 1e-3) d = d < 0 ? -1e-3 : 1e-3;
            t[i] = res[i] / d;
        }
    }
    return false;
}

inline bool use_chebyshev(const SpectatorCZSystem& S, const Basis& B) {
    return S.propagator == SpectatorPropagator::chebyshev || (S.propagator == SpectatorPropagator::automatic && int(B.states[0].size() + B.states[1].size()) > 300);
}

// An exception that leaves an OpenMP loop ends the process. run() keeps the first one, rethrow() passes it on after the loop.
struct LoopErrors {
    std::exception_ptr first;
    template <class F> void run(F&& body) {
        try { body(); } catch (...) {
            const std::exception_ptr e = std::current_exception();
#pragma omp critical(qpuforge_loop_errors)
            if (!first) first = e;
        }
    }
    void rethrow() const { if (first) std::rethrow_exception(first); }
};

// Refuse a drive the propagation cannot run.
inline void check_drive(const SpectatorCZSystem& S, const SpectatorDrive& W) {
    check_fluxes(spectator_idle_flux(S), "SpectatorCZSystem (idle)");
    if (W.flux.size() != W.h.size()) throw std::invalid_argument("SpectatorDrive: one set of fluxes per step");
    for (double h : W.h) if (!std::isfinite(h) || h < 0) throw std::invalid_argument("SpectatorDrive: step lengths must be finite and not negative");
    if (!(W.duration() <= max_drive_ns)) throw std::invalid_argument("SpectatorDrive: a drive lasts at most 1e7 ns");
    for (const auto& f : W.flux) {
        if (int(f.size()) != S.n_el()) throw std::invalid_argument("SpectatorDrive: a step needs one flux per element");
        check_fluxes(f, "SpectatorDrive");
    }
}

// The computational states of one parity block propagated through a drive (psi of the other block is left alone).
inline void propagate_drive(const SpectatorCZSystem& S, const Basis& B, const std::vector<Coupling>& cpl, const SpectatorDrive& W, const SpectatorDressed& d0,
                            int parity, std::vector<std::vector<cplx>>& psi) {
    std::vector<int> cs;
    for (int c = 0; c < int(d0.block.size()); ++c) if (d0.block[std::size_t(c)] == parity) cs.push_back(c);
    const std::size_t n = B.states[std::size_t(parity)].size(), m = cs.size();
    if (use_chebyshev(S, B)) {
        std::vector<double> X(2 * n * m, 0.0);
        for (std::size_t j = 0; j < m; ++j) for (std::size_t r = 0; r < n; ++r) X[2 * (r * m + j)] = d0.vec[std::size_t(cs[j])][r];
        for (std::size_t st = 0; st < W.h.size();) {
            double tau = W.h[st];                      // steps with the same fluxes are one step
            std::size_t e = st + 1;
            while (e < W.h.size() && W.flux[e] == W.flux[st]) tau += W.h[e++];
            // a step below 1e-30 ns does nothing, and bessel_j_all overflows for it
            if (tau > 1e-30) chebyshev_evolve_block(sparse_block(B, spectra_at(S, W.flux[st]), cpl, parity), X, int(m), tau);
            st = e;
        }
        for (std::size_t j = 0; j < m; ++j) {
            auto& p = psi[std::size_t(cs[j])];
            p.resize(n);
            for (std::size_t r = 0; r < n; ++r) p[r] = cplx(X[2 * (r * m + j)], X[2 * (r * m + j) + 1]);
        }
        return;
    }
    for (int c : cs) psi[std::size_t(c)].assign(d0.vec[std::size_t(c)].begin(), d0.vec[std::size_t(c)].end());
    std::vector<double> ev, V;
    const std::vector<double>* at = nullptr;           // the fluxes ev and V belong to
    std::vector<cplx> tmp(n), work(n);
    for (std::size_t st = 0; st < W.h.size(); ++st) {
        if (W.h[st] <= 0) continue;
        if (!at || W.flux[st] != *at) { ev = sym_eigen_tri(block_hamiltonian(B, spectra_at(S, W.flux[st]), cpl, parity), int(n), V); at = &W.flux[st]; }
        for (int c : cs) {
            auto& p = psi[std::size_t(c)];
            for (std::size_t q = 0; q < n; ++q) {
                cplx acc = 0;
                for (std::size_t r = 0; r < n; ++r) acc += V[r * n + q] * p[r];
                tmp[q] = acc * std::exp(cplx(0, -2 * PI * ev[q] * W.h[st]));
            }
            for (std::size_t r = 0; r < n; ++r) {
                cplx acc = 0;
                for (std::size_t q = 0; q < n; ++q) acc += V[r * n + q] * tmp[q];
                work[r] = acc;
            }
            p.swap(work);
        }
    }
}

// Energies of the single-qubit rotating frame: each computational state at the sum of its qubits' dressed energies.
inline std::vector<double> frame_energies(const SpectatorDressed& d0) {
    std::vector<double> Ef;
    for (std::size_t c = 0; c < d0.E.size(); ++c) {
        double e = d0.E[0];
        for (int q = 0; q < d0.nq; ++q) if ((c >> q) & 1) e += d0.E[std::size_t(1) << q] - d0.E[0];
        Ef.push_back(e);
    }
    return Ef;
}

inline SpectatorCZResult drive_result(const SpectatorDressed& d0, const std::vector<std::vector<cplx>>& psi, double duration_ns, const std::vector<double>& target_phase) {
    const std::size_t nc = d0.E.size();
    const auto Ef = frame_energies(d0);
    SpectatorCZResult R;
    R.k = d0.nq - 2; R.duration_ns = duration_ns; R.E = d0.E;
    R.min_weight = *std::min_element(d0.weight.begin(), d0.weight.end());
    R.M.assign(nc * nc, 0.0);
    for (std::size_t i = 0; i < nc; ++i) for (std::size_t j = 0; j < nc; ++j) {
        if (d0.block[i] != d0.block[j]) continue;
        cplx acc = 0;                                  // the dressed vectors are real
        for (std::size_t r = 0; r < psi[j].size(); ++r) acc += d0.vec[i][r] * psi[j][r];
        R.M[i * nc + j] = acc * std::exp(cplx(0, 2 * PI * Ef[i] * duration_ns));
    }
    finish_result(R, d0, target_phase);
    return R;
}

}   // namespace spectator_detail

// spectator_dressed at the idle biases without a dense diagonalisation (which takes minutes above ~3000 states): the
// same eigenvectors one at a time from the sparse blocks, up to their sign. Falls back to the dense route if a
// computational state has less than half of its bare weight in one eigenvector.
inline SpectatorDressed spectator_dressed_sparse(const SpectatorCZSystem& S) {
    using namespace spectator_detail;
    if (S.max_excitations > 0 && S.max_excitations < 4 + S.n_spec())
        throw std::invalid_argument("spectator_dressed_sparse: max_excitations must be 0 or at least 4 + k (computational states + 2)");
    const Basis B(S.levels(), S.max_excitations);
    const auto sp = spectra_at(S, spectator_idle_flux(S));
    const auto cpl = couplings(S);
    const std::array<Sparse, 2> H = {sparse_block(B, sp, cpl, 0), sparse_block(B, sp, cpl, 1)};
    SpectatorDressed d;
    d.nq = 2 + S.n_spec();
    const int nc = 1 << d.nq;
    d.block.resize(std::size_t(nc)); d.E.resize(std::size_t(nc)); d.weight.resize(std::size_t(nc)); d.vec.resize(std::size_t(nc));
    std::vector<char> ok(static_cast<std::size_t>(nc), 0);
    LoopErrors errors;
#pragma omp parallel for schedule(dynamic, 1)
    for (int c = 0; c < nc; ++c) errors.run([&] {
        const int x = bare_index(S, B, c), p = B.par[std::size_t(x)];
        d.block[std::size_t(c)] = p;
        ok[std::size_t(c)] = dressed_vector(H[std::size_t(p)], B.pos[std::size_t(x)], d.E[std::size_t(c)], d.weight[std::size_t(c)], d.vec[std::size_t(c)]);
    });
    errors.rethrow();
    for (char g : ok) if (!g) return spectator_dressed(S, S.pair.flux1_idle, S.pair.fluxc_idle);
    return d;
}

// Propagate a drive through the spectator model. target_phase: the diagonal target of the register metrics (empty: CZ on
// the pair, as simulate_cz_spectators); the pair-block metrics always compare with CZ on the pair. The drive sets every
// flux itself, so SpectatorQubit::flux_q_move is not used.
inline SpectatorCZResult simulate_cz_spectators_drive(const SpectatorCZSystem& S, const SpectatorDrive& W, std::vector<double> target_phase = {}) {
    using namespace spectator_detail;
    const int k = S.n_spec(), nc = 1 << (2 + k);
    if (target_phase.empty()) target_phase = spectator_target_phases(k, true);
    if (int(target_phase.size()) != nc) throw std::invalid_argument("simulate_cz_spectators_drive: target_phase needs 2^(2+k) entries");
    for (double p : target_phase) if (!std::isfinite(p)) throw std::invalid_argument("simulate_cz_spectators_drive: target phases must be finite");
    check_drive(S, W);
    const Basis B(S.levels(), S.max_excitations);
    const auto cpl = couplings(S);
    const auto d0 = use_chebyshev(S, B) ? spectator_dressed_sparse(S) : spectator_dressed(S, S.pair.flux1_idle, S.pair.fluxc_idle);
    std::vector<std::vector<cplx>> psi(static_cast<std::size_t>(nc));
    LoopErrors errors;
#pragma omp parallel for schedule(static, 1)
    for (int p = 0; p < 2; ++p) errors.run([&] { propagate_drive(S, B, cpl, W, d0, p, psi); });
    errors.rethrow();
    return drive_result(d0, psi, W.duration(), target_phase);
}

// The opt-in term's definition (cz_spectator_term) applied to any result: register minus the pair block with the
// spectators in |0>, each floored at 0 (0 second in std::max: a NaN stays one instead of passing as "no error").
inline CZSpectatorTerm spectator_term_of(const SpectatorCZResult& r) {
    if (r.leak_sigma.empty() || r.err_2q_sigma.empty()) throw std::invalid_argument("spectator_term_of: an empty result");
    CZSpectatorTerm t;
    t.leak = std::max(r.leak_full - r.leak_sigma[0], 0.0);
    t.err_2q = std::max(r.err_2q_equiv - r.err_2q_sigma[0], 0.0);
    t.err_ctrl = std::max(t.err_2q - t.leak, 0.0);
    return t;
}

// ---------------------------------------------------------------- simultaneous CZs on neighbouring pairs
// Pair X (the SpectatorCZSystem's pair) and a neighbouring pair Y = (y_link, y_other) that runs its CZ at the same time.
// y_link is coupled to X's qubit x_anchor through a parked link coupler (with the designed g12 of that pair); y_other sits
// behind Y's own CZ coupler. The register is the chain  X_other - X coupler - x_anchor - link coupler - y_link - Y coupler
// - y_other: spectator 0 = y_link (on x_anchor), spectator 1 = y_other (on spectator 0). Y's mover (the higher frequency
// of the two) and Y's coupler follow Y's calibrated pulse; all pulses start together. Only one link between the pairs is
// modelled (two pairs on one plaquette, linked twice, are outside this model), and no further spectators.
struct NeighbourPair {
    int x_anchor{0};                             // 0: X's mover, 1: X's target
    double f_link{0}, a_link{0}, f_other{0}, a_other{0};
    double g12_link{std::nan("")}, g12_y{std::nan("")};   // GHz: designed direct coupling of (x_anchor, y_link) and of Y; to be set
    CZPulse Py;                                  // Y's calibrated (pair-only) pulse
    bool link_is_mover() const { return f_link >= f_other; }
};

// Default truncation: every qubit and coupler with 4 levels, as simulate_cz. Y's gate needs its qubits' |2> and |3> as much
// as X's does, and three spectator levels overstate leakage 2.6x (cz-spectators.md, truncation). Levels sum to at most 9.
// f_xa, a_xa: frequency and anharmonicity (GHz) of X's qubit x_anchor at its idle flux. The qubits of the chain must be the
// ones asked for, to 1 MHz: an unset, non-finite or unreachable number (MHz for GHz) builds some other qubit without an error,
// and an x_anchor left at its default may be X's other qubit. The coupler must have the frequency asked for, to 10 MHz (the
// charge cutoff moves one of low anharmonicity by a few MHz).
inline SpectatorCZSystem neighbour_chain(const CZSystem& X, double f_xa, double a_xa, const NeighbourPair& N, const CouplerElement& ce, int Ls = 4, int Lsc = 4, int nmax = 9) {
    if (N.x_anchor != 0 && N.x_anchor != 1) throw std::invalid_argument("neighbour_chain: x_anchor is 0 (X's mover) or 1 (X's target)");
    for (const auto& [f, a] : {std::pair{f_xa, a_xa}, std::pair{N.f_link, N.a_link}, std::pair{N.f_other, N.a_other}, std::pair{ce.f_max_GHz, ce.alpha_GHz}})
        if (!(f > 0 && a < 0) || !std::isfinite(f) || !std::isfinite(a)) throw std::invalid_argument("neighbour_chain: a qubit or coupler needs a finite frequency above 0 and a finite anharmonicity below 0 (GHz)");
    if (!std::isfinite(N.g12_link) || !std::isfinite(N.g12_y)) throw std::invalid_argument("neighbour_chain: g12_link and g12_y must be set, and finite");
    spectator_detail::check_fluxes({X.flux1_idle, X.fluxc_idle, X.flux2_idle}, "neighbour_chain");
    SpectatorCZSystem S;
    S.pair = X; S.Ls = Ls; S.Lsc = Lsc; S.max_excitations = nmax;
    S.spec.push_back(make_spectator(-1, N.x_anchor, f_xa, a_xa, N.f_link, N.a_link, ce, N.g12_link));
    S.spec.push_back(make_spectator(-1, 2, N.f_link, N.a_link, N.f_other, N.a_other, ce, N.g12_y));
    auto check = [](const char* which, const FluxTransmon& q, double flux, double f, double a) {
        const double fq = q.f01(flux), aq = q.alpha(flux);
        if (!(std::abs(fq - f) < 1e-3 && std::abs(aq - a) < 1e-3))
            throw std::invalid_argument(std::string("neighbour_chain: ") + which + " has " + std::to_string(fq) + " GHz and an anharmonicity of " + std::to_string(aq) +
                                        " GHz at its idle flux, not the " + std::to_string(f) + " and " + std::to_string(a) + " given");
    };
    if (N.x_anchor == 0) check("X's mover", X.q1, X.flux1_idle, f_xa, a_xa);
    else check("X's target", X.q2, X.flux2_idle, f_xa, a_xa);
    check("the transmon built for y_link", S.spec[0].q, S.spec[0].flux_q, N.f_link, N.a_link);
    check("the transmon built for y_other", S.spec[1].q, S.spec[1].flux_q, N.f_other, N.a_other);
    const double fc = S.spec[0].c.f01(S.spec[0].flux_c);
    if (!(std::abs(fc - ce.f_max_GHz) < 1e-2))
        throw std::invalid_argument("neighbour_chain: the transmon built for the coupler has " + std::to_string(fc) + " GHz, not the " + std::to_string(ce.f_max_GHz) + " given");
    return S;
}

struct SimultaneousCZResult {
    int dim{0};
    double shift_x{0}, shift_y{0};               // carried-over interaction flux of X and of Y (Phi0)
    // the four-qubit register against its target (CZ on the pairs that ran), free Z on every qubit: error
    // (4 (1 - F_pro) + leakage) / 5 and leakage, with both gates, X alone (Y idle) and Y alone (X idle), all over the longer
    // gate's duration; err_idle: nobody driven for that time (the idle ZZ phases, no leakage)
    double err_both{0}, err_x{0}, err_y{0}, err_idle{0}, leak_both{0}, leak_x{0}, leak_y{0};
    // parallel-gate crosstalk: both - X alone - Y alone + idle (zero for independent gates up to products of their errors)
    double d_err{0}, d_leak{0}, d_ctrl{0};
    double cphase_xy{0};                         // x_anchor - y_link conditional phase that only the simultaneous run adds (rad)
    SpectatorCZResult both, x_only, y_only;
};

// Run X's pulse Px and Y's pulse N.Py together and each alone through a neighbour_chain. link_coupling scales the link
// between the pairs as spectator_coupling does (0: two independent gates). Both pulses are carried over by the shift of
// their |11>-|20> crossing caused by the other pair's linked qubit only (carry_pulse with that one spectator, k = 1, levels
// summed to at most nmax - 1; the far qubit behind the other pair's coupler shifts it at fourth order in g/Delta). The
// three runs share the chain, its basis and its idle states.
// The other neighbours of the four qubits are left out, and with them the ~10 MHz by which each of their parked couplers
// pulls a qubit. Next to a resonance (Y's mover on its flat top near X's target) that is enough to change the size and the
// sign of the crosstalk: read such a number together with its spread over about +-10 MHz (cz_spectator_study --simultaneous).
inline SimultaneousCZResult simulate_simultaneous_cz(const CZSystem& X, const CZPulse& Px, double f_xa, double a_xa, const NeighbourPair& N, const CouplerElement& ce,
                                                     int Ls = 4, int Lsc = 4, int nmax = 9, double dt = CZModel::dt_ns, double link_coupling = 1,
                                                     SpectatorPropagator prop = SpectatorPropagator::automatic) {
    using namespace spectator_detail;
    if (X.L1 < 3 || Ls < 3) throw std::invalid_argument("simulate_simultaneous_cz: both movers need at least 3 levels (their |2> makes the CZ)");
    if (nmax > 0 && nmax < 6) throw std::invalid_argument("simulate_simultaneous_cz: nmax must be 0 or at least 6 (computational states + 2)");
    if (!(link_coupling >= rounded_zero) || !std::isfinite(link_coupling)) throw std::invalid_argument("simulate_simultaneous_cz: link_coupling must be finite and not negative");
    check_fluxes({X.flux1_idle, X.fluxc_idle, X.flux2_idle, Px.flux1_int, Px.fluxc_on, N.Py.flux1_int, N.Py.fluxc_on}, "simulate_simultaneous_cz");
    SimultaneousCZResult R;
    SpectatorCZSystem S = neighbour_chain(X, f_xa, a_xa, N, ce, Ls, Lsc, nmax);
    S.propagator = prop;
    const bool lm = N.link_is_mover();
    auto no_gate = [](const CZPulse& P, double flux_q, double flux_c) { return (P.flux1_int == 0 && P.fluxc_on == 0) || (P.flux1_int == flux_q && P.fluxc_on == flux_c); };
    if (no_gate(Px, X.flux1_idle, X.fluxc_idle) || no_gate(N.Py, S.spec[lm ? 0 : 1].flux_q, S.spec[1].flux_c))
        throw std::invalid_argument("simulate_simultaneous_cz: Px or N.Py is not filled in, or moves neither its qubit nor its coupler");
    auto scale_link = [&](SpectatorQubit& s) { const double r = std::sqrt(std::max(0.0, link_coupling)); s.G_ac *= r; s.G_sc *= r; s.G_as *= link_coupling; };
    scale_link(S.spec[0]);
    const auto L = S.levels();
    // carry-over of X: the chain without y_other
    SpectatorCZSystem Sx = S; Sx.spec.resize(1); Sx.max_excitations = nmax > 0 ? nmax - 1 : 0;
    const CZPulse Pxc = carry_pulse(Sx, Px, &R.shift_x);
    // carry-over of Y: Y as the pair, x_anchor as its spectator on y_link
    const double fhi = lm ? N.f_link : N.f_other, ahi = lm ? N.a_link : N.a_other, flo = lm ? N.f_other : N.f_link, alo = lm ? N.a_other : N.a_link;
    SpectatorCZSystem Sy;
    Sy.pair = pair_system(fhi, ahi, flo, alo, ce, N.g12_y);
    Sy.pair.L1 = lm ? L[4] : L[6]; Sy.pair.Lc = L[5]; Sy.pair.L2 = lm ? L[6] : L[4];
    Sy.Ls = N.x_anchor == 0 ? L[0] : L[2]; Sy.Lsc = L[3]; Sy.max_excitations = Sx.max_excitations;
    Sy.spec.push_back(make_spectator(-1, lm ? 0 : 1, N.f_link, N.a_link, f_xa, a_xa, ce, N.g12_link));
    scale_link(Sy.spec[0]);
    const CZPulse Pyc = carry_pulse(Sy, N.Py, &R.shift_y);

    const ElementPulse ex{0, 1, Pxc}, ey{lm ? 4 : 6, 5, Pyc};
    const std::array<SpectatorDrive, 3> W = {spectator_pulse_drive(S, {ex, ey}, dt),
                                             spectator_pulse_drive(S, {ex}, dt, std::max(0.0, Pyc.duration() - Pxc.duration())),
                                             spectator_pulse_drive(S, {ey}, dt, std::max(0.0, Pxc.duration() - Pyc.duration()))};
    for (const auto& w : W) check_drive(S, w);
    const std::array<std::vector<double>, 3> target = {spectator_target_phases(2, true, {{0, 1}}), spectator_target_phases(2, true), spectator_target_phases(2, false, {{0, 1}})};
    const Basis B(L, S.max_excitations);
    const auto cpl = couplings(S);
    const auto d0 = use_chebyshev(S, B) ? spectator_dressed_sparse(S) : spectator_dressed(S, S.pair.flux1_idle, S.pair.fluxc_idle);
    R.dim = int(B.states[0].size() + B.states[1].size());
    constexpr int nc = 16;
    std::array<std::vector<std::vector<cplx>>, 3> psi;
    for (auto& p : psi) p.resize(nc);
    LoopErrors errors;
#pragma omp parallel for schedule(dynamic, 1)
    for (int job = 0; job < 6; ++job) errors.run([&] { propagate_drive(S, B, cpl, W[std::size_t(job / 2)], d0, job % 2, psi[std::size_t(job / 2)]); });
    errors.rethrow();
    R.both = drive_result(d0, psi[0], W[0].duration(), target[0]);
    R.x_only = drive_result(d0, psi[1], W[1].duration(), target[1]);
    R.y_only = drive_result(d0, psi[2], W[2].duration(), target[2]);
    // nobody driven: the dressed states only collect phase, relative to the rotating frame that of the idle ZZ
    const double T = R.both.duration_ns;
    const auto Ef = frame_energies(d0);
    std::vector<cplx> Mi(nc * nc, 0.0);
    for (std::size_t c = 0; c < nc; ++c) Mi[c * nc + c] = std::exp(cplx(0, 2 * PI * (Ef[c] - d0.E[c]) * T));
    R.err_idle = 4 * (1 - process_fidelity_free_z(Mi, 4, spectator_target_phases(2, false))) / 5;

    R.err_both = R.both.err_2q_equiv; R.err_x = R.x_only.err_2q_equiv; R.err_y = R.y_only.err_2q_equiv;
    R.leak_both = R.both.leak_full; R.leak_x = R.x_only.leak_full; R.leak_y = R.y_only.leak_full;
    R.d_err = R.err_both - R.err_x - R.err_y + R.err_idle;
    R.d_leak = R.leak_both - R.leak_x - R.leak_y;
    R.d_ctrl = R.d_err - R.d_leak;
    // conditional phase x_anchor - y_link: both - X alone - Y alone + idle
    const std::size_t ba = N.x_anchor == 0 ? 8 : 4, bl = 2;
    auto zz = [&](const std::vector<cplx>& M) { auto ph = [&](std::size_t c) { return std::arg(M[c * nc + c]); }; return ph(ba | bl) - ph(ba) - ph(bl) + ph(0); };
    R.cphase_xy = std::remainder(zz(R.both.M) - zz(R.x_only.M) - zz(R.y_only.M) + zz(Mi), 2 * PI);
    return R;
}

}   // namespace qpuforge
