// AF-17 lever study (study only): one full check of a cell file with split collar slots and no series line. Every
// qubit's own coupling (0.5 um cells, warm-started from 1 um) and T1 limits, the pick-up of every line on every qubit
// it shares a coupler with (1 um cells, 48 pairs), flux reach, the representative coupler's own line, placement / DRC /
// connectivity and the fabrication gates (LVS plane-ground, strap load). About 12 minutes on 4 threads.
// Needs layout.hpp with patches/01 and 02 applied (see README.md).
// usage: full_check cells.json meas_slot_A meas_slot_B data_slot_A data_slot_B
//   A: qubits with a coupler on the launcher's -y arm; B: without (Q0, Q12 measure; Q1, Q3, Q9 data)
//   environment: SLOT_LO (the coupler collar slot's short side, um), DATA_NSLOT / MEAS_NSLOT (squares of the single-slot
//   feed stretch, default 10), DATA_BUMPSIDE / MEAS_BUMPSIDE (0 default; 1 the pad's ground bumps on the qubit side)
#include "qpuforge/qpuforge.hpp"
#include "qpuforge/layout.hpp"
#include "qpuforge/fab_gates.hpp"
#include <fstream>
#include <sstream>
using namespace qpuforge; using namespace qpuforge::layout;
int main(int, char** argv) {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    std::ifstream f(argv[1]); std::stringstream ss; ss << f.rdbuf();
    CellSet C = cells_from_json(Json::parse(ss.str()));

    C.meas.slot_down = std::atof(argv[2]); C.meas.slot_down_open = std::atof(argv[3]);
    C.data.slot_down = std::atof(argv[4]); C.data.slot_down_open = std::atof(argv[5]);
    if (const char* e = std::getenv("SLOT_LO")) C.cg.slot_lo = std::atof(e);
    if (const char* e = std::getenv("DATA_NSLOT")) C.data.flux_slot_squares = std::atoi(e);
    if (const char* e = std::getenv("DATA_BUMPSIDE")) C.data.flux_bump_side = std::atoi(e);
    if (const char* e = std::getenv("MEAS_NSLOT")) C.meas.flux_slot_squares = std::atoi(e);
    if (const char* e = std::getenv("MEAS_BUMPSIDE")) C.meas.flux_bump_side = std::atoi(e);
    std::printf("study route: data feed-slot squares %d, bump side %d; measure %d, %d\n", C.data.flux_slot_squares, C.data.flux_bump_side, C.meas.flux_slot_squares, C.meas.flux_bump_side);
    const ChipDesign D = alpha1_v11(3);
    const ChipLayout L = assemble_chip(D, C);
    const ChipReport R = analyze(D);
    const LayoutMetrics m = evaluate_cells(C, MeshOptions{1.5, 50.0, 1.6});
    const auto P = post_layout(D, R, m);
    const auto arm = launcher_arm_coupled(D);
    std::printf("slots: measure %.1f (coupler on the launcher arm) / %.1f (none); data %.1f / %.1f; coupler short side %.1f\n", C.meas.slot_down, C.meas.slot_down_open, C.data.slot_down, C.data.slot_down_open, C.cg.slot_lo);
    std::printf("pitch %.0f um, outline %.0f x %.0f um; %s; problems %zu%s\n%s\n", L.pitch_um, L.outline.w(), L.outline.h(), drc_summary(L).c_str(), L.problems.size(),
                L.problems.empty() ? "" : (" (" + L.problems.front() + ")").c_str(), connectivity_summary(L).c_str());
    const FabGates G = fab_gates(L);
    std::printf("%s\n", fab_gates_summary(G).c_str());
    std::map<int, FluxPair> own; std::map<int, double> mb; std::map<int, std::size_t> ix;
    for (std::size_t i = 0; i < D.qubits.size(); ++i) ix[D.qubits[i].id] = i;
    double worst_t1 = 1e300, max_I = 0; int wq = -1;
    for (std::size_t i = 0; i < D.qubits.size(); ++i) {
        const auto& q = D.qubits[i]; const auto& rq = R.q[i];
        const std::string qn = "Q" + std::to_string(q.id);
        own[q.id] = flux_coupling_pair(L, qn, "FQ" + std::to_string(q.id), kFluxGrid);
        mb[q.id] = bump_return_pH(L, "SQ" + std::to_string(q.id));
        const auto& F = own[q.id].fine;
        const double Mcm = F.M_cm_pH + kBumpOwnFraction * mb[q.id];
        const double tcm = flux_cm_T1_us(Mcm, rq.EJ, rq.f01, 50) / rq.T1_us;
        const double dd = std::max(std::abs(q.squid_d), kAssumedSquidAsymmetry);
        const double tl = flux_loop_T1_us(F.M_pH, EJ_from_Rn_GHz(q.Rn_kOhm, D.gap_ueV), rq.EC, dd, q.flux, rq.f01, 50) / rq.T1_us;
        const double pw = flux_drive_power_dBm(F.M_cm_pH - kBumpOwnFraction * mb[q.id], rq.EJ, rq.EC, kRabiMHz, 50);
        std::printf("Q%-2d %-9s %s: M %.4f pH, M_cm %+.4f pH (1 um %+.4f), I(Phi0/2) %.3f mA, Lb/N %.4f pH; T1 common mode %.2fx, loop %.0fx; drive %.1f dBm; mesh %.4f pH\n",
                    q.id, q.role.c_str(), arm[i] ? "A" : "B", F.M_pH, F.M_cm_signed_pH, own[q.id].coarse.M_cm_signed_pH, F.I_half_mA, mb[q.id], tcm, tl, pw,
                    std::abs(F.M_cm_signed_pH - own[q.id].coarse.M_cm_signed_pH));
        if (tcm < worst_t1) { worst_t1 = tcm; wq = q.id; }
        max_I = std::max(max_I, F.I_half_mA);
    }
    std::printf("worst common-mode T1: %.2fx (Q%d); largest I(Phi0/2) %.3f mA\n", worst_t1, wq, max_I);
    double wx = 0; std::string wname;
    for (const auto& q : D.qubits) for (const auto& cp : D.couplings) {
        const int j = cp.a == q.id ? cp.b : cp.b == q.id ? cp.a : -1; if (j < 0) continue;
        const FluxCoupling X = flux_coupling(L, "Q" + std::to_string(j), "FQ" + std::to_string(q.id), kFluxCrossGrid, kFluxMargin_um);
        const double num = std::abs(X.M_cm_signed_pH) + kBumpNeighbourFraction * mb[q.id], den = own[j].fine.M_cm_pH - kBumpOwnFraction * mb[j];
        const double r = den > 0 && num >= 0 ? num / den : 1e300;       // no M_cm on either side: not a number, never the smaller ratio
        std::printf("pick-up FQ%d -> Q%d: M_cm %+.4f pH (M %.4f), ratio %.2f %%\n", q.id, j, X.M_cm_signed_pH, X.M_pH, 100 * r);
        if (r > wx) { wx = r; wname = "FQ" + std::to_string(q.id) + " -> Q" + std::to_string(j); }
    }
    std::printf("worst drive crosstalk, every line on every coupled neighbour: %.2f %% (%s)\n", 100 * wx, wname.c_str());
    double T1max = 0; for (const auto& q : R.q) T1max = std::max(T1max, q.T1_us);
    const FluxPair Cc = flux_coupling_pair(L, "C5-1", "FC5-1", kFluxGrid);
    const FluxTransmon ct = FluxTransmon::from_target(D.coupler.f_max_GHz, D.coupler.alpha_GHz);
    const double mbc = kBumpOwnFraction * bump_return_pH(L, "SC5-1");
    const double tc = flux_cm_T1_us(Cc.fine.M_cm_pH + mbc, ct.EJ(ct.flux_for_f01(P.park_fc_GHz)), P.park_fc_GHz, 50);
    std::printf("coupler C5-1 own flux line: M %.4f pH, M_cm %.4f pH, I(Phi0/2) %.3f mA, T1 limit %.4g us = %.2fx the longest qubit T1; park gap %.3f MHz\n",
                Cc.fine.M_pH, Cc.fine.M_cm_pH, Cc.fine.I_half_mA, tc, tc / T1max, P.park_gap_MHz);
}
