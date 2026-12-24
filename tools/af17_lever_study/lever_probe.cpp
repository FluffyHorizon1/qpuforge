// AF-17 lever study, verification probe (study only). Own couplings and pick-ups of the combined flux/drive lines for
// a cell file with split collar slots, with the grid cell, the window margin and study-only route / bump parameters as
// arguments, printed with full precision together with the per-qubit device values, so that every number of the lever
// table can be recomputed without rounding.
//
//   lv cells=<cells.json> slots=<measA,measB,dataA,dataB> [slot_lo=<um>] [own=<ids|all>] [pairs=<i:j,k;i:j|all>]
//      [noncoupled=<line id>] [grid=<um, 0.5>] [xgrid=<um, 1.0>] [margin=<um, 300>] [xmargin=<um, 300>] [d=<0.1>]
//      [data_nslot=<squares>] [meas_nslot=<squares>] [data_bump=<0..4>] [meas_bump=<0..4>]
//
//   own=...    each qubit's own line: M (loop), M_cm (common mode) on the grid and on twice its cell, bump return,
//              T1 limits as multiples of the qubit's design T1: common mode, loop at asymmetry d, and both added as
//              amplitudes (1/sqrt(T1) adds: one port, one operator), the current for the target Rabi rate
//   pairs=...  line i on qubit j (i:j,k means i on j and on k; all: every coupled pair, both ways): pick-up and the
//              crosstalk ratio in both normalisations, without and with the asymmetry term in the drive coupling
//   noncoupled=<i>  line i on every other qubit
#include "qpuforge/qpuforge.hpp"
#include "qpuforge/layout.hpp"
#include <fstream>
#include <sstream>
using namespace qpuforge; using namespace qpuforge::layout;
int main(int argc, char** argv) {
    std::setvbuf(stdout, nullptr, _IOLBF, 0);
    std::map<std::string, std::string> a;
    for (int i = 1; i < argc; ++i) { const std::string s = argv[i]; const auto e = s.find('='); if (e == std::string::npos) { std::fprintf(stderr, "bad argument %s\n", argv[i]); return 2; } a[s.substr(0, e)] = s.substr(e + 1); }
    auto num = [&](const char* k, double dflt) { return a.count(k) ? std::atof(a[k].c_str()) : dflt; };
    if (!a.count("cells") || !a.count("slots")) { std::fputs("usage: lv cells=<json> slots=<mA,mB,dA,dB> [own=..] [pairs=..] ... (see the source)\n", stderr); return 2; }
    std::ifstream f(a["cells"]); if (!f) { std::fprintf(stderr, "cannot read %s\n", a["cells"].c_str()); return 2; }
    std::stringstream ss; ss << f.rdbuf();
    CellSet C = cells_from_json(Json::parse(ss.str()));
    { std::stringstream s(a["slots"]); std::string t; std::vector<double> v; while (std::getline(s, t, ',')) v.push_back(std::atof(t.c_str()));
      if (v.size() != 4) { std::fputs("slots needs 4 values\n", stderr); return 2; }
      C.meas.slot_down = v[0]; C.meas.slot_down_open = v[1]; C.data.slot_down = v[2]; C.data.slot_down_open = v[3]; }
    if (a.count("slot_lo")) C.cg.slot_lo = num("slot_lo", 0);
    C.data.flux_slot_squares = int(num("data_nslot", 0)); C.meas.flux_slot_squares = int(num("meas_nslot", 0));
    C.data.flux_bump_side = int(num("data_bump", 0)); C.meas.flux_bump_side = int(num("meas_bump", 0));
    const double cell = num("grid", 0.5), xcell = num("xgrid", 1.0), margin = num("margin", kFluxMargin_um), xmargin = num("xmargin", kFluxMargin_um), dd = num("d", kAssumedSquidAsymmetry);
    FluxGrid G = kFluxGrid; G.cell_um = cell; FluxGrid XG = kFluxCrossGrid; XG.cell_um = xcell;
    const ChipDesign D = alpha1_v11(3);
    const ChipLayout L = assemble_chip(D, C);
    const ChipReport R = analyze(D);
    const auto arm = launcher_arm_coupled(D);
    std::printf("cells %s pitch %.0f um; slots measure %.2f / %.2f, data %.2f / %.2f, coupler short side %.2f; route: data feed squares %d bump mode %d, measure %d %d\n",
                a["cells"].substr(a["cells"].find_last_of('/') + 1).c_str(), L.pitch_um, C.meas.slot_down, C.meas.slot_down_open, C.data.slot_down, C.data.slot_down_open, C.cg.slot_lo,
                C.data.flux_slot_squares, C.data.flux_bump_side, C.meas.flux_slot_squares, C.meas.flux_bump_side);
    std::printf("solve: own grid %.3f um (and twice), margin %.0f um; pick-up grid %.3f um, margin %.0f um; asymmetry d %.4f; outline %.0f x %.0f um; %s; problems %zu\n",
                cell, margin, xcell, xmargin, dd, L.outline.w(), L.outline.h(), drc_summary(L).c_str(), L.problems.size());
    std::map<int, std::size_t> ix; for (std::size_t i = 0; i < D.qubits.size(); ++i) ix[D.qubits[i].id] = i;
    auto ids = [&](const std::string& s) { std::vector<int> v; if (s == "all") { for (const auto& q : D.qubits) v.push_back(q.id); return v; }
                                           std::stringstream t(s); for (std::string x; std::getline(t, x, ',');) if (!x.empty()) v.push_back(std::atoi(x.c_str())); return v; };
    struct Own { double M{0}, Mcm{0}, Mcm_coarse{0}, mb{0}, self{0}, k{0}, tcm{0}, tl{0}, loop_eq{0}; bool have{false}; };
    std::map<int, Own> own;
    auto solve_own = [&](int id) -> Own& {
        Own& o = own[id]; if (o.have) return o;
        const auto& q = D.qubits[ix[id]]; const auto& rq = R.q[ix[id]];
        const std::string qn = "Q" + std::to_string(id), fn = "FQ" + std::to_string(id);
        const FluxPair P = flux_coupling_pair(L, qn, fn, G, margin);
        o.have = true; o.M = P.fine.M_pH; o.Mcm = P.fine.M_cm_signed_pH; o.Mcm_coarse = P.coarse.M_cm_signed_pH; o.mb = bump_return_pH(L, "SQ" + std::to_string(id));
        o.self = P.fine.M_cm_pH - kBumpOwnFraction * o.mb;                                   // the drive coupling line_budget uses
        o.k = rq.EJ * std::pow(2 * rq.EC / rq.EJ, 0.25);                                     // Rabi rate per (pH A), up to a constant
        o.tcm = flux_cm_T1_us(P.fine.M_cm_pH + kBumpOwnFraction * o.mb, rq.EJ, rq.f01, 50) / rq.T1_us;
        const double d0 = std::max(std::abs(q.squid_d), dd);
        o.tl = flux_loop_T1_us(P.fine.M_pH, EJ_from_Rn_GHz(q.Rn_kOhm, D.gap_ueV), rq.EC, d0, q.flux, rq.f01, 50) / rq.T1_us;
        o.loop_eq = (P.fine.M_cm_pH + kBumpOwnFraction * o.mb) * std::sqrt(o.tcm / o.tl);     // the common-mode mutual with the loop channel's T1
        const double sum = 1 / std::pow(1 / std::sqrt(o.tcm) + 1 / std::sqrt(o.tl), 2);
        std::printf("own Q%-2d %-9s %s: M %.5f pH, M_cm %+.5f pH (twice the cell %+.5f), Lb/N %.5f pH, I(Phi0/2) %.4f mA, window %.0f x %.0f um, cells %d, iterations %d; "
                    "EJ %.4f EC %.5f f01 %.5f GHz, design T1 %.3f us, flux %.3f, squid_d %.3f; T1 common mode %.4fx, loop %.2fx (as a common-mode mutual %.5f pH = %.4f d M / 2), "
                    "amplitude sum %.4fx; drive %.2f dBm\n", id, q.role.c_str(), arm[ix[id]] ? "A" : "B", o.M, o.Mcm, o.Mcm_coarse, o.mb, P.fine.I_half_mA,
                    P.fine.window.w(), P.fine.window.h(), P.fine.panels, P.fine.iterations, rq.EJ, rq.EC, rq.f01, rq.T1_us, q.flux, q.squid_d, o.tcm, o.tl, o.loop_eq,
                    o.loop_eq / (d0 * o.M / 2), sum, flux_drive_power_dBm(o.self, rq.EJ, rq.EC, kRabiMHz, 50));
        return o;
    };
    if (a.count("own")) for (int id : ids(a["own"])) solve_own(id);
    std::vector<std::pair<int, int>> pairs;
    if (a.count("pairs")) {
        if (a["pairs"] == "all") { for (const auto& q : D.qubits) for (const auto& cp : D.couplings) { const int j = cp.a == q.id ? cp.b : cp.b == q.id ? cp.a : -1; if (j >= 0) pairs.push_back({q.id, j}); } }
        else { std::stringstream ps(a["pairs"]); for (std::string g; std::getline(ps, g, ';');) { const auto c = g.find(':'); if (c == std::string::npos) continue;
                   for (int j : ids(g.substr(c + 1))) pairs.push_back({std::atoi(g.substr(0, c).c_str()), j}); } }
    }
    if (a.count("noncoupled")) { const int i = std::atoi(a["noncoupled"].c_str()); for (const auto& q : D.qubits) if (q.id != i) pairs.push_back({i, q.id}); }
    double w1 = 0, w2 = 0, w3 = 0, w4 = 0; std::string n1, n2, n3, n4;
    for (const auto& [i, j] : pairs) {
        const Own& oi = solve_own(i); const Own& oj = solve_own(j);
        const std::string name = "FQ" + std::to_string(i) + " -> Q" + std::to_string(j);
        const FluxCoupling X = flux_coupling(L, "Q" + std::to_string(j), "FQ" + std::to_string(i), XG, xmargin);
        if (!X.ok) { std::printf("pick-up %s: NOT ok (%s)\n", name.c_str(), X.note.c_str()); continue; }
        bool coupled = false; for (const auto& cp : D.couplings) coupled = coupled || (cp.a == i && cp.b == j) || (cp.a == j && cp.b == i);
        const double nm = std::abs(X.M_cm_signed_pH) + kBumpNeighbourFraction * oi.mb;
        const double r_own = nm / oj.self, r_rabi = nm * oj.k / (oi.self * oi.k);
        const double nmd = nm + dd * X.M_pH / 2;                                             // the neighbour's own loop term, worst sign
        const double r_own_d = nmd / (oj.self - oj.loop_eq), r_rabi_d = nmd * oj.k / ((oi.self - oi.loop_eq) * oi.k);
        std::printf("pick-up %-11s %s: M_cm %+.5f pH (M %.5f), window %.0f x %.0f um, cells %d; ratio own-line %.3f %%, target-Rabi %.3f %%; with the asymmetry term in the "
                    "drive coupling (worst sign): own-line %.3f %%, target-Rabi %.3f %%\n", name.c_str(), coupled ? "coupled" : "NOT coupled", X.M_cm_signed_pH, X.M_pH,
                    X.window.w(), X.window.h(), X.panels, 100 * r_own, 100 * r_rabi, 100 * r_own_d, 100 * r_rabi_d);
        if (!coupled) continue;
        auto worse = [&](double r, double& w, std::string& n) { if (std::isnan(r)) r = 1e300; if (r > w) { w = r; n = name; } };      // no M_cm on either side: never the smaller ratio
        worse(r_own, w1, n1); worse(r_rabi, w2, n2); worse(r_own_d, w3, n3); worse(r_rabi_d, w4, n4);
    }
    double wt = 1e300, wc = 1e300; int qt = -1, qc = -1;
    for (const auto& [id, o] : own) { const double s = 1 / std::pow(1 / std::sqrt(o.tcm) + 1 / std::sqrt(o.tl), 2); if (s < wt) { wt = s; qt = id; } if (o.tcm < wc) { wc = o.tcm; qc = id; } }
    if (!own.empty()) std::printf("worst of the %zu qubits solved: T1 amplitude sum %.4fx (Q%d), common mode alone %.4fx (Q%d)\n", own.size(), wt, qt, wc, qc);
    if (w1 > 0) std::printf("worst of the coupled pairs solved: own-line %.3f %% (%s), target-Rabi %.3f %% (%s); with the asymmetry term: own-line %.3f %% (%s), target-Rabi %.3f %% (%s)\n",
                            100 * w1, n1.c_str(), 100 * w2, n2.c_str(), 100 * w3, n3.c_str(), 100 * w4, n4.c_str());
}
