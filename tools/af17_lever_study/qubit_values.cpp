// AF-17 lever study: the device values of each qubit that the line-budget formulas use (no solve).
#include "qpuforge/qpuforge.hpp"
#include "qpuforge/layout.hpp"
using namespace qpuforge; using namespace qpuforge::layout;
int main() {
    const ChipDesign D = alpha1_v11(3);
    const ChipReport R = analyze(D);
    const auto arm = launcher_arm_coupled(D);
    std::printf("# id role class EJ_GHz EC_GHz f01_GHz T1_design_us flux squid_d EJsum_from_Rn_GHz x_um y_um\n");
    for (std::size_t i = 0; i < D.qubits.size(); ++i) {
        const auto& q = D.qubits[i]; const auto& r = R.q[i];
        std::printf("%d %s %s %.6f %.6f %.6f %.4f %.4f %.4f %.6f %.1f %.1f\n", q.id, q.role.c_str(), arm[i] ? "A" : "B", r.EJ, r.EC, r.f01, r.T1_us, q.flux, q.squid_d,
                    EJ_from_Rn_GHz(q.Rn_kOhm, D.gap_ueV), q.x_um, q.y_um);
    }
    std::printf("# couplings (coupler pairs):");
    for (const auto& c : D.couplings) std::printf(" %d-%d", c.a, c.b);
    std::printf("\n# constants: kAssumedSquidAsymmetry %.3f kBumpOwnFraction %.2f kBumpNeighbourFraction %.2f kBumpInductance_pH %.2f kRabiMHz %.1f kLineT1Margin %.1f kMaxDriveCrosstalk %.2f\n",
                kAssumedSquidAsymmetry, kBumpOwnFraction, kBumpNeighbourFraction, kBumpInductance_pH, kRabiMHz, kLineT1Margin, kMaxDriveCrosstalk);
}
