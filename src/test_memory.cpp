// 内存核对：600,000 格（600001 节点）高阶导热网格上开启双面热流量热，
// 并在同一进程内保持大网格存活的同时运行完整反算流水线
// （灵敏度矩阵 + SVD + Tikhonov + 重跑）。
// 要求进程峰值工作集 RSS <= 144 MiB。
// 大网格时间推进用 Crank-Nicolson（显式 RK4 在该分辨率下步长 ~1e-10 s）；
// 反算本身仍在独立粗网格上走 RK4 高阶路径，与交付工具一致。
#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "inverse.hpp"
#include "rng.hpp"
#include "scenario.hpp"

using namespace tp;

int main() {
    const int kCells = 600000;          // 六十万格
    const int n = kCells + 1;           // 节点数（含两端）
    const double dt = kSampleDt;        // CN 每采样间隔一步
    const double tEnd = kTEnd;

    Material mat = defaultMaterial();
    std::cout << "[mem] allocating CN solver n=" << n << " cells=" << kCells
              << " dx=" << mat.L / kCells << " m\n";
    CrankNicolsonSolver cn(mat, n, dt);
    Vec T0(n, kTInit);
    cn.setInitial(T0);

    FluxFunc qL = [](double t) { return knownLeftFlux(t); };
    FluxFunc qR = [](double t) { return unknownRightFluxTruth(t); };
    double x1 = probeXForId(1, mat.L);
    double x2 = probeXForId(2, mat.L);

    // 采样 + 双面量热 + 储热记账。
    std::vector<double> ts{0.0}, p1{cn.sampleAtX(x1)}, p2{cn.sampleAtX(x2)};
    Vec qLs{qL(0.0)}, qRs{qR(0.0)};
    double t0mean = cn.meanTemperature();
    Vec dU{HeatSolver::storageDeltaPerArea(mat, cn.meanTemperature(), t0mean)};
    int steps = static_cast<int>(std::llround(tEnd / dt));
    for (int k = 1; k <= steps; ++k) {
        cn.step(qL, qR);
        double tk = cn.time();
        ts.push_back(tk);
        p1.push_back(cn.sampleAtX(x1));
        p2.push_back(cn.sampleAtX(x2));
        qLs.push_back(qL(tk));
        qRs.push_back(qR(tk));
        dU.push_back(HeatSolver::storageDeltaPerArea(mat, cn.meanTemperature(), t0mean));
    }
    Vec QL(ts.size(), 0.0), QR(ts.size(), 0.0);
    for (std::size_t i = 1; i < ts.size(); ++i) {
        QL[i] = QL[i - 1] + 0.5 * (qLs[i - 1] + qLs[i]) * (ts[i] - ts[i - 1]);
        QR[i] = QR[i - 1] + 0.5 * (qRs[i - 1] + qRs[i]) * (ts[i] - ts[i - 1]);
    }
    std::cout << "[mem] dual-face calorimetry on 600k grid: QL="
              << std::fixed << std::setprecision(1) << QL.back()
              << " QR=" << QR.back() << " dU=" << dU.back() << " J/m^2\n";

    // 用大网格探针读数构造观测（固定种子噪声），在大网格存活时跑完整反算。
    Observation obs;
    obs.mat = mat;
    obs.t = ts;
    obs.dt = dt;
    obs.probeIds = {1, 2};
    obs.probeX = {x1, x2};
    obs.qKnown = qLs;
    int nT = static_cast<int>(ts.size());
    obs.Y = Mat(nT, Vec(2, 0.0));
    Pcg32 rng1(kNoiseSeed + 1000003ull);
    Pcg32 rng2(kNoiseSeed + 2000009ull);
    for (int k = 0; k < nT; ++k) {
        obs.Y[k][0] = p1[k] + kNoiseSigma * rng1.next_gaussian();
        obs.Y[k][1] = p2[k] + kNoiseSigma * rng2.next_gaussian();
    }

    InverseOptions iopt;  // 默认 8 段、101 节点 RK4/order4、sigma=0.05
    std::cout << "[mem] running full inversion while 600k solver is alive ...\n";
    InverseResult inv = runInverse(obs, iopt);
    std::cout << "[mem] inversion done: reversal=" << inv.direction
              << " confirmed=" << (inv.reversalConfirmed ? 1 : 0)
              << " QR_rec=" << std::fixed << std::setprecision(1)
              << inv.qrTotal << " J/m^2\n";

    unsigned long long rss = peakWorkingSetBytes();
    const double rssMiB = static_cast<double>(rss) / (1024.0 * 1024.0);
    const double limitMiB = 144.0;
    std::cout << "[mem] peak RSS = " << std::fixed << std::setprecision(2)
              << rssMiB << " MiB (" << rss << " bytes), limit " << limitMiB
              << " MiB\n";
    bool ok = rss > 0 && rssMiB <= limitMiB;
    std::cout << "[mem] RSS check: " << (ok ? "PASS" : "FAIL") << "\n";
    return ok ? 0 : 1;
}
