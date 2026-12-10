// 光滑制造解（MMS）空间收敛测试：
//   取精确温度 T_ex(t,x) = 300 + A*sin(pi x/L)*cos(omega t) + B*(x/L)
//   由 PDE rho cp T_t = k T_xx + s 反解体积源 s，并按 Neumann 符号约定
//   给定两面热流 qL=-k T_x(0)、qR=k T_x(L)。
// 在多套网格上积分到同一时刻，比较节点 L2 误差，用相邻网格误差估算阶数，
// 要求 order=2 与 order=4 求解器的实测收敛阶均 >= 2.0（高阶方案应明显更高）。
// 另含一个常热流符号/能量 sanity：单面恒定 q 注入，平均温升应≈ q t/(rho cp L)。
#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>

#include "heat1d.hpp"
#include "material.hpp"

using namespace tp;

namespace {
constexpr double kPi = 3.14159265358979323846;

struct MmsCase {
    Material mat;
    double A = 12.0;     // K
    double B = 8.0;      // K，线性分量（产生非零边界热流）
    double omega = 0.35; // rad/s
    double tEnd = 6.0;   // s
};

double exactT(const MmsCase& c, double t, double x) {
    double xi = x / c.mat.L;
    return 300.0 + c.A * std::sin(kPi * xi) * std::cos(c.omega * t) + c.B * xi;
}

double exactTx(const MmsCase& c, double t, double x) {
    double xi = x / c.mat.L;
    return c.A * (kPi / c.mat.L) * std::cos(kPi * xi) * std::cos(c.omega * t)
           + c.B / c.mat.L;
}

double mmsSource(const MmsCase& c, double t, double x) {
    // s = rho cp T_t - k T_xx
    double xi = x / c.mat.L;
    double Tt = -c.A * c.omega * std::sin(kPi * xi) * std::sin(c.omega * t);
    double Txx = -c.A * (kPi * kPi) / (c.mat.L * c.mat.L) *
                 std::sin(kPi * xi) * std::cos(c.omega * t);
    return c.mat.rho * c.mat.cp * Tt - c.mat.k * Txx;
}

double runMmsGrid(const MmsCase& c, int n, int order, double& l2err,
                  double& maxerr) {
    SolverConfig cfg;
    cfg.n = n;
    cfg.order = order;
    // 让时间误差相对空间误差可忽略：固定很小的步长上限。
    cfg.dtMax = 1.0e-4;
    Vec T0(n);
    for (int i = 0; i < n; ++i) {
        double x = c.mat.L * i / (n - 1);
        T0[i] = exactT(c, 0.0, x);
    }
    HeatSolver solver(c.mat, cfg, T0);
    FluxFunc qL = [&](double t) { return -c.mat.k * exactTx(c, t, 0.0); };
    FluxFunc qR = [&](double t) { return c.mat.k * exactTx(c, t, c.mat.L); };
    SourceFunc src = [&](double t, double x) { return mmsSource(c, t, x); };
    solver.advanceTo(c.tEnd, qL, qR, src);

    double sum2 = 0.0;
    maxerr = 0.0;
    double dx = c.mat.L / (n - 1);
    for (int i = 0; i < n; ++i) {
        double x = c.mat.L * i / (n - 1);
        double e = solver.T()[i] - exactT(c, c.tEnd, x);
        sum2 += e * e;
        maxerr = std::max(maxerr, std::fabs(e));
    }
    // 离散 L2（梯形/矩形权重 dx）。
    l2err = std::sqrt(sum2 * dx / c.mat.L);  // 归一化 L2
    return solver.dtMax();
}

bool checkConvergenceOrder(int order, const std::vector<int>& grids,
                           double minOrder) {
    MmsCase c;
    std::vector<double> errs;
    std::cout << "\n[MMS] solver order=" << order
              << "  (smooth manufactured solution, tEnd=" << c.tEnd << "s)\n";
    std::cout << "  nodes   dx(m)        L2_norm_err   max_err\n";
    for (int n : grids) {
        double l2, mx;
        runMmsGrid(c, n, order, l2, mx);
        errs.push_back(l2);
        std::cout << "  " << std::setw(5) << n << "  " << std::scientific
                  << std::setprecision(3) << c.mat.L / (n - 1) << "  "
                  << l2 << "   " << mx << "\n";
    }
    bool ok = true;
    std::cout << "  observed orders (L2):\n";
    for (std::size_t i = 1; i < errs.size(); ++i) {
        double hCoarse = c.mat.L / (grids[i - 1] - 1);
        double hFine = c.mat.L / (grids[i] - 1);
        double p = std::log(errs[i - 1] / errs[i]) / std::log(hCoarse / hFine);
        std::cout << "    n " << grids[i - 1] << "->" << grids[i]
                  << ": p=" << std::fixed << std::setprecision(3) << p << "\n";
        if (i == errs.size() - 1 && p < minOrder) ok = false;
    }
    std::cout << "  requirement p >= " << minOrder << " on finest pair: "
              << (ok ? "PASS" : "FAIL") << "\n";
    return ok;
}

bool checkFluxSignAndEnergy() {
    // 左端面恒定注入 qL=+2000 W/m^2，右端面 qR=0，无热源；
    // 短时间内温度近似均匀抬升（扩散时间 L^2/alpha ~ 34s，取 t=2s），
    // 平均温升应≈ qL*t/(rho cp L)。
    Material m = defaultMaterial();
    SolverConfig cfg;
    cfg.n = 201;
    cfg.order = 4;
    double tEnd = 2.0;
    Vec T0(cfg.n, 300.0);
    HeatSolver s(m, cfg, T0);
    FluxFunc qL = [](double) { return 2000.0; };
    FluxFunc qR = [](double) { return 0.0; };
    s.advanceTo(tEnd, qL, qR, nullptr);
    double dT = s.meanTemperature() - 300.0;
    double expected = 2000.0 * tEnd / (m.rho * m.cp * m.L);
    double rel = std::fabs(dT - expected) / expected;
    std::cout << "\n[sign/energy] qL=+2000 W/m2 into plate, t=" << tEnd
              << "s: mean dT=" << std::fixed << std::setprecision(5) << dT
              << " K, lumped expectation=" << expected
              << " K, rel err=" << std::scientific << rel << "\n";
    bool ok = rel < 0.02;  // 2s 内有少量非均匀扩散，2% 容差
    std::cout << "[sign/energy] sign convention (q>0 = into plate) & energy: "
              << (ok ? "PASS" : "FAIL") << "\n";
    return ok;
}

}  // namespace

int main() {
    std::vector<int> grids{41, 81, 161, 321};
    bool ok2 = checkConvergenceOrder(2, grids, 2.0);
    bool ok4 = checkConvergenceOrder(4, grids, 2.0);
    bool okSign = checkFluxSignAndEnergy();
    std::cout << "\n[convergence] OVERALL: "
              << ((ok2 && ok4 && okSign) ? "PASS" : "FAIL") << "\n";
    return (ok2 && ok4 && okSign) ? 0 : 1;
}
