#ifndef THINPLATE_HEAT1D_HPP
#define THINPLATE_HEAT1D_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <vector>

#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <psapi.h>
#endif

#include "linalg.hpp"

// 一维薄板瞬态导热（单位面积，厚度 L，坐标 x∈[0,L]）：
//   rho*cp * dT/dt = k * d2T/dx2 + s(t,x)
// 边界采用热流（Neumann）条件，符号约定为“进入板内为正”：
//   左端面 x=0:  -k dT/dx(0)   = qL(t)   -> dT/dx(0) = -qL/k
//   右端面 x=L:   k dT/dx(L)   = qR(t)   -> dT/dx(L) =  qR/k
// 因此 q>0 表示该面向板内吸热，q<0 表示向板外放热。
// 空间离散：order=2 三点中心差分；order=4 内部五点中心差分，
// 边界节点用满足 Neumann 条件的高阶单侧/鬼点公式（边界局部 3 阶、
// 全局实测不低于 2 阶，MMS 用例专门核对收敛阶）。
// 时间推进：经典四阶 RK4，步长按显式稳定性 + 目标输出时刻精确命中。

namespace tp {

using FluxFunc = std::function<double(double t)>;
using SourceFunc = std::function<double(double t, double x)>;

struct Material {
    double rho = 7850.0;   // kg/m^3
    double cp = 490.0;     // J/(kg K)
    double k = 45.0;       // W/(m K)
    double L = 0.02;       // m，板厚 20 mm
    double alpha() const { return k / (rho * cp); }  // m^2/s
    double volumetricHeatCapacity() const { return rho * cp; }  // J/(m^3 K)
};

struct SolverConfig {
    int n = 200;                 // 均匀网格节点数（含两端）
    int order = 4;               // 2 或 4
    double dtMax = -1.0;         // <=0 时按稳定性自动取 dtSafety*dx^2/alpha
    double dtSafety = 0.45;      // RK4 显式稳定余量（RK4 实轴限 ~2.78，留裕度）
};

class HeatSolver {
public:
    HeatSolver(Material mat, SolverConfig cfg, Vec T0)
        : mat_(std::move(mat)), cfg_(std::move(cfg)) {
        n_ = cfg_.n;
        dx_ = mat_.L / static_cast<double>(n_ - 1);
        alpha_ = mat_.alpha();
        rc_ = mat_.volumetricHeatCapacity();
        T_ = std::move(T0);
        if (static_cast<int>(T_.size()) != n_)
            throw std::runtime_error("HeatSolver: T0 size != n");
        if (cfg_.order != 2 && cfg_.order != 4)
            throw std::runtime_error("HeatSolver: order must be 2 or 4");
        dtStable_ = cfg_.dtSafety * dx_ * dx_ / alpha_;
        dtMax_ = cfg_.dtMax > 0.0 ? std::min(cfg_.dtMax, dtStable_) : dtStable_;
        wk1_.assign(n_, 0.0); wk2_.assign(n_, 0.0); wk3_.assign(n_, 0.0);
        wk4_.assign(n_, 0.0); wt2_.assign(n_, 0.0); wt3_.assign(n_, 0.0);
        wt4_.assign(n_, 0.0);
    }

    int n() const { return n_; }
    double dx() const { return dx_; }
    double alpha() const { return alpha_; }
    double dtMax() const { return dtMax_; }
    const Vec& T() const { return T_; }
    const Material& material() const { return mat_; }

    // 线性插值取任意 x 处温度（探针位置）。
    double sampleAtX(double x) const {
        double u = x / dx_;
        int i = static_cast<int>(std::floor(u));
        if (i <= 0) return T_.front();
        if (i >= n_ - 1) return T_.back();
        double w = u - static_cast<double>(i);
        return (1.0 - w) * T_[i] + w * T_[i + 1];
    }

    double meanTemperature() const {
        // 梯形积分 / L（端点权重 1/2）。
        double s = 0.5 * T_.front();
        for (int i = 1; i < n_ - 1; ++i) s += T_[i];
        s += 0.5 * T_.back();
        return s * dx_ / mat_.L;
    }

    // 单位面积、相对 T0 均匀基准的板内储热差：rho*cp * ∫(T-Tref) dx。
    // 这里传入当前平均温度与参考平均温度。
    static double storageDeltaPerArea(const Material& m, double meanT, double meanTref) {
        return m.volumetricHeatCapacity() * m.L * (meanT - meanTref);  // J/m^2
    }

    // 计算 dT/dt（已含 1/(rho cp)），写入 d（长度 n）。qL/qR 为当前时刻
    // 边界热流，source 为体积热源 W/m^3（可为空）。
    void derivativeInto(double t, const Vec& T, double qL, double qR,
                        const SourceFunc& source, Vec& d) const {
        const double invRc = 1.0 / rc_;
        const double k = mat_.k;
        const double dx2 = dx_ * dx_;

        // ---- 边界处理 ----
        // order=2：三点中心 + 鬼点，鬼点由 Neumann 条件解出：
        //   左：-k(T1-T[-1])/(2dx)=qL  ->  T[-1] = T1 + 2 dx qL/k
        //   右： k(T[N]-T[N-2])/(2dx)=qR -> T[N] = T[N-2] + 2 dx qR/k
        // order=4：
        //   端点 i=0 / i=n-1 用满足 Neumann 的四阶单侧二阶导模板
        //     f''(0) ≈ (10 f0 -56 f1 +78 f2 -40 f3 +8 f4)/(12 h^2) + qL/(k h)
        //     f''(L) ≈ (10 fN -56 fN-1 +78 fN-2 -40 fN-3 +8 fN-4)/(12 h^2) + qR/(k h)
        //   （对 f'=∓q/k 的线性剖面严格为零，已验证；局部截断 O(h^3)）
        //   内部五点中心模板在 i=1 / i=n-2 需要网格外值，用四阶外推鬼点：
        //     f(-h) ≈ 5 f0 -10 f1 +10 f2 -5 f3 + f4   （误差 O(h^5)）
        double Tm1 = 0.0, Tp1 = 0.0;
        if (cfg_.order == 2) {
            Tm1 = T[1] + 2.0 * dx_ * qL / k;
            Tp1 = T[n_ - 2] + 2.0 * dx_ * qR / k;
        } else {
            Tm1 = 5.0 * T[0] - 10.0 * T[1] + 10.0 * T[2] - 5.0 * T[3] + T[4];
            Tp1 = 5.0 * T[n_ - 1] - 10.0 * T[n_ - 2] + 10.0 * T[n_ - 3] -
                  5.0 * T[n_ - 4] + T[n_ - 5];
        }

        // 取值辅助：负索引取左鬼点，>=n 取右鬼点（五点模板最多越界一格）。
        auto val = [&](int idx) -> double {
            if (idx >= 0 && idx < n_) return T[idx];
            if (idx == -1) return Tm1;
            if (idx == n_) return Tp1;
            return 0.0;
        };

        auto lap = [&](int i) -> double {
            if (cfg_.order == 2) {
                // 三点中心（含鬼点）。
                return (val(i - 1) - 2.0 * val(i) + val(i + 1)) / dx2;
            }
            if (i == 0) {
                return (10.0 * T[0] - 56.0 * T[1] + 78.0 * T[2] -
                        40.0 * T[3] + 8.0 * T[4]) / (12.0 * dx2) +
                       qL / (mat_.k * dx_);
            }
            if (i == n_ - 1) {
                return (10.0 * T[n_ - 1] - 56.0 * T[n_ - 2] +
                        78.0 * T[n_ - 3] - 40.0 * T[n_ - 4] +
                        8.0 * T[n_ - 5]) / (12.0 * dx2) +
                       qR / (mat_.k * dx_);
            }
            // 内部五点中心：(-f_{i-2}+16 f_{i-1}-30 f_i+16 f_{i+1}-f_{i+2})/(12 dx^2)
            return (-val(i - 2) + 16.0 * val(i - 1) - 30.0 * val(i) +
                    16.0 * val(i + 1) - val(i + 2)) /
                   (12.0 * dx2);
        };

        for (int i = 0; i < n_; ++i) {
            double s = source ? source(t, i * dx_) : 0.0;
            d[i] = invRc * (mat_.k * lap(i) + s);
        }
    }

    // 单个 RK4 子步（给定步长与该步内的通量/源函数），复用成员工作数组。
    void rk4Step(double t, double dt, const FluxFunc& qL, const FluxFunc& qR,
                 const SourceFunc& source) {
        derivativeInto(t, T_, qL(t), qR(t), source, wk1_);
        for (int i = 0; i < n_; ++i) wt2_[i] = T_[i] + 0.5 * dt * wk1_[i];
        derivativeInto(t + 0.5 * dt, wt2_, qL(t + 0.5 * dt),
                       qR(t + 0.5 * dt), source, wk2_);
        for (int i = 0; i < n_; ++i) wt3_[i] = T_[i] + 0.5 * dt * wk2_[i];
        derivativeInto(t + 0.5 * dt, wt3_, qL(t + 0.5 * dt),
                       qR(t + 0.5 * dt), source, wk3_);
        for (int i = 0; i < n_; ++i) wt4_[i] = T_[i] + dt * wk3_[i];
        derivativeInto(t + dt, wt4_, qL(t + dt), qR(t + dt), source, wk4_);
        for (int i = 0; i < n_; ++i)
            T_[i] += dt / 6.0 * (wk1_[i] + 2.0 * wk2_[i] + 2.0 * wk3_[i] + wk4_[i]);
        time_ += dt;
    }

    double time() const { return time_; }

    // 推进到目标时刻 tTarget（精确命中），内部自动切分稳定子步。
    void advanceTo(double tTarget, const FluxFunc& qL, const FluxFunc& qR,
                   const SourceFunc& source = nullptr) {
        if (tTarget < time_ - 1e-15)
            throw std::runtime_error("HeatSolver::advanceTo: target in the past");
        double remaining = tTarget - time_;
        while (remaining > 1e-12) {
            double dt = std::min(dtMax_, remaining);
            // 避免浮点残余导致的极小末步反复。
            if (remaining - dt < 1e-12) dt = remaining;
            rk4Step(time_, dt, qL, qR, source);
            remaining = tTarget - time_;
        }
        time_ = tTarget;
    }

private:
    Material mat_;
    SolverConfig cfg_;
    int n_ = 0;
    double dx_ = 0.0;
    double alpha_ = 0.0;
    double rc_ = 0.0;
    double dtStable_ = 0.0;
    double dtMax_ = 0.0;
    double time_ = 0.0;
    Vec T_;
    Vec wk1_, wk2_, wk3_, wk4_, wt2_, wt3_, wt4_;
};

struct ProbeSeries {
    Vec t;                 // 采样时刻
    std::vector<Vec> probes;  // probes[p][k]
    Vec mean;              // 截面平均温度
    Vec qL;                // 采样时刻已知/给定的左面热流
    Vec qR;                // 采样时刻右面热流（正=入板）
    Vec QL;                // 截至该时刻左面累计入板热量 J/m^2（梯形）
    Vec QR;                // 右面累计
    Vec dU;                // 板内储热差 J/m^2（相对 t=0）
};

// 以 sampleDt 等间隔采样运行正问题，并同步做逐面热量与储热记账。
// probeX 为探针坐标（米）。qL/qR 为任意时间热流函数。
inline ProbeSeries runProbeSeries(const Material& mat, const SolverConfig& cfg,
                                  const Vec& T0, double tEnd, double sampleDt,
                                  const std::vector<double>& probeX,
                                  const FluxFunc& qL, const FluxFunc& qR,
                                  const SourceFunc& source = nullptr) {
    HeatSolver solver(mat, cfg, T0);
    ProbeSeries out;
    const int np = static_cast<int>(probeX.size());
    out.probes.resize(np);
    double t0mean = solver.meanTemperature();

    auto record = [&](double t) {
        out.t.push_back(t);
        for (int p = 0; p < np; ++p)
            out.probes[p].push_back(solver.sampleAtX(probeX[p]));
        double m = solver.meanTemperature();
        out.mean.push_back(m);
        out.qL.push_back(qL(t));
        out.qR.push_back(qR(t));
        out.dU.push_back(HeatSolver::storageDeltaPerArea(mat, m, t0mean));
    };

    record(0.0);
    int kSteps = static_cast<int>(std::llround(tEnd / sampleDt));
    for (int k = 1; k <= kSteps; ++k) {
        double tk = k * sampleDt;
        solver.advanceTo(tk, qL, qR, source);
        record(tk);
    }

    // 梯形累计热量（逐面，单位面积 J/m^2）。
    int nt = static_cast<int>(out.t.size());
    out.QL.assign(nt, 0.0);
    out.QR.assign(nt, 0.0);
    for (int i = 1; i < nt; ++i) {
        out.QL[i] = out.QL[i - 1] + 0.5 * (out.qL[i - 1] + out.qL[i]) *
                                          (out.t[i] - out.t[i - 1]);
        out.QR[i] = out.QR[i - 1] + 0.5 * (out.qR[i - 1] + out.qR[i]) *
                                          (out.t[i] - out.t[i - 1]);
    }
    return out;
}

// Windows 进程峰值工作集（RSS），字节；非 Windows 返回 0。
inline unsigned long long peakWorkingSetBytes() {
#ifdef _WIN32
    PROCESS_MEMORY_COUNTERS pmc{};
    if (GetProcessMemoryInfo(GetCurrentProcess(), &pmc, sizeof(pmc)))
        return static_cast<unsigned long long>(pmc.PeakWorkingSetSize);
#endif
    return 0;
}

// Crank-Nicolson 隐式求解器（空间二阶三点 + Neumann 鬼点，时间二阶）。
// 仅用于 60 万格级内存/记账场景：显式 RK4 在该网格下步长约 1e-10 s 不可行，
// CN 无条件稳定，可用与采样同阶的大步长；反算的灵敏度数学仍由 RK4 高阶
// 求解器在独立粗网格上完成。矩阵恒定，Thomas 分解只做一次。
class CrankNicolsonSolver {
public:
    CrankNicolsonSolver(Material mat, int n, double dt)
        : mat_(std::move(mat)), n_(n), dx_(mat_.L / static_cast<double>(n - 1)),
          dt_(dt), T_(n, 0.0), lo_(n, 0.0), di_(n, 0.0), up_(n, 0.0),
          cp_(n, 0.0), rhs_(n, 0.0) {
        double a = mat_.alpha() / (dx_ * dx_);
        // M = I - dt/2 A，A 为二阶 Neumann 离散算子。
        for (int i = 0; i < n_; ++i) {
            if (i == 0) {
                di_[i] = 1.0 + dt_ * a;
                up_[i] = -dt_ * a;       // A[0][1]=+2a -> M[0][1]=-dt a
            } else if (i == n_ - 1) {
                lo_[i] = -dt_ * a;       // A[n-1][n-2]=+2a
                di_[i] = 1.0 + dt_ * a;
            } else {
                lo_[i] = -0.5 * dt_ * a;
                di_[i] = 1.0 + dt_ * a;
                up_[i] = -0.5 * dt_ * a;
            }
        }
        // Thomas 前向消元预计算 cp。
        cp_[0] = up_[0] / di_[0];
        for (int i = 1; i < n_; ++i) {
            double denom = di_[i] - lo_[i] * cp_[i - 1];
            if (i < n_ - 1) cp_[i] = up_[i] / denom;
        }
    }

    void setInitial(const Vec& T0) { T_ = T0; }
    const Vec& T() const { return T_; }
    int n() const { return n_; }
    double time() const { return time_; }

    double sampleAtX(double x) const {
        double u = x / dx_;
        int i = static_cast<int>(std::floor(u));
        if (i <= 0) return T_.front();
        if (i >= n_ - 1) return T_.back();
        double w = u - static_cast<double>(i);
        return (1.0 - w) * T_[i] + w * T_[i + 1];
    }

    double meanTemperature() const {
        double s = 0.5 * T_.front();
        for (int i = 1; i < n_ - 1; ++i) s += T_[i];
        s += 0.5 * T_.back();
        return s * dx_ / mat_.L;
    }

    // 推进一个 CN 步：t -> t+dt，边界热流取两端时刻值（梯形）。
    void step(const FluxFunc& qL, const FluxFunc& qR) {
        double t0 = time_;
        double t1 = t0 + dt_;
        double qL0 = qL(t0), qL1 = qL(t1);
        double qR0 = qR(t0), qR1 = qR(t1);
        double a = mat_.alpha() / (dx_ * dx_);
        double cB = 2.0 / (mat_.rho * mat_.cp * dx_);  // 边界通量强迫系数

        // rhs = T + dt/2 (A T + g_n) + dt/2 g_{n+1}
        for (int i = 0; i < n_; ++i) {
            double AT;
            double g = 0.0;
            if (i == 0) {
                AT = 2.0 * a * (T_[1] - T_[0]);
                g = cB * 0.5 * (qL0 + qL1);  // 已含 dt/2 外的 g 时间平均
                rhs_[i] = T_[i] + 0.5 * dt_ * AT + dt_ * g;
            } else if (i == n_ - 1) {
                AT = 2.0 * a * (T_[n_ - 2] - T_[n_ - 1]);
                g = cB * 0.5 * (qR0 + qR1);
                rhs_[i] = T_[i] + 0.5 * dt_ * AT + dt_ * g;
            } else {
                AT = a * (T_[i - 1] - 2.0 * T_[i] + T_[i + 1]);
                rhs_[i] = T_[i] + 0.5 * dt_ * AT;
            }
        }

        // Thomas 求解 M T^{n+1} = rhs，解直接写入 T_。
        // 前向（dp 复用 T_ 不行，用 rhs_ 自身做更新会破坏？用 T_ 暂存 dp）。
        // 先把 rhs 前向消元结果存入 T_（作为 dp），再回代。
        T_[0] = rhs_[0] / di_[0];
        for (int i = 1; i < n_; ++i) {
            double denom = di_[i] - lo_[i] * cp_[i - 1];
            T_[i] = (rhs_[i] - lo_[i] * T_[i - 1]) / denom;
        }
        for (int i = n_ - 2; i >= 0; --i)
            T_[i] = T_[i] - cp_[i] * T_[i + 1];
        time_ = t1;
    }

private:
    Material mat_;
    int n_;
    double dx_;
    double dt_;
    double time_ = 0.0;
    Vec T_;
    Vec lo_, di_, up_, cp_, rhs_;
};

}  // namespace tp

#endif
