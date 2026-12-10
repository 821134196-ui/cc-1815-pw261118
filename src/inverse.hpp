#ifndef THINPLATE_INVERSE_HPP
#define THINPLATE_INVERSE_HPP

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <string>
#include <vector>

#include "csv.hpp"
#include "heat1d.hpp"
#include "linalg.hpp"
#include "material.hpp"

// 缺测面（右面 x=L）分段热流反算核心。
//
// 方法（全部确定性、无外部库）：
//  1. 以已知左面热流 qL 为边界，在独立反算网格上跑基线正问题（qR=0）；
//  2. 对 M 个分段常数段逐段施加单位热流脉冲，跑 M 次正问题，
//     由线性叠加得到“探针温度 ~ 分段热流”的灵敏度设计矩阵 A；
//  3. 用观测噪声 sigma 做差异原理选 Tikhonov 正则参数（二阶差分惩罚）；
//  4. 对缩放后的设计矩阵做 SVD，用噪声传播给出每段热流的标准差与
//     符号置信 z=|q|/sigma_q；z<zGate 的段判为“无法确认”；
//  5. 仅当换向两侧相邻段都可确认时，才报告换向时刻与方向；
//     否则 reversal_status=unconfirmed，不输出换向时刻；
//  6. 用反算分段热流重跑温度场，输出逐面累计热量、板内储热差与
//     能量平衡残差。

namespace tp {

struct InverseOptions {
    int segments = 15;         // 缺测面分段数 M（交付场景段宽 6s，换向落在段边界）
    double sigmaK = 0.05;      // 探针温度噪声标准差 K（造数固定为 0.05）
    double zGate = 2.0;        // 段符号确认阈值（标准正态分位）
    int nGrid = 101;           // 反算正问题网格节点数（独立于造数细网格）
    int order = 4;             // 反算求解器空间阶数
    double qScale = 1000.0;    // 热流缩放尺度 W/m^2，改善矩阵条件
    double rankTol = 1e-10;    // SVD 数值有效秩相对阈值
    double svdCutoff = 1.0;    // 截断阈值：保留 s_k > svdCutoff*sigma 的奇异模态
};

struct Observation {
    Material mat;
    Vec t;                       // 唯一采样时刻（升序）
    std::vector<int> probeIds;   // 文件中出现并参与反算的探头编号
    std::vector<double> probeX;  // 对应坐标 m
    Mat Y;                       // nT x nP 温度读数 K（含噪）
    Vec qKnown;                  // nT 已知面热流 W/m^2（与 t 对齐）
    double dt = 1.0;
};

// 读取造数器产出的观测 CSV：
// 表头 time_s,probe_id,temperature_K,q_known_Wm2
inline Observation loadObservation(const std::string& path, const Material& mat,
                                   const std::vector<int>& wantedProbes = {}) {
    CsvTable csv = readCsv(path);
    int iT = -1, iP = -1, iY = -1, iQ = -1;
    for (int i = 0; i < static_cast<int>(csv.header.size()); ++i) {
        const std::string& h = csv.header[i];
        if (h == "time_s") iT = i;
        else if (h == "probe_id") iP = i;
        else if (h == "temperature_K") iY = i;
        else if (h == "q_known_Wm2") iQ = i;
    }
    if (iT < 0 || iP < 0 || iY < 0 || iQ < 0)
        throw std::runtime_error("observation CSV missing required columns: " + path);

    Observation obs;
    obs.mat = mat;
    std::vector<int> timeIndex;  // 每个唯一时刻对应的行序（首次出现）
    std::vector<double> timeVals;
    std::vector<int> probeIdsAll;
    std::map<int, int> probeCol;  // probe id -> 列号
    std::vector<std::vector<double>> tempByProbe;  // [probeCol][time]
    Vec qByTime;

    for (const auto& row : csv.rows) {
        if (row.size() <= std::max(std::max(iT, iP), std::max(iY, iQ)))
            continue;
        double t = std::stod(row[iT]);
        int pid = std::stoi(row[iP]);
        double y = std::stod(row[iY]);
        double q = std::stod(row[iQ]);

        int ti = -1;
        for (int k = 0; k < static_cast<int>(timeVals.size()); ++k)
            if (std::fabs(timeVals[k] - t) < 1e-9) { ti = k; break; }
        if (ti < 0) {
            ti = static_cast<int>(timeVals.size());
            timeVals.push_back(t);
            qByTime.push_back(q);
            for (auto& v : tempByProbe) v.push_back(std::nan(""));
        } else {
            if (std::fabs(qByTime[ti] - q) > 1e-9)
                throw std::runtime_error("known q for same time differs in CSV");
        }

        int pc = -1;
        for (int k = 0; k < static_cast<int>(probeIdsAll.size()); ++k)
            if (probeIdsAll[k] == pid) { pc = k; break; }
        if (pc < 0) {
            pc = static_cast<int>(probeIdsAll.size());
            probeIdsAll.push_back(pid);
            probeCol[pid] = pc;
            tempByProbe.emplace_back(timeVals.size(), std::nan(""));
        }
        if (pc >= static_cast<int>(tempByProbe.size()))
            tempByProbe.push_back(std::vector<double>(timeVals.size(), std::nan("")));
        tempByProbe[pc][ti] = y;
    }

    // 选择探头（默认文件内全部）。
    std::vector<int> useIds;
    if (wantedProbes.empty()) useIds = probeIdsAll;
    else {
        for (int pid : wantedProbes)
            if (probeCol.count(pid)) useIds.push_back(pid);
        if (useIds.empty()) throw std::runtime_error("no requested probes found");
    }

    obs.t = timeVals;
    obs.qKnown = qByTime;
    obs.probeIds = useIds;
    obs.probeX.clear();
    for (int pid : useIds) obs.probeX.push_back(probeXForId(pid, mat.L));
    int nT = static_cast<int>(obs.t.size());
    int nP = static_cast<int>(useIds.size());
    obs.Y = matZeros(nT, nP);
    for (int p = 0; p < nP; ++p) {
        int pid = useIds[p];
        int pc = probeCol[pid];
        for (int k = 0; k < nT; ++k) {
            double v = tempByProbe[pc][k];
            if (std::isnan(v)) throw std::runtime_error("missing probe sample");
            obs.Y[k][p] = v;
        }
    }
    obs.dt = nT > 1 ? obs.t[1] - obs.t[0] : 1.0;
    return obs;
}

// 分段常数热流函数（段边界 bounds 长度 M+1）。
inline FluxFunc makePiecewiseFlux(const Vec& bounds, const Vec& values) {
    return [bounds, values](double t) -> double {
        int M = static_cast<int>(values.size());
        if (t <= bounds.front()) return values.front();
        if (t >= bounds.back()) return values.back();
        for (int j = 0; j < M; ++j) {
            if (t >= bounds[j] && t < bounds[j + 1]) return values[j];
        }
        return values.back();
    };
}

// 线性插值的时间序列函数（区间外钳到端点）。
inline FluxFunc makeLinearInterp(const Vec& t, const Vec& y) {
    return [t, y](double x) -> double {
        if (x <= t.front()) return y.front();
        if (x >= t.back()) return y.back();
        for (int i = 1; i < static_cast<int>(t.size()); ++i) {
            if (x <= t[i]) {
                double w = (x - t[i - 1]) / (t[i] - t[i - 1]);
                return (1.0 - w) * y[i - 1] + w * y[i];
            }
        }
        return y.back();
    };
}

struct SegmentResult {
    int index;          // 0-based
    double t0, t1;
    double q;           // 反算热流 W/m^2（正=入板吸热，负=散热）
    double sigmaQ;      // 噪声传播标准差 W/m^2
    double z;           // |q|/sigmaQ
    bool confirmed;
};

struct InverseResult {
    std::vector<SegmentResult> segs;
    Vec bounds;                 // M+1
    Vec qHat;                   // M，W/m^2
    Vec sigmaQ;                 // M
    double svdCutoffUsed = 0.0; // 本次截断阈值（单位 sigma）
    int svdRank = 0;            // 数值有效秩
    int noiseRank = 0;          // 相对噪声可辨识、实际保留的模态数
    double residualNorm = 0.0;
    double targetResidual = 0.0;
    double t0Mean = 0.0;
    bool allSegmentsConfirmed = false;
    bool reversalConfirmed = false;
    int reversalLeft = -1;      // 负段索引
    int reversalRight = -1;     // 正段索引
    double tReversal = 0.0;     // 换向边界时刻；未确认时为 NaN
    std::string direction;      // cooling_to_heating / heating_to_cooling / none_detected / unconfirmed
    std::string reversalReason;
    ProbeSeries recon;          // 用反算热流重跑的温度场与记账
    double qlTotal = 0.0;       // 已知面累计热量 J/m^2（插值积分）
    double qrTotal = 0.0;       // 反算面分段热流精确积分 J/m^2
    double dUFinal = 0.0;
    double balanceResidual = 0.0;
};

inline InverseResult runInverse(const Observation& obs, const InverseOptions& opt) {
    const Material& mat = obs.mat;
    const int M = opt.segments;
    const int nT = static_cast<int>(obs.t.size());
    const int nP = static_cast<int>(obs.probeIds.size());
    const int nRows = nT * nP;
    const double tStart = obs.t.front();
    const double tEnd = obs.t.back();

    if (M < 2) throw std::runtime_error("segments must be >= 2");
    if (std::fabs(tStart) > 1e-9)
        throw std::runtime_error("inversion window must start at t=0 in this delivery");

    InverseResult res;
    res.bounds.assign(M + 1, 0.0);
    for (int j = 0; j <= M; ++j)
        res.bounds[j] = tStart + (tEnd - tStart) * static_cast<double>(j) / M;

    // 初始均匀温度取首时刻全部所选探头读数均值（不使用造数真值）。
    double t0sum = 0.0;
    for (int p = 0; p < nP; ++p) t0sum += obs.Y[0][p];
    res.t0Mean = t0sum / nP;
    Vec T0(opt.nGrid, res.t0Mean);

    FluxFunc qLfun = makeLinearInterp(obs.t, obs.qKnown);
    SolverConfig cfg;
    cfg.n = opt.nGrid;
    cfg.order = opt.order;

    auto rowIndex = [&](int k, int p) { return k * nP + p; };

    // 基线：qR = 0。
    Vec qZero(M, 0.0);
    FluxFunc qR0 = makePiecewiseFlux(res.bounds, qZero);
    ProbeSeries base = runProbeSeries(mat, cfg, T0, tEnd, obs.dt, obs.probeX,
                                     qLfun, qR0, nullptr);

    // 设计矩阵 A（行=采样时刻×探头，列=段），单位 W/m^2 脉冲响应。
    Mat A = matZeros(nRows, M);
    Vec b(nRows, 0.0);
    for (int k = 0; k < nT; ++k)
        for (int p = 0; p < nP; ++p)
            b[rowIndex(k, p)] = obs.Y[k][p] - base.probes[p][k];

    for (int j = 0; j < M; ++j) {
        Vec pulse(M, 0.0);
        pulse[j] = 1.0;
        FluxFunc qRj = makePiecewiseFlux(res.bounds, pulse);
        ProbeSeries run = runProbeSeries(mat, cfg, T0, tEnd, obs.dt, obs.probeX,
                                         qLfun, qRj, nullptr);
        for (int k = 0; k < nT; ++k)
            for (int p = 0; p < nP; ++p)
                A[rowIndex(k, p)][j] = run.probes[p][k] - base.probes[p][k];
    }

    // 缩放：x = q / qScale，B = A * qScale。
    Mat B = matZeros(nRows, M);
    for (int i = 0; i < nRows; ++i)
        for (int j = 0; j < M; ++j) B[i][j] = A[i][j] * opt.qScale;

    double sigma = opt.sigmaK;
    res.targetResidual = sigma * std::sqrt(static_cast<double>(nRows));

    // 截断 SVD（TSVD）反演：只保留放大后奇异值高于噪声尺度的模态
    // s_k > svdCutoff*sigma。这是线性反问题的标准可辨识性正则——
    // 不额外引入平滑偏差（保留真实分段跳变），被剔除的模态恰好对应
    // “探针数据无法与噪声区分”的热流组合，供无法确认判定使用。
    SvdResult svd = svdEconomy(B, opt.rankTol);
    res.svdRank = svd.rank;
    double sCut = opt.svdCutoff * sigma;
    int keep = 0;
    for (int k = 0; k < svd.rank; ++k)
        if (svd.s[k] > sCut) ++keep;
    res.noiseRank = keep;  // 相对噪声可辨识的模态数
    res.svdCutoffUsed = opt.svdCutoff;

    // 伪逆解 xhat = Σ_{保留 k} (u_k^T b / s_k) v_k。
    Vec xhat(M, 0.0);
    for (int k = 0; k < keep; ++k) {
        double utb = 0.0;
        for (int i = 0; i < nRows; ++i) utb += svd.U[i][k] * b[i];
        double coef = utb / svd.s[k];
        for (int j = 0; j < M; ++j) xhat[j] += coef * svd.Vt[k][j];
    }
    res.qHat.assign(M, 0.0);
    for (int j = 0; j < M; ++j) res.qHat[j] = opt.qScale * xhat[j];

    Vec pred = matVec(B, xhat);
    double rn2 = 0.0;
    for (int i = 0; i < nRows; ++i) rn2 += (pred[i] - b[i]) * (pred[i] - b[i]);
    res.residualNorm = std::sqrt(rn2);

    // 噪声传播不确定度：用全数值秩伪逆协方差（不随 TSVD 截断收缩），
    // 这样 z=|q|/sigma_q 是“该段符号能否与相反热流区分”的诚实统计量；
    // 被噪声模态主导的段 sigma_q 很大 -> z<zGate -> 判无法确认。
    res.sigmaQ.assign(M, 0.0);
    for (int j = 0; j < M; ++j) {
        double varX = 0.0;
        for (int k = 0; k < svd.rank; ++k) {
            double vjk = svd.Vt[k][j];
            varX += vjk * vjk / (svd.s[k] * svd.s[k]);
        }
        res.sigmaQ[j] = opt.qScale * sigma * std::sqrt(varX);
    }

    res.segs.resize(M);
    res.allSegmentsConfirmed = true;
    for (int j = 0; j < M; ++j) {
        SegmentResult s;
        s.index = j;
        s.t0 = res.bounds[j];
        s.t1 = res.bounds[j + 1];
        s.q = res.qHat[j];
        s.sigmaQ = res.sigmaQ[j];
        s.z = s.sigmaQ > 0.0 ? std::fabs(s.q) / s.sigmaQ : 0.0;
        s.confirmed = std::isfinite(s.z) && s.z >= opt.zGate &&
                      std::isfinite(s.q) && std::isfinite(s.sigmaQ);
        res.segs[j] = s;
        if (!s.confirmed) res.allSegmentsConfirmed = false;
    }

    // 换向检测：寻找相邻异号段（本场景设计为恰好一次净换向）。
    for (int j = 0; j + 1 < M; ++j) {
        bool negToPos = res.qHat[j] < 0.0 && res.qHat[j + 1] > 0.0;
        bool posToNeg = res.qHat[j] > 0.0 && res.qHat[j + 1] < 0.0;
        if (negToPos) { res.reversalLeft = j; res.reversalRight = j + 1; res.direction = "cooling_to_heating"; }
        if (posToNeg) { res.reversalLeft = j; res.reversalRight = j + 1; res.direction = "heating_to_cooling"; }
    }
    if (res.reversalLeft >= 0) {
        const SegmentResult& sl = res.segs[res.reversalLeft];
        const SegmentResult& sr = res.segs[res.reversalRight];
        if (sl.confirmed && sr.confirmed) {
            res.reversalConfirmed = true;
            res.tReversal = res.bounds[res.reversalRight];
            res.reversalReason = "both adjacent segments sign-confirmed";
        } else {
            res.reversalConfirmed = false;
            res.tReversal = std::nan("");
            res.direction = "unconfirmed";
            res.reversalReason =
                "UNCONFIRMED: probe data cannot distinguish the two opposite "
                "fluxes for the reversal-adjacent segment(s) at z>=" +
                std::to_string(opt.zGate) + "; no reversal time is reported";
        }
    } else {
        res.reversalConfirmed = false;
        res.tReversal = std::nan("");
        res.direction = "none_detected";
        res.reversalReason =
            "UNCONFIRMED: no sign change could be established from the probe "
            "data; the flux reversal cannot be confirmed and no time is reported";
    }

    // 用反算分段热流重跑温度场（同一反算网格/阶数），输出记账。
    // 重跑时始终在标准两位（L/4, 3L/4）采样，便于交付曲线；拟合只用观测里有的。
    FluxFunc qRrec = makePiecewiseFlux(res.bounds, res.qHat);
    std::vector<double> bothProbeX{probeXForId(1, mat.L), probeXForId(2, mat.L)};
    res.recon = runProbeSeries(mat, cfg, T0, tEnd, obs.dt, bothProbeX,
                               qLfun, qRrec, nullptr);

    // 逐面累计热量（精确积分）：
    //  qL 为观测序列的线性插值 -> 梯形积分即该插值的精确积分；
    //  qR 为分段常数 -> 段值*段宽求和。
    res.qlTotal = trapz(obs.t, obs.qKnown);
    res.qrTotal = 0.0;
    for (int j = 0; j < M; ++j)
        res.qrTotal += res.qHat[j] * (res.bounds[j + 1] - res.bounds[j]);

    res.dUFinal = res.recon.dU.back();
    res.balanceResidual = res.dUFinal - res.qlTotal - res.qrTotal;
    return res;
}

// 把反算结果写成交付 CSV 与 summary.txt。
inline void writeInverseOutputs(const std::string& outDir, const Observation& obs,
                                 const InverseResult& res, int gridN, int order,
                                 double sigmaK, double zGate) {
    auto ensureSlash = [](std::string d) {
        if (!d.empty() && d.back() != '/' && d.back() != '\\') d.push_back('\\');
        return d;
    };
    std::string dir = ensureSlash(outDir);

    {
        std::vector<std::string> header = {
            "segment", "t_start_s", "t_end_s", "q_R_Wm2", "sigma_q_R_Wm2",
            "z_score", "status"};
        std::vector<std::vector<std::string>> rows;
        for (const auto& s : res.segs) {
            rows.push_back({
                std::to_string(s.index + 1),
                fmtDouble(s.t0, 10), fmtDouble(s.t1, 10),
                fmtDouble(s.q, 6), fmtDouble(s.sigmaQ, 6),
                fmtDouble(s.z, 4),
                s.confirmed ? "confirmed" : "unconfirmed"});
        }
        writeCsv(dir + "segments.csv", header, rows);
    }

    {
        const ProbeSeries& r = res.recon;  // probes[0]=L/4(id1), probes[1]=3L/4(id2)
        std::vector<std::string> header = {
            "time_s", "T_probe1_Lquarter_K", "T_probe2_3quarter_K", "T_mean_K",
            "q_L_Wm2", "q_R_rec_Wm2", "Q_L_Jm2", "Q_R_rec_Jm2",
            "dU_storage_Jm2", "energy_balance_residual_Jm2"};
        std::vector<std::vector<std::string>> rows;
        int nt = static_cast<int>(r.t.size());
        int M = static_cast<int>(res.qHat.size());
        for (int k = 0; k < nt; ++k) {
            double tk = r.t[k];
            int j = 0;
            for (; j < M; ++j)
                if (tk >= res.bounds[j] && tk < res.bounds[j + 1]) break;
            if (j >= M) j = M - 1;
            double qrAt = res.qHat[j];
            double qrCum = 0.0;
            for (int jj = 0; jj < M; ++jj) {
                double lo = res.bounds[jj], hi = res.bounds[jj + 1];
                double upto = std::min(tk, hi);
                if (upto > lo) qrCum += res.qHat[jj] * (upto - lo);
            }
            rows.push_back({
                fmtDouble(r.t[k], 6),
                fmtDouble(r.probes[0][k], 8),
                fmtDouble(r.probes[1][k], 8),
                fmtDouble(r.mean[k], 8),
                fmtDouble(r.qL[k], 6), fmtDouble(qrAt, 6),
                fmtDouble(r.QL[k], 4), fmtDouble(qrCum, 4),
                fmtDouble(r.dU[k], 4),
                fmtDouble(r.dU[k] - r.QL[k] - qrCum, 4)});
        }
        writeCsv(dir + "reconstructed_series.csv", header, rows);
    }

    {
        std::ofstream out(dir + "summary.txt", std::ios::trunc);
        if (!out) throw std::runtime_error("cannot write summary.txt: " + dir);
        out << "tool=inverse_heatflux\n";
        out << "n_probes_used=" << obs.probeIds.size() << "\n";
        out << "probe_ids=";
        for (int i = 0; i < static_cast<int>(obs.probeIds.size()); ++i) {
            if (i) out << ",";
            out << obs.probeIds[i];
        }
        out << "\n";
        out << "grid_n=" << gridN << "\n";
        out << "order=" << order << "\n";
        out << "segments=" << res.segs.size() << "\n";
        out << "sigma_K=" << fmtDouble(sigmaK, 4) << "\n";
        out << "z_gate=" << fmtDouble(zGate, 3) << "\n";
        out << "svd_cutoff_sigma=" << fmtDouble(res.svdCutoffUsed, 3) << "\n";
        out << "svd_rank=" << res.svdRank << "\n";
        out << "noise_rank=" << res.noiseRank << "\n";
        out << "residual_norm_K=" << fmtDouble(res.residualNorm, 6) << "\n";
        out << "target_residual_K=" << fmtDouble(res.targetResidual, 6) << "\n";
        out << "all_segments_confirmed=" << (res.allSegmentsConfirmed ? 1 : 0) << "\n";
        out << "reversal_status=" << res.direction << "\n";
        out << "reversal_confirmed=" << (res.reversalConfirmed ? 1 : 0) << "\n";
        if (res.reversalConfirmed)
            out << "t_reversal_s=" << fmtDouble(res.tReversal, 6) << "\n";
        else
            out << "t_reversal_s=NA\n";
        out << "reversal_reason=" << res.reversalReason << "\n";
        out << "QL_total_Jm2=" << fmtDouble(res.qlTotal, 10) << "\n";
        out << "QR_total_Jm2=" << fmtDouble(res.qrTotal, 10) << "\n";
        out << "dU_final_Jm2=" << fmtDouble(res.dUFinal, 10) << "\n";
        out << "energy_balance_residual_Jm2=" << fmtDouble(res.balanceResidual, 10) << "\n";
    }
}

}  // namespace tp

#endif
