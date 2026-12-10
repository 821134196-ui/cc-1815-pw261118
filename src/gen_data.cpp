// 造数器：独立细网格正向生成两支探针的带噪温度，输出观测 CSV；
// 换向真值只写入 truth/ 目录（核对端专用，反算器不读取）。
// 同一固定种子、同一噪声实现同时产出双探针样本与遮掉 3L/4 探头的不可辨识样本。
// 场景参数可用命令行覆盖（默认取 scenario.hpp 的交付场景），便于可辨识性实验。
#include <cstdio>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "csv.hpp"
#include "heat1d.hpp"
#include "rng.hpp"
#include "scenario.hpp"

using namespace tp;

int main(int argc, char** argv) {
    std::string outDir = "data";
    double tEnd = kTEnd;
    double tRev = kRevTime;
    double qCool = kQCool;
    double qHeat = kQHeat;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() -> std::string {
            if (i + 1 >= argc) throw std::runtime_error("missing value for " + a);
            return argv[++i];
        };
        if (a == "--outdir") outDir = next();
        else if (a == "--tend") tEnd = std::stod(next());
        else if (a == "--rev") tRev = std::stod(next());
        else if (a == "--qcool") qCool = std::stod(next());
        else if (a == "--qheat") qHeat = std::stod(next());
        else { std::cerr << "unknown argument: " << a << "\n"; return 2; }
    }
    if (!outDir.empty() && outDir.back() != '/' && outDir.back() != '\\')
        outDir.push_back('\\');
    std::filesystem::create_directories(outDir);
    std::filesystem::create_directories(outDir + "truth");

    Material mat = defaultMaterial();
    SolverConfig fine;
    fine.n = kFineN;
    fine.order = kFineOrder;

    Vec T0(kFineN, kTInit);
    std::vector<double> probeX{probeXForId(1, mat.L), probeXForId(2, mat.L)};

    FluxFunc qL = [](double t) { return knownLeftFlux(t); };
    FluxFunc qR = [&](double t) { return t < tRev ? qCool : qHeat; };

    std::cout << "[gen] fine-grid forward: n=" << kFineN
              << " order=" << kFineOrder << " tEnd=" << tEnd
              << "s tRev=" << tRev << "s qCool=" << qCool
              << " qHeat=" << qHeat << "\n" << std::flush;
    ProbeSeries clean =
        runProbeSeries(mat, fine, T0, tEnd, kSampleDt, probeX, qL, qR, nullptr);

    int nT = static_cast<int>(clean.t.size());
    const int nP = 2;

    // 每支探头独立的固定种子噪声流；同一实现复用于两个输出文件。
    Pcg32 rngP1(kNoiseSeed + 1000003ull);
    Pcg32 rngP2(kNoiseSeed + 2000009ull);
    Mat noisy(nP, Vec(nT, 0.0));
    for (int k = 0; k < nT; ++k)
        noisy[0][k] = clean.probes[0][k] + kNoiseSigma * rngP1.next_gaussian();
    for (int k = 0; k < nT; ++k)
        noisy[1][k] = clean.probes[1][k] + kNoiseSigma * rngP2.next_gaussian();

    // 观测 CSV（不含任何换向信息）。
    std::vector<std::string> obsHeader{
        "time_s", "probe_id", "temperature_K", "q_known_Wm2"};
    auto obsRows = [&](bool masked) {
        std::vector<std::vector<std::string>> rows;
        for (int k = 0; k < nT; ++k) {
            for (int p = 0; p < nP; ++p) {
                int probeId = p + 1;
                if (masked && probeId == 2) continue;  // 遮掉 3L/4 近缺测面探头
                rows.push_back({
                    fmtDouble(clean.t[k], 6),
                    std::to_string(probeId),
                    fmtDouble(noisy[p][k], 8),
                    fmtDouble(clean.qL[k], 6)});
            }
        }
        return rows;
    };
    writeCsv(outDir + "obs_dual.csv", obsHeader, obsRows(false));
    writeCsv(outDir + "obs_masked_probe2.csv", obsHeader, obsRows(true));

    // 真值（仅核对端）：逐时刻真热流、精确累计逐面热量、干净平均温度与储热。
    {
        std::vector<std::string> h{
            "time_s", "qL_true_Wm2", "qR_true_Wm2",
            "QL_true_Jm2", "QR_true_exact_Jm2",
            "meanT_clean_K", "dU_clean_Jm2"};
        std::vector<std::vector<std::string>> rows;
        for (int k = 0; k < nT; ++k) {
            double tk = clean.t[k];
            double qRtrue = qR(tk);
            double cumCool = qCool * std::min(tk, tRev);
            double cumHeat = (tk > tRev) ? qHeat * (tk - tRev) : 0.0;
            double qrExact = cumCool + cumHeat;
            rows.push_back({
                fmtDouble(tk, 6),
                fmtDouble(clean.qL[k], 6),
                fmtDouble(qRtrue, 6),
                fmtDouble(clean.QL[k], 4),
                fmtDouble(qrExact, 4),
                fmtDouble(clean.mean[k], 8),
                fmtDouble(clean.dU[k], 4)});
        }
        writeCsv(outDir + "truth\\truth_heat.csv", h, rows);
    }

    {
        std::ofstream m(outDir + "truth\\truth_scenario.txt", std::ios::trunc);
        m << "t_reversal_s=" << tRev << "\n";
        m << "q_cool_Wm2=" << qCool << "\n";
        m << "q_heat_Wm2=" << qHeat << "\n";
        m << "direction=cooling_to_heating\n";
        m << "noise_sigma_K=" << kNoiseSigma << "\n";
        m << "noise_seed=" << kNoiseSeed << "\n";
        m << "t_end_s=" << tEnd << "\n";
        m << "fine_n=" << kFineN << "\n";
        m << "fine_order=" << kFineOrder << "\n";
    }

    // 观测侧元数据（不含换向信息）。
    {
        std::ofstream m(outDir + "dataset_meta.txt", std::ios::trunc);
        m << "t_end_s=" << tEnd << "\n";
        m << "sample_dt_s=" << kSampleDt << "\n";
        m << "noise_sigma_K=" << kNoiseSigma << "\n";
        m << "noise_seed=" << kNoiseSeed << "\n";
        m << "fine_n=" << kFineN << "\n";
        m << "fine_order=" << kFineOrder << "\n";
        m << "rho=" << mat.rho << "\n";
        m << "cp=" << mat.cp << "\n";
        m << "k=" << mat.k << "\n";
        m << "L=" << mat.L << "\n";
        m << "t_init_K=" << kTInit << "\n";
        m << "probe1_x=L/4=" << probeXForId(1, mat.L) << "\n";
        m << "probe2_x=3L/4=" << probeXForId(2, mat.L) << "\n";
        m << "masked_file=obs_masked_probe2.csv (probe_id 2 removed)\n";
    }

    std::cout << "[gen] wrote " << outDir << "obs_dual.csv ("
              << nT * nP << " rows), obs_masked_probe2.csv ("
              << nT << " rows), truth/truth_heat.csv\n";
    return 0;
}
