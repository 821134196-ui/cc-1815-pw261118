// 反算 CLI：读取观测 CSV（time_s,probe_id,temperature_K,q_known_Wm2），
// 反算缺测面（右面 x=L）分段热流，写出 segments.csv / reconstructed_series.csv
// / summary.txt。不读取任何 truth 文件。
#include <filesystem>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "inverse.hpp"
#include "material.hpp"

using namespace tp;

static std::vector<int> parseIntList(const std::string& s) {
    std::vector<int> out;
    std::stringstream ss(s);
    std::string tok;
    while (std::getline(ss, tok, ','))
        if (!tok.empty()) out.push_back(std::stoi(tok));
    return out;
}

int main(int argc, char** argv) {
    try {
    std::string obsPath = "data\\obs_dual.csv";
    std::string outDir = "results";
    InverseOptions opt;  // sigmaK 默认 0.05 K，与造数噪声一致（不依赖真值文件）
    std::vector<int> probes;  // 空 = 文件内全部
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&](const std::string& name) -> std::string {
            if (i + 1 >= argc) throw std::runtime_error("missing value for " + name);
            return argv[++i];
        };
        if (a == "--obs") obsPath = next(a);
        else if (a == "--outdir") outDir = next(a);
        else if (a == "--segments") opt.segments = std::stoi(next(a));
        else if (a == "--sigma") opt.sigmaK = std::stod(next(a));
        else if (a == "--zgate") opt.zGate = std::stod(next(a));
        else if (a == "--grid") opt.nGrid = std::stoi(next(a));
        else if (a == "--order") opt.order = std::stoi(next(a));
        else if (a == "--probes") probes = parseIntList(next(a));
        else {
            std::cerr << "unknown argument: " << a << "\n";
            return 2;
        }
    }
    std::filesystem::create_directories(outDir);

    std::cout << "[inverse] obs=" << obsPath << " out=" << outDir
              << " segments=" << opt.segments << " sigma=" << opt.sigmaK
              << "K zgate=" << opt.zGate << " grid=" << opt.nGrid
              << " order=" << opt.order << "\n" << std::flush;

    Observation obs = loadObservation(obsPath, defaultMaterial(), probes);
    std::cout << "[inverse] probes used:";
    for (int id : obs.probeIds) std::cout << " " << id;
    std::cout << " | samples=" << obs.t.size() << "\n";

    InverseResult res = runInverse(obs, opt);
    writeInverseOutputs(outDir, obs, res, opt.nGrid, opt.order,
                        opt.sigmaK, opt.zGate);

    std::cout << "[inverse] svd_rank=" << res.svdRank
              << " retained_modes=" << res.noiseRank
              << " cutoff=" << opt.svdCutoff << "*sigma"
              << " residual=" << fmtDouble(res.residualNorm, 4)
              << " (noise floor target " << fmtDouble(res.targetResidual, 4) << ")\n";
    std::cout << "[inverse] reversal_status=" << res.direction
              << " confirmed=" << (res.reversalConfirmed ? 1 : 0);
    if (res.reversalConfirmed)
        std::cout << " t_reversal=" << fmtDouble(res.tReversal, 3) << "s";
    std::cout << "\n";
    std::cout << "[inverse] QL=" << fmtDouble(res.qlTotal, 2)
              << " QR=" << fmtDouble(res.qrTotal, 2)
              << " dU=" << fmtDouble(res.dUFinal, 2)
              << " balance_res=" << fmtDouble(res.balanceResidual, 2)
              << " J/m^2\n";
    for (const auto& s : res.segs)
        std::cout << "  seg " << s.index + 1 << " [" << fmtDouble(s.t0, 1)
                  << "," << fmtDouble(s.t1, 1) << "]s qR="
                  << fmtDouble(s.q, 2) << " +-" << fmtDouble(s.sigmaQ, 2)
                  << " W/m2 z=" << fmtDouble(s.z, 2)
                  << (s.confirmed ? " CONFIRMED" : " UNCONFIRMED") << "\n";
    return 0;
    } catch (const std::exception& e) {
        std::cerr << "[inverse] ERROR: " << e.what() << "\n";
        return 1;
    }
}
