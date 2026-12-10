// 交付验收核对（在造数与两次 CLI 反算之后运行）：
//  A. 双探针样本反算：
//     - 复热后第一次换向必须被确认，方向 cooling_to_heating，时刻与真值
//       相差不超过一个分段宽度（真值只在核对端读取）；
//     - 累计热量误差按各面参考进出热量之和归一：
//         E = (|QL_rec-QL_ref| + |QR_rec-QR_ref|) / (|QL_ref| + |QR_ref|)
//       要求 E <= 0.5%。
//  B. 遮掉 3L/4 探针的样本：反算器必须输出“无法确认”，不得给出换向时刻；
//     同时核对 CLI 写出的 results/masked/summary.txt 含 unconfirmed 提示。
//  另核对 CLI summary 与进程内结果一致。
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#include "csv.hpp"
#include "inverse.hpp"
#include "material.hpp"

using namespace tp;

namespace {
int g_fail = 0;
int g_check = 0;

void check(bool cond, const std::string& name, const std::string& detail = "") {
    ++g_check;
    std::cout << "[" << (cond ? "PASS" : "FAIL") << "] " << name;
    if (!detail.empty()) std::cout << " -- " << detail;
    std::cout << "\n";
    if (!cond) ++g_fail;
}

std::map<std::string, std::string> readKeyValue(const std::string& path) {
    std::map<std::string, std::string> kv;
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        auto pos = line.find('=');
        if (pos != std::string::npos)
            kv[line.substr(0, pos)] = line.substr(pos + 1);
    }
    return kv;
}

double colValue(const CsvTable& t, const std::string& col, int row) {
    int idx = -1;
    for (int i = 0; i < (int)t.header.size(); ++i)
        if (t.header[i] == col) idx = i;
    if (idx < 0) throw std::runtime_error("missing column " + col);
    return std::stod(t.rows[row][idx]);
}
}  // namespace

int main() {
    Material mat = defaultMaterial();

    // ---- 核对端真值（反算器进程从不读取这些文件）----
    std::map<std::string, std::string> scen =
        readKeyValue("data\\truth\\truth_scenario.txt");
    double tRevTruth = std::stod(scen.at("t_reversal_s"));
    CsvTable truth = readCsv("data\\truth\\truth_heat.csv");
    int last = (int)truth.rows.size() - 1;
    double qlRef = colValue(truth, "QL_true_Jm2", last);
    double qrRef = colValue(truth, "QR_true_exact_Jm2", last);
    std::cout << "[verify] truth: t_rev=" << tRevTruth
              << "s QL_ref=" << qlRef << " QR_ref=" << qrRef
              << " J/m^2 (sum=" << qlRef + qrRef << ")\n";

    // ---- A. 双探针：进程内反算 ----
    Observation dual = loadObservation("data\\obs_dual.csv", mat);
    InverseOptions opt;  // 与 inverse_cli 默认一致
    InverseResult rd = runInverse(dual, opt);

    std::cout << "\n[verify] dual segment estimates:\n";
    for (const auto& s : rd.segs)
        std::cout << "  seg" << s.index + 1 << " [" << s.t0 << "," << s.t1
                  << "] q=" << std::fixed << std::setprecision(1) << s.q
                  << " +-" << std::setprecision(1) << s.sigmaQ
                  << " z=" << std::setprecision(2) << s.z << " "
                  << (s.confirmed ? "OK" : "UNCONF") << "\n";

    check(rd.reversalConfirmed, "dual: reversal confirmed by two probes",
          "status=" + rd.direction);
    check(rd.direction == "cooling_to_heating",
          "dual: direction is cooling(散热)->heating(吸热)");
    double revErr = rd.reversalConfirmed ? std::fabs(rd.tReversal - tRevTruth)
                                         : 1e9;
    double segWidth = dual.t.back() / opt.segments;
    check(rd.reversalConfirmed && revErr <= segWidth + 1e-9,
          "dual: reversal time matches truth within one segment",
          "t_rec=" + fmtDouble(rd.tReversal, 2) + " t_true=" +
              fmtDouble(tRevTruth, 2) + " err=" + fmtDouble(revErr, 2) +
              "s tol=" + fmtDouble(segWidth, 1) + "s");

    double heatNum = std::fabs(rd.qlTotal - qlRef) +
                     std::fabs(rd.qrTotal - qrRef);
    double heatDen = std::fabs(qlRef) + std::fabs(qrRef);
    double heatErr = heatNum / heatDen;
    std::cout << "[verify] heat: QL_rec=" << rd.qlTotal
              << " (ref " << qlRef << ", rel "
              << std::scientific << std::fabs(rd.qlTotal - qlRef) / std::fabs(qlRef)
              << ") QR_rec=" << std::fixed << std::setprecision(1) << rd.qrTotal
              << " (ref " << qrRef << ", rel "
              << std::scientific << std::fabs(rd.qrTotal - qrRef) / std::fabs(qrRef)
              << ")\n";
    check(heatErr <= 0.005,
          "dual: cumulative heat error <= 0.5% of per-face reference sum",
          "E=" + fmtDouble(100.0 * heatErr, 4) + "%");
    check(std::fabs(rd.balanceResidual) / heatDen < 0.01,
          "dual: reconstructed field energy balance residual < 1%",
          "res=" + fmtDouble(rd.balanceResidual, 2) + " J/m2");

    // CLI 写出的双探针 summary 与进程内结论一致。
    {
        auto kv = readKeyValue("results\\dual\\summary.txt");
        check(kv.count("reversal_confirmed") && kv["reversal_confirmed"] == "1",
              "CLI results/dual/summary.txt reports confirmed reversal");
        check(kv.count("reversal_status") &&
                  kv["reversal_status"] == "cooling_to_heating",
              "CLI dual summary direction cooling_to_heating");
        double cliQR = std::stod(kv["QR_total_Jm2"]);
        check(std::fabs(cliQR - rd.qrTotal) < 1.0,
              "CLI dual QR total matches in-process result");
    }

    // ---- B. 遮掉 3L/4 探针：必须无法确认 ----
    Observation masked = loadObservation("data\\obs_masked_probe2.csv", mat);
    check(masked.probeIds.size() == 1 && masked.probeIds[0] == 1,
          "masked sample contains only probe 1 (x=L/4)");
    InverseResult rm = runInverse(masked, opt);
    std::cout << "\n[verify] masked (probe1 only) segment estimates:\n";
    for (const auto& s : rm.segs)
        std::cout << "  seg" << s.index + 1 << " [" << s.t0 << "," << s.t1
                  << "] q=" << std::fixed << std::setprecision(1) << s.q
                  << " +-" << std::setprecision(1) << s.sigmaQ
                  << " z=" << std::setprecision(2) << s.z << " "
                  << (s.confirmed ? "OK" : "UNCONF") << "\n";
    std::cout << "[verify] masked reversal_status=" << rm.direction
              << " confirmed=" << rm.reversalConfirmed
              << " reason=" << rm.reversalReason << "\n";

    // 遮掉 3L/4 探针后，工具的诚实结论只能是“无法确认”：
    //   direction=unconfirmed      —— 出现候选异号段，但换向相邻段显著性不足；
    //   direction=none_detected    —— 连可靠的符号变化都建立不起来。
    // 两种情况都不得报告换向时刻，且分段表中必须有 unconfirmed 段。
    bool maskedUnconfirmed =
        !rm.reversalConfirmed &&
        (rm.direction == "unconfirmed" || rm.direction == "none_detected");
    check(maskedUnconfirmed,
          "masked: reversal reported UNCONFIRMED (no fabricated curve/time)",
          "status=" + rm.direction + " | " + rm.reversalReason);
    // 至少有一段被判 unconfirmed（证据链）。
    bool anySegUnconf = false;
    for (const auto& s : rm.segs)
        if (!s.confirmed) anySegUnconf = true;
    check(anySegUnconf,
          "masked: at least one segment lacks sign confidence (z < gate)");

    {
        auto kv = readKeyValue("results\\masked\\summary.txt");
        check(kv.count("reversal_confirmed") && kv["reversal_confirmed"] == "0",
              "CLI results/masked/summary.txt contains unconfirmed notice");
        check(kv.count("t_reversal_s") && kv["t_reversal_s"] == "NA",
              "CLI masked summary emits t_reversal_s=NA (no invented time)");
        std::string st = kv.count("reversal_status") ? kv["reversal_status"] : "";
        check(st == "unconfirmed" || st == "none_detected",
              "CLI masked summary reversal_status is an honest non-confirmation (" +
                  st + ")");
    }
    // masked 的 segments.csv 中必须有 unconfirmed 行。
    {
        CsvTable seg = readCsv("results\\masked\\segments.csv");
        int st = -1;
        for (int i = 0; i < (int)seg.header.size(); ++i)
            if (seg.header[i] == "status") st = i;
        bool hasUnconf = false;
        for (const auto& r : seg.rows)
            if (st >= 0 && r[st] == "unconfirmed") hasUnconf = true;
        check(hasUnconf, "results/masked/segments.csv contains unconfirmed segment(s)");
    }

    std::cout << "\n[verify] checks=" << g_check << " failures=" << g_fail << "\n";
    std::cout << "[verify] OVERALL: " << (g_fail == 0 ? "PASS" : "FAIL") << "\n";
    return g_fail == 0 ? 0 : 1;
}
