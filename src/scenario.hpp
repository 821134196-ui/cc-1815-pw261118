#ifndef THINPLATE_SCENARIO_HPP
#define THINPLATE_SCENARIO_HPP

#include <cstdint>

#include "material.hpp"

// 现场场景（仅造数器与核对端可见；反算器只读观测 CSV，不包含本文件）。
// 薄板（钢）两面热流边界：
//   左面 x=0 ：已知面，热流连续记录；
//   右面 x=L ：缺测面，短时停报期间由反算恢复；真值在 t_rev 处发生
//              一次净换向：散热(qR<0) -> 吸热(qR>0)。
// 两支测温探针位于 x=L/4（编号 1）与 x=3L/4（编号 2）。

namespace tp {

constexpr double kTInit = 300.0;       // K，初始均匀温度
constexpr double kTEnd = 90.0;         // s
constexpr double kSampleDt = 1.0;      // s，记录间隔
constexpr int kFineN = 301;            // 独立细网格节点数（300 格）
constexpr int kFineOrder = 4;
constexpr double kNoiseSigma = 0.05;   // K，固定高斯噪声标准差
constexpr uint64_t kNoiseSeed = 20261210ull;

constexpr double kRevTime = 84.0;      // s，缺测面净换向真值时刻（复热段仅 6s）
constexpr double kQCool = -1600.0;     // W/m^2，换向前散热
constexpr double kQHeat = 2200.0;      // W/m^2，换向后吸热（复热）

// 已知面热流（光滑，无换向信息泄漏）。
inline double knownLeftFlux(double t) {
    return 1500.0 + 600.0 * std::sin(3.14159265358979323846 * t / 60.0);
}

// 缺测面热流真值：一次净换向（分段常数）。
inline double unknownRightFluxTruth(double t) {
    return t < kRevTime ? kQCool : kQHeat;
}

}  // namespace tp

#endif
