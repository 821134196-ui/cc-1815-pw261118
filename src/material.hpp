#ifndef THINPLATE_MATERIAL_HPP
#define THINPLATE_MATERIAL_HPP

#include <stdexcept>

#include "heat1d.hpp"

// 公开的板材物性与探针布置（正问题、造数、反算、核对共用；不含工况真值）。
namespace tp {

inline Material defaultMaterial() {
    Material m;
    m.rho = 7850.0;   // kg/m^3
    m.cp = 490.0;     // J/(kg K)
    m.k = 45.0;       // W/(m K)
    m.L = 0.02;       // 板厚 20 mm
    return m;
}

// 两支测温探针：编号 1 在板厚 1/4（靠近已知左面），编号 2 在 3/4（靠近缺测右面）。
constexpr double kProbeXQuarter = 0.25;
constexpr double kProbeXThreeQuarter = 0.75;

inline double probeXForId(int id, double L) {
    if (id == 1) return kProbeXQuarter * L;
    if (id == 2) return kProbeXThreeQuarter * L;
    throw std::runtime_error("unknown probe id (only 1=L/4, 2=3L/4)");
}

}  // namespace tp

#endif
