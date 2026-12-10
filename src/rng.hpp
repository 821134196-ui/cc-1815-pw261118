#ifndef THINPLATE_RNG_HPP
#define THINPLATE_RNG_HPP

#include <cstdint>
#include <cmath>

// 固定种子可复现的 PCG32 随机数发生器（造数脚本用于生成固定噪声实现）。
class Pcg32 {
public:
    explicit Pcg32(uint64_t seed = 0x9e3779b97f4a7c15ull) {
        state_ = 0;
        inc_ = (seed << 1u) | 1u;
        next_u32();
        state_ += seed;
        next_u32();
    }

    uint32_t next_u32() {
        uint64_t oldstate = state_;
        state_ = oldstate * 6364136223846793005ull + inc_;
        uint32_t xorshifted = static_cast<uint32_t>(((oldstate >> 18u) ^ oldstate) >> 27u);
        uint32_t rot = static_cast<uint32_t>(oldstate >> 59u);
        return (xorshifted >> rot) | (xorshifted << ((-static_cast<int32_t>(rot)) & 31));
    }

    // 标准正态（Box-Muller，一次缓存一个）。
    double next_gaussian() {
        if (have_spare_) {
            have_spare_ = false;
            return spare_;
        }
        double u1, u2, s;
        do {
            u1 = 1.0 - next_double();
            u2 = next_double();
            s = u1 * u1 + u2 * u2;
        } while (s <= 1e-18 || s >= 1.0);
        double mag = std::sqrt(-2.0 * std::log(u1) / s);
        spare_ = mag * u2;
        have_spare_ = true;
        return mag * u1;
    }

    double next_double() {
        // [0,1)，53 位有效数字。
        return (static_cast<uint64_t>(next_u32()) << 21 |
                (static_cast<uint64_t>(next_u32()) >> 11)) * (1.0 / 9007199254740992.0);
    }

private:
    uint64_t state_ = 0;
    uint64_t inc_ = 0;
    double spare_ = 0.0;
    bool have_spare_ = false;
};

#endif
