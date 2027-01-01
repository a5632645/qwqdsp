#pragma once

#include <cmath>

namespace qwqdsp_filter {

class Ladder {
public:
    void Reset() noexcept {
        s1_ = 0;
        s2_ = 0;
        s3_ = 0;
        s4_ = 0;
    }

    template <class Func>
    auto TickMultiMode(float x, Func&& func) noexcept {
        struct Output {
            float hp;
            float lp1;
            float lp2;
            float lp3;
            float lp4;
        };
        Output r;

        float S = g2_ * s2_ + glp_ * (s3_ + s1_ * g2_) + s4_;
        S /= (1 + g_);
        r.hp = (x - k_ * S) / (1 + k_ * g4_);
        r.lp1 = func(TickLpTPT(r.hp, s1_, glp_));
        r.lp2 = func(TickLpTPT(r.lp1, s2_, glp_));
        r.lp3 = func(TickLpTPT(r.lp2, s3_, glp_));
        r.lp4 = func(TickLpTPT(r.lp3, s4_, glp_));
        return r;
    }

    /**
     * @param w [0, pi-0.1]
     * @param k [0, 3.99] => [实数极点, 自震荡]
     */
    void Set(float w, float k, float Q) noexcept {
        R_ = 0.5f / Q;
        g_ = std::tan(w / 2);
        glp_ = g_ / (1 + g_);
        g2_ = glp_ * glp_;
        g4_ = g2_ * g2_;
        k_ = k;
    }

private:
    static float TickLpTPT(float x, float& s, float geps) noexcept {
        float const delta = geps * (x - s);
        s += delta;
        float const y = s;
        s += delta;
        return y;
    }

    float R_{};
    float k_{};
    float g_{};
    float g2_{};
    float g4_{};
    float glp_{};
    float s1_{};
    float s2_{};
    float s3_{};
    float s4_{};
};

} // namespace qwqdsp_filter
