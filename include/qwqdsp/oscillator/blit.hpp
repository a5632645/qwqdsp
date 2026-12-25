#pragma once
#include "../misc/integrator.hpp"
#include "dsf.hpp"

namespace qwqdsp_oscillator {
/** Band-limited impulse trains and their integrated waveforms. */
class Blit {
public:
    float Sine() noexcept {
        phase_ += phase_inc_;
        return Table::Sine(phase_);
    }

    float Impluse() noexcept {
        return TickRaw() * saw_blit_g_;
    }

    float OddImpluse() noexcept {
        return TickRawOdd() * odd_blit_g_;
    }

    float Sawtooth() noexcept {
        float const it = TickRaw() * saw_g_;
        return saw_inte_.Tick(it);
    }

    float Sqaure() noexcept {
        float const it = TickRawOdd() * square_g_;
        return square_inte_.Tick(it);
    }

    float Triangle() noexcept {
        float const it = TickRawOdd() * square_g_;
        float const square = square_inte_.Tick(it) * triangle_g_;
        return triangle_inte_.Tick(square);
    }

    // --------------------------------------------------------------------------------
    // set
    // --------------------------------------------------------------------------------
    /**
     * @param w [0, pi]
     */
    void SetW(float w) noexcept {
        phase_inc_ = Table::Omega2PhaseInc(w);
        UpdateSpectrum();
        // Match the fundamental amplitudes of unit-peak bipolar waveforms.
        constexpr float kTwoOverPi = 2 * std::numbers::inv_pi_v<float>;
        saw_g_ = saw_inte_.InverseGain(w) * kTwoOverPi;
        square_g_ = 2 * saw_g_;
        triangle_g_ = triangle_inte_.InverseGain(w) * kTwoOverPi;
    }

    /** @param a Ratio between successive included partials, clamped to [0, 1]. */
    void SetAmp(float a) noexcept {
        saw_.radius = odd_.radius = std::clamp(a, 0.0f, 1.0f);
        UpdateSpectrum();
    }

    /** @param n Maximum partial count, including the fundamental. */
    void SetNLimit(uint32_t n) noexcept {
        n_limit_ = std::max(n, uint32_t{1});
        UpdateSpectrum();
    }

private:
    using Table = TableSine<float, 13, CubicInterpolation>;

    void UpdateSpectrum() noexcept {
        saw_n_ = odd_n_ = n_limit_;
        if (phase_inc_ != 0) {
            uint32_t const harmonics = 0x80000000u / phase_inc_;
            saw_n_ = std::min(n_limit_, harmonics);
            odd_n_ = std::min(n_limit_, (harmonics + 1) / 2);
        }
        saw_.Update(saw_n_);
        odd_.Update(odd_n_);
        saw_blit_g_ = saw_.Gain(saw_n_);
        odd_blit_g_ = odd_.Gain(odd_n_);
    }

    float TickRaw() noexcept {
        phase_ += phase_inc_;
        return (Table::GetCpx(phase_) * saw_.Sum<Table>(phase_, saw_n_)).real();
    }

    float TickRawOdd() noexcept {
        phase_ += phase_inc_;
        return (Table::GetCpx(phase_) * odd_.Sum<Table>(2 * phase_, odd_n_)).real();
    }

    uint32_t phase_inc_{};
    uint32_t phase_{};
    uint32_t n_limit_{1};

    dsf_detail::Geometric saw_{};
    float saw_blit_g_{1};
    uint32_t saw_n_{1};
    float saw_g_{};
    qwqdsp_misc::LeakyIntegrator<float> saw_inte_;

    dsf_detail::Geometric odd_{};
    float odd_blit_g_{1};
    uint32_t odd_n_{1};
    float square_g_{};
    float triangle_g_{};
    qwqdsp_misc::LeakyIntegrator<float> square_inte_;
    qwqdsp_misc::LeakyIntegrator<float> triangle_inte_;
};
} // namespace qwqdsp_oscillator
