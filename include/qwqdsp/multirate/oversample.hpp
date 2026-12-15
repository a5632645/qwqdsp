#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <concepts>
#include <cstddef>
#include <span>
#include <tuple>
#include <type_traits>
#include <vector>

namespace qwqdsp_multirate::oversample_coeff {
/**
 * @brief Compile-time halfband FIR preset for Oversample.
 *
 * Number of taps N = 4*M + 1, where M = kOddCoeffs.size(). The center tap is
 * fixed at 0.5 and all even taps except the center are zero, so only the first
 * half of the odd taps is stored: h[1], h[3], ..., h[2*M-1]. The remaining odd
 * taps follow from linear-phase symmetry.
 */
template <class T>
concept CHalfbandFirCoeff = requires {
    typename std::remove_cvref_t<decltype(T::kOddCoeffs)>;
} && requires {
    requires (std::tuple_size_v<std::remove_cvref_t<decltype(T::kOddCoeffs)>> >= 1);
    { T::kOddCoeffs[0] } -> std::convertible_to<double>;
};

/// 41 taps, transition width 0.12 (of the 2x rate), passband ripple 0.0015 dB, stopband 81 dB.
struct RemezN41Tw12 {
    static constexpr std::array<double, 10> kOddCoeffs{
        -0.000266166039607293,
        0.00091510089699131387,
        -0.002344477245806074,
        0.0050445974839200417,
        -0.009703261413134618,
        0.017342095762831366,
        -0.029792467211481058,
        0.051459275397873067,
        -0.098344956760258354,
        0.31564716228305473,
    };
};

/// 49 taps, transition width 0.1 (of the 2x rate), passband ripple 0.0015 dB, stopband 81 dB.
struct RemezN49Tw10 {
    static constexpr std::array<double, 12> kOddCoeffs{
        -0.00019800873002099383,
        0.00057680561083979368,
        -0.0013521584068417541,
        0.0027291953451447624,
        -0.0049882045752121821,
        0.0084994832989932038,
        -0.013788522125579766,
        0.02171313423337529,
        -0.033980005382962121,
        0.054944834612713711,
        -0.10065738790035535,
        0.3164573437067783,
    };
};

/// 65 taps, transition width 0.075 (of the 2x rate), passband ripple 0.0015 dB, stopband 81 dB.
struct RemezN65Tw075 {
    static constexpr std::array<double, 16> kOddCoeffs{
        -0.00013444574717371362,
        0.00029914977287752551,
        -0.0006125146159080587,
        0.0011194392556661326,
        -0.0018923832998127645,
        0.0030195759197956611,
        -0.004608976123512654,
        0.006796584505967704,
        -0.0097638534540498752,
        0.013774553868805103,
        -0.019255975640005366,
        0.026993007492339426,
        -0.038659336054045451,
        0.058626889040366378,
        -0.10301263629859556,
        0.31726783036144607,
    };
};

/// 81 taps, transition width 0.075 (of the 2x rate), passband ripple 0.0002 dB, stopband 99 dB.
struct RemezN81Tw075 {
    static constexpr std::array<double, 20> kOddCoeffs{
        -2.244688117628664e-05,
        5.9409766756798631e-05,
        -0.00013385977256780761,
        0.00026441370032741576,
        -0.00047763796450766497,
        0.0008073869244899206,
        -0.0012956119279755678,
        0.0019933248115387167,
        -0.002962046161567694,
        0.0042764012388810018,
        -0.0060290696067808883,
        0.0083403879996994789,
        -0.01137726007588075,
        0.015391548891692844,
        -0.020802679238277662,
        0.02839278787543071,
        -0.03983856488567112,
        0.059520766038625807,
        -0.10357051414283894,
        0.31745747709342459,
    };
};

/// 97 taps, transition width 0.05 (of the 2x rate), passband ripple 0.0015 dB, stopband 82 dB.
struct RemezN97Tw05 {
    static constexpr std::array<double, 24> kOddCoeffs{
        -8.9444018274981564e-05,
        0.00013472256042964663,
        -0.00023220710506170021,
        0.00037226273964599169,
        -0.00056644293818927346,
        0.00082806474326225816,
        -0.0011723503176717075,
        0.0016166250251577858,
        -0.0021806443995596655,
        0.0028871381985674655,
        -0.0037626879414834869,
        0.0048391552758127237,
        -0.0061560478284731239,
        0.0077644042541371089,
        -0.0097333494187102701,
        0.012161505244913551,
        -0.015197741478746406,
        0.01908127823028502,
        -0.024225690602588768,
        0.03141502129250371,
        -0.042335968099248097,
        0.061387164011030962,
        -0.10472452713663419,
        0.31784796230307361,
    };
};

/// 97 taps, transition width 0.075 (of the 2x rate), passband ripple 0.00003 dB, stopband 116 dB.
struct RemezN97Tw075 {
    static constexpr std::array<double, 24> kOddCoeffs{
        -3.8251591946880426e-06,
        1.1755859024437385e-05,
        -2.8961789165041762e-05,
        6.1571784586254171e-05,
        -0.00011857229527658617,
        0.0002122417869796443,
        -0.0003587439494378787,
        0.00057869987301040779,
        -0.00089774214672448975,
        0.0013470902722897736,
        -0.0019642487169443845,
        0.0027940271766644419,
        -0.0038902470261231608,
        0.005318785436428994,
        -0.0071631415260469799,
        0.0095347804898405619,
        -0.012592836200053519,
        0.016583274988317753,
        -0.021922162564791285,
        0.029391295750267676,
        -0.040670282783217063,
        0.060146010614125181,
        -0.10395861424794585,
        0.31758905307017649,
    };
};
} // namespace qwqdsp_multirate::oversample_coeff

namespace qwqdsp_multirate {
namespace detail {
/**
 * @brief Build the doubled, reversed FIR coefficient array used by FirOptimise.
 *
 * Layout is [g[L-1], ..., g[0]] repeated twice, so a circular lag buffer dot
 * product can start at any index and read linearly without modulo.
 */
template <class T, class TCoeff, double kScale>
constexpr auto MakeHalfbandFirCoeffs() noexcept {
    constexpr std::size_t M = TCoeff::kOddCoeffs.size();
    constexpr std::size_t L = 2 * M;
    std::array<T, 2 * L> out{};
    for (std::size_t p = 0; p < L; ++p) {
        std::size_t const i = p < M ? p : L - 1 - p;
        T const v = static_cast<T>(TCoeff::kOddCoeffs[i]) * static_cast<T>(kScale);
        out[p] = v;
        out[L + p] = v;
    }
    return out;
}
} // namespace detail

/**
 * @brief 2^K-fold halfband FIR oversampler with compile-time remez presets.
 *
 * @tparam T sample type
 * @tparam TCoeff halfband coefficient preset from oversample_coeff
 */
template <
    class T = float,
    oversample_coeff::CHalfbandFirCoeff TCoeff = oversample_coeff::RemezN65Tw075>
class Oversample {
public:
    static constexpr std::size_t kM = TCoeff::kOddCoeffs.size();
    static constexpr std::size_t kHalfLen = 2 * kM;
    static constexpr std::size_t kNumTaps = 4 * kM + 1;

    void Init(int states) {
        assert(states >= 0);
        num_stages_ = states;
        up_stages_.assign(static_cast<std::size_t>(states), StageState{});
        down_stages_.assign(static_cast<std::size_t>(states), StageState{});
    }

    void Reset() noexcept {
        for (auto& s : up_stages_) {
            s = StageState{};
        }
        for (auto& s : down_stages_) {
            s = StageState{};
        }
    }

    void Upsample(std::span<const T> x_vec, std::span<T> up_vec) {
        std::size_t const n_in = x_vec.size();
        if (n_in == 0) {
            return;
        }
        if (num_stages_ == 0) {
            std::copy_n(x_vec.begin(), n_in, up_vec.begin());
            return;
        }

        std::size_t const final_n = n_in << num_stages_;
        assert(up_vec.size() >= final_n);

        scratch_.resize(final_n >> 1);
        T const* src = x_vec.data();
        T* dst = ((num_stages_ - 1) % 2 == 0) ? up_vec.data() : scratch_.data();
        std::size_t src_n = n_in;

        for (int stage = 0; stage < num_stages_; ++stage) {
            std::size_t const dst_n = src_n * 2;
            Upsample2x(up_stages_[static_cast<std::size_t>(stage)], src, src_n, dst);
            src = dst;
            src_n = dst_n;
            dst = (dst == up_vec.data()) ? scratch_.data() : up_vec.data();
        }
    }

    void Downsample(std::span<const T> up_vec, std::span<T> y_vec) {
        std::size_t const n_in = up_vec.size();
        if (n_in == 0) {
            return;
        }
        if (num_stages_ == 0) {
            std::copy_n(up_vec.begin(), n_in, y_vec.begin());
            return;
        }

        assert(n_in % (std::size_t{1} << num_stages_) == 0);
        std::size_t const final_n = n_in >> num_stages_;
        assert(y_vec.size() >= final_n);

        if (num_stages_ > 1) {
            scratch_.resize(n_in >> 1);
            scratch2_.resize(n_in >> 1);
        }
        T const* src = up_vec.data();
        std::size_t src_n = n_in;
        int const last_stage = num_stages_ - 1;

        for (int stage = 0; stage < num_stages_; ++stage) {
            std::size_t const dst_n = src_n >> 1;
            T* dst;
            if (stage == last_stage) {
                dst = y_vec.data();
            }
            else if (stage % 2 == 0) {
                dst = scratch_.data();
            }
            else {
                dst = scratch2_.data();
            }
            Downsample2x(down_stages_[static_cast<std::size_t>(stage)], src, src_n, dst);
            src = dst;
            src_n = dst_n;
        }
    }

    /**
     * @return total group delay of the oversampling chain in input samples
     *
     * Each stage contributes 2*half_len samples at its own rate, giving
     * latency = 2*half_len*(1 - 1/2^num_stages).
     */
    float Latency() const noexcept {
        if (num_stages_ == 0) {
            return 0.0f;
        }
        float const sum = 1.0f - 1.0f / static_cast<float>(1 << num_stages_);
        return 2.0f * static_cast<float>(kHalfLen) * sum;
    }
private:
    struct StageState {
        std::array<T, kHalfLen> lags{};
        std::array<T, kM + 1> even{};
        std::size_t lag_pos{};
        std::size_t even_pos{};
    };

    static constexpr auto kUpCoeffs = detail::MakeHalfbandFirCoeffs<T, TCoeff, 2.0>();
    static constexpr auto kDownCoeffs = detail::MakeHalfbandFirCoeffs<T, TCoeff, 1.0>();

    static void Upsample2x(StageState& st, T const* x, std::size_t n_in, T* y) noexcept {
        for (std::size_t i = 0; i < n_in; ++i) {
            T const v = x[i];
            st.lags[st.lag_pos] = v;
            if (++st.lag_pos == kHalfLen) {
                st.lag_pos = 0;
            }
            std::size_t const begin = kHalfLen - st.lag_pos;
            T odd{};
            for (std::size_t j = 0; j < kHalfLen; ++j) {
                odd += st.lags[j] * kUpCoeffs[begin + j];
            }
            st.even[st.even_pos] = v;
            if (++st.even_pos == kM + 1) {
                st.even_pos = 0;
            }
            y[2 * i] = st.even[st.even_pos];
            y[2 * i + 1] = odd;
        }
    }

    static void Downsample2x(StageState& st, T const* x, std::size_t n_in, T* y) noexcept {
        std::size_t const n_out = n_in >> 1;
        for (std::size_t i = 0; i < n_out; ++i) {
            T const e = x[2 * i];
            T const o = x[2 * i + 1];
            st.even[st.even_pos] = e;
            if (++st.even_pos == kM + 1) {
                st.even_pos = 0;
            }
            T sum = st.even[st.even_pos] * static_cast<T>(0.5);
            std::size_t const begin = kHalfLen - st.lag_pos;
            for (std::size_t j = 0; j < kHalfLen; ++j) {
                sum += st.lags[j] * kDownCoeffs[begin + j];
            }
            y[i] = sum;

            st.lags[st.lag_pos] = o;
            if (++st.lag_pos == kHalfLen) {
                st.lag_pos = 0;
            }
        }
    }

    int num_stages_{};
    std::vector<StageState> up_stages_;
    std::vector<StageState> down_stages_;
    std::vector<T> scratch_;
    std::vector<T> scratch2_;
};

} // namespace qwqdsp_multirate
