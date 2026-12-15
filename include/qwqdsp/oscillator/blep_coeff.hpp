#pragma once
#include <cmath>
#include <complex>
#include <numbers>

namespace qwqdsp_oscillator::blep_coeff {
static constexpr float x2(float x) noexcept {
    return x * x;
}
static constexpr float x3(float x) noexcept {
    return x2(x) * x;
}
static constexpr float x4(float x) noexcept {
    return x2(x) * x2(x);
}
static constexpr float x5(float x) noexcept {
    return x2(x) * x3(x);
}

namespace detail {
template <int Num>
static constexpr float EvalPolynomial(float const (&coeffs)[Num], float x) noexcept {
    float y = coeffs[Num - 1];
    for (int i = Num - 2; i >= 0; --i) {
        y = y * x + coeffs[i];
    }
    return y;
}
}

struct Triangle {
    static constexpr float kHalfLen = 1.0f;
    /**
     * @param x normalized positive half [0, 1]
     */
    static constexpr float GetBlepHalf(float x) noexcept {
        float v = x - 1.0f;
        return -v * v * 0.5f;
    }

    /**
     * @param x normalized positive half [0, 1]
     */
    static constexpr float GetBlampHalf(float x) noexcept {
        float v = x - 1;
        return -v * v * v / 6;
    }
};

/**
 * Blackman-Nuttall window as band-limited impulse, integrated once and twice
 * to get the BLEP/BLAMP residuals, then approximated by degree-8 minimax
 * polynomials in v = 2x-1 (x is the normalized positive half in [0,1]).
 * Max absolute error: BLEP ~9.5e-6, BLAMP ~1.3e-6.
 */
struct BlackmanNutallApprox {
    static constexpr float kHalfLen = 2.0f;
    static constexpr float kBlepPoly[] = {
        -0.0374138412687f, 0.156144723072f, -0.247168187215f, 0.153534887488f,
        0.0240482214736f, -0.0726941030926f, 0.0149360352372f, 0.0130144925326f,
        -0.00440222822692f,
    };
    static constexpr float kBlampPoly[] = {
        0.00369080526275f, -0.01869896891f, 0.0390366620695f, -0.0413056561109f,
        0.0191872526585f, 0.00281236542144f, -0.00604676418573f, 0.000518397126855f,
        0.0008059066676f,
    };
    static constexpr float GetBlepHalf(float x) noexcept {
        float const v = x * 2.0f - 1.0f;
        return detail::EvalPolynomial(kBlepPoly, v);
    }
    static constexpr float GetBlampHalf(float x) noexcept {
        float const v = x * 2.0f - 1.0f;
        return detail::EvalPolynomial(kBlampPoly, v);
    }
};

/**
 * @brief Minimax polynomial BLEP kernels: N=4,6,8,10, r=2, stopband edge phi=2.
 * Designed on the normalized positive half x in [0,1] and mirrored;
 * kHalfLen=2 places the first null near phi=2, matching the other two-sample
 * kernels.  The BLEP half has the form
 * p(x) = -0.5 + x * sum(kBlepOdd[k] * (x^2)^k), and the BLAMP half is its
 * integral with b(1)=0.
 */
struct MinimaxN4 {
    static constexpr float kHalfLen = 2.0f;
    static constexpr float kBlampConst = 0.118197059f;
    static constexpr float kBlepOdd[] = {
        1.31041457f, -2.16606162f, 2.85799665f, -2.59975814f,
        1.59319220f, -0.601275902f, 0.105492237f,
    };
    static constexpr float kBlampEven[] = {
        0.655207284f, -0.541515405f, 0.476332775f, -0.324969767f,
        0.159319220f, -0.0501063251f, 0.00753515978f,
    };
    static constexpr float GetBlepHalf(float x) noexcept {
        return x * detail::EvalPolynomial(kBlepOdd, x * x) - 0.5f;
    }
    static constexpr float GetBlampHalf(float x) noexcept {
        return kBlampConst + x * (-0.5f + x * detail::EvalPolynomial(kBlampEven, x * x));
    }
};

struct MinimaxN6 {
    static constexpr float kHalfLen = 2.0f;
    static constexpr float kBlampConst = 0.111147148f;
    static constexpr float kBlepOdd[] = {
        1.40117651f, -2.69985366f, 4.29750970f, -4.98625938f, 4.32557356f,
        -2.84125008f, 1.37174157f, -0.436224959f, 0.0675867306f,
    };
    static constexpr float kBlampEven[] = {
        0.700588257f, -0.674963414f, 0.716251617f, -0.623282423f, 0.432557356f,
        -0.236770840f, 0.0979815408f, -0.0272640600f, 0.00375481837f,
    };
    static constexpr float GetBlepHalf(float x) noexcept {
        return x * detail::EvalPolynomial(kBlepOdd, x * x) - 0.5f;
    }
    static constexpr float GetBlampHalf(float x) noexcept {
        return kBlampConst + x * (-0.5f + x * detail::EvalPolynomial(kBlampEven, x * x));
    }
};

struct MinimaxN8 {
    static constexpr float kHalfLen = 2.0f;
    static constexpr float kBlampConst = 0.111615295f;
    static constexpr float kBlepOdd[] = {
        1.39555281f, -2.66903122f, 4.22227862f, -4.89618701f, 4.37704409f,
        -3.37000838f, 2.67272597f, -2.24457436f, 1.56066313f, -0.679896720f,
        0.131433063f,
    };
    static constexpr float kBlampEven[] = {
        0.697776403f, -0.667257806f, 0.703713104f, -0.612023376f, 0.437704409f,
        -0.280834032f, 0.190908998f, -0.140285898f, 0.0867035073f, -0.0339948360f,
        0.00597423012f,
    };
    static constexpr float GetBlepHalf(float x) noexcept {
        return x * detail::EvalPolynomial(kBlepOdd, x * x) - 0.5f;
    }
    static constexpr float GetBlampHalf(float x) noexcept {
        return kBlampConst + x * (-0.5f + x * detail::EvalPolynomial(kBlampEven, x * x));
    }
};

struct MinimaxN10 {
    static constexpr float kHalfLen = 2.0f;
    static constexpr float kBlampConst = 0.112084041f;
    static constexpr float kBlepOdd[] = {
        1.38996212f, -2.63862270f, 4.15101055f, -4.86462456f, 5.01445899f,
        -7.37466982f, 16.8383336f, -34.9762244f, 52.1302455f, -52.3944687f,
        33.7076459f, -12.5279106f, 2.04486411f,
    };
    static constexpr float kBlampEven[] = {
        0.694981061f, -0.659655676f, 0.691835092f, -0.608078070f, 0.501445899f,
        -0.614555818f, 1.20273811f, -2.18601402f, 2.89612475f, -2.61972344f,
        1.53216572f, -0.521996273f, 0.0786486195f,
    };
    static constexpr float GetBlepHalf(float x) noexcept {
        return x * detail::EvalPolynomial(kBlepOdd, x * x) - 0.5f;
    }
    static constexpr float GetBlampHalf(float x) noexcept {
        return kBlampConst + x * (-0.5f + x * detail::EvalPolynomial(kBlampEven, x * x));
    }
};

/**
 * Half-kernel coeffs take a normalized positive coordinate x in [0, 1];
 * kHalfLen is the sample-domain half length used by the oscillator.
 */
template <class T>
concept CBlepCoeff = requires(float x) {
    { T::GetBlepHalf(x) } -> std::same_as<float>;
    { T::GetBlampHalf(x) } -> std::same_as<float>;
    T::kHalfLen;
};
} // namespace qwqdsp_oscillator::blep_coeff
