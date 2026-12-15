#pragma once
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <span>
#include <tuple>
#include <type_traits>
#include <vector>

namespace qwqdsp_multirate::polyphase_resample_mx_iir_coeff {
/**
 * @brief First-order section kinds used by the Mx polyphase IIR chains.
 *
 * A: y = u + a*(x - w)            (z = -p allpass)
 * G: y = u + a*(x - w) + b*(x - u) (general recursive section)
 * K: y = w + a*((x - w) + (u - w)) (z = 0 notch)
 * F: y = u + a*(x - u)             (first-order FIR)
 * D: y = u                         (unit delay)
 * where x is the current input, u the previous input, w the previous output.
 */
enum class SectionKind : std::uint8_t {
    A,
    G,
    K,
    F,
    D,
};

struct Section {
    SectionKind kind;
    double a;
    double b;
};

template <class T>
concept CMxIirCoeff = requires {
    { T::kM } -> std::convertible_to<std::size_t>;
    typename std::remove_cvref_t<decltype(T::kBranchOffsets)>;
    typename std::remove_cvref_t<decltype(T::kSections)>;
} && requires {
    requires (std::tuple_size_v<std::remove_cvref_t<decltype(T::kBranchOffsets)>> == T::kM + 1);
    requires (std::tuple_size_v<std::remove_cvref_t<decltype(T::kSections)>> >= 1);
    { T::kSections[0].kind } -> std::convertible_to<SectionKind>;
    { T::kSections[0].a } -> std::convertible_to<double>;
    { T::kSections[0].b } -> std::convertible_to<double>;
};

// Built-in prime-M presets, all targeting >= 100 dB stopband attenuation.
// Frequency x = omega/pi is normalized to the high-rate Nyquist.
// Symmetric masks use passband [0,(1-transition)/M] and stopband [(1+transition)/M,1] around 1/M.
// Coefficients are emitted from the search results as exact float32 constants.
// M=3, transition=0.3, Rp=0.1 dB, Rs=100 dB; pass=[0,0.233333], stop=[0.433333,1]
struct Chain3x100W30 {
    static constexpr std::size_t kM = 3;
    static constexpr std::array<std::size_t, 4> kBranchOffsets{0, 6, 12, 17};
    static constexpr std::array<Section, 17> kSections{{
        {SectionKind::A, 0x1.143fe80000000p-5, 0.0},
        {SectionKind::A, 0x1.c102280000000p-3, 0.0},
        {SectionKind::G, 0x1.c7a3c00000000p-2, -0x1.cc2fd60000000p-6},
        {SectionKind::G, 0x1.2af2f60000000p-1, 0x1.ae10d60000000p-4},
        {SectionKind::G, 0x1.b18fda0000000p-1, 0x1.f61d460000000p-3},
        {SectionKind::D, 0.0, 0.0},
        {SectionKind::A, 0x1.2487840000000p-2, 0.0},
        {SectionKind::G, 0x1.7e71040000000p-3, -0x1.8f7ff60000000p-4},
        {SectionKind::A, 0x1.f954b00000000p-2, 0.0},
        {SectionKind::G, 0x1.b18be00000000p-1, 0x1.c983920000000p-5},
        {SectionKind::G, 0x1.3a97340000000p-4, 0x1.ae38aa0000000p-1},
        {SectionKind::D, 0.0, 0.0},
        {SectionKind::F, 0x1.0229840000000p+0, 0.0},
        {SectionKind::A, 0x1.2ac9020000000p-3, 0.0},
        {SectionKind::G, 0x1.77a59a0000000p-2, -0x1.242e5a0000000p-6},
        {SectionKind::G, 0x1.25804e0000000p-1, 0x1.ae6a5e0000000p-6},
        {SectionKind::F, 0x1.2aa95c0000000p-7, 0.0},
    }};
};

// M=3, transition=0.2, Rp=0.02 dB, Rs=100 dB; pass=[0,0.266667], stop=[0.4,1]
struct Chain3x100W20 {
    static constexpr std::size_t kM = 3;
    static constexpr std::array<std::size_t, 4> kBranchOffsets{0, 4, 9, 14};
    static constexpr std::array<Section, 14> kSections{{
        {SectionKind::A, 0x1.6b60b00000000p-7, 0.0},
        {SectionKind::G, 0x1.44e4fe0000000p-3, -0x1.4dc51e0000000p-10},
        {SectionKind::G, 0x1.7e5e700000000p-1, -0x1.4a80900000000p-8},
        {SectionKind::G, 0x1.a801b20000000p-2, 0x1.0bb6120000000p-8},
        {SectionKind::A, 0x1.3b31580000000p-5, 0.0},
        {SectionKind::G, 0x1.ebd2ec0000000p-3, -0x1.c1758a0000000p-10},
        {SectionKind::G, 0x1.3d7e1a0000000p-1, 0x1.09f42c0000000p-3},
        {SectionKind::G, 0x1.ba291e0000000p-1, 0x1.3388fc0000000p-2},
        {SectionKind::G, 0x1.0028d60000000p-1, 0x1.91c2160000000p-7},
        {SectionKind::A, 0x1.6fecba0000000p-4, 0.0},
        {SectionKind::G, 0x1.5208360000000p-2, -0x1.94475e0000000p-9},
        {SectionKind::G, 0x1.7e81640000000p-1, 0x1.4167e60000000p-2},
        {SectionKind::K, 0x1.dd0fd20000000p-1, 0.0},
        {SectionKind::G, 0x1.20966c0000000p-1, 0x1.3306ca0000000p-5},
    }};
};

// M=3, transition=0.1, Rp=0.005 dB, Rs=100 dB; pass=[0,0.3], stop=[0.366667,1]
struct Chain3x100W10 {
    static constexpr std::size_t kM = 3;
    static constexpr std::array<std::size_t, 4> kBranchOffsets{0, 7, 14, 21};
    static constexpr std::array<Section, 21> kSections{{
        {SectionKind::G, -0x1.98dbfc0000000p-14, -0x1.f450f00000000p-11},
        {SectionKind::G, 0x1.f31e5c0000000p-5, 0x1.d000a20000000p-14},
        {SectionKind::G, 0x1.0a93680000000p-1, -0x1.1568ca0000000p-8},
        {SectionKind::G, 0x1.ad3d740000000p-1, 0x1.5124640000000p-3},
        {SectionKind::G, 0x1.e367ea0000000p-1, -0x1.b50a3e0000000p-10},
        {SectionKind::G, 0x1.72c4480000000p-1, 0x1.5baafc0000000p-8},
        {SectionKind::G, 0x1.0fd8080000000p-2, 0x1.61ee720000000p-9},
        {SectionKind::G, 0x1.8351460000000p-8, -0x1.5beccc0000000p-10},
        {SectionKind::G, 0x1.67198a0000000p-2, 0x1.73b21c0000000p-10},
        {SectionKind::G, 0x1.32f6880000000p-1, -0x1.946d7a0000000p-8},
        {SectionKind::G, 0x1.b727260000000p-1, -0x1.f1d7ea0000000p-6},
        {SectionKind::G, 0x1.e3ec440000000p-1, 0x1.0f026c0000000p-5},
        {SectionKind::G, 0x1.81dfca0000000p-1, 0x1.c291d00000000p-3},
        {SectionKind::G, 0x1.d9911a0000000p-4, 0x1.7b3ece0000000p-10},
        {SectionKind::G, 0x1.860c4e0000000p-6, -0x1.30d4d80000000p-10},
        {SectionKind::G, 0x1.860c9c0000000p-6, 0x1.f414140000000p-1},
        {SectionKind::G, 0x1.c172860000000p-2, -0x1.5593a80000000p-9},
        {SectionKind::G, 0x1.52c8140000000p-1, 0x1.e37fb20000000p-12},
        {SectionKind::G, 0x1.79e1560000000p-3, 0x1.b7055e0000000p-9},
        {SectionKind::G, 0x1.e2716e0000000p-1, 0x1.2458be0000000p-4},
        {SectionKind::G, 0x1.b67d8a0000000p-1, 0x1.0cb5820000000p-7},
    }};
};

// M=5, transition=0.2, Rp=0.02 dB, Rs=100 dB; pass=[0,0.16], stop=[0.24,1]
struct Chain5x100W20 {
    static constexpr std::size_t kM = 5;
    static constexpr std::array<std::size_t, 6> kBranchOffsets{0, 6, 13, 19, 25, 31};
    static constexpr std::array<Section, 31> kSections{{
        {SectionKind::A, 0x1.758e280000000p-6, 0.0},
        {SectionKind::G, 0x1.753e520000000p-3, -0x1.13ffc80000000p-9},
        {SectionKind::G, 0x1.369ea40000000p-1, 0x1.9a8c860000000p-2},
        {SectionKind::A, 0x1.771f540000000p-1, 0.0},
        {SectionKind::G, 0x1.aa16260000000p-2, 0x1.1154c20000000p-7},
        {SectionKind::D, 0.0, 0.0},
        {SectionKind::A, 0x1.5421460000000p-5, 0.0},
        {SectionKind::G, 0x1.d5bbf20000000p-3, -0x1.aa7fe40000000p-9},
        {SectionKind::G, 0x1.2c30480000000p-1, 0x1.c821840000000p-2},
        {SectionKind::G, 0x1.76535a0000000p-1, 0x1.d528c20000000p-3},
        {SectionKind::G, 0x1.c170380000000p-1, -0x1.53575a0000000p-5},
        {SectionKind::G, 0x1.ca1dac0000000p-2, 0x1.8f5e880000000p-6},
        {SectionKind::D, 0.0, 0.0},
        {SectionKind::A, 0x1.1876f20000000p-4, 0.0},
        {SectionKind::G, 0x1.1f7ccc0000000p-2, -0x1.92d9840000000p-8},
        {SectionKind::G, 0x1.1eed1a0000000p-1, -0x1.8fc7bc0000000p-7},
        {SectionKind::A, 0x1.c174b80000000p-1, 0.0},
        {SectionKind::G, 0x1.9cc6300000000p-2, 0x1.28f36e0000000p-1},
        {SectionKind::D, 0.0, 0.0},
        {SectionKind::G, 0x1.ebb7360000000p-9, -0x1.3010500000000p-11},
        {SectionKind::A, 0x1.9c615e0000000p-4, 0.0},
        {SectionKind::A, 0x1.4a73080000000p-2, 0.0},
        {SectionKind::G, 0x1.78ad060000000p-1, 0x1.34b83c0000000p-2},
        {SectionKind::G, 0x1.c16f1c0000000p-1, 0x1.4ebe900000000p-5},
        {SectionKind::G, 0x1.24358e0000000p-1, 0x1.42ba6c0000000p-6},
        {SectionKind::G, 0x1.6adece0000000p-7, -0x1.25057a0000000p-11},
        {SectionKind::A, 0x1.1a3bca0000000p-3, 0.0},
        {SectionKind::A, 0x1.7f769e0000000p-2, 0.0},
        {SectionKind::G, 0x1.7807a20000000p-1, -0x1.5137160000000p-5},
        {SectionKind::G, 0x1.c16e1a0000000p-1, 0x1.4da3e40000000p-4},
        {SectionKind::G, 0x1.285d780000000p-1, 0x1.9751220000000p-2},
    }};
};

// M=5, transition=0.1, Rp=0.005 dB, Rs=100 dB; pass=[0,0.18], stop=[0.22,1]
struct Chain5x100W10 {
    static constexpr std::size_t kM = 5;
    static constexpr std::array<std::size_t, 6> kBranchOffsets{0, 7, 15, 23, 30, 37};
    static constexpr std::array<Section, 37> kSections{{
        {SectionKind::A, 0x1.622ac80000000p-3, 0.0},
        {SectionKind::A, 0x1.4a42300000000p-6, 0.0},
        {SectionKind::A, 0x1.b2e1400000000p-2, 0.0},
        {SectionKind::G, 0x1.4ec78c0000000p-1, -0x1.87a6a20000000p-13},
        {SectionKind::G, 0x1.e68afc0000000p-1, -0x1.6c1a580000000p-10},
        {SectionKind::G, 0x1.9a33d60000000p-1, 0x1.50c64a0000000p-11},
        {SectionKind::D, 0.0, 0.0},
        {SectionKind::A, 0x1.323fc40000000p-5, 0.0},
        {SectionKind::A, 0x1.c21b020000000p-3, 0.0},
        {SectionKind::A, 0x1.e6b4580000000p-2, 0.0},
        {SectionKind::G, 0x1.619a8e0000000p-1, -0x1.3691240000000p-11},
        {SectionKind::G, 0x1.c95c1c0000000p-1, 0x1.e51a1c0000000p-4},
        {SectionKind::G, 0x1.e6875c0000000p-1, 0x1.0461960000000p-6},
        {SectionKind::G, 0x1.a2862c0000000p-1, 0x1.76b3520000000p-8},
        {SectionKind::D, 0.0, 0.0},
        {SectionKind::A, 0x1.0052000000000p-4, 0.0},
        {SectionKind::A, 0x1.13a7e40000000p-2, 0.0},
        {SectionKind::A, 0x1.0c5ac60000000p-1, 0.0},
        {SectionKind::G, 0x1.7261480000000p-1, -0x1.d54e780000000p-11},
        {SectionKind::G, 0x1.c8f4560000000p-1, -0x1.4ccb240000000p-6},
        {SectionKind::G, 0x1.e68a2a0000000p-1, 0x1.0e60ee0000000p-5},
        {SectionKind::G, 0x1.a8438c0000000p-1, 0x1.4233540000000p-3},
        {SectionKind::D, 0.0, 0.0},
        {SectionKind::A, 0x1.65d0aa0000000p-9, 0.0},
        {SectionKind::A, 0x1.7f8cb00000000p-4, 0.0},
        {SectionKind::A, 0x1.4842880000000p-2, 0.0},
        {SectionKind::A, 0x1.2414be0000000p-1, 0.0},
        {SectionKind::G, 0x1.811c040000000p-1, -0x1.c273b60000000p-11},
        {SectionKind::G, 0x1.c8c8080000000p-1, -0x1.240c040000000p-8},
        {SectionKind::G, 0x1.ae228c0000000p-1, 0x1.3e3ddc0000000p-3},
        {SectionKind::A, 0x1.0b63540000000p-3, 0.0},
        {SectionKind::A, 0x1.2954fe0000000p-7, 0.0},
        {SectionKind::A, 0x1.7dbbc00000000p-2, 0.0},
        {SectionKind::A, 0x1.3a3c3c0000000p-1, 0.0},
        {SectionKind::G, 0x1.8e8a560000000p-1, -0x1.8d044e0000000p-11},
        {SectionKind::G, 0x1.e689b00000000p-1, 0x1.0d878c0000000p-4},
        {SectionKind::G, 0x1.c863e80000000p-1, 0x1.902d560000000p-7},
    }};
};

// M=7, transition=0.2, Rp=0.02 dB, Rs=100 dB; pass=[0,0.114286], stop=[0.171429,1]
struct Chain7x100W20 {
    static constexpr std::size_t kM = 7;
    static constexpr std::array<std::size_t, 8> kBranchOffsets{0, 7, 13, 19, 25, 32, 38, 44};
    static constexpr std::array<Section, 44> kSections{{
        {SectionKind::A, 0x1.93e8ac0000000p-3, 0.0},
        {SectionKind::A, 0x1.7383f20000000p-6, 0.0},
        {SectionKind::G, 0x1.d99c340000000p-2, -0x1.b67f360000000p-10},
        {SectionKind::G, 0x1.87c1f60000000p-1, 0x1.2dedb00000000p-2},
        {SectionKind::G, 0x1.c737920000000p-1, 0x1.54df1e0000000p-4},
        {SectionKind::G, 0x1.420d4a0000000p-1, 0x1.7034960000000p-5},
        {SectionKind::D, 0.0, 0.0},
        {SectionKind::G, 0x1.2677c60000000p-5, -0x1.211d4c0000000p-5},
        {SectionKind::A, 0x1.dfb8240000000p-3, 0.0},
        {SectionKind::A, 0x1.fa92840000000p-2, 0.0},
        {SectionKind::G, 0x1.4f27740000000p-1, 0x1.59fa7e0000000p-2},
        {SectionKind::G, 0x1.8795de0000000p-1, -0x1.4dadd80000000p-7},
        {SectionKind::F, 0x1.164c380000000p-5, 0.0},
        {SectionKind::A, 0x1.b6f6d20000000p-5, 0.0},
        {SectionKind::A, 0x1.169f840000000p-2, 0.0},
        {SectionKind::A, 0x1.0e9e3e0000000p-1, 0.0},
        {SectionKind::G, 0x1.c72fe40000000p-1, 0x1.1c05540000000p-3},
        {SectionKind::G, 0x1.865e820000000p-1, 0x1.07ee040000000p-6},
        {SectionKind::D, 0.0, 0.0},
        {SectionKind::A, 0x1.3dc5c00000000p-2, 0.0},
        {SectionKind::A, 0x1.38a3040000000p-4, 0.0},
        {SectionKind::A, 0x1.1fcc0a0000000p-1, 0.0},
        {SectionKind::G, 0x1.c739940000000p-1, 0x1.54588c0000000p-3},
        {SectionKind::G, 0x1.8605a80000000p-1, 0x1.56819e0000000p-5},
        {SectionKind::D, 0.0, 0.0},
        {SectionKind::A, 0x1.1a2e760000000p-9, 0.0},
        {SectionKind::A, 0x1.653f8e0000000p-2, 0.0},
        {SectionKind::G, 0x1.c9717c0000000p-2, -0x1.408c100000000p-2},
        {SectionKind::G, 0x1.2bd4080000000p-1, 0x1.a5a4b80000000p-8},
        {SectionKind::G, 0x1.8cd4940000000p-1, 0x1.eeb2e60000000p-5},
        {SectionKind::G, 0x1.c731460000000p-1, 0x1.7731000000000p-3},
        {SectionKind::G, 0x1.a092560000000p-4, 0x1.5286d20000000p-1},
        {SectionKind::A, 0x1.9bf38e0000000p-8, 0.0},
        {SectionKind::G, 0x1.8efc3c0000000p-2, -0x1.d50d4c0000000p-3},
        {SectionKind::G, 0x1.c72da40000000p-1, 0x1.c64f8e0000000p-6},
        {SectionKind::G, 0x1.3659be0000000p-1, 0x1.eb24a60000000p-7},
        {SectionKind::G, 0x1.89e94a0000000p-1, 0x1.089e980000000p-2},
        {SectionKind::G, 0x1.0b397a0000000p-3, 0x1.7ac3000000000p-3},
        {SectionKind::A, 0x1.4d3ffc0000000p-3, 0.0},
        {SectionKind::A, 0x1.a6a19c0000000p-7, 0.0},
        {SectionKind::G, 0x1.b4d3fc0000000p-2, -0x1.cedae60000000p-10},
        {SectionKind::G, 0x1.88ebbc0000000p-1, 0x1.1c1ed40000000p-2},
        {SectionKind::K, 0x1.e396cc0000000p-1, 0.0},
        {SectionKind::G, 0x1.3e06d00000000p-1, 0x1.c2ddf00000000p-6},
    }};
};

// M=11, transition=0.2, Rp=0.02 dB, Rs=100 dB; pass=[0,0.0727273], stop=[0.109091,1]
struct Chain11x100W20 {
    static constexpr std::size_t kM = 11;
    static constexpr std::array<std::size_t, 12> kBranchOffsets{0, 7, 14, 21, 28, 35, 42, 49, 56, 62, 68, 74};
    static constexpr std::array<Section, 74> kSections{{
        {SectionKind::G, 0x1.33f7760000000p-8, -0x1.528ef00000000p-13},
        {SectionKind::A, 0x1.b263c40000000p-2, 0.0},
        {SectionKind::G, 0x1.5a0d800000000p-3, 0x1.4f5c800000000p-12},
        {SectionKind::G, 0x1.3e9d7c0000000p-1, -0x1.cbda9e0000000p-10},
        {SectionKind::G, 0x1.cdbb3a0000000p-1, -0x1.0742f20000000p-5},
        {SectionKind::G, 0x1.8d84a40000000p-1, 0x1.9d594c0000000p-3},
        {SectionKind::D, 0.0, 0.0},
        {SectionKind::A, 0x1.5323720000000p-7, 0.0},
        {SectionKind::A, 0x1.8832d00000000p-3, 0.0},
        {SectionKind::A, 0x1.c918160000000p-2, 0.0},
        {SectionKind::A, 0x1.4491400000000p-1, 0.0},
        {SectionKind::G, 0x1.cdb6020000000p-1, -0x1.089fec0000000p-6},
        {SectionKind::G, 0x1.8ca1d00000000p-1, 0x1.bd3b200000000p-3},
        {SectionKind::D, 0.0, 0.0},
        {SectionKind::A, -0x1.6b11540000000p-8, 0.0},
        {SectionKind::G, 0x1.b3f9f80000000p-3, -0x1.7972480000000p-3},
        {SectionKind::G, 0x1.4802400000000p-1, 0x1.46163a0000000p-8},
        {SectionKind::G, 0x1.e0dee20000000p-2, -0x1.04c04e0000000p-10},
        {SectionKind::G, 0x1.8b79680000000p-1, 0x1.de42be0000000p-3},
        {SectionKind::A, 0x1.cdb8a00000000p-1, 0.0},
        {SectionKind::G, 0x1.8cb1000000000p-6, 0x1.3f01d80000000p-3},
        {SectionKind::A, -0x1.d2cc360000000p-8, 0.0},
        {SectionKind::G, 0x1.e30f2e0000000p-3, -0x1.8cf90a0000000p-3},
        {SectionKind::G, 0x1.4a6bf20000000p-1, 0x1.7be4a80000000p-7},
        {SectionKind::G, 0x1.f6bd7e0000000p-2, -0x1.76c7e40000000p-10},
        {SectionKind::G, 0x1.8bfabe0000000p-1, 0x1.f7678c0000000p-3},
        {SectionKind::G, 0x1.cdb9aa0000000p-1, 0x1.0af7480000000p-6},
        {SectionKind::G, 0x1.20819c0000000p-5, 0x1.4ca0bc0000000p-3},
        {SectionKind::A, -0x1.106e0c0000000p-7, 0.0},
        {SectionKind::A, 0x1.09522a0000000p-2, 0.0},
        {SectionKind::A, 0x1.86cb2e0000000p-5, 0.0},
        {SectionKind::G, 0x1.05edba0000000p-1, -0x1.0b00080000000p-9},
        {SectionKind::G, 0x1.8bc98c0000000p-1, 0x1.09a8cc0000000p-2},
        {SectionKind::G, 0x1.cdbbbe0000000p-1, 0x1.0b9c860000000p-5},
        {SectionKind::G, 0x1.4b06ac0000000p-1, 0x1.55805c0000000p-6},
        {SectionKind::A, -0x1.2231100000000p-7, 0.0},
        {SectionKind::A, 0x1.215d500000000p-2, 0.0},
        {SectionKind::A, 0x1.f6e4100000000p-5, 0.0},
        {SectionKind::G, 0x1.1036940000000p-1, -0x1.89b22a0000000p-9},
        {SectionKind::G, 0x1.8b95c00000000p-1, -0x1.5e9cee0000000p-5},
        {SectionKind::K, 0x1.e6df540000000p-1, 0.0},
        {SectionKind::G, 0x1.4926bc0000000p-1, 0x1.4ed3ec0000000p-2},
        {SectionKind::A, -0x1.1ba4de0000000p-7, 0.0},
        {SectionKind::A, 0x1.380a280000000p-4, 0.0},
        {SectionKind::A, 0x1.39c0c20000000p-2, 0.0},
        {SectionKind::G, 0x1.19f5900000000p-1, -0x1.08ab6a0000000p-8},
        {SectionKind::G, 0x1.8ba8400000000p-1, -0x1.f993560000000p-6},
        {SectionKind::G, 0x1.cdc0f00000000p-1, 0x1.0c3d8a0000000p-4},
        {SectionKind::G, 0x1.4512d20000000p-1, 0x1.600a320000000p-2},
        {SectionKind::A, -0x1.fb71bc0000000p-8, 0.0},
        {SectionKind::A, 0x1.79cdae0000000p-4, 0.0},
        {SectionKind::A, 0x1.524b700000000p-2, 0.0},
        {SectionKind::G, 0x1.2316b40000000p-1, -0x1.4666580000000p-8},
        {SectionKind::G, 0x1.8bf44e0000000p-1, -0x1.2f02fc0000000p-6},
        {SectionKind::G, 0x1.cdc2180000000p-1, 0x1.4f49b80000000p-4},
        {SectionKind::G, 0x1.3f0cc00000000p-1, 0x1.7310280000000p-2},
        {SectionKind::A, -0x1.8db7dc0000000p-8, 0.0},
        {SectionKind::A, 0x1.c0fa160000000p-4, 0.0},
        {SectionKind::A, 0x1.6acc480000000p-2, 0.0},
        {SectionKind::G, 0x1.2a58420000000p-1, -0x1.109af60000000p-8},
        {SectionKind::G, 0x1.8c67680000000p-1, -0x1.73dcde0000000p-8},
        {SectionKind::G, 0x1.3b8bcc0000000p-1, 0x1.80b0380000000p-2},
        {SectionKind::A, -0x1.cd25120000000p-9, 0.0},
        {SectionKind::A, 0x1.06a48c0000000p-3, 0.0},
        {SectionKind::A, 0x1.8326660000000p-2, 0.0},
        {SectionKind::A, 0x1.2e82540000000p-1, 0.0},
        {SectionKind::G, 0x1.cdb6ee0000000p-1, 0x1.d4711c0000000p-4},
        {SectionKind::G, 0x1.8ca2ac0000000p-1, 0x1.03eca60000000p-7},
        {SectionKind::A, 0x1.2f6dd40000000p-3, 0.0},
        {SectionKind::G, 0x1.376fe00000000p-1, -0x1.f689180000000p-10},
        {SectionKind::G, 0x1.9a8e940000000p-2, 0x1.64a6ce0000000p-12},
        {SectionKind::G, 0x1.cdbfa40000000p-1, 0x1.0a40880000000p-3},
        {SectionKind::G, 0x1.8d51e80000000p-1, 0x1.6014b60000000p-6},
        {SectionKind::D, 0.0, 0.0},
    }};
};

} // namespace qwqdsp_multirate::polyphase_resample_mx_iir_coeff

namespace qwqdsp_multirate {
namespace mx_iir_detail {
template <class T, polyphase_resample_mx_iir_coeff::CMxIirCoeff TCoeff>
class Core {
public:
    static constexpr std::size_t kM = TCoeff::kM;
    static constexpr std::size_t kNumSections =
        std::tuple_size_v<std::remove_cvref_t<decltype(TCoeff::kSections)>>;

    static constexpr bool IsRecursive(polyphase_resample_mx_iir_coeff::SectionKind kind) noexcept {
        using Kind = polyphase_resample_mx_iir_coeff::SectionKind;
        return kind == Kind::A || kind == Kind::G || kind == Kind::K;
    }

    static constexpr std::size_t BranchSectionCount(std::size_t branch) noexcept {
        return TCoeff::kBranchOffsets[branch + 1] - TCoeff::kBranchOffsets[branch];
    }

    static constexpr std::size_t BranchStateCount(std::size_t branch) noexcept {
        std::size_t const count = BranchSectionCount(branch);
        if (count == 0) {
            return 0;
        }
        auto const kind = TCoeff::kSections[TCoeff::kBranchOffsets[branch] + count - 1].kind;
        return count + (IsRecursive(kind) ? 1 : 0);
    }

    static constexpr std::array<std::size_t, kM + 1> MakeStateOffsets() noexcept {
        std::array<std::size_t, kM + 1> offsets{};
        for (std::size_t k = 0; k < kM; ++k) {
            offsets[k + 1] = offsets[k] + BranchStateCount(k);
        }
        return offsets;
    }

    static constexpr bool ValidateCoeffs() noexcept {
        if constexpr (kM < 2 || TCoeff::kBranchOffsets[0] != 0 ||
                      TCoeff::kBranchOffsets[kM] != kNumSections) {
            return false;
        }
        for (std::size_t k = 0; k < kM; ++k) {
            if (BranchSectionCount(k) == 0) {
                return false;
            }
        }
        for (auto const& section : TCoeff::kSections) {
            auto const raw = static_cast<unsigned>(section.kind);
            if (raw > static_cast<unsigned>(polyphase_resample_mx_iir_coeff::SectionKind::D)) {
                return false;
            }
        }
        return true;
    }

    static_assert(ValidateCoeffs(), "invalid Mx IIR polyphase coefficient set");

    static constexpr auto kStateOffsets = MakeStateOffsets();
    static constexpr std::size_t kTotalState = kStateOffsets[kM];

    void Reset() noexcept {
        state_.fill(T{});
    }

    void TickUp(T x, std::span<T, kM> out) noexcept {
        TickUpImpl(x, out, std::make_index_sequence<kM>{});
    }

    [[nodiscard]] T TickDown(std::span<const T, kM> in) noexcept {
        return TickDownImpl(in, std::make_index_sequence<kM>{});
    }
private:
    template <std::size_t kBranch, std::size_t kLocal>
    void ProcessSection(T& x) noexcept {
        using Kind = polyphase_resample_mx_iir_coeff::SectionKind;
        constexpr std::size_t kGlobal = TCoeff::kBranchOffsets[kBranch] + kLocal;
        constexpr auto kSection = TCoeff::kSections[kGlobal];
        constexpr std::size_t kState = kStateOffsets[kBranch] + kLocal;
        T const a = static_cast<T>(kSection.a);
        T const b = static_cast<T>(kSection.b);
        T const in = x;

        if constexpr (kSection.kind == Kind::A) {
            T& s0 = state_[kState];
            T& s1 = state_[kState + 1];
            x = std::fma(a, in - s1, s0);
            s0 = in;
        }
        else if constexpr (kSection.kind == Kind::G) {
            T& s0 = state_[kState];
            T& s1 = state_[kState + 1];
            x = std::fma(b, in - s0, std::fma(a, in - s1, s0));
            s0 = in;
        }
        else if constexpr (kSection.kind == Kind::K) {
            T& s0 = state_[kState];
            T& s1 = state_[kState + 1];
            x = std::fma(a, (in - s1) + (s0 - s1), s1);
            s0 = in;
        }
        else if constexpr (kSection.kind == Kind::F) {
            T& s0 = state_[kState];
            x = std::fma(a, in - s0, s0);
            s0 = in;
        }
        else {
            T& s0 = state_[kState];
            x = s0;
            s0 = in;
        }
    }

    template <std::size_t kBranch, std::size_t... I>
    T ProcessBranch(T x, std::index_sequence<I...>) noexcept {
        (ProcessSection<kBranch, I>(x), ...);
        constexpr std::size_t kCount = BranchSectionCount(kBranch);
        constexpr auto kLastKind = TCoeff::kSections[TCoeff::kBranchOffsets[kBranch] + kCount - 1].kind;
        if constexpr (IsRecursive(kLastKind)) {
            state_[kStateOffsets[kBranch] + kCount] = x;
        }
        return x;
    }

    template <std::size_t kBranch>
    T ProcessBranch(T x) noexcept {
        return ProcessBranch<kBranch>(x, std::make_index_sequence<BranchSectionCount(kBranch)>{});
    }

    template <std::size_t... Ks>
    void TickUpImpl(T x, std::span<T, kM> out, std::index_sequence<Ks...>) noexcept {
        ((out[Ks] = ProcessBranch<Ks>(x)), ...);
    }

    template <std::size_t... Ks>
    [[nodiscard]] T TickDownImpl(std::span<const T, kM> in, std::index_sequence<Ks...>) noexcept {
        T sum{};
        ((sum += ProcessBranch<Ks>(in[kM - 1 - Ks])), ...);
        return sum * (T{1} / static_cast<T>(kM));
    }

    std::array<T, kTotalState> state_{};
};
} // namespace mx_iir_detail

/**
 * @brief Arbitrary-M polyphase IIR upsampler.
 * @tparam T sample type
 * @tparam TCoeff compile-time coefficient set (kM branches and their section chains)
 */
template <class T = float, polyphase_resample_mx_iir_coeff::CMxIirCoeff TCoeff = polyphase_resample_mx_iir_coeff::Chain3x100W20>
class PolyphaseUpsamplerMxIir {
public:
    static constexpr std::size_t kM = TCoeff::kM;

    void Reset() noexcept {
        core_.Reset();
    }

    /**
     * @brief Advance one low-rate input sample and emit kM high-rate samples.
     */
    void Tick(T x, std::span<T, kM> out) noexcept {
        core_.TickUp(x, out);
    }

    /**
     * @brief Process one whole input buffer. Call Reset() before each pass.
     */
    std::vector<T> Process(std::span<const T> x) {
        std::vector<T> out(x.size() * kM);
        for (std::size_t i = 0; i < x.size(); ++i) {
            Tick(x[i], std::span<T, kM>{out.data() + i * kM, kM});
        }
        return out;
    }
private:
    mx_iir_detail::Core<T, TCoeff> core_;
};

/**
 * @brief Arbitrary-M polyphase IIR decimator.
 *
 * Tick() consumes exactly kM high-rate samples in chronological order and returns one
 * low-rate sample. Process() pads a trailing partial block with zeros, matching the
 * other decimator conventions in this library; call Reset() before each pass.
 */
template <class T = float, polyphase_resample_mx_iir_coeff::CMxIirCoeff TCoeff = polyphase_resample_mx_iir_coeff::Chain3x100W20>
class PolyphaseDownsamplerMxIir {
public:
    static constexpr std::size_t kM = TCoeff::kM;

    void Reset() noexcept {
        core_.Reset();
    }

    [[nodiscard]] T Tick(std::span<const T, kM> in) noexcept {
        return core_.TickDown(in);
    }

    /**
     * @brief Process one whole input buffer. Call Reset() before each pass.
     * @return ceil(x.size() / kM) outputs; a trailing partial block is zero-padded
     */
    std::vector<T> Process(std::span<const T> x) {
        std::vector<T> out;
        out.reserve((x.size() + kM - 1) / kM);

        std::size_t pos = 0;
        while (pos + kM <= x.size()) {
            out.push_back(Tick(std::span<const T, kM>{x.data() + pos, kM}));
            pos += kM;
        }
        if (pos < x.size()) {
            std::array<T, kM> tail{};
            for (std::size_t i = 0; i < x.size() - pos; ++i) {
                tail[i] = x[pos + i];
            }
            out.push_back(Tick(tail));
        }
        return out;
    }
private:
    mx_iir_detail::Core<T, TCoeff> core_;
};
} // namespace qwqdsp_multirate
