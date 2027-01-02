#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <span>
#include <vector>

#include "raylib.h"
#include "slider.hpp"

#include "qwqdsp/convert.hpp"
#include "qwqdsp/multirate/oversample.hpp"
#include "qwqdsp/oscillator/polyblep.hpp"

#include "common.hpp"
#include "cytomic_sallen_key.hpp"
#include "ladder.hpp"
#include "ladder_8pole.hpp"
#include "ota_sallen_key.hpp"
#include "ota_tpt_svf.hpp"
#include "sallen_key_4pole.hpp"
#include "scream.hpp"
#include "transpose_sallen_key.hpp"

// ------------------------------------------------------------
// nonlinear
// ------------------------------------------------------------

enum class NonlinearType {
    Tanh,
    HardClip,
    ArcTan,
    NumTypes
};

static constexpr const char* kNonlinearTypeNames[]{"tanh", "hard clip", "atan"};

static std::atomic<NonlinearType> g_nonlinear_type{NonlinearType::Tanh};
// Single user-facing drive in [0, 1], used by the OTA topologies as their
// saturation threshold control. Other topologies do not display it.
static std::atomic<float> g_drive{0.0f};
static std::atomic<float> g_asymmetry{0.0f};

struct NonlinearFunctor {
    float operator()(float x) const noexcept {
        float const bias = 0.3f * g_asymmetry.load(std::memory_order_relaxed);
        auto const type = g_nonlinear_type.load(std::memory_order_relaxed);
        float const y = x + bias;

        switch (type) {
            case NonlinearType::Tanh:
                return std::tanh(y);
            case NonlinearType::HardClip:
                return std::clamp(y, -1.0f, 1.0f);
            case NonlinearType::ArcTan:
                return std::atan(y);
            default:
                return y;
        }
    }
};

// ------------------------------------------------------------
// app
// ------------------------------------------------------------

static constexpr int kWidth = 760;
static constexpr int kHeight = 384;
static constexpr Color kBackground{18, 22, 28, 255};
static constexpr Color kPanel{28, 34, 42, 255};
static constexpr Color kText{231, 237, 245, 255};
static constexpr Color kMutedText{153, 167, 184, 255};
static constexpr float kFs = 48000.0f;
static constexpr float kPi = std::numbers::pi_v<float>;

enum FilterType {
    OtaTptSvf = 0,
    Ladder,
    Ladder8Pole,
    Scream,
    SallenKey,
    SallenKeyTrackingHp,
    SallenKey4Pole,
    SallenKey4PoleTrackingHp,
    CytomicSallenKeyNaive,
    CytomicSallenKeyHp,
    OtaSallenKey,
    NumFilterTypes
};
static constexpr const char* kFilterNames[]{"OTA SVF",    "Ladder",     "Ladder 8P", "Scream",
                                            "TSK",        "TSK Scream", "TSK 4P",    "TSK 4P Scream",
                                            "Cytomic SK", "SK Scream",  "OTA SK"};

enum OutputMode {
    Lowpass = 0,
    Bandpass,
    Highpass,
    NumOutputModes
};
static constexpr const char* kOutputModeNames[]{"lp", "bp", "hp"};

using SawOsc = qwqdsp_oscillator::PolyBlep<qwqdsp_oscillator::blep_coeff::BlackmanNutallApprox>;

static std::atomic<FilterType> filter_type{FilterType::OtaTptSvf};
static std::atomic<OutputMode> output_mode{OutputMode::Lowpass};
static std::atomic<float> pitch{48.0f};
static std::atomic<float> cutoff_pitch{72.0f};
static std::atomic<float> resonance{0.2f};
static std::atomic<float> output_gain{0.35f};
static std::atomic<float> osc_level{0.5f};
static std::atomic<float> scream_amount{0.5f};

static SawOsc saw;
static qwqdsp_filter::OtaTptSvf ota_tpt_svf;
static qwqdsp_filter::Ladder ladder;
static qwqdsp_filter::Ladder8Pole ladder_8pole;
static qwqdsp_filter::TransposeSallenKey sallen_key;
static qwqdsp_filter::OtaSallenKey ota_sallen_key;
static qwqdsp_filter::NaiveCytomicSallenKey cytomic_sallen_key;
static qwqdsp_filter::CytomicSallenKeyTrackingHp cytomic_sallen_key_hp;
static qwqdsp_filter::Scream scream;
static qwqdsp_filter::TransposeSallenKeyTrackingHp sallen_key_tracking_hp;
static qwqdsp_filter::TransposeSallenKey4Pole sallen_key_4pole;
static qwqdsp_filter::TransposeSallenKey4PoleTrackingHp sallen_key_4pole_tracking_hp;

static NonlinearFunctor g_nonlinear;

static qwqdsp_multirate::Oversample g_oversample;

static float scale(float value, float min, float max) noexcept {
    return min + value * (max - min);
}

// Topologies whose internal OTA model exposes the drive parameter.
static bool UsesOtaDrive(FilterType type) noexcept {
    return type == FilterType::OtaTptSvf || type == FilterType::OtaSallenKey;
}

// Topologies that feed the tracking highpass with the scream amount.
static bool UsesScream(FilterType type) noexcept {
    return type == FilterType::CytomicSallenKeyHp || type == FilterType::Scream
        || type == FilterType::SallenKeyTrackingHp || type == FilterType::SallenKey4PoleTrackingHp;
}

// Topologies that insert the shared waveshaper between their stages.
static bool UsesWaveshaper(FilterType type) noexcept {
    return type == FilterType::Ladder || type == FilterType::Ladder8Pole || type == FilterType::SallenKey
        || type == FilterType::SallenKeyTrackingHp || type == FilterType::SallenKey4Pole
        || type == FilterType::SallenKey4PoleTrackingHp || type == FilterType::CytomicSallenKeyNaive
        || type == FilterType::CytomicSallenKeyHp;
}

static bool isOutputModeAvailable(FilterType type, OutputMode mode) noexcept {
    if (mode == OutputMode::Lowpass) {
        return true;
    }

    return type == FilterType::OtaTptSvf || type == FilterType::Ladder || type == FilterType::SallenKey
        || type == FilterType::SallenKeyTrackingHp || type == FilterType::SallenKey4Pole
        || type == FilterType::SallenKey4PoleTrackingHp || type == FilterType::CytomicSallenKeyNaive
        || type == FilterType::CytomicSallenKeyHp || type == FilterType::OtaSallenKey;
}

static OutputMode effectiveOutputMode(FilterType type, OutputMode mode) noexcept {
    return isOutputModeAvailable(type, mode) ? mode : OutputMode::Lowpass;
}

// Topologies that offer more than the lowpass output.
static bool HasOutputModes(FilterType type) noexcept {
    return isOutputModeAvailable(type, OutputMode::Bandpass) || isOutputModeAvailable(type, OutputMode::Highpass);
}

static float TrackingHpRatio(float amount) noexcept {
    constexpr float kScreamOctaveSpan = 131.5892f / 12.0f;
    return std::exp2((amount - 1.0f) * kScreamOctaveSpan);
}

static void updateFilterCoeff(FilterType type, float w, float res, float scream_amt) noexcept {
    switch (type) {
        case FilterType::OtaTptSvf:
            ota_tpt_svf.SetCoeffSVF(w, scale(res, 1.0f, 0.0f));
            ota_tpt_svf.SetAsymmetry(g_asymmetry.load(std::memory_order_relaxed),
                                     g_drive.load(std::memory_order_relaxed));
            break;
        case FilterType::Ladder:
            ladder.Set(w, scale(res, 0.0f, 4.0f), 1.0f);
            break;
        case FilterType::Ladder8Pole:
            ladder_8pole.Set(w, scale(res, 0.0f, 1.884f));
            break;
        case FilterType::CytomicSallenKeyNaive:
            cytomic_sallen_key.Set(w, scale(res, 0.0f, 2.0f));
            break;
        case FilterType::CytomicSallenKeyHp:
            cytomic_sallen_key_hp.Set(w, w * TrackingHpRatio(scream_amt), scale(res, 0.0f, 2.6f));
            break;
        case FilterType::SallenKey:
            sallen_key.Set(w, scale(res, 0.0f, 2.0f));
            break;
        case FilterType::OtaSallenKey:
            ota_sallen_key.Set(w, scale(res, 0.0f, 2.0f));
            ota_sallen_key.SetAsymmetry(g_asymmetry.load(std::memory_order_relaxed),
                                        g_drive.load(std::memory_order_relaxed));
            break;
        case FilterType::Scream: {
            // scream=0 时高通在低通下方约 11 个八度, scream=1 时两者重合
            float const lp_freq = w * kFs / kPi;
            float const ratio = TrackingHpRatio(scream_amt);
            float const hp_freq = std::clamp(lp_freq * ratio, 5.0f, kFs * 0.9f);
            scream.Set(w, qwqdsp::convert::Freq2W(hp_freq, kFs * 2), res);
            break;
        }
        case FilterType::SallenKeyTrackingHp:
            sallen_key_tracking_hp.Set(w, w * TrackingHpRatio(scream_amt), scale(res, 0.0f, 2.6f));
            break;
        case FilterType::SallenKey4Pole:
            sallen_key_4pole.Set(w, scale(res, 1.0f, 0.0f));
            break;
        case FilterType::SallenKey4PoleTrackingHp:
            sallen_key_4pole_tracking_hp.Set(w, w * TrackingHpRatio(scream_amt), scale(res, 1.0f, -0.5f));
            break;
        default:
            break;
    }
}

static float SelectSallenKeyOutput(const auto& output, OutputMode mode) noexcept {
    if (mode == OutputMode::Bandpass) {
        return output.bp2;
    }
    if (mode == OutputMode::Highpass) {
        return output.hp2;
    }
    return output.lp2;
}

static float SelectSallenKey4PoleOutput(const qwqdsp_filter::detail::SallenKey4PoleOutput& output,
                                        OutputMode mode) noexcept {
    if (mode == OutputMode::Bandpass) {
        return output.bp4;
    }
    if (mode == OutputMode::Highpass) {
        return output.hp4;
    }
    return output.lp4;
}

static float tickFilter(FilterType type, OutputMode mode, float x) noexcept {
    mode = effectiveOutputMode(type, mode);

    switch (type) {
        case FilterType::OtaTptSvf: {
            auto const r = ota_tpt_svf.TickMultiMode(x);
            if (mode == OutputMode::Bandpass)
                return r[1];
            if (mode == OutputMode::Highpass)
                return r[0];
            return r[2];
        }
        case FilterType::Ladder: {
            auto const r = ladder.TickMultiMode(x, g_nonlinear);
            if (mode == OutputMode::Bandpass)
                return r.lp2 + r.lp4 - 2.0f * r.lp3;
            if (mode == OutputMode::Highpass)
                return r.hp - 4.0f * (r.lp1 + r.lp3) + r.lp4 + 6.0f * r.lp2;
            return r.lp4;
        }
        case FilterType::Ladder8Pole:
            return ladder_8pole.Tick(x, g_nonlinear).lp8;
        case FilterType::CytomicSallenKeyNaive:
            return SelectSallenKeyOutput(cytomic_sallen_key.Tick(x, g_nonlinear), mode);
        case FilterType::CytomicSallenKeyHp:
            return SelectSallenKeyOutput(cytomic_sallen_key_hp.Tick(x, g_nonlinear), mode);
        case FilterType::SallenKey:
            return SelectSallenKeyOutput(sallen_key.Tick(x, g_nonlinear), mode);
        case FilterType::OtaSallenKey:
            return SelectSallenKeyOutput(ota_sallen_key.Tick(x), mode);
        case FilterType::Scream:
            return scream.Tick(x);
        case FilterType::SallenKeyTrackingHp:
            return SelectSallenKeyOutput(sallen_key_tracking_hp.Tick(x, g_nonlinear), mode);
        case FilterType::SallenKey4Pole:
            return SelectSallenKey4PoleOutput(sallen_key_4pole.Tick(x, g_nonlinear), mode);
        case FilterType::SallenKey4PoleTrackingHp:
            return SelectSallenKey4PoleOutput(sallen_key_4pole_tracking_hp.Tick(x, g_nonlinear), mode);
        default:
            return 0.0f;
    }
}

static void audioInputCallback(void* _buffer, unsigned int frames) {
    struct T {
        float l;
        float r;
    };
    std::span buffer{reinterpret_cast<T*>(_buffer), frames};

    auto const type = filter_type.load(std::memory_order_relaxed);
    auto const mode = output_mode.load(std::memory_order_relaxed);
    auto const gain = output_gain.load(std::memory_order_relaxed);
    auto const osc_lvl = osc_level.load(std::memory_order_relaxed);
    auto const scream_lvl = scream_amount.load(std::memory_order_relaxed);

    // 2x 超采样: 振荡器与滤波器以 96kHz 运行
    saw.SetFreq(qwqdsp::convert::Pitch2Freq(pitch.load(std::memory_order_relaxed)), kFs * 2);
    {
        float const freq = qwqdsp::convert::Pitch2Freq(cutoff_pitch.load(std::memory_order_relaxed));
        float const safe_freq = std::clamp(freq, 10.0f, kFs * 2 * 0.45f);
        float const w = qwqdsp::convert::Freq2W(safe_freq, kFs * 2);
        updateFilterCoeff(type, w, resonance.load(std::memory_order_relaxed), scream_lvl);
    }

    static std::vector<float> up;
    static std::vector<float> down;
    up.resize(frames * 2);
    down.resize(frames);

    for (size_t i = 0; i < up.size(); ++i) {
        float const x = saw.Sawtooth() * osc_lvl;
        up[i] = tickFilter(type, mode, x);
        // up[i] = x;
    }

    // 多相下采样 2→1
    g_oversample.Downsample(up, down);

    for (size_t i = 0; i < down.size(); ++i) {
        buffer[i].l = down[i] * gain;
        buffer[i].r = down[i] * gain;
    }
}

static void setupKnob(Knob& knob, Rectangle bound, const char* title) {
    knob.set_bound(bound);
    knob.set_bg_color(kPanel);
    knob.set_fore_color(kText);
    knob.set_title(title);
}

template <size_t kCount>
static size_t DrawSelector(Rectangle first_row, size_t columns, const char* const (&names)[kCount], size_t selected,
                           auto is_enabled, auto on_select) {
    constexpr float kGap = 8.0f;
    constexpr int kFontSize = 16;
    constexpr Color kSelectedFill{232, 233, 235, 255};
    constexpr Color kSelectedText{18, 20, 23, 255};
    constexpr Color kBorder{75, 80, 85, 255};
    constexpr Color kHoveredBorder{190, 194, 198, 255};
    constexpr Color kDisabledText{110, 110, 110, 255};
    auto const mouse_pos = GetMousePosition();
    float const width = (first_row.width + kGap) / static_cast<float>(columns) - kGap;
    auto item_bounds = [&](size_t i) {
        return Rectangle{first_row.x + (width + kGap) * static_cast<float>(i % columns),
                         first_row.y + (first_row.height + kGap) * static_cast<float>(i / columns), width,
                         first_row.height};
    };

    if (IsMouseButtonPressed(MOUSE_BUTTON_LEFT)) {
        for (size_t i = 0; i < kCount; ++i) {
            if (is_enabled(i) && CheckCollisionPointRec(mouse_pos, item_bounds(i))) {
                selected = i;
                on_select(i);
                break;
            }
        }
    }
    for (size_t i = 0; i < kCount; ++i) {
        Rectangle const item = item_bounds(i);
        bool const enabled = is_enabled(i);
        bool const hovered = enabled && CheckCollisionPointRec(mouse_pos, item);
        bool const is_selected = i == selected;
        Color const border = is_selected ? kSelectedFill : (hovered ? kHoveredBorder : kBorder);
        Color const foreground = is_selected ? kSelectedText : (enabled ? kText : kDisabledText);
        if (is_selected) {
            DrawRectangleRec(item, kSelectedFill);
        }
        else {
            DrawRectangleLinesEx(item, 1.0f, border);
        }
        int const text_width = MeasureText(names[i], kFontSize);
        DrawText(names[i], static_cast<int>(item.x + (item.width - text_width) * 0.5f),
                 static_cast<int>(item.y + (item.height - kFontSize) * 0.5f), kFontSize, foreground);
    }
    return selected;
}

int main(void) {
    InitWindow(kWidth, kHeight, "nonlinear filter");

    InitAudioDevice();
    SetAudioStreamBufferSizeDefault(512);
    AudioStream stream = LoadAudioStream(48000, 32, 2);
    SetAudioStreamCallback(stream, audioInputCallback);
    PlayAudioStream(stream);

    // 初始化 2x 超采样器（半带 FIR 系数）
    g_oversample.Init(1);

    constexpr float kMargin = 24.0f;
    constexpr float kContentWidth = kWidth - 2.0f * kMargin;
    Rectangle bound{kMargin, 258.0f, kContentWidth / 8.0f, 76.0f};

    Knob pitch_knob;
    pitch_knob.on_value_change = [](float value) { pitch.store(value, std::memory_order_relaxed); };
    setupKnob(pitch_knob, bound, "pitch");
    pitch_knob.set_range(0.0f, 127.0f, 0.1f, pitch.load(std::memory_order_relaxed));

    bound.x += bound.width;
    Knob cutoff_knob;
    cutoff_knob.on_value_change = [](float value) { cutoff_pitch.store(value, std::memory_order_relaxed); };
    setupKnob(cutoff_knob, bound, "cutoff");
    cutoff_knob.set_range(0.0f, 127.0f, 0.1f, cutoff_pitch.load(std::memory_order_relaxed));

    bound.x += bound.width;
    Knob resonance_knob;
    resonance_knob.on_value_change = [](float value) { resonance.store(value, std::memory_order_relaxed); };
    setupKnob(resonance_knob, bound, "res");
    resonance_knob.set_range(0.0f, 1.1f, 0.01f, resonance.load(std::memory_order_relaxed));

    bound.x += bound.width;
    Knob scream_knob;
    scream_knob.on_value_change = [](float value) { scream_amount.store(value, std::memory_order_relaxed); };
    setupKnob(scream_knob, bound, "scream");
    scream_knob.set_range(0.0f, 1.0f, 0.001f, scream_amount.load(std::memory_order_relaxed));

    bound.x += bound.width;
    Knob output_knob;
    output_knob.on_value_change = [](float value) { output_gain.store(value, std::memory_order_relaxed); };
    setupKnob(output_knob, bound, "output");
    output_knob.set_range(0.0f, 1.0f, 0.001f, output_gain.load(std::memory_order_relaxed));

    bound.x += bound.width;
    Knob osc_level_knob;
    osc_level_knob.on_value_change = [](float value) { osc_level.store(value, std::memory_order_relaxed); };
    setupKnob(osc_level_knob, bound, "osc lvl");
    osc_level_knob.set_range(0.0f, 4.0f, 0.01f, osc_level.load(std::memory_order_relaxed));

    bound.x += bound.width;
    Knob drive_knob;
    drive_knob.on_value_change = [](float value) { g_drive.store(value, std::memory_order_relaxed); };
    setupKnob(drive_knob, bound, "drive");
    drive_knob.set_range(0.0f, 1.0f, 0.01f, g_drive.load(std::memory_order_relaxed));

    bound.x += bound.width;
    Knob asymmetry_knob;
    asymmetry_knob.on_value_change = [](float value) { g_asymmetry.store(value, std::memory_order_relaxed); };
    setupKnob(asymmetry_knob, bound, "asym");
    asymmetry_knob.set_range(-1.0f, 1.0f, 0.01f, g_asymmetry.load(std::memory_order_relaxed));

    constexpr Rectangle kFilterRow{kMargin, 52.0f, kContentWidth, 42.0f};
    constexpr Rectangle kModeRow{kMargin, 178.0f, 220.0f, 38.0f};
    constexpr Rectangle kNonlinearRow{kMargin + 244.0f, 178.0f, kContentWidth - 244.0f, 38.0f};

    SetTargetFPS(30);
    while (!WindowShouldClose()) {
        BeginDrawing();
        {
            ClearBackground(kBackground);

            auto const always_enabled = [](size_t) { return true; };
            auto const current_filter = static_cast<FilterType>(DrawSelector(
                kFilterRow, 6, kFilterNames, filter_type.load(std::memory_order_relaxed), always_enabled,
                [](size_t i) { filter_type.store(static_cast<FilterType>(i), std::memory_order_relaxed); }));

            DrawText("Filter topology", kMargin, 22, 20, kText);
            DrawText("Output mode", kModeRow.x, 154, 16, kMutedText);
            DrawText("Nonlinearity", kNonlinearRow.x, 154, 16, kMutedText);

            pitch_knob.display();
            cutoff_knob.display();
            resonance_knob.display();
            scream_knob.SetEnable(UsesScream(current_filter));
            scream_knob.display();
            output_knob.display();
            osc_level_knob.display();
            drive_knob.SetEnable(UsesOtaDrive(current_filter));
            drive_knob.display();
            asymmetry_knob.display();

            auto const mode_selector_enabled = HasOutputModes(current_filter);
            auto const current_mode = effectiveOutputMode(current_filter, output_mode.load(std::memory_order_relaxed));
            DrawSelector(
                kModeRow, NumOutputModes, kOutputModeNames,
                static_cast<size_t>(mode_selector_enabled ? current_mode : NumOutputModes),
                [current_filter, mode_selector_enabled](size_t i) {
                    return mode_selector_enabled && isOutputModeAvailable(current_filter, static_cast<OutputMode>(i));
                },
                [](size_t i) { output_mode.store(static_cast<OutputMode>(i), std::memory_order_relaxed); });

            auto const nonlinear_selector_enabled = UsesWaveshaper(current_filter);
            DrawSelector(
                kNonlinearRow, static_cast<size_t>(NonlinearType::NumTypes), kNonlinearTypeNames,
                nonlinear_selector_enabled ? static_cast<size_t>(g_nonlinear_type.load(std::memory_order_relaxed))
                                           : static_cast<size_t>(NonlinearType::NumTypes),
                [nonlinear_selector_enabled](size_t) { return nonlinear_selector_enabled; },
                [](size_t i) { g_nonlinear_type.store(static_cast<NonlinearType>(i), std::memory_order_relaxed); });

            DrawText("Right-click a knob to reset", kMargin, 360, 13, kMutedText);
        }
        EndDrawing();
    }

    UnloadAudioStream(stream);
    CloseAudioDevice();
    CloseWindow();
}
