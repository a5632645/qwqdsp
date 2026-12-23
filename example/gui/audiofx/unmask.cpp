#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <format>
#include <functional>
#include <iostream>
#include <memory>
#include <string>

#include "miniaudio.h"
#include "raylib.h"
#include "slider.hpp"

#include "unmask_dsp.hpp"

namespace unmask_demo {

static constexpr int kWindowWidth = 840;
static constexpr int kWindowHeight = 440;
static constexpr float kSampleRate = 48000.0f;

static constexpr Color kBackground{18, 20, 23, 255};
static constexpr Color kPanelColor{22, 24, 27, 255};
static constexpr Color kPanelLine{38, 41, 46, 255};
static constexpr Color kTextColor{232, 233, 235, 255};
static constexpr Color kDimColor{126, 132, 139, 255};
static constexpr Color kFaintColor{80, 85, 92, 255};
static constexpr Color kAccent{225, 172, 74, 255};
static constexpr Color kMeterColor{76, 201, 151, 255};

static std::unique_ptr<Engine> g_engine;
static std::array<std::atomic<float>, kCount> g_settings;
static std::atomic<bool> g_delta{false};
static std::atomic<bool> g_bypass{false};
static std::atomic<bool> g_auto{true};
static std::atomic<float> g_input_peak{0.0f};
static std::atomic<float> g_output_peak{0.0f};

static void LoadDefaultSettings() {
    for (int i = 0; i < kCount; ++i) {
        g_settings[i].store(kDefault[i], std::memory_order_relaxed);
    }
    g_delta.store(kDefault[kDelta] != 0, std::memory_order_relaxed);
    g_bypass.store(kDefault[kBypass] != 0, std::memory_order_relaxed);
    g_auto.store(kDefault[kAuto] != 0, std::memory_order_relaxed);
}

static Settings SnapshotSettings() {
    Settings s;
    for (int i = 0; i < kCount; ++i) {
        s[i] = g_settings[i].load(std::memory_order_relaxed);
    }
    s[kDelta] = g_delta.load(std::memory_order_relaxed) ? 1.0f : 0.0f;
    s[kBypass] = g_bypass.load(std::memory_order_relaxed) ? 1.0f : 0.0f;
    s[kAuto] = g_auto.load(std::memory_order_relaxed) ? 1.0f : 0.0f;
    return s;
}

static void SetupKnob(Knob& knob, Rectangle bound, const char* title, float min, float max, float step, float value,
                      int sensitivity, std::function<std::string(float)> format, std::function<void(float)> on_change) {
    knob.set_bound(bound)
        .set_title(title)
        .set_range(min, max, step, value)
        .set_value(value)
        .set_sensitivity(sensitivity)
        .set_name_font_size(11)
        .set_number_font_size(10)
        .set_fore_color(kTextColor)
        .set_bg_color(Color{24, 26, 29, 255});
    knob.value_to_text_function = std::move(format);
    knob.on_value_change = std::move(on_change);
    knob.on_value_change(knob.get_value());
}

static void DrawToggle(Rectangle bound, const char* label, bool active) {
    DrawRectangleRec(bound, active ? kAccent : Color{24, 26, 29, 255});
    DrawRectangleLinesEx(bound, 1.0f, active ? kAccent : Color{60, 64, 70, 255});
    int const label_width = MeasureText(label, 12);
    Color const foreground = active ? Color{20, 22, 26, 255} : kDimColor;
    DrawText(label, static_cast<int>(bound.x + (bound.width - static_cast<float>(label_width)) * 0.5f),
             static_cast<int>(bound.y + (bound.height - 12.0f) * 0.5f), 12, foreground);
}

static bool HandleToggleClick(Rectangle bound, std::atomic<bool>& state) {
    if (IsMouseButtonPressed(MOUSE_LEFT_BUTTON) && CheckCollisionPointRec(GetMousePosition(), bound)) {
        bool const next = !state.load(std::memory_order_relaxed);
        state.store(next, std::memory_order_relaxed);
        return next;
    }
    return state.load(std::memory_order_relaxed);
}

static void DrawDisabledKnob(Rectangle bound, const char* title) {
    int const title_width = MeasureText(title, 11);
    DrawText(title, static_cast<int>(bound.x + (bound.width - static_cast<float>(title_width)) * 0.5f),
             static_cast<int>(bound.y), 11, kFaintColor);
    Rectangle const slider{bound.x, bound.y + 11.0f, bound.width, bound.height - 21.0f};
    float const cx = slider.x + slider.width * 0.5f;
    float const cy = slider.y + slider.height * 0.5f;
    float const radius = std::min(slider.width, slider.height) * 0.5f;
    DrawCircle(cx, cy, radius, Color{22, 24, 27, 255});
    DrawCircleLines(static_cast<int>(cx), static_cast<int>(cy), radius, kFaintColor);
    constexpr char kLabel[] = "AUTO";
    int const label_width = MeasureText(kLabel, 10);
    DrawText(kLabel, static_cast<int>(bound.x + (bound.width - static_cast<float>(label_width)) * 0.5f),
             static_cast<int>(bound.y + bound.height - 10.0f), 10, kFaintColor);
}

static float AmplitudeToNorm(float amplitude) noexcept {
    float const db = 20.0f * std::log10(std::max(amplitude, 1.0e-6f));
    return std::clamp((db + 60.0f) / 60.0f, 0.0f, 1.0f);
}

static void DrawVerticalMeter(float x, float y, float width, float height, float amplitude, const char* label) {
    DrawRectangle(static_cast<int>(x), static_cast<int>(y), static_cast<int>(width), static_cast<int>(height),
                  Color{25, 25, 30, 255});
    DrawRectangleLines(static_cast<int>(x), static_cast<int>(y), static_cast<int>(width), static_cast<int>(height),
                       Color{60, 60, 70, 255});
    float const norm = AmplitudeToNorm(amplitude);
    if (norm > 0.0f) {
        int const fill_height = static_cast<int>(norm * (height - 2.0f));
        DrawRectangle(static_cast<int>(x) + 1, static_cast<int>(y + height - 1.0f) - fill_height,
                      static_cast<int>(width) - 2, fill_height, kMeterColor);
    }
    int const label_width = MeasureText(label, 10);
    DrawText(label, static_cast<int>(x + (width - static_cast<float>(label_width)) * 0.5f),
             static_cast<int>(y + height + 6.0f), 10, kDimColor);
}

} // namespace unmask_demo

extern "C" void MaCallback(ma_device* pDevice, void* pOutput, const void* pInput, ma_uint32 frameCount) {
    (void)pDevice;

    auto* output = static_cast<float*>(pOutput);
    auto const* input = static_cast<const float*>(pInput);
    if (output == nullptr) {
        return;
    }
    if (input == nullptr || !unmask_demo::g_engine) {
        std::fill_n(output, static_cast<size_t>(frameCount) * 2, 0.0f);
        return;
    }

    using namespace unmask_demo;

    Settings const settings = SnapshotSettings();
    Engine& engine = *g_engine;
    float input_peak = 0.0f;
    float output_peak = 0.0f;
    for (ma_uint32 i = 0; i < frameCount; ++i) {
        float const left = input[2 * i];
        float const right = input[2 * i + 1];
        input_peak = std::max({input_peak, std::abs(left), std::abs(right)});
        Stereo const y = engine.Process(Stereo{left, right}, settings);
        output[2 * i] = y[0];
        output[2 * i + 1] = y[1];
        output_peak = std::max({output_peak, std::abs(y[0]), std::abs(y[1])});
    }
    g_input_peak.store(input_peak, std::memory_order_relaxed);
    g_output_peak.store(output_peak, std::memory_order_relaxed);
}

int main() {
    using namespace unmask_demo;

    LoadDefaultSettings();

    Knob amount_knob;
    Knob cut_knob;
    Knob lift_knob;
    Knob temporal_knob;
    Knob floor_knob;
    Knob release_knob;
    Knob mix_knob;
    Knob time_amount_knob;

    SetupKnob(amount_knob, Rectangle{20.0f, 84.0f, 104.0f, 132.0f}, kRanges[kAmount].name, kRanges[kAmount].min,
              kRanges[kAmount].max, 1.0f, kRanges[kAmount].initial, 2,
              [](float v) { return std::format("{:.0f} %", v); },
              [](float v) { g_settings[kAmount].store(v, std::memory_order_relaxed); });
    SetupKnob(cut_knob, Rectangle{136.0f, 84.0f, 104.0f, 132.0f}, kRanges[kCut].name, kRanges[kCut].min,
              kRanges[kCut].max, 0.1f, kRanges[kCut].initial, 2,
              [](float v) { return std::format("{:.1f} dB", v); },
              [](float v) { g_settings[kCut].store(v, std::memory_order_relaxed); });
    SetupKnob(lift_knob, Rectangle{252.0f, 84.0f, 104.0f, 132.0f}, kRanges[kLift].name, kRanges[kLift].min,
              kRanges[kLift].max, 0.1f, kRanges[kLift].initial, 2,
              [](float v) { return std::format("{:.1f} dB", v); },
              [](float v) { g_settings[kLift].store(v, std::memory_order_relaxed); });
    SetupKnob(temporal_knob, Rectangle{368.0f, 84.0f, 104.0f, 132.0f}, kRanges[kTemporal].name, kRanges[kTemporal].min,
              kRanges[kTemporal].max, 0.1f, kRanges[kTemporal].initial, 2,
              [](float v) { return std::format("{:.1f} dB", v); },
              [](float v) { g_settings[kTemporal].store(v, std::memory_order_relaxed); });
    SetupKnob(floor_knob, Rectangle{20.0f, 236.0f, 104.0f, 132.0f}, kRanges[kFloor].name, kRanges[kFloor].min,
              kRanges[kFloor].max, 1.0f, kRanges[kFloor].initial, 2,
              [](float v) { return std::format("{:.0f} dBFS", v); },
              [](float v) { g_settings[kFloor].store(v, std::memory_order_relaxed); });
    SetupKnob(release_knob, Rectangle{136.0f, 236.0f, 104.0f, 132.0f}, kRanges[kRelease].name, kRanges[kRelease].min,
              kRanges[kRelease].max, 1.0f, kRanges[kRelease].initial, 2,
              [](float v) { return std::format("{:.0f} ms", v); },
              [](float v) { g_settings[kRelease].store(v, std::memory_order_relaxed); });
    SetupKnob(mix_knob, Rectangle{252.0f, 236.0f, 104.0f, 132.0f}, kRanges[kMix].name, kRanges[kMix].min,
              kRanges[kMix].max, 1.0f, kRanges[kMix].initial, 2,
              [](float v) { return std::format("{:.0f} %", v); },
              [](float v) { g_settings[kMix].store(v, std::memory_order_relaxed); });
    SetupKnob(time_amount_knob, Rectangle{368.0f, 236.0f, 104.0f, 132.0f}, kRanges[kTimeAmount].name,
              kRanges[kTimeAmount].min, kRanges[kTimeAmount].max, 1.0f, kRanges[kTimeAmount].initial, 2,
              [](float v) { return std::format("{:.0f} %", v); },
              [](float v) { g_settings[kTimeAmount].store(v, std::memory_order_relaxed); });

    try {
        g_engine = std::make_unique<Engine>(kSampleRate);
    }
    catch (std::exception const& e) {
        std::cerr << "failed to initialize Unmask: " << e.what() << '\n';
        return 1;
    }

    // Input: default microphone, stereo. Output: default speaker, stereo.
    ma_device_config config = ma_device_config_init(ma_device_type_duplex);
    config.capture.format = ma_format_f32;
    config.capture.channels = 2;
    config.playback.format = ma_format_f32;
    config.playback.channels = 2;
    config.sampleRate = static_cast<ma_uint32>(kSampleRate);
    config.dataCallback = MaCallback;
    config.pUserData = nullptr;
    config.periodSizeInMilliseconds = 10;

    ma_device device{};
    ma_result const result = ma_device_init(nullptr, &config, &device);
    bool audio_running = result == MA_SUCCESS;
    if (audio_running && ma_device_start(&device) != MA_SUCCESS) {
        audio_running = false;
    }
    if (!audio_running) {
        std::cout << "miniaudio: device start failed (" << static_cast<int>(result) << ")\n";
    }

    SetConfigFlags(FLAG_MSAA_4X_HINT);
    InitWindow(kWindowWidth, kWindowHeight, "Unmask — Mic to Speaker");
    SetTargetFPS(60);

    float display_input = 0.0f;
    float display_output = 0.0f;
    float const latency_ms = 1000.0f * g_engine->Latency() / kSampleRate;

    while (!WindowShouldClose()) {
        bool const auto_enabled = HandleToggleClick(Rectangle{492.0f, 84.0f, 96.0f, 32.0f}, g_auto);
        bool const delta_enabled = HandleToggleClick(Rectangle{600.0f, 84.0f, 96.0f, 32.0f}, g_delta);
        bool const bypass_enabled = HandleToggleClick(Rectangle{708.0f, 84.0f, 96.0f, 32.0f}, g_bypass);
        (void)delta_enabled;
        (void)bypass_enabled;

        constexpr float kDecay = 0.88f;
        display_input = std::max(g_input_peak.load(std::memory_order_relaxed), display_input * kDecay);
        display_output = std::max(g_output_peak.load(std::memory_order_relaxed), display_output * kDecay);

        BeginDrawing();
        ClearBackground(kBackground);

        // Header
        DrawRectangle(0, 0, kWindowWidth, 60, Color{24, 26, 29, 255});
        DrawRectangle(0, 59, kWindowWidth, 1, Color{48, 52, 57, 255});
        DrawText("UNMASK", 20, 12, 24, kTextColor);
        DrawText("DECOMPOSED SPECTRAL PEAK MASKING — MAIN MIC TO MAIN SPEAKER", 20, 40, 10, kDimColor);

        // Left parameter panel
        DrawRectangle(10, 72, 476, 304, kPanelColor);
        DrawRectangleLinesEx(Rectangle{10.0f, 72.0f, 476.0f, 304.0f}, 1.0f, kPanelLine);
        cut_knob.SetEnable(!auto_enabled);
        lift_knob.SetEnable(!auto_enabled);
        temporal_knob.SetEnable(!auto_enabled);
        amount_knob.display();
        if (auto_enabled) {
            DrawDisabledKnob(Rectangle{136.0f, 84.0f, 104.0f, 132.0f}, kRanges[kCut].name);
            DrawDisabledKnob(Rectangle{252.0f, 84.0f, 104.0f, 132.0f}, kRanges[kLift].name);
            DrawDisabledKnob(Rectangle{368.0f, 84.0f, 104.0f, 132.0f}, kRanges[kTemporal].name);
        }
        else {
            cut_knob.display();
            lift_knob.display();
            temporal_knob.display();
        }
        floor_knob.display();
        release_knob.display();
        mix_knob.display();
        time_amount_knob.display();

        // Right control panel
        DrawRectangle(492, 72, 338, 304, kPanelColor);
        DrawRectangleLinesEx(Rectangle{492.0f, 72.0f, 338.0f, 304.0f}, 1.0f, kPanelLine);
        DrawToggle(Rectangle{492.0f, 84.0f, 96.0f, 32.0f}, "AUTO", auto_enabled);
        DrawToggle(Rectangle{600.0f, 84.0f, 96.0f, 32.0f}, "DELTA", delta_enabled);
        DrawToggle(Rectangle{708.0f, 84.0f, 96.0f, 32.0f}, "BYPASS", bypass_enabled);

        DrawText("MASTER", 508, 132, 9, kDimColor);
        DrawVerticalMeter(508.0f, 148.0f, 24.0f, 190.0f, display_input, "IN");
        DrawVerticalMeter(544.0f, 148.0f, 24.0f, 190.0f, display_output, "OUT");

        DrawText("MODE", 604, 132, 9, kDimColor);
        if (auto_enabled) {
            DrawText("AUTO", 604, 148, 14, kAccent);
            DrawText("Amount drives spectral cut/lift.", 604, 170, 10, kDimColor);
            DrawText("Temporal Amount scales", 604, 190, 10, kDimColor);
            DrawText("time-domain lift and cut.", 604, 204, 10, kDimColor);
            DrawText("Amount above 100%", 604, 224, 10, kDimColor);
            DrawText("scales dB targets.", 604, 238, 10, kDimColor);
            DrawText("Manual knobs locked in Auto.", 604, 258, 10, kDimColor);
        }
        else {
            DrawText("MANUAL", 604, 148, 14, kTextColor);
            DrawText("Cut, lift and temporal lift", 604, 170, 10, kDimColor);
            DrawText("apply at their set values.", 604, 184, 10, kDimColor);
            DrawText("Temporal Amount applies too.", 604, 204, 10, kDimColor);
            DrawText("Amount is capped at 100%.", 604, 224, 10, kDimColor);
        }
        DrawText(std::format("Latency {:.1f} ms", latency_ms).c_str(), 604, 282, 10, kDimColor);
        if (!audio_running) {
            DrawText("AUDIO DEVICE FAILED", 604, 302, 10, Color{230, 90, 80, 255});
        }

        DrawText("drag knob: adjust   shift/alt: fine   right click: reset", 20, kWindowHeight - 22, 10, kFaintColor);

        EndDrawing();
    }

    if (audio_running) {
        ma_device_stop(&device);
    }
    if (result == MA_SUCCESS) {
        ma_device_uninit(&device);
    }
    g_engine.reset();
    CloseWindow();
    return 0;
}
