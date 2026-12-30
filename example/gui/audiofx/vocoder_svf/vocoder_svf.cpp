// Real-time all-Bell channel vocoder demo (24 bands, selectable order).
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <format>
#include <iostream>
#include <string>

#include "miniaudio.h"
#include "raylib.h"
#include "slider.hpp"

#include "vocoder_svf_dsp.hpp"
#include "vocoder_svf_limiter.hpp"

namespace vocoder_svf {

using detail::kNumBands;
using detail::kSampleRate;

static constexpr int kWindowWidth = 1000;
static constexpr int kWindowHeight = 336;
static constexpr const char* kWindowTitle = "SVF Vocoder — All Bell";

static constexpr Color kBackground{18, 20, 23, 255};
static constexpr Color kPanel{20, 22, 26, 255};
static constexpr Color kPanelLine{45, 48, 52, 255};
static constexpr Color kText{232, 233, 235, 255};
static constexpr Color kMuted{126, 132, 139, 255};
static constexpr Color kAccent{76, 201, 151, 255};
static constexpr Color kInputWave{92, 132, 178, 255};
static constexpr Color kBar{92, 132, 178, 150};

} // namespace vocoder_svf

static vocoder_svf::detail::Vocoder g_vocoder;
static vocoder_svf::detail::Limiter g_limiter;
static std::atomic<int> g_order_index{vocoder_svf::detail::kDefaultOrderIndex};
static std::atomic<float> g_manual_f0{vocoder_svf::detail::kDefaultCarrierHz};
static std::atomic<float> g_volume_db{24.0f};
static std::atomic<float> g_env_time_ms{vocoder_svf::detail::kLongEnvDefaultMs};
static std::atomic<float> g_bw_comp{vocoder_svf::detail::kDefaultBwComp};
static std::atomic<float> g_peak{0.0f};
static std::atomic<float> g_carrier_f0{vocoder_svf::detail::kDefaultCarrierHz};
static std::atomic<bool> g_lr{false};
static std::atomic<float> g_right_peak{0.0f};
static std::atomic<float> g_input_peak{0.0f};
static std::atomic<float> g_output_peak{0.0f};
static std::array<std::atomic<float>, vocoder_svf::kNumBands> g_target_db{};

extern "C" void MaCallback(ma_device* device, void* output_buffer, const void* input_buffer,
                           ma_uint32 frame_count) {
    auto const channels = device->capture.channels;
    auto* output = static_cast<float*>(output_buffer);
    auto const* input = static_cast<const float*>(input_buffer);
    if (output == nullptr) {
        return;
    }
    if (input == nullptr) {
        std::fill_n(output, frame_count, 0.0f);
        return;
    }

    bool const lr = channels >= 2 && g_lr.load(std::memory_order_relaxed);
    vocoder_svf::detail::EngineStatus status{};
    g_vocoder.Process(input, output, frame_count, g_order_index.load(std::memory_order_relaxed),
                      g_manual_f0.load(std::memory_order_relaxed),
                      g_env_time_ms.load(std::memory_order_relaxed), &status, channels, lr,
                      g_bw_comp.load(std::memory_order_relaxed));

    g_limiter.Process(output, static_cast<int>(frame_count),
                      g_volume_db.load(std::memory_order_relaxed));

    float input_peak = 0.0f;
    float right_peak = 0.0f;
    float output_peak = 0.0f;
    for (ma_uint32 i = 0; i < frame_count; ++i) {
        float const left = input[i * channels];
        float const right = channels >= 2 ? input[i * channels + 1] : left;
        input_peak = std::max(input_peak, std::abs(lr ? left : 0.5f * (left + right)));
        right_peak = std::max(right_peak, std::abs(right));
        output[i] = std::clamp(output[i], -1.0f, 1.0f);
        output_peak = std::max(output_peak, std::abs(output[i]));
    }
    for (int band = 0; band < vocoder_svf::kNumBands; ++band) {
        g_target_db[static_cast<std::size_t>(band)].store(status.target_db[static_cast<std::size_t>(band)],
                                                          std::memory_order_relaxed);
    }
    g_peak.store(status.peak, std::memory_order_relaxed);
    g_carrier_f0.store(status.carrier_f0, std::memory_order_relaxed);
    g_right_peak.store(right_peak, std::memory_order_relaxed);
    g_input_peak.store(std::max(input_peak, g_input_peak.load(std::memory_order_relaxed) * 0.9f),
                       std::memory_order_relaxed);
    g_output_peak.store(std::max(output_peak, g_output_peak.load(std::memory_order_relaxed) * 0.9f),
                        std::memory_order_relaxed);
}

namespace vocoder_svf {

static void DrawMeter(int x, int y, int width, float value, char const* label, Color color) {
    float const normalized = std::clamp(value, 0.0f, 1.0f);
    int const bar_width = width - 30;
    int const fill_width = static_cast<int>(static_cast<float>(bar_width) * normalized);
    DrawText(label, x, y - 2, 10, kMuted);
    DrawRectangle(x + 30, y, bar_width, 7, Color{45, 48, 52, 255});
    DrawRectangle(x + 30, y, fill_width, 7, color);
}

static bool DrawControls(bool stereo) {
    ClearBackground(kBackground);
    DrawText("SVF VOCODER  /  24 BELLS", 28, 6, 12, kMuted);

    Rectangle const toggle{556, 104, 156, 34};
    bool lr = g_lr.load(std::memory_order_relaxed);
    bool const hover = stereo && CheckCollisionPointRec(GetMousePosition(), toggle);
    if (hover && IsMouseButtonPressed(MOUSE_BUTTON_LEFT)) {
        lr = !lr;
        g_lr.store(lr, std::memory_order_relaxed);
    }
    DrawRectangleRounded(toggle, 0.3f, 6, lr ? kAccent : kPanelLine);
    if (hover) DrawRectangleLinesEx(toggle, 1.0f, kAccent);
    DrawText(lr ? "LR VOCODING   ON" : "LR VOCODING   OFF", 568, 115, 12,
             !stereo ? kMuted : lr ? kBackground : kText);
    DrawText(!stereo ? "LR requires stereo input" : lr ? "L: modulator    R: carrier" : "Mono mic + internal carrier",
             556, 144, 11, kMuted);

    int const order = detail::kOrders[static_cast<std::size_t>(
        std::clamp(g_order_index.load(std::memory_order_relaxed), 0, 3))];
    DrawText(TextFormat("N = %d", order), 556, 36, 13, kText);
    if (lr) {
        DrawText("External carrier (R)", 556, 58, 13, kText);
    } else {
        DrawText(TextFormat("Carrier F0  %6.1f Hz", g_carrier_f0.load(std::memory_order_relaxed)), 556, 58, 13, kText);
    }
    float const peak = g_peak.load(std::memory_order_relaxed);
    if (peak > 1e-9f) {
        DrawText(TextFormat("Envelope peak %.1f dB", 20.0f * std::log10(peak)), 556, 80, 11, kMuted);
    }
    else {
        DrawText("Envelope peak     -- dB", 556, 80, 11, kMuted);
    }

    DrawMeter(780, 42, 150, g_input_peak.load(std::memory_order_relaxed), lr ? "L" : "IN", kInputWave);
    if (lr) DrawMeter(780, 62, 150, g_right_peak.load(std::memory_order_relaxed), "R", kBar);
    DrawMeter(780, 82, 150, g_output_peak.load(std::memory_order_relaxed), "OUT", kAccent);
    g_input_peak.store(g_input_peak.load(std::memory_order_relaxed) * 0.96f, std::memory_order_relaxed);
    g_output_peak.store(g_output_peak.load(std::memory_order_relaxed) * 0.96f, std::memory_order_relaxed);
    return lr;

}

static void DrawBands(std::array<float, kNumBands> const& target_db) {
    int const px = 24;
    int const py = 168;
    int const pw = 952;
    int const ph = 152;
    DrawRectangle(px, py, pw, ph, kPanel);
    DrawRectangleLinesEx(Rectangle{static_cast<float>(px), static_cast<float>(py), static_cast<float>(pw),
                                   static_cast<float>(ph)},
                         1.0f, kPanelLine);
    DrawText("24 ERB-spaced bands (dB rel peak)", px + 8, py + 6, 11, kMuted);

    int const plot_x = 74;
    int const plot_y = 200;
    int const plot_w = 878;
    int const plot_h = 94;
    constexpr float kMinDb = detail::kFloorDb - 6.0f;
    constexpr float kMaxDb = 6.0f;

    auto db_to_y = [&](float db) {
        float const t = (db - kMinDb) / (kMaxDb - kMinDb);
        return static_cast<float>(plot_y) + (1.0f - t) * static_cast<float>(plot_h);
    };
    auto freq_to_x = [&](float f) {
        float const t = static_cast<float>(detail::design::ErbPosition(f));
        return static_cast<float>(plot_x) + t * static_cast<float>(plot_w);
    };

    DrawRectangle(plot_x, plot_y, plot_w, plot_h, Color{16, 18, 21, 255});
    for (float db = 0.0f; db >= detail::kFloorDb; db -= 12.0f) {
        float const y = db_to_y(db);
        DrawLine(plot_x, static_cast<int>(y), plot_x + plot_w, static_cast<int>(y), Color{38, 42, 47, 255});
        DrawText(TextFormat("%.0f", db), 30, static_cast<int>(y) - 6, 10, kMuted);
    }
    for (float f : {detail::design::kLowHz, 100.0f, 200.0f, 400.0f, 700.0f, 1000.0f,
                    2000.0f, 4000.0f, 8000.0f, detail::design::kHighHz}) {
        int const x = static_cast<int>(freq_to_x(f));
        DrawLine(x, plot_y, x, plot_y + plot_h, Color{32, 35, 40, 255});
        char const* label = f >= 1000.0f ? TextFormat("%.0fk", f / 1000.0f) : TextFormat("%.0f", f);
        DrawText(label, x - 10, plot_y + plot_h + 6, 10, kMuted);
    }

    auto const& edges = g_vocoder.Edges();
    float const floor_y = db_to_y(detail::kFloorDb);
    for (int band = 0; band < kNumBands; ++band) {
        float const x0 = freq_to_x(edges[static_cast<std::size_t>(band)]);
        float const x1 = freq_to_x(edges[static_cast<std::size_t>(band + 1)]);
        float const level = std::clamp(target_db[static_cast<std::size_t>(band)], detail::kFloorDb, 0.0f);
        float const y1 = db_to_y(level);
        float const height = floor_y - y1;
        if (height > 0.5f) {
            DrawRectangle(static_cast<int>(x0) + 1, static_cast<int>(y1), std::max(1, static_cast<int>(x1 - x0) - 2),
                          static_cast<int>(height), kBar);
        }
    }
}

} // namespace vocoder_svf

int main() {
    using namespace vocoder_svf;

    SetConfigFlags(FLAG_MSAA_4X_HINT);
    InitWindow(kWindowWidth, kWindowHeight, kWindowTitle);
    SetTargetFPS(60);

    g_vocoder.Init(kSampleRate);
    g_limiter.Init(kSampleRate);
    g_limiter.SetThresholdDb(-0.5f);
    g_limiter.SetReleaseSeconds(0.01f);
    for (auto& value : g_target_db) {
        value.store(0.0f, std::memory_order_relaxed);
    }

    Knob order_knob;
    order_knob.set_bound(28, 22, 96, 136)
        .set_title("Order")
        .set_range(0.0f, 3.0f, 1.0f, 0.0f)
        .set_value(0.0f)
        .set_name_font_size(12)
        .set_number_font_size(13)
        .set_fore_color(kText)
        .set_bg_color(Color{24, 26, 29, 255});
    order_knob.value_to_text_function = [](float value) {
        int const index = static_cast<int>(std::lround(value));
        return std::format("N {}", detail::kOrders[static_cast<std::size_t>(std::clamp(index, 0, 3))]);
    };
    order_knob.on_value_change = [](float value) {
        g_order_index.store(static_cast<int>(std::lround(value)), std::memory_order_relaxed);
    };
    g_order_index.store(static_cast<int>(std::lround(order_knob.get_value())), std::memory_order_relaxed);

    Knob f0_knob;
    f0_knob.set_bound(140, 22, 96, 136)
        .set_title("Carrier F0")
        .set_range(detail::kMinCarrierHz, detail::kMaxCarrierHz, 1.0f, detail::kDefaultCarrierHz)
        .set_value(detail::kDefaultCarrierHz)
        .set_sensitivity(1)
        .set_name_font_size(12)
        .set_number_font_size(13)
        .set_fore_color(kText)
        .set_bg_color(Color{24, 26, 29, 255});
    f0_knob.value_to_text_function = [](float value) { return std::format("{:.0f} Hz", value); };
    f0_knob.on_value_change = [](float value) { g_manual_f0.store(value, std::memory_order_relaxed); };
    g_manual_f0.store(f0_knob.get_value(), std::memory_order_relaxed);

    Knob volume_knob;
    volume_knob.set_bound(252, 22, 96, 136)
        .set_title("Volume")
        .set_range(0.0f, 40.0f, 1.0f, 20.0f)
        .set_value(20.0f)
        .set_sensitivity(2)
        .set_name_font_size(12)
        .set_number_font_size(13)
        .set_fore_color(kText)
        .set_bg_color(Color{24, 26, 29, 255});
    volume_knob.value_to_text_function = [](float value) { return std::format("{:.0f} dB", value); };
    volume_knob.on_value_change = [](float value) { g_volume_db.store(value, std::memory_order_relaxed); };
    g_volume_db.store(volume_knob.get_value(), std::memory_order_relaxed);

    Knob bw_knob;
    bw_knob.set_bound(464, 22, 86, 136)
        .set_title("BW Comp")
        .set_range(0.0f, 100.0f, 1.0f, detail::kDefaultBwComp * 100.0f)
        .set_value(detail::kDefaultBwComp * 100.0f)
        .set_sensitivity(1)
        .set_name_font_size(12)
        .set_number_font_size(13)
        .set_fore_color(kText)
        .set_bg_color(Color{24, 26, 29, 255});
    bw_knob.value_to_text_function = [](float value) { return std::format("{:.0f}%", value); };
    bw_knob.on_value_change = [](float value) { g_bw_comp.store(value * 0.01f, std::memory_order_relaxed); };

    Knob env_knob;
    env_knob.set_bound(364, 22, 96, 136)
        .set_title("Env Time")
        .set_range(detail::kLongEnvMinMs, detail::kLongEnvMaxMs, 1.0f, detail::kLongEnvDefaultMs)
        .set_value(detail::kLongEnvDefaultMs)
        .set_sensitivity(1)
        .set_name_font_size(12)
        .set_number_font_size(13)
        .set_fore_color(kText)
        .set_bg_color(Color{24, 26, 29, 255});
    env_knob.value_to_text_function = [](float value) { return std::format("{:.0f} ms", value); };
    env_knob.on_value_change = [](float value) { g_env_time_ms.store(value, std::memory_order_relaxed); };
    g_env_time_ms.store(env_knob.get_value(), std::memory_order_relaxed);

    ma_device_config config = ma_device_config_init(ma_device_type_duplex);
    config.capture.format = ma_format_f32;
    config.capture.channels = 0; // Preserve the native input channel count.
    config.playback.format = ma_format_f32;
    config.playback.channels = 1;
    config.sampleRate = static_cast<ma_uint32>(kSampleRate);
    config.dataCallback = MaCallback;
    config.pUserData = nullptr;
    config.periodSizeInMilliseconds = 10;

    ma_device device{};
    ma_result const init_result = ma_device_init(nullptr, &config, &device);
    bool audio_running = init_result == MA_SUCCESS;
    if (audio_running && ma_device_start(&device) != MA_SUCCESS) {
        audio_running = false;
    }
    if (!audio_running) {
        std::cout << std::format("miniaudio: 设备启动失败 ({})\n", static_cast<int>(init_result));
    }

    while (!WindowShouldClose()) {
        std::array<float, kNumBands> target_db{};
        for (int band = 0; band < kNumBands; ++band) {
            target_db[static_cast<std::size_t>(band)] = g_target_db[static_cast<std::size_t>(band)].load(
                std::memory_order_relaxed);
        }
        BeginDrawing();
        bool const lr = DrawControls(audio_running && device.capture.channels >= 2);
        DrawBands(target_db);
        order_knob.display();
        f0_knob.SetEnable(!lr);
        f0_knob.display();
        if (lr) {
            DrawText("Carrier", 160, 44, 13, kMuted);
            DrawText("R", 174, 70, 26, kAccent);
            DrawText("External", 158, 112, 12, kMuted);
        }
        volume_knob.display();
        env_knob.display();
        bw_knob.display();
        EndDrawing();
    }

    if (init_result == MA_SUCCESS) {
        ma_device_stop(&device);
        ma_device_uninit(&device);
    }
    CloseWindow();
    return 0;
}
