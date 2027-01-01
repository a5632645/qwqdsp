#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <format>
#include <memory>
#include <numbers>
#include <span>

#include <qwqdsp/spectral/dct.hpp>
#include <qwqdsp/window/blackman_harris_3term.hpp>
#include <qwqdsp/window/helper.hpp>

#include "gui_test.hpp"
#include "miniaudio.h"
#include "raylib.h"

static constexpr bool kGuiTest = false;
static constexpr char const* kShotPath = "temp/dct_spectrum/shots/dct_spectrum.png";

static constexpr int kSampleRate = 48000;
static constexpr int kDctSize = 4096;
static constexpr int kHopSize = kDctSize / 4;
static constexpr float kBinHz = static_cast<float>(kSampleRate) / static_cast<float>(2 * kDctSize);

static constexpr int kWidth = 960;
static constexpr int kHeight = 540;
static constexpr int kCanvasX = 64;
static constexpr int kCanvasY = 48;
static constexpr int kCanvasW = kWidth - kCanvasX - 24;
static constexpr int kCanvasH = kHeight - kCanvasY - 60;

static constexpr float kFreqMin = 20.0f;
static constexpr float kFreqMax = 20000.0f;
static constexpr float kDbFloor = -80.0f;
static constexpr float kDbTop = 10.0f;
static constexpr float kDbRawFloor = -160.0f;
static constexpr float kMinGain = 1.0e-8f;

static constexpr float kAttackMs = 40.0f;
static constexpr float kReleaseMs = 80.0f;

static const Color kBgColor = {16, 18, 22, 255};
static const Color kCanvasColor = {22, 26, 32, 255};
static const Color kGridColor = {48, 54, 64, 255};
static const Color kTextColor = {170, 178, 190, 255};
static const Color kCurveDct2{110, 210, 255, 255};
static const Color kCurveDct4{255, 170, 90, 255};
static const Color kCenterGridColor = {80, 92, 108, 255};

struct Snapshot {
    std::array<float, kDctSize> db2;
    std::array<float, kDctSize> db4;
};

static std::array<float, kDctSize> g_window;
static std::array<float, kDctSize> g_history;
static std::array<float, kDctSize> g_work;
static std::array<float, kDctSize> g_coeff2;
static std::array<float, kDctSize> g_coeff4;
static std::array<float, kDctSize> g_smooth2;
static std::array<float, kDctSize> g_smooth4;
static qwqdsp_spectral::DCT g_dct;

static std::array<Snapshot, 2> g_publish;
static std::atomic<int> g_publish_index = 0;

static float g_attack_alpha = 0.0f;
static float g_release_alpha = 0.0f;

struct ColumnSample {
    int lo;
    int hi;
    int idx;
    float frac;
    float mix;
};

static std::array<ColumnSample, kCanvasW> g_columns[2];

static float DbToY(float db) {
    float const norm = (db - kDbFloor) / (kDbTop - kDbFloor);
    return static_cast<float>(kCanvasY + kCanvasH) - norm * static_cast<float>(kCanvasH);
}

static float FreqToX(float freq) {
    float const t = (std::log(freq) - std::log(kFreqMin)) / (std::log(kFreqMax) - std::log(kFreqMin));
    return static_cast<float>(kCanvasX) + t * static_cast<float>(kCanvasW);
}

static void InitColumns() {
    // mode 0: DCT-II bins at k * kBinHz, mode 1: DCT-IV bins at (k + 0.5) * kBinHz
    for (int mode = 0; mode < 2; ++mode) {
        float const offset = (mode == 0) ? 0.0f : 0.5f;
        for (int px = 0; px < kCanvasW; ++px) {
            float const f0 = kFreqMin * std::pow(kFreqMax / kFreqMin,
                                                 static_cast<float>(px) / static_cast<float>(kCanvasW));
            float const f1 = kFreqMin * std::pow(kFreqMax / kFreqMin,
                                                 static_cast<float>(px + 1) / static_cast<float>(kCanvasW));
            int lo = static_cast<int>(std::ceil(f0 / kBinHz - offset));
            int hi = static_cast<int>(std::floor(f1 / kBinHz - offset));
            lo = std::clamp(lo, 0, kDctSize - 1);
            hi = std::clamp(hi, 0, kDctSize - 1);
            float const f_mid = std::sqrt(f0 * f1);
            float const pos = std::clamp(f_mid / kBinHz - offset, 0.0f, static_cast<float>(kDctSize - 1));
            int const idx = std::min(static_cast<int>(pos), kDctSize - 2);
            float const frac = pos - static_cast<float>(idx);
            float const mix = std::clamp((f1 - f0) / kBinHz - 1.0f, 0.0f, 1.0f);
            if (hi < lo) {
                lo = 1;
                hi = 0;
            }
            g_columns[mode][px] = {lo, hi, idx, frac, mix};
        }
    }
}

static void Dsp_Init() {
    qwqdsp_window::BlackmanHarrisThreeTerm::Window(g_window, true);
    qwqdsp_window::Helper::Normalize(g_window);
    g_history.fill(0.0f);
    g_smooth2.fill(kDbRawFloor);
    g_smooth4.fill(kDbRawFloor);
    for (auto& snapshot : g_publish) {
        snapshot.db2.fill(kDbRawFloor);
        snapshot.db4.fill(kDbRawFloor);
    }
    g_dct.Init(kDctSize);

    float const dt = static_cast<float>(kHopSize) / static_cast<float>(kSampleRate);
    g_attack_alpha = 1.0f - std::exp(-dt / (kAttackMs * 0.001f));
    g_release_alpha = 1.0f - std::exp(-dt / (kReleaseMs * 0.001f));
}

static void ProcessHop(float const* input) {
    std::memmove(g_history.data(), g_history.data() + kHopSize, (kDctSize - kHopSize) * sizeof(float));
    std::copy_n(input, kHopSize, g_history.data() + kDctSize - kHopSize);

    for (int i = 0; i < kDctSize; ++i) {
        g_work[i] = g_history[i] * g_window[i];
    }
    g_dct.Dct2(g_work, g_coeff2);
    g_dct.Dct4(g_work, g_coeff4);

    for (int k = 0; k < kDctSize; ++k) {
        float const db2 = 20.0f * std::log10(std::max(std::abs(g_coeff2[k]), kMinGain));
        float const db4 = 20.0f * std::log10(std::max(std::abs(g_coeff4[k]), kMinGain));
        float const a2 = (db2 > g_smooth2[k]) ? g_attack_alpha : g_release_alpha;
        float const a4 = (db4 > g_smooth4[k]) ? g_attack_alpha : g_release_alpha;
        g_smooth2[k] += a2 * (db2 - g_smooth2[k]);
        g_smooth4[k] += a4 * (db4 - g_smooth4[k]);
    }

    int const write_index = 1 - g_publish_index.load(std::memory_order_relaxed);
    g_publish[write_index].db2 = g_smooth2;
    g_publish[write_index].db4 = g_smooth4;
    g_publish_index.store(write_index, std::memory_order_release);
}

extern "C" void MaCaptureCallback(ma_device* pDevice, void* pOutput, const void* pInput, ma_uint32 frameCount) {
    (void)pDevice;
    (void)pOutput;
    float const* src = static_cast<float const*>(pInput);
    if (src == nullptr) {
        return;
    }

    int remaining = static_cast<int>(frameCount);
    static std::array<float, kHopSize> hop_buf;
    static int hop_count = 0;
    while (remaining > 0) {
        int const need = kHopSize - hop_count;
        int const count = std::min(need, remaining);
        std::copy_n(src, count, hop_buf.data() + hop_count);
        hop_count += count;
        remaining -= count;
        src += count;
        if (hop_count == kHopSize) {
            ProcessHop(hop_buf.data());
            hop_count = 0;
        }
    }
}

static void FeedTestSignal() {
    static constexpr float kFreqs[] = {440.0f, 3000.0f, 10000.0f};
    static constexpr float kAmps[] = {1.0f, 0.5f, 0.25f};
    std::array<float, kHopSize> hop{};
    int sample_index = 0;
    for (int h = 0; h < 60; ++h) {
        for (int i = 0; i < kHopSize; ++i, ++sample_index) {
            float const t = static_cast<float>(sample_index) / static_cast<float>(kSampleRate);
            float value = 0.0f;
            for (size_t j = 0; j < std::size(kFreqs); ++j) {
                value += kAmps[j] * std::sin(2.0f * std::numbers::pi_v<float> * kFreqs[j] * t);
            }
            hop[i] = value;
        }
        ProcessHop(hop.data());
    }
}

static void BuildCurve(std::span<float const> db, int mode, std::span<float> curve_y) {
    for (int px = 0; px < kCanvasW; ++px) {
        ColumnSample const& col = g_columns[mode][px];
        float const interp = db[col.idx] + col.frac * (db[col.idx + 1] - db[col.idx]);
        float db_val = interp;
        if (col.lo <= col.hi) {
            float max_val = db[col.lo];
            for (int bin = col.lo + 1; bin <= col.hi; ++bin) {
                max_val = std::max(max_val, db[bin]);
            }
            db_val = interp + col.mix * (max_val - interp);
        }
        curve_y[px] = DbToY(db_val);
    }
}

static void DrawGrid() {
    DrawRectangle(kCanvasX, kCanvasY, kCanvasW, kCanvasH, kCanvasColor);

    static constexpr float kYTickStep = 20.0f;
    float const first_tick = std::floor(kDbTop / kYTickStep) * kYTickStep;
    for (float db = first_tick; db >= kDbFloor - 0.5f; db -= kYTickStep) {
        float const y = DbToY(db);
        Color const color = (std::abs(db) < 0.5f) ? kCenterGridColor : kGridColor;
        DrawLineV({static_cast<float>(kCanvasX), y},
                  {static_cast<float>(kCanvasX + kCanvasW), y}, color);
        std::string const label = std::format("{:.0f}", db);
        DrawText(label.c_str(), kCanvasX - MeasureText(label.c_str(), 12) - 8, static_cast<int>(y) - 6, 12,
                 kTextColor);
    }
    DrawText("dB", 18, kCanvasY - 18, 12, kTextColor);

    static constexpr float kDecadeStart[] = {20.0f, 200.0f, 2000.0f};
    for (float start : kDecadeStart) {
        float const step = start;
        for (float freq = start; freq <= start * 10.0f + 0.5f; freq += step) {
            float const x = FreqToX(freq);
            DrawLineV({x, static_cast<float>(kCanvasY)},
                      {x, static_cast<float>(kCanvasY + kCanvasH)}, kGridColor);
        }
    }

    static constexpr float kXTicks[] = {20.0f, 200.0f, 2000.0f, 20000.0f};
    for (float freq : kXTicks) {
        float const x = FreqToX(freq);
        std::string label = std::format("{:.0f}", freq >= 1000.0f ? freq / 1000.0f : freq);
        if (freq >= 1000.0f) {
            label += "k";
        }
        DrawText(label.c_str(), static_cast<int>(x) - MeasureText(label.c_str(), 12) / 2, kCanvasY + kCanvasH + 6,
                 12, kTextColor);
    }
    DrawText("Hz", 6, kCanvasY + kCanvasH + 6, 12, kTextColor);
}

static void DrawCurve(std::span<float const> curve_y, Color color) {
    static std::array<Vector2, kCanvasW> points;
    float const x0 = static_cast<float>(kCanvasX);
    for (int px = 0; px < kCanvasW; ++px) {
        points[px] = {x0 + static_cast<float>(px), curve_y[px]};
    }
    DrawLineStrip(points.data(), kCanvasW, color);
}

int main(void) {
    qwqdsp_gui_test::ShotMode<kGuiTest> shot(kShotPath);
    shot.ApplyWindowFlags();

    SetConfigFlags(FLAG_MSAA_4X_HINT);
    InitWindow(kWidth, kHeight, "DCT Spectrum");
    SetTargetFPS(60);

    Dsp_Init();
    InitColumns();

    ma_device device{};
    ma_result result = MA_DEVICE_NOT_STARTED;
    auto start_audio = [&device]() -> ma_result {
        ma_device_config config = ma_device_config_init(ma_device_type_loopback);
        config.capture.format = ma_format_f32;
        config.capture.channels = 1;
        config.sampleRate = static_cast<ma_uint32>(kSampleRate);
        config.dataCallback = MaCaptureCallback;
        config.pUserData = nullptr;
        config.periodSizeInMilliseconds = 10;
        ma_result r = ma_device_init(nullptr, &config, &device);
        if (r == MA_SUCCESS) {
            ma_device_start(&device);
        }
        else {
            TraceLog(LOG_WARNING, "loopback capture init failed: %s", ma_result_description(r));
        }
        return r;
    };

    if (shot.IsEnabled()) {
        FeedTestSignal();
    }
    else {
        result = start_audio();
    }

    static std::array<float, kCanvasW> curve_y2;
    static std::array<float, kCanvasW> curve_y4;

    while (!WindowShouldClose()) {
        int const read_index = g_publish_index.load(std::memory_order_acquire);
        Snapshot const& snapshot = g_publish[read_index];
        BuildCurve(std::span<float const>{snapshot.db2}, 0, curve_y2);
        BuildCurve(std::span<float const>{snapshot.db4}, 1, curve_y4);

        BeginDrawing();
        ClearBackground(kBgColor);
        DrawText("DCT Spectrum", kCanvasX, 12, 18, kTextColor);
        std::string const info = std::format("DCT-II + DCT-IV  |  N {}  |  {:.2f} Hz/bin", kDctSize, kBinHz);
        DrawText(info.c_str(), kCanvasX + 160, 16, 12, kTextColor);
        DrawText("DCT-II", kWidth - 220, 16, 12, kCurveDct2);
        DrawText("DCT-IV", kWidth - 150, 16, 12, kCurveDct4);

        DrawGrid();
        BeginScissorMode(kCanvasX, kCanvasY, kCanvasW, kCanvasH);
        DrawCurve(curve_y4, kCurveDct4);
        DrawCurve(curve_y2, kCurveDct2);
        EndScissorMode();
        DrawFPS(kWidth - 90, 12);
        EndDrawing();

        if (shot.Tick()) {
            break;
        }
    }

    if (result == MA_SUCCESS) {
        ma_device_stop(&device);
        ma_device_uninit(&device);
    }
    CloseWindow();
    return 0;
}
