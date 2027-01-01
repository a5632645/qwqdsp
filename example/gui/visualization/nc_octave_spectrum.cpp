#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <numbers>
#include <vector>

#include <qwqdsp/spectral/real_fft_adv.hpp>

#include "miniaudio.h"
#include "raylib.h"

#include "gui_test.hpp"

// 1/12-octave spectrum of NC (negative correlation) bin values instead of plain
// FFT magnitudes: Hann-window NC from three zero-padded FFT bins -> octave band smoothing.
// Only the smoothed curve is drawn; the per-bin NC data is an intermediate.

// ── Window and canvas layout ──
static constexpr int kWindowWidth = 640;
static constexpr int kWindowHeight = 320;

static constexpr int kCanvasX = 50;
static constexpr int kCanvasY = 30;
static constexpr int kCanvasW = kWindowWidth - kCanvasX - 20;
static constexpr int kCanvasH = kWindowHeight - kCanvasY - 60;

// ── Grid and labels ──
static constexpr float kDbFloor = -80.0f;
static constexpr float kYTicks[] = {0.0f, -20.0f, -40.0f, -60.0f, -80.0f};
static constexpr float kXTickLabels[] = {20, 200, 2000, 20000};
static const Color kGridColor = {50, 50, 50, 255};
static const Color kTextColor = {180, 180, 180, 255};
static const Color kBgColor = {20, 20, 20, 255};
static const Color kCurveColor = {120, 200, 255, 255};

// ----------------------------------------
// fft + nc
// ----------------------------------------

constexpr int kSampleRate = 48000;
constexpr int kFftSize = 4096;
constexpr int kHopSize = kFftSize / 4;

// Periodic Hann NC: the three bins sit one window bin apart, so zero padding
// spreads NC centres between window bins.
constexpr float kNcHalfWidth = 0.5f;
constexpr int kZeroPad = 2;
constexpr int kFftLen = kFftSize * kZeroPad;
constexpr int kBinSize = kFftLen / 2 + 1;
constexpr int kNcSize = kBinSize - 2 * kZeroPad;
constexpr float kNcBinHz = static_cast<float>(kSampleRate) / static_cast<float>(kFftLen);

/// @brief Frequency (Hz) -> index of the NC bin centred nearest to it.
static constexpr float FreqToNcBin(float freq) noexcept {
    return freq / kNcBinHz - static_cast<float>(kZeroPad);
}

static std::array<float, kFftSize> in_buffer_{};
static std::array<float, kFftLen> fft_in_buffer_{};
static std::array<std::complex<float>, kBinSize> fft_out_{};
static qwqdsp_spectral::RealFftAdv fft_;
static int in_count_{};
static float nc_gain_{};

// ----------------------------------------
// octave
// ----------------------------------------

constexpr float kRefFreq = 1000;
constexpr float kCenterFreqFloor = kRefFreq / 64;
constexpr int kOctaveDivision = 12;
constexpr float kTiltDbPerOctave = 4.5f;
constexpr float kAttackMs = 40.0f;
constexpr float kReleaseMs = 80.0f;
// 10^(kDbFloor/20): bands without correlated content settle on the panel floor
constexpr float kFloorAmp = 1e-4f;

struct OctaveSmoothIndex {
    int begin_idx;
    int end_idx;
    float center_freq;
};
std::vector<OctaveSmoothIndex> octave_idx_;
std::vector<float> octave_tilt_mul_;
std::vector<float> octave_gain_;     // smoothed linear amplitude
std::vector<float> octave_log_freq_;
std::vector<float> octave_gain_dB_; // kDbFloor when octave_gain_ is silent
static float attack_alpha_ = 0.0f;
static float release_alpha_ = 0.0f;

static void Octave_Init() {
    float fcenter = kCenterFreqFloor;
    float fceil_mul = std::exp2(1.0f / (2.0f * static_cast<float>(kOctaveDivision)));
    int i = 1;
    do {
        fcenter = kCenterFreqFloor * std::exp2(static_cast<float>(i++) / static_cast<float>(kOctaveDivision));
        float fceil = fcenter * fceil_mul;
        float ffloor = fcenter / fceil_mul;

        int i32_ceil_bin = static_cast<int>(std::round(FreqToNcBin(fceil)));
        int i32_floor_bin = static_cast<int>(std::round(FreqToNcBin(ffloor)));
        if (i32_ceil_bin == i32_floor_bin) {
            continue;
        }

        i32_ceil_bin = std::clamp(i32_ceil_bin, 0, kNcSize - 1);
        i32_floor_bin = std::clamp(i32_floor_bin, 0, kNcSize - 1);

        octave_idx_.push_back(OctaveSmoothIndex{i32_floor_bin, i32_ceil_bin, fcenter});

        float tilt_dB = kTiltDbPerOctave * std::log2(fcenter / kRefFreq);
        octave_tilt_mul_.push_back(std::pow(10.0f, tilt_dB / 20.0f));
    } while (fcenter < 20000);

    octave_gain_.resize(octave_idx_.size());
    octave_gain_dB_.assign(octave_idx_.size(), kDbFloor);
    octave_log_freq_.resize(octave_idx_.size());
    for (size_t j = 0; j < octave_idx_.size(); ++j) {
        octave_log_freq_[j] = std::log10(octave_idx_[j].center_freq);
    }
}

// ----------------------------------------
// function
// ----------------------------------------

static void Dsp_Init() {
    fft_.Init(kFftLen);
    constexpr float kPi = std::numbers::pi_v<float>;
    nc_gain_ = std::tan(kPi / kFftSize) / std::tan(kPi * kNcHalfWidth / kFftSize);

    // Precomputed one-pole smoothing coefficients
    float T = static_cast<float>(kHopSize) / static_cast<float>(kSampleRate);
    attack_alpha_ = 1.0f - std::exp(-T / (kAttackMs * 0.001f));
    release_alpha_ = 1.0f - std::exp(-T / (kReleaseMs * 0.001f));
}

static void Dsp_Process() {
    // 1. Zero-padded, unwindowed FFT of the raw frame
    std::copy(in_buffer_.begin(), in_buffer_.end(), fft_in_buffer_.begin());
    std::fill(fft_in_buffer_.begin() + kFftSize, fft_in_buffer_.end(), 0.0f);
    fft_.FFT(fft_in_buffer_, fft_out_);

    // 2. Per-NC-bin Hann square difference, kept in the power domain for band averaging
    constexpr float kInvN = 0.5f / static_cast<float>(kFftSize);
    std::array<float, kNcSize + 1> power_cum{};
    for (int k = 0; k < kNcSize; ++k) {
        std::complex<float> const xm = fft_out_[k];
        std::complex<float> const x0 = fft_out_[k + kZeroPad];
        std::complex<float> const xp = fft_out_[k + 2 * kZeroPad];
        std::complex<float> const h = (2.0f * x0 - xm - xp) * kInvN;
        std::complex<float> const diff = (xm - xp) * (nc_gain_ * kInvN);
        std::complex<float> const d = {diff.imag(), -diff.real()};
        float nc_sum = std::norm(h) - std::norm(d);
        power_cum[k + 1] = power_cum[k] + std::max(nc_sum, 0.0f);
    }

    // 3. Octave smoothing over the NC bins: band power -> RMS amplitude -> tilt -> dB
    for (int i = 0; i < static_cast<int>(octave_idx_.size()); ++i) {
        auto const& d = octave_idx_[i];
        float sum_power = power_cum[d.end_idx + 1] - power_cum[d.begin_idx];
        float n = static_cast<float>(d.end_idx + 1 - d.begin_idx);
        float raw = std::sqrt(sum_power / n) * octave_tilt_mul_[i];
        // NC reports no correlated content as nothing, so rest on the floor instead;
        // that also keeps the drawn curve's parabola free of 200 dB jumps.
        raw = std::max(raw, kFloorAmp);
        // The one-pole runs on the linear amplitude, where averaging is meaningful;
        // dB is only the display transform.
        float prev = octave_gain_[i];
        float alpha = (raw > prev) ? attack_alpha_ : release_alpha_;
        octave_gain_[i] = prev + alpha * (raw - prev);
        octave_gain_dB_[i] = 20.0f * log10f(octave_gain_[i]);
    }
}

static void PushAudio(float const* src, int num_frame) {
    while (num_frame != 0) {
        int need = kFftSize - in_count_;
        int can_do = std::min(need, num_frame);
        std::copy_n(src, can_do, in_buffer_.begin() + in_count_);

        in_count_ += can_do;
        num_frame -= can_do;
        src += can_do;

        if (in_count_ == kFftSize) {
            Dsp_Process();
            for (int i = 0; i < (kFftSize - kHopSize); ++i) {
                in_buffer_[i] = in_buffer_[i + kHopSize];
            }
            in_count_ -= kHopSize;
        }
    }
}

extern "C" void MaCaptureCallback(ma_device* pDevice, void* pOutput, const void* pInput, ma_uint32 frameCount) {
    (void)pDevice;
    (void)pOutput;
    PushAudio(reinterpret_cast<float const*>(pInput), static_cast<int>(frameCount));
}

// ── Drawing ──

static void DrawBackground() {
    DrawRectangle(kCanvasX, kCanvasY, kCanvasW, kCanvasH, kBgColor);
}

static void DrawYAxisGrid() {
    for (float db : kYTicks) {
        float norm = (db - kDbFloor) / (-kDbFloor);
        int y = kCanvasY + kCanvasH - static_cast<int>(norm * kCanvasH);
        DrawLine(kCanvasX, y, kCanvasX + kCanvasW, y, kGridColor);
        char label[16];
        snprintf(label, sizeof(label), "%.0f", db);
        int tw = MeasureText(label, 10);
        DrawText(label, kCanvasX - tw - 6, y - 5, 10, kTextColor);
    }
}

static void DrawXAxisGrid() {
    const int octaveCnt = static_cast<int>(octave_log_freq_.size());
    const float logMin = octave_log_freq_[0];
    const float logMax = octave_log_freq_[octaveCnt - 1];

    // Three decades 20→200, 200→2k, 2k→20k, each in 10 log-spaced steps
    constexpr float kDecadeStart[] = {20, 200, 2000};
    for (float start : kDecadeStart) {
        float step = start;
        for (float freq = start; freq <= start * 10.0f; freq += step) {
            if (std::log10(freq) < logMin || std::log10(freq) > logMax)
                continue;
            float norm = (std::log10(freq) - logMin) / (logMax - logMin);
            float sx = kCanvasX + norm * kCanvasW;
            DrawLine(static_cast<int>(sx), kCanvasY, static_cast<int>(sx), kCanvasY + kCanvasH, kGridColor);
        }
    }

    for (float freq : kXTickLabels) {
        if (std::log10(freq) < logMin || std::log10(freq) > logMax)
            continue;
        float norm = (std::log10(freq) - logMin) / (logMax - logMin);
        float sx = kCanvasX + norm * kCanvasW;
        char label[16];
        if (freq >= 1000.0f)
            snprintf(label, sizeof(label), "%.0fk", freq / 1000.0f);
        else
            snprintf(label, sizeof(label), "%.0f", freq);
        int tw = MeasureText(label, 10);
        DrawText(label, static_cast<int>(sx) - tw / 2, kCanvasY + kCanvasH + 4, 10, kTextColor);
    }
}

static void DrawOctaveCurve() {
    const int octaveCnt = static_cast<int>(octave_idx_.size());
    const float logMin = octave_log_freq_[0];
    const float logMax = octave_log_freq_[octaveCnt - 1];
    int prev_x = 0;
    int prev_y = 0;
    for (int i = 0; i < octaveCnt; ++i) {
        float normX = (octave_log_freq_[i] - logMin) / (logMax - logMin);
        float normY = (octave_gain_dB_[i] - kDbFloor) / (-kDbFloor);
        int x = kCanvasX + static_cast<int>(std::lround(normX * static_cast<float>(kCanvasW - 1)));
        int y = kCanvasY + kCanvasH - static_cast<int>(std::lround(normY * static_cast<float>(kCanvasH)));
        if (i > 0) {
            DrawLine(prev_x, prev_y, x, y, kCurveColor);
        }
        prev_x = x;
        prev_y = y;
    }
}

// ── GUI test: deterministic signal + screenshot ──
static constexpr bool kGuiTest = false;
static constexpr char const* kShotPath = "temp/nc_octave_spectrum/shots/spectrum.png";

/// @brief Feed sines snapped to NC bin centres.
///
/// Hann NC peaks on a bin centre. Nominal frequencies are snapped to the nearest
/// bin of the current grid (and dropped above Nyquist), so the same signal works
/// for any fftSize. Equal amplitudes make the 4.5 dB/octave tilt directly readable.
static void FeedTestSignal() {
    constexpr float kNominalFreqs[] = {205.0f, 500.0f, 1000.0f, 2000.0f, 4000.0f, 8000.0f, 16000.0f};
    constexpr float kToneAmp = 0.3f;
    constexpr int kSeconds = 2;
    constexpr int kBlock = 512;

    std::vector<double> freqs;
    for (float freq : kNominalFreqs) {
        float fft_bin_centre = std::round(FreqToNcBin(freq)) + static_cast<float>(kZeroPad);
        double tone = static_cast<double>(fft_bin_centre) * kNcBinHz;
        if (tone < 0.5 * kSampleRate) {
            freqs.push_back(tone);
        }
    }

    std::vector<float> block(kBlock);
    const int total = kSeconds * kSampleRate;
    for (int start = 0; start < total; start += kBlock) {
        const int count = std::min(kBlock, total - start);
        for (int i = 0; i < count; ++i) {
            const double t = static_cast<double>(start + i) / static_cast<double>(kSampleRate);
            double s = 0.0;
            for (double freq : freqs) {
                s += static_cast<double>(kToneAmp) * std::sin(2.0 * std::numbers::pi_v<double> * freq * t);
            }
            block[static_cast<size_t>(i)] = static_cast<float>(s);
        }
        PushAudio(block.data(), count);
    }
}

int main(void) {
    qwqdsp_gui_test::ShotMode<kGuiTest> shot(kShotPath);
    shot.ApplyWindowFlags();

    SetConfigFlags(FLAG_MSAA_4X_HINT);
    InitWindow(kWindowWidth, kWindowHeight, "NC 1/12-Octave Spectrum");
    SetTargetFPS(60);

    // ── Initialize DSP ──
    Octave_Init();
    Dsp_Init();

    // ── miniaudio loopback capture ──
    ma_device device{};
    ma_result result = MA_ERROR;
    if (shot.IsEnabled()) {
        FeedTestSignal();
    }
    else {
        ma_device_config config = ma_device_config_init(ma_device_type_loopback);
        config.capture.format = ma_format_f32;
        config.capture.channels = 1;
        config.sampleRate = static_cast<ma_uint32>(kSampleRate);
        config.dataCallback = MaCaptureCallback;
        config.pUserData = nullptr;
        config.periodSizeInMilliseconds = 10;

        result = ma_device_init(nullptr, &config, &device);
        if (result == MA_SUCCESS) {
            ma_device_start(&device);
        }
        else {
            TraceLog(LOG_WARNING, "miniaudio capture device init failed, running silent");
        }
    }

    // ── Main loop ──
    while (!WindowShouldClose()) {
        BeginDrawing();
        ClearBackground(BLACK);

        DrawBackground();
        DrawYAxisGrid();

        if (!octave_idx_.empty()) {
            DrawXAxisGrid();
            // One pixel short of the panel: the curve resting on the floor maps to
            // the bottom edge, which would otherwise be drawn as a horizontal line.
            BeginScissorMode(kCanvasX, kCanvasY, kCanvasW, kCanvasH - 1);
            DrawOctaveCurve();
            EndScissorMode();
        }

        DrawFPS(kWindowWidth - 80, 10);
        EndDrawing();

        if (shot.Tick())
            break;
    }

    // ── Cleanup ──
    if (result == MA_SUCCESS) {
        ma_device_stop(&device);
        ma_device_uninit(&device);
    }
    CloseWindow();
    return 0;
}
