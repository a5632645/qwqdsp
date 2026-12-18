#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <format>
#include <span>
#include <string>
#include <utility>

#include "miniaudio.h"
#include "raylib.h"

#include "reassignment/colormap_adapter.hpp"
#include "reassignment/freq_reassignment_frame.hpp"
#include "reassignment/scrolling_image.hpp"
#include "reassignment/spectrogram_column.hpp"
#include "reassignment/spectrogram_frame.hpp"
#include "reassignment/tf_derivative_reassignment_frame.hpp"
#include "reassignment/nc_reassignment_frame.hpp"
#include "reassignment/nc_tf_reassignment_frame.hpp"
#include "reassignment/windowless_nc_frame.hpp"
#include "reassignment/tf_reassignment_frame.hpp"
#include "reassignment/time_reassignment_frame.hpp"
#include <qwqdsp/colormap/colormap.hpp>

// ── 音频参数 ──
static constexpr int kSampleRate = 48000;
static constexpr int kFftSize = 4096;
static constexpr int kHopSize = kFftSize / 16;

// ── zeroPad ──
// 简单类（标准谱图/时间重分配）：较大 zeroPad 提升频率分辨率
static constexpr int kZeroPadSimple = 2;
// 全 TF 类（子列缓冲已提供时间精度）
static constexpr int kZeroPadFull = 1;
// ── NC 方法 ──
static constexpr int kNcZeroPad = 2;
// Half-bin offsets are zeros of the NC detector on the unpadded grid.
static constexpr int kNcTfZeroPad = 4;
// ── Windowless NC：NC bin 带宽缩放系数（>1 带宽更宽/分辨率更低，<1 相反）──
static constexpr float kNcBandwidthScale = 1.0f;
static constexpr float kNcMinPeriodsFloor = 2.0f;

static constexpr float kDbFloor = -72.0f;
static constexpr float kWindowLessNcDbFloor = -72.0f;
static constexpr float kFreqMin = 20.0f;
static constexpr float kFreqMax = 20000.0f;

// ── 滚动图像 ──
static constexpr float kScrollSeconds = 3.0f;
static constexpr int kImageWidth = static_cast<int>(kScrollSeconds * kSampleRate / kHopSize);

// ── UI 布局 ──
// 顶部 3 行参数文字（右上角留出 FPS）；画布；底部 4×4 算法切换面板。
static constexpr int kWindowWidth = 800;
static constexpr int kWindowHeight = 470;
static constexpr int kCanvasX = 60;
static constexpr int kCanvasY = 44;
static constexpr int kCanvasW = kWindowWidth - kCanvasX - 20;
static constexpr int kSelectorCols = 4;
static constexpr int kSelectorRows = 4;
static constexpr int kSelectorRowH = 24;
static constexpr int kSelectorGap = 6;        // 画布与面板之间
static constexpr int kBottomMargin = 14;      // 面板下方留白
static constexpr int kCanvasH =
    kWindowHeight - kCanvasY - kSelectorGap - kSelectorRows * kSelectorRowH - kBottomMargin;
// FPS 计数器（raylib 的 DrawFPS 用 20 号字，比参数文字高一倍，故单占右上角）
static constexpr int kFpsX = kWindowWidth - 80;
static constexpr int kFpsY = 4;

// ── UI 颜色与标签 ──
static constexpr float kFreqTickLabels[] = {20, 200, 2000, 20000};
static const Color kGridColor = {50, 50, 50, 255};
static const Color kTextColor = {180, 180, 180, 255};
static const Color kBgColor = {20, 20, 20, 255};

using ColorMap = ColormapAdapter<qwqdsp_colormap::Magma>;

// ----------------------------------------
// 全局状态
// ----------------------------------------

enum class FrameType : int {
    kSpectrogram,
    kFreqReassignment,
    kTimeReassignment,
    kTfReassignment,
    kTfDerivative,
    kTfDerivativePeak,
    kNcMethod,
    kNcTfReassignment,
    kWindowlessNc,
    kWindowlessNcTf,
    kCount
};

static std::atomic<FrameType> g_frame_type{FrameType::kWindowlessNc};

static constexpr const char* kFrameNames[] = {
    "Spectrogram",
    "Frequency Reassignment",
    "Time Reassignment",
    "Time-Frequency Reassignment",
    "Derivative Reassignment",
    "Derivative + Peak Filter",
    "NC Method",
    "NC TF Hann",
    "Windowless NC",
    "Windowless NC TF",
};
static_assert(std::size(kFrameNames) == static_cast<int>(FrameType::kCount));

static SpectrogramFrame<ColorMap> f_sp;
static FreqReassignmentFrame<ColorMap> f_freq;
static TimeReassignmentFrame<ColorMap> f_time;
static TfReassignmentFrame<ColorMap> f_tf;
static TfDerivativeReassignmentFrame<ColorMap, false> f_deriv;
static TfDerivativeReassignmentFrame<ColorMap, true> f_deriv_pk;
static NcReassignmentFrame<ColorMap> f_nc;
static NcTfReassignmentFrame<ColorMap> f_nc_tf;
static WindowlessNcFrame<ColorMap> f_windowless;


static SpectrogramColumn column_;
static ScrollingImage image_;

// ----------------------------------------
// 各算法真实使用的参数
// ----------------------------------------

/**
 * @brief 一个算法实际使用的参数
 *
 * 与 main() 里各帧 Init 的实参一一对应（改 Init 时同步改这张表）。
 */
struct FrameParams {
    int zero_pad;          // 零填充倍数；0 = 该算法不做 FFT
    bool hann_nc;          // true = periodic-Hann NC
    bool sliding;
    int sub_columns;       // 时间轴子列数 = fftSize / hopSize；0 = 不做时间重分配
    float db_floor;        // 颜色映射的幅度下限
    const char* estimator; // 频率/时间估计算子
};

static constexpr FrameParams kFrameParams[] = {
    // kSpectrogram
    {kZeroPadSimple, false, false, 0, kDbFloor,
     "freq: nearest bin (low) + max-hold (high)"},
    // kFreqReassignment
    {kZeroPadFull, false, false, 0, kDbFloor,
     "freq: cross-spectrum phase diff of x[n-1]"},
    // kTimeReassignment
    {kZeroPadSimple, false, false, kFftSize / kHopSize, kDbFloor,
     "time: group delay of roll(X_h,1)"},
    // kTfReassignment
    {kZeroPadFull, false, false, kFftSize / kHopSize, kDbFloor,
     "freq: cross-spectrum phase diff | time: group delay of roll(X_h,1)"},
    // kTfDerivative
    {kZeroPadFull, false, false, kFftSize / kHopSize, kDbFloor,
     "freq: derivative window | time: time-weighted window"},
    // kTfDerivativePeak
    {kZeroPadFull, false, false, kFftSize / kHopSize, kDbFloor,
     "freq: derivative window | time: time-weighted window | + Loris sidelobe reject"},
    // kNcMethod
    {kNcZeroPad, true, false, 0, kWindowLessNcDbFloor,
     "NC: periodic Hann |H|^2 - g^2|B|^2 via 3-point difference"},
    // kNcTfReassignment
    {kNcTfZeroPad, true, false, kFftSize / kHopSize, kDbFloor,
     "NC: Hann |H|^2 - |D|^2 | freq: 1-sample phase diff + slope | time: moment"},
    {0, true, true, 0, kWindowLessNcDbFloor, "Window center | high band: time and frequency peak hold"},
    {0, true, true, 0, kWindowLessNcDbFloor, "Hann NC | phase slope + time moment"},
};
static_assert(std::size(kFrameParams) == static_cast<int>(FrameType::kCount));
static_assert(static_cast<int>(FrameType::kCount) <= kSelectorCols * kSelectorRows);

// ----------------------------------------
// 算法切换面板
// ----------------------------------------

/**
 * @brief 第 index 个算法按钮在切换面板里的矩形
 *
 * @param index 算法下标（0 .. FrameType::kCount-1）
 */
static Rectangle SelectorItemRect(int index) noexcept {
    constexpr int kCellW = kCanvasW / kSelectorCols;
    const int col = index % kSelectorCols;
    const int row = index / kSelectorCols;
    return {
        static_cast<float>(kCanvasX + col * kCellW),
        static_cast<float>(kCanvasY + kCanvasH + kSelectorGap + row * kSelectorRowH),
        static_cast<float>(kCellW) - 2.0f,
        static_cast<float>(kSelectorRowH) - 2.0f,
    };
}

/**
 * @brief 画算法切换面板，并处理左键点击切换
 *
 * 交互与 audiofx/filters.cpp 的 drawSelector 一致：选中项反白（黑字）、未选中项
 * 描边、悬停提亮，左键点击即选中。算法有 16 个，单排放不下完整名字，故排成
 * 4 列 × 4 行。
 */
static void DrawAlgorithmSelector() noexcept {
    constexpr Color kSelectedFore = {255, 220, 60, 255};
    constexpr Color kHoverFore = {235, 235, 235, 255};
    constexpr Color kIdleFore = {120, 120, 120, 255};
    constexpr int kFontSize = 11;
    constexpr int kTextPadX = 6;
    constexpr int kTextPadY = 7;

    const Vector2 mouse = GetMousePosition();
    const bool clicked = IsMouseButtonPressed(MOUSE_LEFT_BUTTON);

    for (int i = 0; i < static_cast<int>(FrameType::kCount); ++i) {
        const Rectangle cell = SelectorItemRect(i);
        const bool hovered = CheckCollisionPointRec(mouse, cell);
        if (hovered && clicked)
            g_frame_type = static_cast<FrameType>(i);

        const bool active = (i == static_cast<int>(g_frame_type.load()));
        const Color fore = active ? kSelectedFore : (hovered ? kHoverFore : kIdleFore);
        if (active)
            DrawRectangleRec(cell, fore);
        else
            DrawRectangleLinesEx(cell, 1.0f, fore);
        DrawText(kFrameNames[i], static_cast<int>(cell.x) + kTextPadX, static_cast<int>(cell.y) + kTextPadY,
                 kFontSize, active ? BLACK : fore);
    }
}

/**
 * @brief 画当前算法的参数信息（3 行）
 *
 * 第 1 行：变换/窗/步进/底噪；第 2 行：时间轴或 NC bin 几何；第 3 行：估计算子。
 * 取值全部来自 kFrameParams 与各帧自身（无窗 NC 的窗长范围由帧给出），
 * 避免显示与实际算法脱节。
 */
static void DrawFrameParams() {
    constexpr int kFontSize = 10;
    constexpr int kTextX = kCanvasX + 4;
    constexpr int kLineY0 = 4;
    constexpr int kLineY1 = 16;
    constexpr int kLineY2 = 28;

    const FrameParams& params = kFrameParams[static_cast<int>(g_frame_type.load())];

    std::string line1;
    if (params.sliding) {
        line1 = std::format(
            "Hann NC | sliding DFT below {:.0f} Hz | FFT {} / hop {} above | display hop {} | {:.0f} dB",
            f_windowless.Crossover(), f_windowless.FftSize(), f_windowless.FftStride(), kHopSize, params.db_floor);
    }
    else {
        const int fft_len = kFftSize * params.zero_pad;
        const double bin_hz = static_cast<double>(kSampleRate) / static_cast<double>(fft_len);
        const double overlap_pct =
            100.0 * (1.0 - static_cast<double>(kHopSize) / static_cast<double>(kFftSize));
        line1 = std::format(
            "FFT: {} x{} = {} (bin {:.2f} Hz) | window: {} | hop: {} ({:.1f}% overlap) | floor: {:.0f} dB",
            kFftSize, params.zero_pad, fft_len, bin_hz, params.hann_nc ? "Hann (NC)" : "BH3-3T",
            kHopSize, overlap_pct, params.db_floor);
    }

    std::string line2;
    if (params.sliding) {
        const int n_min = f_windowless.MinWindowSamples();
        const int n_max = f_windowless.MaxWindowSamples();
        const double ms_per_sample = 1000.0 / static_cast<double>(kSampleRate);
        line2 = std::format("NC: {} log rows | bandwidth x{:.1f} | N: {}-{} samples ({:.1f}-{:.1f} ms)",
                            kCanvasH, kNcBandwidthScale, n_min, n_max,
                            static_cast<double>(n_min) * ms_per_sample,
                            static_cast<double>(n_max) * ms_per_sample);
        line2 += std::format(" | min {:.0f} cycles", kNcMinPeriodsFloor);
    }
    else {
        if (params.hann_nc && params.sub_columns == 0)
            line2 = std::format("NC: Hann 3-point difference (k+/-{}) | ", params.zero_pad);
        if (params.sub_columns > 0)
            line2 += std::format("time axis: {} sub-columns (fftSize/hop = {}/{})", params.sub_columns, kFftSize,
                                 kHopSize);
        else
            line2 += "time axis: none (one column per hop)";
    }

    DrawText(line1.c_str(), kTextX, kLineY0, kFontSize, kTextColor);
    DrawText(line2.c_str(), kTextX, kLineY1, kFontSize, kTextColor);
    std::string line3 = params.estimator;
    if (g_frame_type.load() == FrameType::kWindowlessNcTf)
        line3 += std::format(" | TF fade: {:.0f}-{:.0f} Hz", f_windowless.FadeStart(), f_windowless.FadeEnd());
    DrawText(line3.c_str(), kTextX, kLineY2, kFontSize, kTextColor);
}

// ----------------------------------------
// miniaudio 回调
// ----------------------------------------

extern "C" void MaCaptureCallback(ma_device* pDevice, void* pOutput, const void* pInput, ma_uint32 frameCount) {
    (void)pDevice;
    (void)pOutput;
    float const* src = reinterpret_cast<float const*>(pInput);
    auto push = [&](std::span<const Color> col) { image_.PushColumn(col); };

    const auto mode = g_frame_type.load();
    static bool was_sliding = false;
    const bool sliding = mode == FrameType::kWindowlessNc || mode == FrameType::kWindowlessNcTf;
    if (sliding && !was_sliding)
        f_windowless.Reset();
    if (was_sliding && !sliding)
        column_.Reset();
    was_sliding = sliding;
    switch (mode) {
        case FrameType::kSpectrogram:
            column_.ProcessAudio({src, frameCount}, f_sp, push);
            break;
        case FrameType::kFreqReassignment:
            column_.ProcessAudio({src, frameCount}, f_freq, push);
            break;
        case FrameType::kTimeReassignment:
            column_.ProcessAudio({src, frameCount}, f_time, push);
            break;
        case FrameType::kTfReassignment:
            column_.ProcessAudio({src, frameCount}, f_tf, push);
            break;
        case FrameType::kTfDerivative:
            column_.ProcessAudio({src, frameCount}, f_deriv, push);
            break;
        case FrameType::kTfDerivativePeak:
            column_.ProcessAudio({src, frameCount}, f_deriv_pk, push);
            break;
        case FrameType::kNcMethod:
            column_.ProcessAudio({src, frameCount}, f_nc, push);
            break;
        case FrameType::kNcTfReassignment:
            column_.ProcessAudio({src, frameCount}, f_nc_tf, push);
            break;
        case FrameType::kWindowlessNc:
        case FrameType::kWindowlessNcTf:
            f_windowless.SetReassignment(mode == FrameType::kWindowlessNcTf);
            f_windowless.ProcessAudio({src, frameCount}, push);
            break;
        default:
            break;
    }
}

// ----------------------------------------
// draw
// ----------------------------------------

static void DrawBackground() {
    DrawRectangle(kCanvasX, kCanvasY, kCanvasW, kCanvasH, kBgColor);
}

static void DrawSpectrogram() {
    image_.Draw(kCanvasX, kCanvasY, kCanvasW, kCanvasH);
}

static void DrawFreqGrid() {
    const float logMin = std::log10(kFreqMin);
    const float logMax = std::log10(kFreqMax);

    // 水平频率网格线 + 左侧标签
    for (float freq : kFreqTickLabels) {
        float norm = (std::log10(freq) - logMin) / (logMax - logMin);
        int y = kCanvasY + kCanvasH - static_cast<int>(norm * kCanvasH);
        DrawLine(kCanvasX, y, kCanvasX + kCanvasW, y, kGridColor);

        char label[16];
        if (freq >= 1000.0f)
            snprintf(label, sizeof(label), "%.0fk", freq / 1000.0f);
        else
            snprintf(label, sizeof(label), "%.0f", freq);
        int tw = MeasureText(label, 10);
        DrawText(label, kCanvasX - tw - 6, y - 5, 10, kTextColor);
    }
}

// ----------------------------------------
// main
// ----------------------------------------

int main(void) {
    SetConfigFlags(FLAG_MSAA_4X_HINT);
    InitWindow(kWindowWidth, kWindowHeight, "Spectrogram - miniaudio + qwqdsp + raylib");
    SetTargetFPS(60);

    // ── miniaudio 回环捕获 ──
    ma_device_config config = ma_device_config_init(ma_device_type_loopback);
    config.capture.format = ma_format_f32;
    config.capture.channels = 1;
    config.sampleRate = static_cast<ma_uint32>(kSampleRate);
    config.dataCallback = MaCaptureCallback;
    config.pUserData = nullptr;
    config.periodSizeInMilliseconds = 10;

    ma_device device;
    ma_result result = ma_device_init(nullptr, &config, &device);
    // ── 初始化 ──
    column_.Init(kCanvasH, kSampleRate, kFftSize, kHopSize);
    f_sp.Init(kSampleRate, kFftSize, kZeroPadSimple, kCanvasH, kFreqMin, kFreqMax, kDbFloor);
    f_freq.Init(kSampleRate, kFftSize, kZeroPadFull, kCanvasH, kFreqMin, kFreqMax, kDbFloor);
    f_time.Init(kSampleRate, kFftSize, kHopSize, kZeroPadSimple, kCanvasH, kFreqMin, kFreqMax, kDbFloor);
    f_tf.Init(kSampleRate, kFftSize, kHopSize, kZeroPadFull, kCanvasH, kFreqMin, kFreqMax, kDbFloor);
    f_deriv.Init(kSampleRate, kFftSize, kHopSize, kZeroPadFull, kCanvasH, kFreqMin, kFreqMax, kDbFloor);
    f_deriv_pk.Init(kSampleRate, kFftSize, kHopSize, kZeroPadFull, kCanvasH, kFreqMin, kFreqMax, kDbFloor);
    f_nc.Init(kSampleRate, kFftSize, kNcZeroPad, kCanvasH, kFreqMin, kFreqMax, kWindowLessNcDbFloor);
    f_nc_tf.Init(kSampleRate, kFftSize, kHopSize, kNcTfZeroPad, kCanvasH, kFreqMin, kFreqMax, kDbFloor);
    f_windowless.Init(kSampleRate, kHopSize, kCanvasH, kFreqMin, kFreqMax, kWindowLessNcDbFloor,
                      kNcBandwidthScale, kNcMinPeriodsFloor);
    image_.Init(kImageWidth, kCanvasH);

    if (result == MA_SUCCESS)
        ma_device_start(&device);
    else
        TraceLog(LOG_WARNING, "miniaudio 捕获设备初始化失败，以静默模式运行");

    // ── 主循环 ──
    while (!WindowShouldClose()) {
        BeginDrawing();
        ClearBackground(BLACK);

        DrawBackground();
        DrawSpectrogram();
        DrawFreqGrid();

        // ── 参数信息（按当前算法取真实参数）──
        DrawFrameParams();

        // ── 算法切换面板（左键点击切换）──
        DrawAlgorithmSelector();

        DrawFPS(kFpsX, kFpsY);
        EndDrawing();
    }

    // ── 清理 ──
    if (result == MA_SUCCESS) {
        ma_device_stop(&device);
        ma_device_uninit(&device);
    }
    image_.Unload();
    CloseWindow();
    return 0;
}
