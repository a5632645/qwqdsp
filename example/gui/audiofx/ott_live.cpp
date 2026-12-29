#include "miniaudio.h"
#include "ott_live_dsp.hpp"
#include "raylib.h"
#include <string_view>

namespace ott_demo {
constexpr int kWidth = 1120;
constexpr int kHeight = 426;
constexpr Color kPanel{28, 34, 38, 255};
constexpr Color kMuted{163, 176, 184, 255};
constexpr Color kYellow{255, 211, 36, 255};
constexpr Color kInk{24, 30, 34, 255};
constexpr Color kLine{60, 70, 77, 255};
constexpr Color kColors[]{
    {255, 158, 60, 255},
    {148, 224, 89, 255},
    {255, 216, 50, 255}
};

struct Audio {
    Engine engine_;
    std::atomic<float> params_[Total]{};
    std::atomic<float> levels_[3]{};
    std::atomic<float> dynamics_[3]{};
    std::atomic<float> peak_{};
    std::atomic<bool> mute_{};
    float volume_{};

    void Publish(Params const& p) {
        for (int i = 0; i < Total; ++i)
            params_[i].store(p[i], std::memory_order_relaxed);
    }

    void Process(float const* in, float* out, unsigned count) {
        Params p;
        for (int i = 0; i < Total; ++i)
            p[i] = params_[i].load(std::memory_order_relaxed);
        engine_.Configure(p);
        float peak = 0;
        float target = mute_.load() ? 0.f : 1.f;
        for (unsigned i = 0; i < count; ++i) {
            float sample = engine_.Tick(in ? in[i] : 0);
            volume_ += std::clamp(target - volume_, -.005f, .0002f);
            float y = sample * volume_;
            peak = std::max(peak, std::abs(y));
            out[2 * i] = out[2 * i + 1] = std::clamp(y, -1.f, 1.f);
        }
        for (int i = 0; i < 3; ++i) {
            levels_[i].store(engine_.levels_[i]);
            dynamics_[i].store(engine_.dynamics_[i]);
        }
        peak_.store(std::max(peak, peak_.load() * .95f));
    }
};

void Callback(ma_device* device, void* out, void const* in, ma_uint32 count) {
    static_cast<Audio*>(device->pUserData)->Process(static_cast<float const*>(in), static_cast<float*>(out), count);
}

void Text(char const* text, int x, int y, int size, Color color) {
    DrawText(text, x - MeasureText(text, size) / 2, y, size, color);
}

bool Hover(int x, int y, int w, int h) {
    return CheckCollisionPointRec(GetMousePosition(), {float(x), float(y), float(w), float(h)});
}

bool Button(int x, int y, int w, char const* text, bool on) {
    bool hover = Hover(x, y, w, 26);
    DrawRectangle(x, y, w, 26, on ? kYellow : (hover ? kMuted : kLine));
    Text(text, x + w / 2, y + 6, 14, on || hover ? kInk : RAYWHITE);
    return hover && IsMouseButtonPressed(MOUSE_BUTTON_LEFT);
}

struct Panel {
    Params p_ = kDefault;
    int active_ = -1;
    int start_{};
    float initial_{};

    void Value(int id, int x, int y, int w, float lo, float hi, Color color, char const* format, bool log = false,
               bool knob = false) {
        int height = knob ? 67 : 28;
        bool hover = Hover(x - w / 2, y, w, height);
        auto& v = p_[id];
        auto norm = [&](float t) { return log ? std::log(t / lo) / std::log(hi / lo) : (t - lo) / (hi - lo); };
        if (hover && IsMouseButtonPressed(MOUSE_BUTTON_LEFT)) {
            active_ = id;
            start_ = GetMouseY();
            initial_ = norm(v);
        }
        float wheel = hover ? GetMouseWheelMove() : 0;
        if (hover && IsMouseButtonPressed(MOUSE_BUTTON_RIGHT))
            v = kDefault[id];
        if (active_ == id || wheel != 0) {
            float t = active_ == id ? initial_ + (start_ - GetMouseY()) / 180.f : norm(v) + wheel * .015f;
            t = std::clamp(t, 0.f, 1.f);
            v = log ? lo * std::pow(hi / lo, t) : lo + (hi - lo) * t;
        }
        v = std::clamp(v, lo, hi);
        float t = norm(v);
        if (knob) {
            Vector2 center{float(x), float(y + 22)};
            DrawRing(center, 16, 20, 135, 405, 48, kLine);
            DrawRing(center, 16, 20, 135, 135 + 270 * t, 48, color);
            float angle = (135 + 270 * t) * DEG2RAD;
            DrawLineEx(center, {x + 14 * std::cos(angle), y + 22 + 14 * std::sin(angle)}, 3, RAYWHITE);
        }
        else {
            DrawRectangle(x - w / 2, y, w, 26, hover || active_ == id ? kLine : Color{37, 45, 50, 255});
            DrawRectangle(x - w / 2, y + 24, int(w * t), 2, color);
        }
        Text(id < Low && id % Count == Down && v >= 100 ? "1 : INF" : TextFormat(format, v), x, y + (knob ? 48 : 5), 16,
             hover ? WHITE : color);
    }

    void Draw(Audio& audio, bool live, bool preview) {
        if (!IsMouseButtonDown(MOUSE_BUTTON_LEFT))
            active_ = -1;
        ClearBackground(kPanel);
        DrawRectangle(0, 0, kWidth, 42, kYellow);
        DrawText("OTT", 18, 6, 30, kInk);
        DrawText("MULTIBAND DYNAMICS", 100, 14, 16, kInk);
        Text(preview ? "TEST SIGNAL"
             : live  ? "DEFAULT MIC   >   DEFAULT SPEAKERS"
                     : "AUDIO OFFLINE",
             572, 13, 16, kInk);
        if (Button(834, 8, 74, "RESET", false))
            p_ = kDefault;
        if (Button(918, 8, 86, "BYPASS", p_[Bypass]))
            p_[Bypass] = 1 - p_[Bypass];
        if (Button(1014, 8, 88, "MUTE", audio.mute_.load()) || IsKeyPressed(KEY_SPACE))
            audio.mute_.store(!audio.mute_.load());
        Text("SPLIT / Hz", 70, 60, 16, kMuted);
        Text("INPUT", 174, 60, 16, kMuted);
        Text("BELOW", 273, 60, 16, kMuted);
        Text("BAND LEVEL   /   dB", 480, 60, 16, kMuted);
        Text("ABOVE", 683, 60, 16, kMuted);
        Text("ATT / REL", 790, 60, 16, kMuted);
        Text("OUTPUT", 897, 60, 16, kMuted);
        DrawRectangle(953, 42, 167, 340, Color{34, 41, 46, 255});
        for (int i = 2; i >= 0; --i) {
            int y = 88 + (2 - i) * 88;
            int base = i * Count;
            Color color = kColors[i];
            DrawLine(16, y - 5, 936, y - 5, kLine);
            DrawRectangle(17, y + 6, 4, 62, color);
            Text(i == 2 ? "HIGH" : i == 1 ? "MID" : "LOW", 56, y + 12, 16, color);
            if (Button(91, y + 6, 27, "S", int(p_[Solo]) & (1 << i)))
                p_[Solo] = float(int(p_[Solo]) ^ (1 << i));
            if (i != 1)
                Value(i ? High : Low, 72, y + 41, 90, i ? 600 : 25, i ? 16000 : 550, color, "%.1f", true);
            Value(base + Input, 174, y + 4, 94, -24, 24, color, "%+.1f dB", false, true);
            Value(base + Below, 273, y + 6, 94, -80, 0, color, "%.1f dB");
            Value(base + Up, 273, y + 41, 94, 1, 20, color, "1 : %.2f", true);
            Value(base + Above, 683, y + 6, 94, -80, 0, color, "%.1f dB");
            Value(base + Down, 683, y + 41, 94, 1, 100, color, "1 : %.1f", true);
            if (p_[base + Above] < p_[base + Below]) {
                if (active_ == base + Above || Hover(636, y + 6, 94, 28))
                    p_[base + Below] = p_[base + Above];
                else
                    p_[base + Above] = p_[base + Below];
            }
            Value(base + Attack, 790, y + 6, 98, .1f, 500, color, "%.1f ms", true);
            Value(base + Release, 790, y + 41, 98, 1, 3000, color, "%.0f ms", true);
            Value(base + Output, 897, y + 4, 94, -24, 24, color, "%+.1f dB", false, true);
            auto pos = [](float db) { return 334 + int(std::clamp(db + 80, 0.f, 80.f) * 3.6f); };
            int low = pos(p_[base + Below]);
            int high = pos(p_[base + Above]);
            DrawRectangle(334, y + 6, 288, 62, kInk);
            DrawRectangle(334, y + 6, low - 334, 62, Color{61, 46, 41, 255});
            DrawRectangle(high, y + 6, 622 - high, 62, Color{28, 58, 65, 255});
            for (int j = 0; j <= 8; ++j)
                DrawLine(334 + j * 36, y + 6, 334 + j * 36, y + 68, kLine);
            DrawRectangle(334, y + 14, pos(audio.levels_[i].load()) - 334, 12, color);
            DrawLine(low, y + 6, low, y + 68, kMuted);
            DrawLine(high, y + 6, high, y + 68, kMuted);
            DrawRectangle(433, y + 36, 90, 25, kInk);
            float gain = audio.dynamics_[i].load();
            Text(TextFormat("%+.1f dB", gain), 478, y + 40, 18, color);
        }
        for (int j = 0; j <= 8; ++j)
            Text(TextFormat("%d", 80 - j * 10), 334 + j * 36, 350, 12, kMuted);
        for (int j = 0; j < 3; ++j)
            Text(j == 0 ? "MASTER" : j == 1 ? "TIME" : "AMOUNT", 1019, 59 + j * 104, 16, kMuted);
        Value(Trim, 1019, 79, 100, -36, 12, kYellow, "%+.1f dB", false, true);
        Value(Time, 1019, 183, 100, 10, 1000, kYellow, "%.0f %%", true, true);
        Value(Amount, 1019, 287, 100, 0, 100, kYellow, "%.0f %%", false, true);
        float peak = Db(audio.peak_.load());
        int height = int(std::clamp(peak + 60, 0.f, 60.f) * 4.5f);
        DrawRectangle(1080, 65, 16, 270, kInk);
        DrawRectangle(1080, 335 - height, 16, height, peak > 0 ? RED : kColors[1]);
        Text(peak > 0 ? "CLIP" : "OUT", 1088, 345, 12, peak > 0 ? RED : kMuted);
        DrawRectangle(0, 378, kWidth, 48, kInk);
        if (Button(17, 389, 124, p_[Knee] ? "SOFT KNEE" : "HARD KNEE", p_[Knee]))
            p_[Knee] = 1 - p_[Knee];
        if (Button(151, 389, 84, p_[Rms] ? "RMS" : "PEAK", p_[Rms]))
            p_[Rms] = 1 - p_[Rms];
        DrawText("Drag vertically / wheel     Right click to reset     S = solo     Space = mute", 265, 396, 14,
                 kMuted);
        Text("48 kHz", 1066, 395, 16, kYellow);
        audio.Publish(p_);
    }
};
} // namespace ott_demo

int main(int argc, char** argv) {
    using namespace ott_demo;
    bool preview = argc > 1 && std::string_view(argv[1]) == "--preview";
    SetConfigFlags(FLAG_MSAA_4X_HINT);
    InitWindow(kWidth, kHeight, "OTT - Three Band Dynamics");
    SetTargetFPS(60);
    Audio audio;
    for (auto& level : audio.levels_)
        level.store(-120);
    Panel panel;
    audio.Publish(panel.p_);
    ma_device device{};
    auto config = ma_device_config_init(ma_device_type_duplex);
    config.capture.format = ma_format_f32;
    config.capture.channels = 1;
    config.playback.format = ma_format_f32;
    config.playback.channels = 2;
    config.sampleRate = kRate;
    config.periodSizeInMilliseconds = 10;
    config.dataCallback = Callback;
    config.pUserData = &audio;
    bool ready = !preview && ma_device_init(nullptr, &config, &device) == MA_SUCCESS;
    bool live = ready && ma_device_start(&device) == MA_SUCCESS;
    if (preview) {
        float in[480];
        float out[960];
        for (int j = 0; j < 100; ++j) {
            for (int i = 0; i < 480; ++i) {
                float t = (480 * j + i) * 2 * PI / kRate;
                in[i] = .08f * std::sin(60 * t) + .01f * std::sin(700 * t) + .003f * std::sin(6000 * t);
            }
            audio.Process(in, out, 480);
        }
    }
    while (!WindowShouldClose()) {
        BeginDrawing();
        panel.Draw(audio, live, preview);
        EndDrawing();
        if (preview) {
            TakeScreenshot("ott.png");
            break;
        }
    }
    if (ready)
        ma_device_uninit(&device);
    CloseWindow();
}
