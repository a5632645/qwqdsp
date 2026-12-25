#include <cassert>
#include <cstddef>
#include <mutex>
#include <numbers>
#include <span>

#include "raylib.h"
#include "slider.hpp"

#include "qwqdsp/oscillator/blit.hpp"
#include "qwqdsp/oscillator/blit_pwm.hpp"
#include "qwqdsp/oscillator/dsf.hpp"

static constexpr int kWidth = 500;
static constexpr int kHeight = 130;
static constexpr float kFs = 48000.0f;

enum Waveform {
    Impluse = 0,
    OddImpluse,
    Sawtooth,
    Square,
    Triangle,
    Sine,
    PwmImpluse,
    PWM,
    DsfClassic,
    DsfDampedCos,
    DsfDampedSin,
    DsfOnePoleAllpass,
    DsfTwoPole,
    DsfTwoPoleAllpass,
    NumWaveforms
};
static constexpr const char* kWaveformNames[]{
    "impluse",
    "odd impluse",
    "saw",
    "square",
    "triangle",
    "sine",
    "pwm_impluse",
    "pwm",
    "dsf",
    "dsf_cos",
    "dsf_sin",
    "dsf_1ap",
    "dsf_2p",
    "dsf_2ap"
};

static Waveform waveform = Waveform::Sawtooth;
static qwqdsp_oscillator::Blit dsp;
static qwqdsp_oscillator::BlitPWM dsp2;
static qwqdsp_oscillator::DSFClassic<> dsf_classic;
static qwqdsp_oscillator::DSFDampedCos<> dsf_cos;
static qwqdsp_oscillator::DSFDampedSin<> dsf_sin;
static qwqdsp_oscillator::DSFOnePoleAllpass<> dsf_one_pole_allpass;
static qwqdsp_oscillator::DSFTwoPole<> dsf_two_pole;
static qwqdsp_oscillator::DSFTwoPoleAllpass<> dsf_two_pole_allpass;
static float dsf_classic_gain = 1.0f;
static float dsf_cos_gain = 1.0f;
static float dsf_sin_gain = 1.0f;
static float dsf_one_pole_allpass_gain = 1.0f;
static float dsf_two_pole_gain = 1.0f;
static float dsf_two_pole_allpass_gain = 1.0f;
static std::mutex param_mutex;

// Keep the peak searches outside the audio callback.
static void UpdateDsfNormalization() {
    dsp2.PrepareImpulse();
    dsf_classic_gain = dsf_classic.NormalizeGain();
    dsf_cos_gain = dsf_cos.NormalizeGain();
    dsf_sin_gain = dsf_sin.NormalizeGain();
    dsf_one_pole_allpass_gain = dsf_one_pole_allpass.NormalizeGain();
    dsf_two_pole_gain = dsf_two_pole.NormalizeGain();
    dsf_two_pole_allpass_gain = dsf_two_pole_allpass.NormalizeGain();
}

static void AudioInputCallback(void* _buffer, unsigned int frames) {
    struct T {
        float l;
        float r;
    };
    std::span buffer{reinterpret_cast<T*>(_buffer), frames};
    std::lock_guard lock(param_mutex);

    switch (waveform) {
    case Impluse:
        for (auto& s : buffer) {
            s.l = dsp.Impluse();
            s.r = s.l;
        }
        break;
    case OddImpluse:
        for (auto& s : buffer) {
            s.l = dsp.OddImpluse();
            s.r = s.l;
        }
        break;
    case Sawtooth:
        for (auto& s : buffer) {
            s.l = dsp.Sawtooth();
            s.r = s.l;
        }
        break;
    case Square:
        for (auto& s : buffer) {
            s.l = dsp.Sqaure();
            s.r = s.l;
        }
        break;
    case Triangle:
        for (auto& s : buffer) {
            s.l = dsp.Triangle();
            s.r = s.l;
        }
        break;
    case Sine:
        for (auto& s : buffer) {
            s.l = dsp.Sine();
            s.r = s.l;
        }
        break;
    case PwmImpluse:
        for (auto& s : buffer) {
            s.l = dsp2.Impluse();
            s.r = s.l;
        }
        break;
    case PWM:
        for (auto& s : buffer) {
            s.l = dsp2.PWM();
            s.r = s.l;
        }
        break;
    case DsfClassic: {
        float const gain = dsf_classic_gain;
        for (auto& s : buffer) {
            s.l = dsf_classic.Tick().real() * gain;
            s.r = s.l;
        }
        break;
    }
    case DsfDampedCos: {
        float const gain = dsf_cos_gain;
        for (auto& s : buffer) {
            s.l = dsf_cos.Tick().real() * gain;
            s.r = s.l;
        }
        break;
    }
    case DsfDampedSin: {
        float const gain = dsf_sin_gain;
        for (auto& s : buffer) {
            s.l = dsf_sin.Tick().imag() * gain;
            s.r = s.l;
        }
        break;
    }
    case DsfOnePoleAllpass: {
        float const gain = dsf_one_pole_allpass_gain;
        for (auto& s : buffer) {
            s.l = dsf_one_pole_allpass.Tick().real() * gain;
            s.r = s.l;
        }
        break;
    }
    case DsfTwoPole: {
        float const gain = dsf_two_pole_gain;
        for (auto& s : buffer) {
            s.l = dsf_two_pole.Tick().real() * gain;
            s.r = s.l;
        }
        break;
    }
    case DsfTwoPoleAllpass: {
        float const gain = dsf_two_pole_allpass_gain;
        for (auto& s : buffer) {
            s.l = dsf_two_pole_allpass.Tick().real() * gain;
            s.r = s.l;
        }
        break;
    }
    default:
        assert(false);
    }
}

int main(void) {
    InitWindow(kWidth, kHeight, "simple blit oscillator");

    InitAudioDevice();
    SetAudioStreamBufferSizeDefault(512);
    AudioStream stream = LoadAudioStream(48000, 32, 2);
    SetAudioStreamCallback(stream, AudioInputCallback);
    PlayAudioStream(stream);
    
    Rectangle dsf_bound;
    dsf_bound.x = 0;
    dsf_bound.y = 0;
    dsf_bound.width = 100;
    dsf_bound.height = 50;

    Knob w;
    w.on_value_change = [](float v) {
        std::lock_guard lock(param_mutex);
        dsp.SetW(v);
        dsp2.SetW(v);
        dsf_classic.SetW0(v);
        dsf_cos.SetW0(v);
        dsf_sin.SetW0(v);
        dsf_one_pole_allpass.SetW0(v);
        dsf_two_pole.SetW0(v);
        dsf_two_pole_allpass.SetW0(v);
        UpdateDsfNormalization();
    };
    w.set_bound(dsf_bound);
    w.set_range(0.0f, 3.14f, 0.001f, 0.01f);
    w.set_bg_color(BLACK);
    w.set_fore_color(RAYWHITE);
    w.set_title("w");

    Knob N;
    N.on_value_change = [](float v) {
        std::lock_guard lock(param_mutex);
        dsp.SetNLimit(v);
        dsp2.SetNLimit(v);
        auto const dsf_n = static_cast<uint32_t>(v);
        dsf_classic.SetN(dsf_n);
        dsf_cos.SetN(dsf_n);
        dsf_sin.SetN(dsf_n);
        dsf_one_pole_allpass.SetN(dsf_n);
        dsf_two_pole.SetN(dsf_n);
        dsf_two_pole_allpass.SetN(dsf_n);
        UpdateDsfNormalization();
    };
    dsf_bound.x += dsf_bound.width;
    N.set_bound(dsf_bound);
    N.set_range(1.0f, 1024.0f, 1.0f, 128.0f);
    N.set_bg_color(BLACK);
    N.set_fore_color(RAYWHITE);
    N.set_title("n");

    Knob amp;
    amp.on_value_change = [](float v) {
        std::lock_guard lock(param_mutex);
        dsp.SetAmp(v);
        dsp2.SetAmp(v);
        dsf_classic.SetAmpFactor(v);
        dsf_cos.SetAmpFactor(v);
        dsf_sin.SetAmpFactor(v);
        dsf_one_pole_allpass.SetAmpFactor(v);
        dsf_two_pole.SetAmpFactor(v);
        dsf_two_pole_allpass.SetAmpFactor(v);
        UpdateDsfNormalization();
    };
    dsf_bound.x += dsf_bound.width;
    amp.set_bound(dsf_bound);
    amp.set_range(0.0f, 1.0f, 0.01f, 0.99f);
    amp.set_bg_color(BLACK);
    amp.set_fore_color(RAYWHITE);
    amp.set_title("amp");
    
    Knob space;
    space.on_value_change = [](float v) {
        std::lock_guard lock(param_mutex);
        dsf_classic.SetWSpace(v);
        dsf_cos.SetWSpace(v);
        dsf_sin.SetWSpace(v);
        dsf_one_pole_allpass.SetWSpace(v);
        dsf_two_pole.SetWSpace(v);
        dsf_two_pole_allpass.SetWSpace(v);
        UpdateDsfNormalization();
    };
    dsf_bound.x += dsf_bound.width;
    space.set_bound(dsf_bound);
    space.set_range(0.0f, 3.14f, 0.001f, 0.01f);
    space.set_bg_color(BLACK);
    space.set_fore_color(RAYWHITE);
    space.set_title("space");

    Knob angle;
    angle.on_value_change = [](float v) {
        std::lock_guard lock(param_mutex);
        dsp2.SetPWM(v / std::numbers::pi_v<float>);
        dsp2.PrepareImpulse();
        dsf_cos.SetPoleAngle(v);
        dsf_sin.SetPoleAngle(v);
        dsf_two_pole.SetPoleAngle(v);
        dsf_two_pole_allpass.SetPoleAngle(v);
        UpdateDsfNormalization();
    };
    dsf_bound.x += dsf_bound.width;
    angle.set_bound(dsf_bound);
    angle.set_range(0.0f, 3.14f, 0.001f, 1.57f);
    angle.set_bg_color(BLACK);
    angle.set_fore_color(RAYWHITE);
    angle.set_title("angle");

    dsf_bound.y = dsf_bound.height + 10;
    auto waveform_bound = dsf_bound;
    waveform_bound.width = GetScreenWidth();
    waveform_bound.height = 30;
    size_t const num_waveforms = static_cast<size_t>(NumWaveforms);
    size_t const num_cols = (num_waveforms + 1) / 2;
    float const each_width = waveform_bound.width / static_cast<float>(num_cols);
    float const row_height = waveform_bound.height;
    
    SetTargetFPS(30);
    while (!WindowShouldClose()) {
        BeginDrawing();
        {
            ClearBackground(BLACK);

            w.display();
            N.display();
            amp.display();
            space.display();
            angle.display();

            auto mouse_pos = GetMousePosition();
            for (size_t i = 0; i < num_waveforms; ++i) {
                float x = (i % num_cols) * each_width;
                float y = waveform_bound.y + (i / num_cols) * row_height;
                float w = each_width - 2;
                float h = row_height;
                if (CheckCollisionPointRec(mouse_pos, Rectangle{x,y,w,h}) && IsMouseButtonPressed(MOUSE_LEFT_BUTTON)) {
                    std::lock_guard lock(param_mutex);
                    waveform = static_cast<Waveform>(i);
                }

                if (i != waveform) {
                    DrawRectangleLines(x, y, w, h, WHITE);
                    DrawText(kWaveformNames[i], x, y, 12, WHITE);
                }
                else {
                    DrawRectangle(x, y, w, h, WHITE);
                    DrawText(kWaveformNames[i], x, y, 12, BLACK);
                }
            }
        }
        EndDrawing();
    }

    UnloadAudioStream(stream);
    CloseAudioDevice();
    CloseWindow();
}
