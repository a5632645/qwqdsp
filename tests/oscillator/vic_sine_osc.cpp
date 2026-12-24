#include <qwqdsp/oscillator/vic_sine_osc.hpp>
#include <cmath>
#include <complex>
#include <numbers>

using namespace qwqdsp_oscillator;

bool CheckFlip() {
    VicSineOscT<true> hz, radians;
    hz.Reset(0.7f);
    radians.Reset(0.7f);
    double phase = 0.7;
    for (float f : {24000.f, -23999.f, 12000.f, 12001.f, 0.f, -12001.f, -12000.f, -24000.f, 440.f}) {
        double w = f * std::numbers::pi / 24000;
        hz.SetFreq(f, 48000.f);
        radians.SetFreq(float(w));
        phase += w;
        auto expected = std::polar(1.f, float(phase));
        for (auto* osc : {&hz, &radians}) {
            float sine = osc->Tick();
            if (sine != osc->Sine() || !(std::abs(osc->GetCpx() - expected) < 2e-6f)) return false;
        }
    }
    return true;
}

template <bool kFlip>
bool CheckNewton() {
    VicSineOscT<kFlip, 7> automatic;
    VicSineOscT<kFlip> manual;
    for (int i = 0; i < 10000; ++i) {
        if (i == 31) {
            automatic.Reset(0.4f);
            manual.Reset(0.4f);
        }
        if (i == 89) {
            automatic.Reset();
            manual.Reset();
        }
        int start = i >= 89 ? 89 : (i >= 31 ? 31 : 0);
        float f = kFlip && i % 2 ? 23999.f : 440.f;
        automatic.SetFreq(f, 48000.f);
        manual.SetFreq(f, 48000.f);
        manual.Tick();
        if ((i - start + 1) % 7 == 0) manual.KeepAmpNewton();
        float sine = automatic.Tick();
        if (sine != manual.Sine() || automatic.Cosine() != manual.Cosine()) return false;
        if (!(std::abs(std::norm(automatic.GetCpx()) - 1.f) < 4e-6f)) return false;
    }
    return true;
}

int main() {
    if (!CheckFlip()) return 1;
    if (!CheckNewton<false>()) return 2;
    if (!CheckNewton<true>()) return 3;
}
