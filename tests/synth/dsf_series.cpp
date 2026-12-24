#include <qwqdsp/oscillator/dsf.hpp>
#include <cstdio>
#include <random>

namespace {
using namespace qwqdsp_oscillator;
using Mode = DSF<>::Normalization;
constexpr double kTau = 2 * std::numbers::pi;
constexpr double kUnit = kTau / 0x1p32;
int failures = 0;
double peak = 0;

void Check(bool ok, const char* name) {
    if (!ok && ++failures <= 10) std::printf("FAIL %s\n", name);
}

struct Reference {
    std::complex<double> value{};
    double sum{}, norm{};
};

Reference Direct(double u, double v, double ratio, double count) {
    Reference ref;
    double amplitude = 1;
    for (unsigned i = 0; i < count; ++i) {
        double a = amplitude * std::min(1.0, count - i);
        ref.value += a * std::polar(1.0, u + i * v);
        ref.sum += std::abs(a);
        ref.norm = std::hypot(ref.norm, a);
        amplitude *= ratio;
    }
    return ref;
}

void Compare(DSF<>& osc, const Reference& ref, const char* name) {
    double const gain = ref.sum ? 1 / ref.sum : 0;
    double const rms = ref.norm ? 1 / ref.norm : 0;
    Check(std::abs(osc.PeakGain() - gain) <= 1e-6 * gain + 1e-45, "peak gain");
    Check(std::abs(osc.RmsGain() - rms) <= 1e-6 * rms + 1e-45, "RMS gain");
    for (auto mode : {Mode::None, Mode::Peak, Mode::RMS}) {
        if (mode == Mode::None && ref.sum > 1e37) continue;
        auto copy = osc;
        copy.SetNormalization(mode);
        auto real = copy;
        auto imag = copy;
        std::complex<double> value = copy.Tick();
        double factor = mode == Mode::None ? 1 : mode == Mode::Peak ? gain : rms;
        double error = std::abs(value - factor * ref.value) / std::max(1.0, factor * ref.sum);
        peak = std::max(peak, error);
        if (!(error < 6e-6) && failures < 10)
            std::printf("error %.8g n=%g got=(%g,%g) target=(%g,%g)\n", error, osc.GetPartialCount(),
                        value.real(), value.imag(), factor*ref.value.real(), factor*ref.value.imag());
        Check(error < 6e-6, name);
        double tolerance = 1e-6 * std::max(1.0, factor * ref.sum);
        Check(std::abs(real.TickReal() - value.real()) < tolerance &&
              std::abs(imag.TickImag() - value.imag()) < tolerance, "projection");
    }
    osc.Tick();
}

void Boundaries() {
    DSFClassic<> classic;
    DSFComplexFactor<> complex;
    classic.SetW0(0);
    classic.SetWSpace(0);
    classic.SetN(1024);
    classic.SetAmpFactor(1);
    Check(classic.Tick().real() == 1024 && classic.NormalizeGain() == 1.f/1024, "equal");
    complex.SetAmpPhase(0.2);
    complex.SetAmpGain(0.8f);
    complex.SetN(3);
    Check(std::abs(std::complex<double>(complex.Tick()) - Direct(0,0.2,0.8,3).value) < 1e-6, "legacy");
    DSF<> osc;
    osc.SetN(10);
    osc.SetOmega(0.25f,1);
    Check(osc.GetN() == 3, "last in band");
    osc.SetOmega(2,1.5f);
    Check(osc.GetN() == 1, "carrier only");
    osc.SetFreq(6000,6000,48000);
    Check(osc.GetN() == 3, "strict Nyquist");
    osc.SetFreq(24000,0,48000);
    Check(osc.GetN() == 0 && osc.Tick() == std::complex<float>{}, "out of band");
    osc.SetFreq(0,0,48000);
    Check(osc.GetN() == 10, "restore count");
    osc.SetN(0);
    Compare(osc, {}, "silence");
    osc.SetFreq(3000,6000,48000);
    osc.SetAmpFactor(0.75f);
    osc.SetSmoothBandlimit(true);
    osc.SetN(10);
    osc.Reset();
    Check(osc.GetPartialCount() == 3.5, "Nyquist fade");
    Compare(osc, Direct(kTau/16,kTau/8,0.75,3.5), "fade");
    osc.SetPartialCount(3.25);
    Check(osc.GetPartialCount() == 3.125, "combined fade");
    Compare(osc, Direct(kTau/8,kTau/4,0.75,3.125), "combined fade");
    osc.SetFreq(21000,6000,48000);
    for (auto mode : {Mode::Peak, Mode::RMS}) {
        osc.Reset();
        osc.SetNormalization(mode);
        Check(std::abs(std::abs(osc.Tick()) - 0.5f) < 1e-6f, "carrier fade");
    }
    osc.SetSmoothBandlimit(false);
    Check(std::abs(std::abs(osc.Tick()) - 1.0f) < 1e-6f, "disable fade");
    osc.SetFreq(0,0,48000);
    osc.SetN(100000);
    osc.SetAmpFactor(2);
    osc.SetNormalization(Mode::Peak);
    osc.Reset();
    Check(osc.TickReal() == 1, "normalized overflow");
    osc.SetAmpFactor(-1);
    Check(std::abs(osc.Tick()) < 1e-6f, "even alternating sum");
    DSF<TableSine<float, 8, CubicInterpolation, true>> cubic;
    cubic.SetN(8);
    cubic.SetAmpFactor(0.75f);
    cubic.Reset(0.375, -0.25);
    Check(std::abs(std::complex<double>(cubic.Tick()) - Direct(0.375,-0.25,0.75,8).value) < 1e-6,
          "custom table");
}

void Singularities() {
    DSF<> osc;
    for (float a : {0.f,-1.f,1.f,0.99999994f,1.00000012f,-0.99f,1.5f}) {
        osc.SetAmpFactor(a);
        for (double n : {0.25,1.,1.5,2.,7.75,32.,255.,256.5,1024.}) {
            osc.SetPartialCount(n);
            for (double v : {0.,kUnit,-kUnit,0.0001,-0.0001,0.04,2.9,std::numbers::pi}) {
                osc.Reset(-0.25,v);
                Compare(osc, Direct(-0.25, std::round(v/kUnit)*kUnit, a, n), "near singularity");
            }
        }
    }
}

void Modulation() {
    DSF<> osc;
    std::mt19937 rng(123);
    uint32_t u = 0, v = 0;
    for (int i=0; i<4096; ++i) {
        uint32_t base = rng()%16000;
        uint32_t spacing = rng()%1200;
        uint32_t offset = rng();
        double count = (rng()%512)*0.25;
        float a = float(int(rng()%2201)-1100)/1000;
        osc.SetFreq(float(base),float(spacing),65536);
        osc.SetAmpFactor(a, int32_t(offset)*kUnit);
        osc.SetPartialCount(count);
        if (spacing) count = std::min(count, std::ceil((32768.-base)/spacing));
        Check(count == osc.GetPartialCount(), "modulated count");
        u += base << 16;
        v += spacing << 16;
        Compare(osc, Direct(u*kUnit,(v+offset)*kUnit,a,count), "modulation");
    }
}
}

int main() {
    Boundaries();
    Singularities();
    Modulation();
    std::printf("peak scaled error %.6g, failures %d\n", peak, failures);
    return failures != 0;
}
