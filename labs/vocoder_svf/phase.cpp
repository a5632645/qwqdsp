#include "instrumented.hpp"
#include <cstdio>
#include <fstream>
#include <filesystem>
#include <omp.h>
using namespace vocoder_svf::detail;
using Complex = std::complex<double>;
using Samples = std::vector<float>;
constexpr double kTau = 2 * std::numbers::pi;
constexpr int kFs = 48000;
constexpr int kBins = 44001;
struct Config {
    int range;
    int bias;
};
constexpr Config kConfigs[] = {{60,30},{60,24},{60,18},{48,24},{36,18},{60,12},{60,15},{60,21}};
constexpr int kProbes[] = {110,220,330,440,660,880,1100,1540,2200,3190,4400,6160,8800};

struct Metrics {
    double power{};
    double square{};
    double maximum{};
    double side{};
    double error{};
    double reference{};
    std::vector<double> hist = std::vector<double>(kBins);

    void Add(Metrics const& other) {
        power += other.power;
        square += other.square;
        maximum = std::max(maximum, other.maximum);
        side += other.side;
        error += other.error;
        reference += other.reference;
        for (int j=0;j<kBins;++j) hist[j] += other.hist[j];
    }

    void Print(std::ostream& out) const {
        double sum = 0;
        int j = 0;
        for (;j<kBins;++j) {
            sum += hist[j];
            if (sum >= power*.95) break;
        }
        out << ',' << std::sqrt(square/power) << ',' << (j>=20000 ? j-19800 : j*.01) << ',' << maximum
            << ',' << 100*side/power << ',' << 100*std::sqrt(error/reference) << '\n';
    }
};

Metrics Measure(Samples const& speech, int freq, int order, Config cfg) {
    int const size = int(speech.size());
    Samples probe(size);
    Samples real(size);
    Samples imag(size);
    Samples target(size);
    double const omega = kTau*freq/kFs;
    for (int q=0;q<2;++q) {
        Vocoder v;
        v.Init();
        v.gain = std::pow(10.,cfg.bias/20.);
        v.minimum = std::pow(10.,(cfg.bias-cfg.range)/20.);
        auto const& edges = v.Edges();
        v.band = int(std::upper_bound(edges.begin(),edges.end(),freq)-edges.begin())-1;
        v.targets = target.data();
        v.probe = probe.data();
        for (int i=0;i<size;++i) probe[i] = q ? std::sin(i*omega) : std::cos(i*omega);
        v.Process(speech.data(),q ? imag.data() : real.data(),size,order,110,20,nullptr);
    }
    Metrics m;
    double peak = 0;
    for (int i=0;i<size;++i) peak = std::max(peak,std::hypot(double(real[i]),double(imag[i])));
    Complex const step = std::polar(1.,-omega);
    Complex rot = 1.;
    Complex prev{};
    Complex coherent{};
    for (int i=0;i<size;++i) {
        Complex const z = Complex(real[i],imag[i])*rot;
        rot *= step;
        double const a = std::abs(z);
        double const w = a*a;
        if (!std::isfinite(w)) std::abort();
        if (i>kFs/10) {
            m.error += (a-target[i])*(a-target[i]);
            m.reference += double(target[i])*target[i];
            if (a>peak*.01 && std::abs(prev)>peak*.01) {
                double const hz = std::abs(std::arg(z*std::conj(prev)))*kFs/kTau;
                m.hist[hz>=200 ? 19800+int(hz+.5) : int(hz*100+.5)] += w;
                m.maximum = std::max(m.maximum,hz);
                m.square += w*hz*hz;
                m.power += w;
                coherent += a*z;
            }
        }
        prev = z;
    }
    // Energy orthogonal to an AM-only reference with the measured envelope.
    m.side = m.power - std::norm(coherent)/m.power;
    return m;
}

int main(int argc, char**) {
    std::filesystem::current_path("results/phase");
    Samples speech(std::filesystem::file_size("speech.f32")/sizeof(float));
    std::ifstream in("speech.f32",std::ios::binary);
    in.read(reinterpret_cast<char*>(speech.data()),speech.size()*sizeof(float));
    bool const extra = argc > 1;
    if (extra) {
        for (int c=0;c<8;++c) {
            Vocoder v;
            v.Init();
            auto const cfg = kConfigs[c];
            v.gain = std::pow(10.,cfg.bias/20.);
            v.minimum = std::pow(10.,(cfg.bias-cfg.range)/20.);
            Samples audio(speech.size());
            v.Process(speech.data(),audio.data(),audio.size(),3,110,20,nullptr);
            std::ofstream file(std::string(1,char('A'+c))+".f32",std::ios::binary);
            file.write(reinterpret_cast<char const*>(audio.data()),audio.size()*sizeof(float));
        }
    }
    std::ofstream out(extra ? "bias.csv" : "speech.csv");
    out << "order,config,hz,rms_hz,p95_hz,max_hz,phase_residual_pct,env_nrmse_pct\n";
    for (int order : {3,0,1,2}) {
        if (extra && order != 3) continue;
        int const first = extra ? 5 : 0;
        int const count = extra ? 3 : 5;
        std::array<std::array<Metrics,std::size(kProbes)>,8> data;
        #pragma omp parallel for num_threads(4) schedule(dynamic)
        for (int j=0;j<count*int(std::size(kProbes));++j) {
            int const i = j/count;
            int const c = first+j%count;
            data[c][i] = Measure(speech,kProbes[i],order,kConfigs[c]);
        }
        for(int c=first;c<first+count;++c) {
            Metrics total;
            for(int i=0;i<int(std::size(kProbes));++i) {
                total.Add(data[c][i]);
                out << kOrders[order] << ',' << char('A'+c) << ',' << kProbes[i];
                data[c][i].Print(out);
            }
            out << kOrders[order] << ',' << char('A'+c) << ",all";
            total.Print(out);
        }
        out.flush();
        std::printf("N=%d complete\n",kOrders[order]);
    }
}


