#include "vocoder_svf_dsp.hpp"
#include <fstream>
#include <filesystem>
using namespace vocoder_svf::detail;
using Complex = std::complex<double>;
constexpr double kTau = 2*std::numbers::pi;
constexpr int kFs = 48000;
constexpr int kBand = 10;

template<int Pairs>
void Sweep(std::ofstream& out, std::ofstream& map) {
    constexpr int kOrder = 4*Pairs;
    auto const edges = design::MakeEdges();
    double const w1 = kTau*edges[kBand]/kFs;
    double const w2 = kTau*edges[kBand+1]/kFs;
    double const lo = std::tan(w1/2);
    double const hi = std::tan(w2/2);
    std::array<float,6> damping{};
    for(int j=0;j<Pairs;++j) {
        damping[j] = -2*std::cos(std::numbers::pi*(.5+(j+.5)/(2*Pairs)));
    }
    auto Response = [&](double freq,double db) {
        double const w = std::tan(std::numbers::pi*freq/kFs);
        Complex const s(0,(w-lo*hi/w)/(hi-lo));
        double const r = std::pow(10.,-db/(20*kOrder));
        Complex y = 1.;
        for(int j=0;j<Pairs;++j) {
            double const k = damping[j];
            y *= (s*s+(k/r)*s+1/(r*r))/(s*s+(k*r)*s+r*r);
        }
        return y;
    };
    for(int db=-60;db<=60;++db) {
        for(int i=0;i<=500;++i) {
            double const f = 40*std::pow(300.,i/500.);
            double const slope = std::arg(Response(f,db+.001)/Response(f,db-.001))/.002;
            map << kOrder << ',' << db << ',' << f << ',' << slope << '\n';
        }
    }
    for(double freq : {double(edges[kBand]), kFs/kTau*2*std::atan(std::sqrt(lo*hi)),double(edges[kBand+1])}) {
        for(int depth : {6,12,24,36,60}) {
            for(int bias : {30,24,18}) {
                for(int ms : {1,5,10,20,50}) {
                    int const len = ms*48;
                    int const period = 2*len;
                    int const warm = ((kFs/2+period-1)/period)*period;
                    TptLp2BpBell re;
                    TptLp2BpBell im;
                    re.Init(w1,w2);
                    im.Init(w1,w2);
                    double const omega = kTau*freq/kFs;
                    Complex prev{};
                    Complex frozen{};
                    Complex carrier{};
                    double energy=0;
                    double square=0;
                    double predicted=0;
                    double error=0;
                    double amplitude=0;
                    for(int n=0;n<warm+period;++n) {
                        double const db = bias-depth*std::abs(n%period-len)/double(len);
                        float const r = std::pow(10.,-db/(20*kOrder));
                        Complex const x = std::polar(1.,omega*n);
                        Complex const y(re.Tick<Pairs>(x.real(),r,damping),im.Tick<Pairs>(x.imag(),r,damping));
                        Complex const z = y*std::conj(x);
                        Complex const ideal = n>=warm-1 ? Response(freq,db) : Complex{};
                        if(n>=warm) {
                            double const hz = std::arg(z*std::conj(prev))*kFs/kTau;
                            double const estimate = std::arg(ideal*std::conj(frozen))*kFs/kTau;
                            double const weight = std::norm(z);
                            energy += weight;
                            square += weight*hz*hz;
                            predicted += weight*estimate*estimate;
                            error += weight*(hz-estimate)*(hz-estimate);
                            carrier += z;
                            amplitude += std::abs(z);
                        }
                        prev = z;
                        frozen = ideal;
                    }
                    out << kOrder << ',' << freq << ',' << depth << ',' << bias << ',' << ms << ','
                        << std::sqrt(square/energy) << ',' << std::sqrt(predicted/energy) << ','
                        << std::sqrt(error/energy) << ',' << 100*(1-std::norm(carrier)/(period*energy))
                        << ',' << 100*(1-amplitude*amplitude/(period*energy)) << '\n';
                }
            }
        }
    }
}

int main() {
    std::filesystem::current_path("results/phase");
    std::ofstream out("ramps.csv");
    std::ofstream map("sensitivity.csv");
    out << "order,hz,depth,bias,ms,rms_hz,frozen_hz,error_hz,side_pct,am_side_pct\n";
    map << "order,db,hz,rad_per_db\n";
    Sweep<1>(out,map);
    Sweep<2>(out,map);
    Sweep<4>(out,map);
    Sweep<6>(out,map);
}

