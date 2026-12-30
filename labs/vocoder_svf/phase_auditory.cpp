#include "instrumented.hpp"
#include <filesystem>
#include <fstream>
using namespace vocoder_svf::detail;
using Complex = std::complex<double>;
using Samples = std::vector<float>;
constexpr int kSize = 8192;
constexpr int kFs = 48000;
constexpr double kTau = 2*std::numbers::pi;
constexpr int kHop = 960;

void Transform(std::vector<Complex>& a) {
    for(int i=1;i<kSize;++i) {


        // Reverse bits for the decimation-in-time butterfly.
        unsigned rev=0;
        for(unsigned n=1;n<kSize;n*=2) rev=rev*2+((i&n)!=0);
        if(rev>unsigned(i)) std::swap(a[i],a[rev]);
    }
    for(int n=2;n<=kSize;n*=2) {
        auto const step = std::polar(1.,-kTau/n);
        Complex w=1.;
        for(int j=0;j<n/2;++j) {
            for(int i=j;i<kSize;i+=n) {
                auto const y=w*a[i+n/2];
                a[i+n/2]=a[i]-y;
                a[i]+=y;
            }
            w*=step;
        }
    }
}

double Weight(double f) {
    double const x=f*f;
    double const a=12194.*12194.;
    double const r=a*x*x/((x+20.6*20.6)*(x+a)*std::sqrt((x+107.7*107.7)*(x+737.9*737.9)));
    return r*r;
}

struct Stats {
    double total{};
    double between{};
    double high{};
    double spread{};
    double salient[3]{};
};

Stats Measure(Samples const& audio, int f0) {
    std::vector<Complex> bins(kSize);
    std::vector<double> window(kSize);
    // Fixed time resolution per F0 across all configurations.
    int const length = f0==55 ? 7800 : 4096;
    for(int j=0;j<length;++j) window[j]=.5-.5*std::cos(kTau*j/length);
    Stats s;
    for(int pos=4800;pos+length<=int(audio.size());pos+=kHop) {
        std::fill(bins.begin(),bins.end(),Complex{});
        for(int j=0;j<length;++j) bins[j]=window[j]*audio[pos+j];
        Transform(bins);
        double power[40]{};
        double gap[40]{};
        for(int j=1;j<=kSize/4;++j) {
            double const f=double(j)*kFs/kSize;
            if(f<40) continue;
            int const band=int(21.4*std::log10(1+.00437*f));
            double const w=std::norm(bins[j])*Weight(f);
            double const delta=std::abs(f-f0*std::max(1.,std::round(f/f0)));
            power[band]+=w;
            s.total+=w;
            if(f>7000) s.high+=w;
            if(delta>=2.*kFs/length) {
                double const erb=24.7*(1+.00437*f);
                s.spread+=w*delta/erb;
                gap[band]+=w;
                s.between+=w;
            }
        }
        for(int b=0;b<40;++b) {
            for(int t=0;t<3;++t) {
                if(gap[b]>power[b]*std::pow(10.,-1-t)) s.salient[t]+=gap[b];
            }
        }
    }
    return s;
}

int main() {
    std::filesystem::current_path("results/phase");
    Samples speech(std::filesystem::file_size("speech.f32")/sizeof(float));
    std::ifstream in("speech.f32",std::ios::binary);
    in.read(reinterpret_cast<char*>(speech.data()),speech.size()*sizeof(float));
    constexpr int kBias[] = {30,24,18,24,18,12,15,21};
    constexpr int kRange[] = {60,60,60,48,36,60,60,60};
    std::ofstream out("auditory.csv");
    out<<"f0,config,between_pct,above_7k_pct,erb_spread,gate10_pct,gate20_pct,gate30_pct\n";
    for(int f0:{110,55,220,440}) {
        std::array<Stats,9> data;
        #pragma omp parallel for num_threads(4)
        for(int c=0;c<9;++c) {
            Samples audio(speech.size());
            if(c==8) {
                qwqdsp_oscillator::Blit b;
                b.SetAmp(kBlitHarmonicRatio);
                b.SetNLimit(1024);
                b.SetW(kTau*f0/kFs);
                for(auto& x:audio)x=b.Impluse();
            } else {
                Vocoder v;
                v.Init();
                v.gain=std::pow(10.,kBias[c]/20.);
                v.minimum=std::pow(10.,(kBias[c]-kRange[c])/20.);
                v.Process(speech.data(),audio.data(),audio.size(),3,f0,20,nullptr);
            }
            data[c]=Measure(audio,f0);
        }
        for(int c=0;c<9;++c) {
            auto const& s=data[c];
            out<<f0<<','<<(c==8?'X':char('A'+c))<<','<<100*s.between/s.total<<','<<100*s.high/s.total<<','<<s.spread/s.total;
            for(double x:s.salient)out<<','<<100*x/s.total;
            out<<'\n';
        }
        out.flush();
    }
}

