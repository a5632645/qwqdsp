#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

// Mono look-ahead peak limiter following the detector and gain-smoothing design
// of zita-dpl1 by Fons Adriaensen (temp/zita-lv2-source.tar/.../zita-dpl1-lv2).
// The example only needs one channel, so the multichannel plumbing is removed.
namespace vocoder_svf::detail {

class Histmin {
public:
    void Init(int hlen) noexcept {
        _hlen = std::clamp(hlen, 1, kSize);
        _hold = _hlen;
        _wind = 0;
        _vmin = 1.0f;
        for (float& h : _hist) {
            h = _vmin;
        }
    }

    float Write(float v) noexcept {
        int const i = _wind;
        _hist[i] = v;
        if (v <= _vmin) {
            _vmin = v;
            _hold = _hlen;
        }
        else if (--_hold == 0) {
            _vmin = v;
            _hold = _hlen;
            for (int j = 1 - _hlen; j < 0; ++j) {
                v = _hist[(i + j) & kMask];
                if (v < _vmin) {
                    _vmin = v;
                    _hold = _hlen + j;
                }
            }
        }
        _wind = (i + 1) & kMask;
        return _vmin;
    }

    float Min() const noexcept { return _vmin; }

private:
    static constexpr int kSize = 32;
    static constexpr int kMask = kSize - 1;
    int _hlen{};
    int _hold{};
    int _wind{};
    float _vmin{1.0f};
    float _hist[kSize]{};
};

class Limiter {
public:
    void Init(float fs) noexcept {
        _fsamp = fs;
        _div1 = std::clamp(static_cast<int>(std::ceil(fs / 6000.0f)), 8, 32);
        _div2 = 8;
        _len1 = static_cast<int>(std::ceil(1.2e-3f * fs / static_cast<float>(_div1)));
        _len2 = 12;
        _delay = _len1 * _div1;
        for (_dsize = 64; _dsize < _delay + _div1; _dsize *= 2) {
        }
        _dmask = _dsize - 1;
        _dbuff.assign(static_cast<std::size_t>(_dsize), 0.0f);
        _hist1.Init(_len1 + 1);
        _hist2.Init(_len2);
        _ri = 0;
        _c1 = _div1;
        _c2 = _div2;
        _m1 = 0.0f;
        _m2 = 0.0f;
        _w1 = 10.0f / static_cast<float>(_delay);
        _w2 = _w1 / static_cast<float>(_div2);
        _wlf = 6.28f * 500.0f / fs;
        _zlf = 0.0f;
        _z1 = 1.0f;
        _z2 = 1.0f;
        _z3 = 1.0f;
        _phld = 0;
        _peak = 0.0f;
        _grac = 0.0f;
        _gc = 1.0f;
        SetThresholdDb(-0.5f);
        SetReleaseSeconds(0.01f);
    }

    void SetThresholdDb(float db) noexcept { _gt = std::pow(10.0f, -0.05f * db); }

    void SetReleaseSeconds(float seconds) noexcept { _w3 = 1.0f / (seconds * _fsamp); }

    int DelaySamples() const noexcept { return _delay; }

    void Process(float* data, int nsamp, float input_gain_db) noexcept {
        if (nsamp <= 0) {
            return;
        }

        // Input gain stage with the factor-two-per-block slew from zita's Gainctl.
        float const target = std::pow(10.0f, input_gain_db * 0.05f);
        float ramp_target = target;
        if (target > 2.0f * _gc) {
            ramp_target = _gc * 2.0f;
        }
        else if (_gc > 2.0f * target) {
            ramp_target = _gc * 0.5f;
        }
        float const dg = (ramp_target - _gc) / static_cast<float>(nsamp);
        float g = _gc;
        for (int i = 0; i < nsamp; ++i) {
            g += dg;
            data[i] *= g;
        }
        _gc = g;

        ProcessLimited(data, nsamp);
    }

private:
    void ProcessLimited(float* data, int nsamp) noexcept {
        int ri = _ri;
        int wi = (ri + _delay) & _dmask;
        float g1 = _hist1.Min();
        int c1 = _c1;
        float m1 = _m1;
        float g2 = _hist2.Min();
        int c2 = _c2;
        float m2 = _m2;
        float z1 = _z1;
        float z2 = _z2;
        float z3 = _z3;
        float pk = _peak;
        float gr = _grac;
        float z = _zlf;

        while (nsamp > 0) {
            int const k = std::min(c1, nsamp);
            for (int i = 0; i < k; ++i) {
                float x = data[i];
                z += _wlf * (x - z) + 1e-20f;
                _dbuff[static_cast<std::size_t>((wi + i) & _dmask)] = x;
                x = std::fabs(x);
                if (x > m1) {
                    m1 = x;
                }
                x = std::fabs(z);
                if (x > m2) {
                    m2 = x;
                }
            }
            _zlf = z;

            c1 -= k;
            if (c1 == 0) {
                m1 *= _gt;
                if (m1 > pk) {
                    pk = m1;
                    _phld = 75;
                }
                float const v = z3 < 0.95f ? 1.0f : 0.0f;
                gr += 3e-4f * (v - gr);
                g1 = m1 > 1.0f ? 1.0f / m1 : 1.0f;
                g1 = _hist1.Write(g1);
                c1 = _div1;
                m1 = 0.0f;
                if (--c2 == 0) {
                    m2 *= _gt;
                    g2 = m2 > 1.0f ? 1.0f / m2 : 1.0f;
                    g2 = _hist2.Write(g2);
                    c2 = _div2;
                    m2 = 0.0f;
                    if (_phld != 0) {
                        --_phld;
                    }
                    else {
                        pk *= 0.998f;
                    }
                }
            }

            for (int i = 0; i < k; ++i) {
                z1 += _w1 * (g1 - z1);
                z2 += _w2 * (g2 - z2);
                float const zmin = z2 < z1 ? z2 : z1;
                if (zmin < z3) {
                    z3 += _w1 * (zmin - z3);
                }
                else {
                    z3 += _w3 * (zmin - z3);
                }
                data[i] = z3 * _dbuff[static_cast<std::size_t>((ri + i) & _dmask)];
            }

            data += k;
            nsamp -= k;
            wi = (wi + k) & _dmask;
            ri = (ri + k) & _dmask;
        }

        _ri = ri;
        _c1 = c1;
        _m1 = m1;
        _c2 = c2;
        _m2 = m2;
        _z1 = z1;
        _z2 = z2;
        _z3 = z3;
        _peak = pk;
        _grac = gr;
    }

    float _fsamp{48000.0f};
    int _div1{8};
    int _div2{8};
    int _len1{8};
    int _len2{12};
    int _delay{64};
    int _dsize{128};
    int _dmask{127};
    std::vector<float> _dbuff{};
    int _ri{};
    int _c1{};
    int _c2{};
    float _gt{1.0f};
    float _gc{1.0f};
    float _m1{};
    float _m2{};
    float _wlf{};
    float _w1{};
    float _w2{};
    float _w3{};
    float _zlf{};
    float _z1{1.0f};
    float _z2{1.0f};
    float _z3{1.0f};
    int _phld{};
    float _peak{};
    float _grac{};
    Histmin _hist1{};
    Histmin _hist2{};
};

} // namespace vocoder_svf::detail
