#pragma once
#include "biquad_coeff.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <complex>
#include <limits>
#include <numbers>
#include <optional>
#include <span>
#include <vector>

namespace qwqdsp_filter {
struct IIRDesign {
    static constexpr auto pi = std::numbers::pi;
    /// Ivantsov 变换的默认形状参数, 与 ivantsov.hpp 的 Ivantsov::kDefaultSigma 一致
    static constexpr double kDefaultIvantsovSigma = 2.0;

    struct ZPK {
        std::optional<std::complex<double>> z; // 如果Null则在无穷远处
        std::complex<double> p;
        double k;
    };

    /**
     * @brief 复数按实数等比缩放
     * @param a 被缩放的复数
     * @param b 缩放系数
     * @return a * b
     */
    static std::complex<double> ScaleComplex(const std::complex<double>& a, double b) {
        return {a.real() * b, a.imag() * b};
    }

    // --------------------------------------------------------------------------------
    // 原型滤波器
    //
    // 所有原型都是模拟低通原型, 每个 ZPK 对应一个二阶节(一对共轭极点),
    // 因此阶数 = 2 * num_filter(总是偶数)。原型的 "1rad/sec" 是模拟角频率,
    // 要得到数字滤波器还需要经过 ProtyleTo* 映射与 Bilinear / Ivantsov 离散化。
    // --------------------------------------------------------------------------------

    /**
     * @brief 巴特沃斯原型, 通带最平坦, (1)rad/sec 处 -3.01dB, 直流增益 0dB
     * @param ret 输出的零极点节, 至少 num_filter 个
     * @param num_filter 极点对数, 阶数 = 2 * num_filter
     * @note 零点全在无穷远处; 函数会把 ret[i].z 置为 nullopt
     * @note 逐节 k = 1
     */
    static void Butterworth(std::span<ZPK> ret, size_t num_filter) {
        assert(ret.size() >= num_filter);

        size_t n = 2 * num_filter;
        size_t i = 0;
        for (size_t k = 1; k <= num_filter; ++k) {
            double phi = (2.0 * static_cast<double>(k) - 1.0) * pi / (2.0 * static_cast<double>(n));
            ret[i].z = std::nullopt;
            ret[i].p = std::complex{-std::sin(phi), std::cos(phi)};
            ret[i].k = 1;
            ++i;
        }
    }

    /**
     * @brief 切比雪夫 I 型原型, 通带等波纹, (1)rad/sec 处 -ripple dB
     * @param ret 输出的零极点节, 至少 num_filter 个
     * @param num_filter 极点对数, 阶数 = 2 * num_filter
     * @param ripple 通带纹波(dB, >0), 通带在 0dB 与 -ripple dB 之间等波纹
     * @param even_pole_modify 偶数阶修正(见 @ref 链接): 把通带参考电平从 -ripple dB
     *        抬到 0dB(直流增益 1), 通带变成 [0, -ripple]dB; (1)rad/sec 处仍是 -ripple dB
     * @note 零点全在无穷远处; 函数会把 ret[i].z 置为 nullopt
     * @note 逐节 k = |p|^2; 不修正时 section 0 再除以 sqrt(1 + eps^2)
     * @ref https://en.wikipedia.org/wiki/Chebyshev_filter
     */
    static void Chebyshev1(std::span<ZPK> ret, size_t num_filter, double ripple, bool even_pole_modify) {
        assert(ret.size() >= num_filter);

        size_t n = 2 * num_filter;
        size_t i = 0;
        double eps = std::sqrt(std::pow(10.0, ripple / 10.0) - 1.0);
        double A = 1.0 / static_cast<double>(n) * std::asinh(1.0 / eps);
        double k_re = std::sinh(A);
        double k_im = std::cosh(A);
        double first_pole = std::cos(pi * (static_cast<double>(n) - 1.0) / (2.0 * static_cast<double>(n)));
        first_pole = first_pole * first_pole;
        for (size_t k = 1; k <= num_filter; ++k) {
            double phi = (2.0 * static_cast<double>(k) - 1.0) * pi / (2.0 * static_cast<double>(n));
            ret[i].z = std::nullopt;
            if (even_pole_modify) {
                auto pole = std::complex{-std::sin(phi) * k_re, std::cos(phi) * k_im};
                auto modified = std::sqrt((pole * pole + first_pole) / (1.0 - first_pole));
                // 复数 sqrt 有两个根, 主值分支会落到右半平面(滤波器不稳定)。
                // 两个根给出的 |H(jw)| 完全相同, 所以直接取另一个根保证稳定。
                if (modified.real() > 0.0) {
                    modified = -modified;
                }
                ret[i].p = modified;
            }
            else {
                ret[i].p = std::complex{-std::sin(phi) * k_re, std::cos(phi) * k_im};
            }
            ret[i].k = std::norm(ret[i].p);
            ++i;
        }
        if (!even_pole_modify) {
            ret[0].k /= std::sqrt(1.0f + eps * eps);
        }
    }

    /**
     * @brief 切比雪夫 II 型(逆切比雪夫)原型, 通带最平坦, 阻带等波纹
     *
     * (1)rad/sec 处 -3.01dB, 直流增益 0dB, 阻带等波纹深度为 -ripple dB。
     * 形状与 scipy/MATLAB 的 cheby2 相同, 区别只是归一化位置: 这里把 -3.01dB 点
     * 放在 (1)rad/sec, 而 scipy 的 Wn 是阻带边沿(第一瓣峰值处)。
     *
     * @param ret 输出的零极点节, 至少 num_filter 个
     * @param num_filter 极点对数, 阶数 = 2 * num_filter
     * @param ripple 阻带衰减(dB, <0, 例如 -40), 注意与 Chebyshev1 的正的通带纹波相反
     * @param even_order_modify 偶数阶修正: 让最后一对极点不再有有限零点
     * @note 零点在虚轴上(有限频率)
     * @note 阻带第一个等波纹峰值在模拟角频率 cosh(acosh(sqrt(S))/n) rad/sec 处,
     *       其中 S = 10^(-ripple/10) - 1, n = 2 * num_filter
     * @ref https://en.wikipedia.org/wiki/Chebyshev_filter
     * @ref https://en.wikipedia.org/wiki/Chebyshev_nodes#Even_order_modified_Chebyshev_nodes
     */
    static void Chebyshev2(std::span<ZPK> ret, size_t num_filter, double ripple, bool even_order_modify) {
        assert(ret.size() >= num_filter);

        size_t n = 2 * num_filter;
        size_t i = 0;
        double eps = 1.0 / std::sqrt(std::pow(10.0, -ripple / 10.0) - 1.0);
        double A = 1.0 / static_cast<double>(n) * std::asinh(1.0 / eps);
        double scale =
            1.0 / std::cosh(std::acosh(std::sqrt(std::pow(10.0, -ripple / 10.0) - 1.0)) / static_cast<double>(n));
        double k_re = std::sinh(A) * scale;
        double k_im = std::cosh(A) * scale;

        double first_pole = std::cos(pi * (static_cast<double>(n) - 1.0) / (2.0 * static_cast<double>(n)));
        first_pole = first_pole * first_pole;
        // 最接近0的零点
        double const first_zero =
            std::cos((static_cast<double>(n) / 2.0 - 1.0 + 0.5) * std::numbers::pi_v<double> / static_cast<double>(n));
        for (size_t k = 1; k <= num_filter; ++k) {
            double phi = (2.0 * static_cast<double>(k) - 1.0) * pi / (2.0 * static_cast<double>(n));
            if (!even_order_modify) {
                ret[i].z = 1.0 / std::complex{0.0, std::cos(phi) * scale};
                ret[i].p = 1.0 / std::complex{-std::sin(phi) * k_re, std::cos(phi) * k_im};
            }
            else {
                auto pole = std::complex{-std::sin(phi) * k_re, std::cos(phi) * k_im};
                auto modified = std::sqrt((pole * pole + first_pole) / (1.0 - first_pole));
                // 同 Chebyshev1: 取另一个根, 免得极点(以及它的倒数)落到右半平面。
                // 复数取倒数不改变实部符号, 所以要 1/x 在左半平面就得 x 在左半平面。
                if (modified.real() > 0.0) {
                    modified = -modified;
                }
                ret[i].p = 1.0 / modified;
                ret[i].z = std::nullopt;
                if (k != num_filter) {
                    // 最靠近0的切比雪夫多项式的零点被映射到0，所以零点在无穷远处不赋值
                    double const zero = std::cos(phi);
                    double const tt = std::sqrt(
                        std::max(0.0, (zero * zero - first_zero * first_zero) / (1.0 - first_zero * first_zero)));
                    ret[i].z = 1.0 / std::complex{0.0, tt * scale};
                }
            }
            if (ret[i].z) {
                ret[i].k = std::norm(ret[i].p) / std::norm(*ret[i].z);
            }
            else {
                ret[i].k = std::norm(ret[i].p);
            }
            ++i;
        }
    }

    /**
     * @brief 切比雪夫 II 型(逆切比雪夫)原型, 自然归一化(阻带边沿在 1 rad/sec)
     *
     * 与 @ref Chebyshev2 的唯一区别是归一化位置: Chebyshev2 把 -3.01dB 点钉在
     * (1)rad/sec, 于是那个频率尺度会随阻带衰减一起变, 顺便把传输零点也搬走;
     * 这里把阻带边沿(第一个等波纹峰值)钉在 (1)rad/sec, 于是
     * **传输零点只由阶数决定, 与 ripple 无关**。
     *
     * 这个性质是做 shelving 滤波器的前提: shelf 的分子分母是两个"只有 ripple 不同"
     * 的原型, 传输零点必须逐点相同才能相消(见 IIRDesignShelf::Chebyshev2)。
     *
     * @param ret 输出的零极点节, 至少 num_filter 个
     * @param num_filter 极点对数, 阶数 = 2 * num_filter
     * @param ripple 阻带衰减(dB, <0, 例如 -40), 与 Chebyshev1 的正纹波相反
     * @param even_order_modify 偶数阶修正: 把最靠近 0dB 的那个传输零点推到无穷远,
     *        使高频端不再"饱和"; 极点取左半平面的那一支(稳定)
     * @note 零点在虚轴上, 位置 z_m = j / cos(phi_m) 只由 num_filter 决定
     * @note 直流增益 0dB
     * @note 与 scipy/MATLAB 的 cheby2(N, rs, Wn=1) 形状一致
     * @see Chebyshev2
     */
    static void Chebyshev2Natural(std::span<ZPK> ret, size_t num_filter, double ripple, bool even_order_modify) {
        assert(ret.size() >= num_filter);

        size_t const n = 2 * num_filter;
        double const eps = 1.0 / std::sqrt(std::pow(10.0, -ripple / 10.0) - 1.0);
        double const a = 1.0 / static_cast<double>(n) * std::asinh(1.0 / eps);
        double const sh = std::sinh(a);
        double const ch = std::cosh(a);
        // 偶数阶修正用: c = 最小切比雪夫节点
        double const c = std::cos(pi * (static_cast<double>(n) - 1.0) / (2.0 * static_cast<double>(n)));
        double const c2 = c * c;

        for (size_t k = 1; k <= num_filter; ++k) {
            double const phi = (2.0 * static_cast<double>(k) - 1.0) * pi / (2.0 * static_cast<double>(n));
            double const cos_phi = std::cos(phi);
            if (even_order_modify) {
                // T_N 的根 u_k = cos(phi)*cosh(a) + j*sin(phi)*sinh(a)
                auto const u = std::complex{cos_phi * ch, std::sin(phi) * sh};
                auto x = std::sqrt((u * u - c2) / (1.0 - c2));
                if (x.real() < 0.0) {
                    x = -x;
                }
                auto p = std::complex{0.0, 1.0} / x;
                if (p.imag() < 0.0) {
                    p = -p;
                }
                if (p.real() > 0.0) {
                    p = -std::conj(p); // 反射到左半平面(幅度响应不变)
                }
                ret[k - 1].p = p;
                if (cos_phi * cos_phi > c2) {
                    double const xz = std::sqrt((cos_phi * cos_phi - c2) / (1.0 - c2));
                    ret[k - 1].z = std::complex{0.0, 1.0 / xz};
                }
                else {
                    ret[k - 1].z = std::nullopt; // 最靠近 0dB 的那个零点推到无穷远
                }
            }
            else {
                // 极点 = 1/q (q 是切比雪夫 I 的 s 平面极点); 取共轭让代表落在上半平面,
                // 与 Butterworth / Chebyshev1 的约定一致
                auto const q = std::complex{-std::sin(phi) * sh, cos_phi * ch};
                ret[k - 1].p = std::conj(std::complex{1.0, 0.0} / q);
                ret[k - 1].z = std::complex{0.0, 1.0 / cos_phi};
            }
            if (ret[k - 1].z) {
                ret[k - 1].k = std::norm(ret[k - 1].p) / std::norm(*ret[k - 1].z);
            }
            else {
                ret[k - 1].k = std::norm(ret[k - 1].p);
            }
        }
    }

    struct EllipticHelper {
        static constexpr double kError = std::numeric_limits<double>::epsilon();
        static constexpr bool kUseStd = false;

        EllipticHelper(double k0) {
            while (k0 > kError) {
                k_.push_back(k0);
                double kdot = std::sqrt(1.0 - k0 * k0);
                kdot_.push_back(kdot);
                k0 = (1.0 - kdot) / (1.0 + kdot);
            }
            k_.push_back(k0);
            kdot_.push_back(Kdot(k0));
        }

        double CompleteIntegral() {
#ifndef __APPLE__
            if constexpr (kUseStd) {
                return std::comp_ellint_1(k_.front());
            }
            else {
#endif
                const double a = std::sqrt(1.0 - 1.0e-3);
                const double k0 = k_.front();
                if (k0 <= a) {
                    double km = pi / 2.0;
                    for (size_t i = 1; i < k_.size(); ++i) {
                        double const k = k_[i];
                        km = km * (1 + k);
                    }
                    return km;
                }
                else {
                    const double kdot = kdot_.front();
                    double L = -std::log(kdot / 4.0);
                    return L + (L - 1.0) * (kdot * kdot) / 2.0;
                }
#ifndef __APPLE__
            }
#endif
        }

        std::complex<double> Cd(std::complex<double> u) {
            auto cdm = std::cos(u * pi / 2.0);
            for (size_t i = 0; i < k_.size() - 1; ++i) {
                double const k = k_[k_.size() - i - 1];
                cdm = (1.0 + k) / (1.0 / cdm + k * cdm);
            }
            return cdm;
        }

        double Cd(double u) {
            auto cdm = std::cos(u * pi / 2.0);
            for (size_t i = 0; i < k_.size() - 1; ++i) {
                double const k = k_[k_.size() - i - 1];
                cdm = (1.0 + k) / (1.0 / cdm + k * cdm);
            }
            return cdm;
        }

        std::complex<double> Sn(std::complex<double> u) {
            auto snm = std::sin(u * (pi / 2.0));
            for (size_t i = 0; i < k_.size() - 1; ++i) {
                double const k = k_[k_.size() - 1 - i];
                snm = (1.0 + k) / (1.0 / snm + k * snm);
            }
            return snm;
        }

        double Sn(double u) {
            auto snm = std::sin(u * (pi / 2.0));
            for (size_t i = 0; i < k_.size() - 1; ++i) {
                double const k = k_[k_.size() - 1 - i];
                snm = (1.0 + k) / (1.0 / snm + k * snm);
            }
            return snm;
        }

        std::complex<double> ArcSn(std::complex<double> sn0) {
            for (size_t i = 1; i < k_.size(); ++i) {
                sn0 = 2.0 * sn0 / ((1.0 + k_[i]) * (1.0 + std::sqrt(1.0 - k_[i - 1] * k_[i - 1] * sn0 * sn0)));
            }
            return std::asin(sn0) * (2.0 / pi);
        }

        double ArcSn(double sn0) {
            for (size_t i = 1; i < k_.size(); ++i) {
                sn0 = 2.0 * sn0 / ((1.0 + k_[i]) * (1.0 + std::sqrt(1.0 - k_[i - 1] * k_[i - 1] * sn0 * sn0)));
            }
            return std::asin(sn0) * (2.0 / pi);
        }

        static double Kdot(double k) {
            return std::sqrt(1.0 - k * k);
        }
    private:
        std::vector<double> k_;
        std::vector<double> kdot_;
    };

    /**
     * @brief cephes 椭圆函数工具(移植自 ref_repos/cephes-master/ellf)
     *
     * 与 EllipticHelper 的区别:
     * - 完全积分 K 用 minimax 多项式逼近(cephes ellpk), 不做 Landen 下降;
     * - 由 nome 的 theta 级数反解模数(cephes cay), 在 k 逼近 1 时收敛最快,
     *   不会像 Landen 上升/下降那样退化或死循环;
     * - sn/cn/dn 用 AGM + 反向递推(cephes ellpj), 参数是弧度;
     * - 不完全积分 F(phi|m) 用 AGM(cephes ellik)。
     *
     * @note cephes 的 ellpk(x) 里 x = 1 - m, 即 ellpk(x) = K(m)
     */
    struct EllipticHelperCephes {
        /// cephes polevl: 降幂 Horner 求值
        static double Polevl(double x, std::span<double const> coef) {
            double ans = coef[0];
            for (size_t i = 1; i < coef.size(); ++i) {
                ans = ans * x + coef[i];
            }
            return ans;
        }

        /**
         * @brief 完全椭圆积分 K(m), 参数 m = 1 - m1
         * @param m1 互补参数, 即 K 的奇点在 m1 = 0
         * @return K(m)
         */
        static double Ellpk(double m1) {
            static constexpr std::array<double, 11> kP{
                1.37982864606273237150E-4, 2.28025724005875567385E-3, 7.97404013220415179367E-3,
                9.85821379021226008714E-3, 6.87489687449949877925E-3, 6.18901033637687613229E-3,
                8.79078273952743772254E-3, 1.49380448916805252718E-2, 3.08851465246711995998E-2,
                9.65735902811690126535E-2, 1.38629436111989062502E0};
            static constexpr std::array<double, 11> kQ{
                2.94078955048598507511E-5, 9.14184723865917226571E-4, 5.94058303753167793257E-3,
                1.54850516649762399335E-2, 2.39089602715924892727E-2, 3.01204715227604046988E-2,
                3.73774314173823228969E-2, 4.88280347570998239232E-2, 7.03124996963957469739E-2,
                1.24999999999870820058E-1, 4.99999999999999999821E-1};
            constexpr double kMachep = 2.220446049250313e-16;
            if (m1 > kMachep) {
                return Polevl(m1, kP) - std::log(m1) * Polevl(m1, kQ);
            }
            // log(4) - log(sqrt(m1))
            return 1.3862943611198906188E0 - 0.5 * std::log(m1);
        }

        /**
         * @brief 由 nome 反解模数 k = sqrt(m)
         * @param q nome, 0 < q < 1
         * @return 模数 k; q 太大时会返回 >= 1 的值, 由调用者判无效
         * @note cephes cay(): (2K/pi)^(1/2) m^(1/4) 用 theta 级数展开后反解
         */
        static double Cay(double q) {
            constexpr double kMachep = 2.220446049250313e-16;
            double a = 1.0;
            double b = 1.0;
            double r = 1.0;
            double p = q;
            for (int iter = 0; iter < 10000; ++iter) {
                r *= p;
                a += 2.0 * r;
                double t1 = std::abs(r / a);
                r *= p;
                b += r;
                p *= q;
                double const t2 = std::abs(r / b);
                if (t2 > t1) {
                    t1 = t2;
                }
                if (!(t1 > kMachep)) {
                    break;
                }
            }
            a = b / a;
            return 4.0 * std::sqrt(q) * a * a;
        }

        /**
         * @brief 不完全椭圆积分 F(phi|m)
         * @param phi 幅角(弧度)
         * @param m 参数 m = k^2
         * @return F(phi|m)
         */
        static double Ellik(double phi, double m) {
            constexpr double kMachep = 2.220446049250313e-16;
            if (m == 0.0) {
                return phi;
            }
            double const a0 = 1.0 - m;
            if (a0 == 0.0) {
                if (std::abs(phi) >= pi / 2.0) {
                    return std::numeric_limits<double>::max();
                }
                return std::log(std::tan((pi / 2.0 + phi) / 2.0));
            }
            int npio2 = static_cast<int>(std::floor(phi / (pi / 2.0)));
            if (npio2 & 1) {
                npio2 += 1;
            }
            double K = 0.0;
            if (npio2) {
                K = Ellpk(a0);
                phi = phi - static_cast<double>(npio2) * (pi / 2.0);
            }
            int sign = 0;
            if (phi < 0.0) {
                phi = -phi;
                sign = -1;
            }
            double b = std::sqrt(a0);
            double t = std::tan(phi);
            bool transformed = false;
            double result = 0.0;
            if (std::abs(t) > 10.0) {
                double const e = 1.0 / (b * t);
                if (std::abs(e) < 10.0) {
                    if (npio2 == 0) {
                        K = Ellpk(a0);
                    }
                    result = K - Ellik(std::atan(e), m);
                    transformed = true;
                }
            }
            if (!transformed) {
                double a = 1.0;
                double c = std::sqrt(m);
                int d = 1;
                int mod = 0;
                while (std::abs(c / a) > kMachep) {
                    double const ratio = b / a;
                    phi = phi + std::atan(t * ratio) + static_cast<double>(mod) * pi;
                    mod = static_cast<int>((phi + pi / 2.0) / pi);
                    t = t * (1.0 + ratio) / (1.0 - ratio * t * t);
                    c = (a - b) / 2.0;
                    double const next_b = std::sqrt(a * b);
                    a = (a + b) / 2.0;
                    b = next_b;
                    d += d;
                }
                result = (std::atan(t) + static_cast<double>(mod) * pi) / (static_cast<double>(d) * a);
            }
            if (sign < 0) {
                result = -result;
            }
            return result + static_cast<double>(npio2) * K;
        }

        /**
         * @brief 实参数下的 Jacobi 椭圆函数 sn/cn/dn
         * @param u 自变量(弧度)
         * @param m 参数 m = k^2, 需要 0 <= m <= 1
         * @param sn 输出 sn(u, k)
         * @param cn 输出 cn(u, k)
         * @param dn 输出 dn(u, k)
         */
        static void Ellpj(double u, double m, double& sn, double& cn, double& dn) {
            constexpr double kMachep = 2.220446049250313e-16;
            if (m < 1.0e-9) {
                double const t = std::sin(u);
                double const b = std::cos(u);
                double const ai = 0.25 * m * (u - t * b);
                sn = t - ai * b;
                cn = b + ai * t;
                dn = 1.0 - 0.5 * m * t * t;
                return;
            }
            if (m >= 0.9999999999) {
                double const ai = 0.25 * (1.0 - m);
                double const b = std::cosh(u);
                double const t = std::tanh(u);
                double const ph = 1.0 / b;
                double const twon = b * std::sinh(u);
                sn = t + ai * (twon - u) / (b * b);
                double const ai2 = ai * t * ph;
                cn = ph - ai2 * (twon - u);
                dn = ph + ai2 * (twon + u);
                return;
            }
            std::array<double, 9> a{};
            std::array<double, 9> c{};
            a[0] = 1.0;
            double b = std::sqrt(1.0 - m);
            double twon = 1.0;
            c[0] = std::sqrt(m);
            int i = 0;
            while (std::abs(c[static_cast<size_t>(i)] / a[static_cast<size_t>(i)]) > kMachep && i <= 7) {
                double const ai = a[static_cast<size_t>(i)];
                ++i;
                c[static_cast<size_t>(i)] = (ai - b) / 2.0;
                double const next_b = std::sqrt(ai * b);
                a[static_cast<size_t>(i)] = (ai + b) / 2.0;
                b = next_b;
                twon *= 2.0;
            }
            // 反向递推
            double phi = twon * a[static_cast<size_t>(i)] * u;
            do {
                double const t = c[static_cast<size_t>(i)] * std::sin(phi) / a[static_cast<size_t>(i)];
                b = phi;
                phi = (std::asin(t) + phi) / 2.0;
            } while (--i > 0);
            sn = std::sin(phi);
            double const t = std::cos(phi);
            cn = t;
            dn = t / std::cos(phi - b);
        }
    };

    /**
     * @brief 椭圆原型的偶数阶修正(就地修改)
     *
     * 偶数阶椭圆原型以 -db_passband 为直流电平、以 -db_stopband 为 w->inf 电平,
     * 于是它既不是直流归一的、也不是严格真的(部分分式展开带常数项)。
     * 本函数用 w^2 上唯一的 Mobius 变换
     *
     *     s'^2 = (1 - k^2 snL^2)(s^2 + snL^2) / (cnL^2 (1 + k^2 snL^2 s^2))
     *
     * 把最低反射零点 snL 映到 0、把最高传输零点 1/(k*snL) 映到无穷远, 并固定 w = 1,
     * 两端等波纹深度不变(snL = sn(K/N), cnL = sqrt(1 - snL^2))。
     * 代价: 少了一个传输零点, 阻带边沿略微外移。
     *
     * @param ret 零极点节, 就地修改(最后一节的零点被置为无穷远)
     * @param num_filter 极点对数
     * @param k 椭圆模数(第一模数)
     * @param sn_lowest 最低反射零点(取自未修正的原型 sn(K/N))
     * @note 修正后每节 k = |p|^2/|z|^2(无零点节 k = |p|^2), 直流增益为 1
     * @ref https://en.wikipedia.org/wiki/Elliptic_filter#Even_order_modifications
     */
    static void EllipticEvenOrderModify(std::span<ZPK> ret, size_t num_filter, double k, double sn_lowest) {
        assert(ret.size() >= num_filter);

        double const a = sn_lowest * sn_lowest;
        double const k2a = k * k * a;
        // sqrt 的两个根 |H| 相同, 于是分支只影响极点/零点落在哪一半平面
        auto const root = [&](std::complex<double> s, bool keep_imag_sign) {
            auto const s2 = s * s;
            auto const v = std::sqrt((1.0 - k2a) * (s2 + a) / ((1.0 - a) * (1.0 + k2a * s2)));
            if (keep_imag_sign) {
                return v.imag() * s.imag() >= 0.0 ? v : -v;
            }
            return v.real() < 0.0 ? v : -v;
        };
        for (size_t i = 0; i < num_filter; ++i) {
            auto& s = ret[i];
            s.p = root(s.p, false);
            if (i + 1 == num_filter) {
                s.z = std::nullopt; // 最高传输零点 -> 无穷远
            }
            else {
                s.z = root(*s.z, true);
            }
            s.k = s.z ? std::norm(s.p) / std::norm(*s.z) : std::norm(s.p);
        }
    }

    /**
     * @brief 椭圆(考尔)原型, 通带与阻带都等波纹
     *
     * 通带边沿在 (1)rad/sec 且增益为 -db_passband dB, 直流增益也是 -db_passband dB;
     * 阻带边沿在 (1)rad/sec 的 1/k 倍处(k 是椭圆模数, 由阶数与两个纹波决定),
     * 从那里起等波纹深度为 -db_stopband dB。相同阶数下过渡带最陡。
     *
     * 模数 k 用 cephes 的做法(由 nome 的 theta 级数反解)计算, 不使用 Landen 下降
     * 序列, 因此在很陡的规格下也不会陷入死循环; 旧的 Orfanidis 式实现保留在
     * EllipticLanden 里。
     *
     * @param ret 输出的零极点节, 至少 num_filter 个
     * @param num_filter 极点对数, 阶数 = 2 * num_filter
     * @param db_passband 通带纹波(dB, >0), 通带边沿电平
     * @param db_stopband 阻带衰减(dB, >0), 需要大于 db_passband
     * @param even_order_modify 偶数阶修正: 把最低反射零点搬到直流、最高传输零点搬到
     *        无穷远, 使直流增益为 0dB(不再是 -db_passband)、且高频端严格衰减到 0
     * @return 成功返回 true
     * @retval false db_stopband <= db_passband, 或该规格要求的模数在 double 下就是 1
     *         (规格过陡, 阻带边沿与通带边沿重合; 例如 order=16, 通带 6dB, 阻带 10dB)
     * @note 零点在虚轴上(有限频率); 修正后最后一节的零点在无穷远
     * @note 偶数阶(本类的阶数恒为偶数)椭圆滤波器的直流在高频端的镜像位置: 直流电平
     *       落在纹波谷(-db_passband dB), 而 w->inf 的电平落在纹波峰(-db_stopband dB),
     *       于是部分分式展开必然带常数项(直接项)。修正用 w^2 上唯一的 Mobius 变换
     *         s'^2 = (1 - k^2 snL^2)(s^2 + snL^2) / (cnL^2 (1 + k^2 snL^2 s^2))
     *       (snL = sn(K/N) 即最低反射零点, 对偶地 1/(k*snL) 是最高传输零点)把
     *       最低反射零点映到 0、最高传输零点映到无穷远、并固定 w = 1, 两端等波纹
     *       深度不变; 代价是阻带边沿略微外移(少了一个传输零点)。
     * @ref https://en.wikipedia.org/wiki/Elliptic_filter#Even_order_modifications
     * @ref Gray & Markel, "A Computer Program for Designing Digital Elliptic Filters",
     *      IEEE Trans. ASSP, Dec. 1976; 以及 cephes 的 ellf.c
     */
    [[nodiscard]] static bool Elliptic(std::span<ZPK> ret, size_t num_filter, double db_passband, double db_stopband,
                                       bool even_order_modify) {
        assert(ret.size() >= num_filter);

        double const eps_passband = std::sqrt(std::pow(10.0, db_passband / 10.0) - 1.0);
        double const eps_stopband = std::sqrt(std::pow(10.0, db_stopband / 10.0) - 1.0);
        if (!(eps_stopband > eps_passband)) {
            return false;
        }
        size_t const N = 2 * num_filter;
        double const m1 = eps_passband / eps_stopband; // 选择性(第二模数)
        double const m1_sq = m1 * m1;
        // 设计模数: q = exp(-pi*K(k1')/(N*K(k1))), k = cay(q)
        double const Kk1 = EllipticHelperCephes::Ellpk(1.0 - m1_sq);
        double const Kpk1 = EllipticHelperCephes::Ellpk(m1_sq);
        double const q = std::exp(-pi * Kpk1 / (static_cast<double>(N) * Kk1));
        double const k = EllipticHelperCephes::Cay(q);
        if (!(k > 0.0 && k < 1.0)) {
            return false;
        }
        double const m = k * k;
        double const Kk = EllipticHelperCephes::Ellpk(1.0 - m);
        // u = F(atan(1/eps_p) | k1'^2) * K(k) / (N*K(k1))
        double const u = EllipticHelperCephes::Ellik(std::atan(1.0 / eps_passband), 1.0 - m1_sq) * Kk
                       / (static_cast<double>(N) * Kk1);
        double sn1 = 0.0;
        double cn1 = 0.0;
        double dn1 = 0.0;
        EllipticHelperCephes::Ellpj(u, 1.0 - m, sn1, cn1, dn1);

        double sn_last = 0.0;
        for (size_t i = 0; i < num_filter; ++i) {
            auto& s = ret[i];
            double const arg =
                (static_cast<double>(N) - 1.0 - 2.0 * static_cast<double>(i)) * Kk / static_cast<double>(N);
            double sn = 0.0;
            double cn = 0.0;
            double dn = 0.0;
            EllipticHelperCephes::Ellpj(arg, m, sn, cn, dn);
            // 零点在虚轴上
            s.z = std::complex{0.0, 1.0 / (k * sn)};
            // 极点: Gray & Markel 的实值公式
            double const r = k * sn * sn1;
            double const den = cn1 * cn1 + r * r;
            s.p = std::complex{-cn * dn * sn1 * cn1 / den, sn * dn1 / den};
            s.k = std::norm(s.p) / std::norm(*s.z);
            if (i + 1 == num_filter) {
                sn_last = sn; // arg = K/N, 即最低反射零点
            }
        }
        if (even_order_modify) {
            EllipticEvenOrderModify(ret, num_filter, k, sn_last);
        }
        else {
            ret[0].k /= std::sqrt(1.0 + eps_passband * eps_passband);
        }
        return true;
    }

    /**
     * @brief 椭圆(考尔)原型, Orfanidis 式实现(Landen 序列求模数)
     *
     * 与 Elliptic 的数学定义相同, 但模数用 k' = (k1')^N * prod sn(u_i)^4 的
     * Landen 路线求, 需要构造多级 Landen 序列。
     *
     * @param ret 输出的零极点节, 至少 num_filter 个
     * @param num_filter 极点对数, 阶数 = 2 * num_filter
     * @param db_passband 通带纹波(dB, >0), 通带边沿电平
     * @param db_stopband 阻带衰减(dB, >0), 需要大于 db_passband
     * @param even_order_modify 偶数阶修正, 与 @ref Elliptic 同义
     * @return 成功返回 true
     * @retval false 参数非法, 或求出的互补模数不在 (0, 1)(此时继续做 Landen 下降
     *         会死循环, 所以直接返回失败)
     * @warning 深阻带 + 小通带纹波时(k1 很小)精度不如 Elliptic(nome 反解),
     *          例如 order=12, 通带 0.05dB, 阻带 140dB 时模数误差可达 1e-2
     * @note 供对照/兼容使用, 新代码建议直接用 Elliptic
     */
    [[nodiscard]] static bool EllipticLanden(std::span<ZPK> ret, size_t num_filter, double db_passband,
                                             double db_stopband, bool even_order_modify) {
        assert(ret.size() >= num_filter);

        double const eps_passband = std::sqrt(std::pow(10.0, db_passband / 10.0) - 1.0);
        double const eps_stopband = std::sqrt(std::pow(10.0, db_stopband / 10.0) - 1.0);
        double const k1 = eps_passband / eps_stopband;
        if (!(k1 > 0.0 && k1 < 1.0)) {
            return false;
        }
        size_t const N = 2 * num_filter;
        auto const k1dot = EllipticHelper::Kdot(k1);
        if (!(k1dot > 0.0 && k1dot < 1.0)) {
            return false;
        }
        // ellipdeg: k' = (k1')^N * prod sn(u_i)^4
        double kdot = 0.0;
        {
            EllipticHelper helper{k1dot};
            double const f1 = std::pow(k1dot, N);
            std::complex<double> back{1.0, 0.0};
            for (size_t i = 1; i <= num_filter; ++i) {
                auto ui = (2.0 * static_cast<double>(i) - 1.0) / static_cast<double>(N);
                back *= std::pow(helper.Sn(ui), 4.0);
            }
            kdot = f1 * std::real(back);
        }
        if (!(kdot > 0.0 && kdot < 1.0)) {
            return false;
        }
        double const k = EllipticHelper::Kdot(kdot);
        // 注意: 这里必须检验 k 本身。kdot 只要是"非零的很小值"(例如 2e-9),
        // sqrt(1 - kdot^2) 就会在 double 下舍入成精确的 1.0, 于是下面的
        // EllipticHelper{k} 会卡在 k0 恒为 1 的 Landen 下降里死循环。
        if (!(k > 0.0 && k < 1.0)) {
            return false;
        }

        EllipticHelper helper{k};
        EllipticHelper helper1{k1};
        // ArcSn 返回的就是以 K(k1) 归一化的自变量, 所以这里只除以 N;
        // 若再除一次 K(k1) 会让极点整体偏移, 通带纹波变成向上凸
        auto const v0 =
            std::complex{0.0, -1.0} * helper1.ArcSn(std::complex{0.0, 1.0} / eps_passband) / static_cast<double>(N);
        double sn_last = 0.0;
        for (size_t i = 0; i < num_filter; ++i) {
            auto& s = ret[i];
            auto ui = (2.0 * static_cast<double>(i + 1) - 1.0) / static_cast<double>(N);
            // zero
            auto epsi = helper.Cd(ui);
            s.z = std::complex<double>{0.0, 1.0} / (k * epsi);
            // pole
            s.p = std::complex{0.0, 1.0} * helper.Cd(ui - v0 * std::complex{0.0, 1.0});
            s.k = std::norm(s.p) / std::norm(*s.z);
            sn_last = std::abs(epsi); // 逐次覆盖: 最后一段的 |Cd| 最小
        }
        if (even_order_modify) {
            EllipticEvenOrderModify(ret, num_filter, k, sn_last);
        }
        else {
            ret[0].k /= std::sqrt(1.0 + eps_passband * eps_passband);
        }
        return true;
    }

    // --------------------------------------------------------------------------------
    // 滤波器映射
    // --------------------------------------------------------------------------------
    /**
     * @brief 原型 -> 低通: 极点与零点整体乘以 omega
     * @param analog 被就地修改的原型节
     * @param num_filter 参与的极点对数, 只处理前 num_filter 节
     * @param omega 目标通带边沿的模拟角频率(rad/sec)
     * @note 原型 (1)rad/sec 处的边沿被搬到 omega
     * @note 无有限零点(零点在无穷远)的节 k 乘 omega^2, 有零点的节 k 不变,
     *       这样直流增益与原型相同
     */
    static void ProtyleToLowpass(std::span<ZPK> analog, size_t num_filter, double omega) {
        assert(analog.size() >= num_filter);

        for (size_t i = 0; i < num_filter; ++i) {
            const auto& s = analog[i];
            ZPK lps = analog[i];
            double gain = omega * omega;
            lps.p = ScaleComplex(s.p, omega);
            if (s.z) {
                lps.z = ScaleComplex(*s.z, omega);
                gain = 1.0;
            }
            analog[i] = lps;
            analog[i].k *= gain;
        }
    }

    /**
     * @brief 原型 -> 高通: 做 s -> omega/s 的频率反转
     * @param protyle 被就地修改的原型节
     * @param num_filter 参与的极点对数, 只处理前 num_filter 节
     * @param omega 目标通带边沿的模拟角频率(rad/sec)
     * @note 极点为 omega/p; 原型有有限零点时零点变成 omega/z, 否则在原点补一个零点
     * @note k 按 1/|p|^2(有零点时再乘 |z|^2) 归一化, 使高频增益与原型直流增益相同
     */
    static void ProtyleToHighpass(std::span<ZPK> protyle, size_t num_filter, double omega) {
        assert(protyle.size() >= num_filter);

        for (size_t i = 0; i < num_filter; ++i) {
            const auto& s = protyle[i];
            ZPK hps = protyle[i];
            double gain = 1.0 / std::norm(s.p);
            hps.p = omega / s.p;
            if (s.z) {
                gain *= std::norm(*s.z);
                hps.z = omega / *s.z;
            }
            else {
                hps.z = 0;
            }
            protyle[i] = hps;
            protyle[i].k *= gain;
        }
    }

    /**
     * @brief 原型 -> 带通, 用中心频率与 Q 指定带宽
     *
     * 做 u = (s^2 + wo^2) / (s * bw) 的映射(bw = wo / Q), 原型 (1)rad/sec 处的边沿
     * 变成 s^2 - bw*s + wo^2 = 0 的两个根, 两个边沿的几何平均是 wo、差是 bw。
     *
     * @param protyle 被就地修改的原型节
     * @param num_filter 原型极点对数, 处理前 num_filter 节
     * @param wo 带通中心角频率(rad/sec), 两个边沿的几何平均
     * @param Q 中心频率 / 带宽, 需要 > 0
     * @note 节数会翻倍: 结果写入 [0, num_filter) 与 [num_filter, 2*num_filter) 两半,
     *       因此 protyle 至少要有 2 * num_filter 个元素
     * @note 无零点的原型节会拆成"原点零点"与"无穷远零点"两半
     */
    static void ProtyleToBandpass(std::span<ZPK> protyle, size_t num_filter, double wo, double Q) {
        assert(protyle.size() >= num_filter * 2);

        double bw = wo / Q;
        double wo2 = wo * wo;

        for (size_t i = 0; i < num_filter; ++i) {
            ZPK s = protyle[i];
            ZPK bp1;
            ZPK bp2;
            bp1.k = s.k;
            bp2.k = 1;

            if (s.z) {
                auto z_delta = std::sqrt((*s.z * *s.z * bw * bw) - 4.0 * wo2);
                bp1.z = ScaleComplex((*s.z * bw) + z_delta, 0.5);
                bp2.z = ScaleComplex((*s.z * bw) - z_delta, 0.5);
            }
            else {
                bp1.z = 0.0;
                bp2.z = std::nullopt;
                bp1.k *= bw;
                bp2.k *= bw;
            }

            auto p_delta = std::sqrt((s.p * s.p * bw * bw) - 4.0 * wo2);
            bp1.p = ScaleComplex((s.p * bw) + p_delta, 0.5);
            bp2.p = ScaleComplex((s.p * bw) - p_delta, 0.5);

            protyle[i] = bp1;
            protyle[i + num_filter] = bp2;
        }
    }

    /**
     * @brief 原型 -> 带通, 用两个边沿频率指定带宽
     * @param protyle 被就地修改的原型节
     * @param num_filter 原型极点对数, 处理前 num_filter 节
     * @param w1 低边沿的模拟角频率(rad/sec), w1 < w2
     * @param w2 高边沿的模拟角频率(rad/sec)
     * @note 带宽取 bw = w2 - w1; 节数翻倍, protyle 至少要有 2 * num_filter 个元素
     * @note 与 ProtyleToBandpass(wo, Q) 的区别是这里直接给两个边沿,
     *       且两半节的 k 都取 sqrt(原型节 k)
     */
    static void ProtyleToBandpass2(std::span<ZPK> protyle, size_t num_filter, double w1, double w2) {
        assert(protyle.size() >= num_filter * 2);

        double bw = w2 - w1;
        for (size_t i = 0; i < num_filter; ++i) {
            ZPK bp1;
            ZPK bp2;
            ZPK s = protyle[i];
            bp2.k = bp1.k = std::sqrt(s.k);
            if (s.z) {
                auto p_delta = std::sqrt(s.p * s.p * bw * bw - 4.0 * w1 * w2);
                auto z_delta = std::sqrt(*s.z * *s.z * bw * bw - 4.0 * w1 * w2);
                bp1.p = ScaleComplex(s.p * bw + p_delta, 0.5);
                bp2.p = ScaleComplex(s.p * bw - p_delta, 0.5);
                bp1.z = ScaleComplex(*s.z * bw + z_delta, 0.5);
                bp2.z = ScaleComplex(*s.z * bw - z_delta, 0.5);
            }
            else {
                auto delta = std::sqrt(s.p * s.p * bw * bw - 4.0 * w1 * w2);
                bp1.p = ScaleComplex(s.p * bw + delta, 0.5);
                bp2.p = ScaleComplex(s.p * bw - delta, 0.5);
                bp1.z = 0;
                bp1.k *= bw;
                bp2.k *= bw;
            }
            protyle[i] = bp1;
            protyle[i + num_filter] = bp2;
        }
    }

    /**
     * @brief 原型 -> 带阻, 用中心频率与 Q 指定带宽
     *
     * 先做原型 -> 高通(bw = wo / Q), 再做高通 -> 带阻; 原型 (1)rad/sec 处的边沿
     * 变成 s^2 - bw*s + wo^2 = 0 的两个根, 两个边沿的几何平均是 wo、差是 bw。
     *
     * @param protyle 被就地修改的原型节
     * @param num_filter 原型极点对数, 处理前 num_filter 节
     * @param wo 带阻中心角频率(rad/sec), 也是陷波零点所在频率
     * @param Q 中心频率 / 带宽, 需要 > 0
     * @note 节数会翻倍: 结果写入 [0, num_filter) 与 [num_filter, 2*num_filter) 两半,
     *       因此 protyle 至少要有 2 * num_filter 个元素
     */
    static void ProtyleToBandstop(std::span<ZPK> protyle, size_t num_filter, double wo, double Q) {
        assert(protyle.size() >= num_filter * 2);

        double bw = wo / Q;
        // 只遍历原型节, 结果写入 i 与 i + num_filter 两半
        for (size_t i = 0; i < num_filter; ++i) {
            // prototype -> highpass at bw
            ZPK s = protyle[i];
            {
                auto const& ss = protyle[i];
                s.k /= std::norm(ss.p);
                s.p = bw / ss.p;
                if (ss.z) {
                    s.k *= std::norm(*ss.z);
                    s.z = bw / *ss.z;
                }
                else {
                    s.z = 0;
                }
            }
            // highpass -> bandstop
            ZPK bp1;
            ZPK bp2;
            bp1.k = bp2.k = std::sqrt(s.k);
            if (s.z) {
                auto p_delta = std::sqrt(s.p * s.p - 4.0 * wo * wo);
                auto z_delta = std::sqrt(*s.z * *s.z - 4.0 * wo * wo);
                bp1.p = ScaleComplex(s.p + p_delta, 0.5);
                bp2.p = ScaleComplex(s.p - p_delta, 0.5);
                bp1.z = ScaleComplex(*s.z + z_delta, 0.5);
                bp2.z = ScaleComplex(*s.z - z_delta, 0.5);
            }
            else {
                auto delta = std::sqrt(s.p * s.p - 4.0 * wo * wo);
                bp1.p = ScaleComplex(s.p + delta, 0.5);
                bp2.p = ScaleComplex(s.p - delta, 0.5);
                bp1.z = 0;
            }
            protyle[i] = bp1;
            protyle[i + num_filter] = bp2;
        }
    }

    /**
     * @brief 原型 -> 带阻, 用两个边沿频率指定带宽
     * @param protyle 被就地修改的原型节
     * @param num_filter 原型极点对数, 处理前 num_filter 节
     * @param w1 低边沿的模拟角频率(rad/sec), w1 < w2
     * @param w2 高边沿的模拟角频率(rad/sec)
     * @note 带宽取 bw = w2 - w1; 节数翻倍, protyle 至少要有 2 * num_filter 个元素
     * @note 与 ProtyleToBandstop(wo, Q) 的区别是这里直接给两个边沿
     */
    static void ProtyleToBandstop2(std::span<ZPK> protyle, size_t num_filter, double w1, double w2) {
        assert(protyle.size() >= 2 * num_filter);

        double bw = w2 - w1;
        // 只遍历原型节, 结果写入 i 与 i + num_filter 两半
        for (size_t i = 0; i < num_filter; ++i) {
            ZPK s = protyle[i];
            {
                auto const& ss = protyle[i];
                s.k /= std::norm(ss.p);
                s.p = bw / ss.p;
                if (ss.z) {
                    s.k *= std::norm(*ss.z);
                    s.z = bw / *ss.z;
                }
                else {
                    s.z = 0;
                }
            }

            ZPK bp1;
            ZPK bp2;
            bp1.k = bp2.k = std::sqrt(s.k);
            if (s.z) {
                auto p_delta = std::sqrt(s.p * s.p - 4.0 * w1 * w2);
                auto z_delta = std::sqrt(*s.z * *s.z - 4.0 * w1 * w2);
                bp1.p = ScaleComplex(s.p + p_delta, 0.5);
                bp2.p = ScaleComplex(s.p - p_delta, 0.5);
                bp1.z = ScaleComplex(*s.z + z_delta, 0.5);
                bp2.z = ScaleComplex(*s.z - z_delta, 0.5);
            }
            else {
                auto delta = std::sqrt(s.p * s.p - 4.0 * w1 * w2);
                bp1.p = ScaleComplex(s.p + delta, 0.5);
                bp2.p = ScaleComplex(s.p - delta, 0.5);
                bp1.z = 0;
            }
            protyle[i] = bp1;
            protyle[i + num_filter] = bp2;
        }
    }

    // --------------------------------------------------------------------------------
    // 离散化
    // --------------------------------------------------------------------------------
    /**
     * @brief 双线性变换, 模拟 ZPK -> 数字 ZPK
     *
     * 做 s = 2*fs*(1 - z^-1)/(1 + z^-1): 极点为 (k+p)/(k-p), k = 2*fs;
     * 有限零点为 (k+z)/(k-z), 无穷远零点变成 z = -1(Nyquist)。
     *
     * @param analog 被就地修改的模拟域零极点节
     * @param fs 采样率(Hz)
     * @note 每节的 k 按 |k-z|^2/|k-p|^2(无零点时 1/|k-p|^2)缩放, 保持频响幅度不变
     * @note 变换后每节一定带有有限零点, 可以直接交给 TfToBiquad
     */
    static void Bilinear(std::span<ZPK> analog, double fs) {
        std::complex k = 2.0 * fs;
        for (size_t i = 0; i < analog.size(); ++i) {
            const ZPK& s = analog[i];
            ZPK z;
            if (s.z) {
                z.p = (k + s.p) / (k - s.p);
                z.z = (k + *s.z) / (k - *s.z);
                z.k = s.k * std::real((k - *s.z) * (k - std::conj(*s.z)) / (k - s.p) / (k - std::conj(s.p)));
            }
            else {
                z.p = (k + s.p) / (k - s.p);
                z.z = -1;
                z.k = s.k / std::real((k - s.p) * (k - std::conj(s.p)));
            }
            analog[i] = z;
        }
    }

    /**
     * @brief Ivantsov 理想双线性变换的一般形式(论文 §4), 模拟 ZPK -> 数字 ZPK
     *
     * 逐节把极点 / 零点当作常数项为 1 的二次因子映射(每个 ZPK 仍是一个共轭对):
     * - 复共轭对: 论文 (3.7) 的 phi1/phi2, 数字根取上半平面的一支;
     * - 实重根: 论文 (4.2) 的一次因子映射两次;
     * - 原点零点(z = 0): 映射为 z = 1 的二重零点, 常数 fs^2;
     * - 无穷远零点(z = nullopt): 映射为 z = -phi(0) 的二重零点;
     * - 每节的 k 按这些因子的常数项归一化, 保持该节的模拟增益.
     *
     * @param analog 被就地修改的模拟域零极点节
     * @param fs 采样率(Hz)
     * @param sigma 形状参数; 论文的幅度最优区间是 [2, pi*sqrt(2/3)]
     * @note 不做预畸变: 直接使用给定的模拟根. 要精确匹配某数字参考频率, 请先用
     *       PrewarpIvantsov() 得到模拟角频率, 再按它缩放根/截止频率后调用
     * @note 变换后每节都有有限零点, 可以直接交给 TfToBiquad
     * @note 每个 ZPK 节仍表示一个共轭对(或实重根), 不改变节数; 不处理原点极点
     */
    static void Ivantsov(std::span<ZPK> analog, double fs, double sigma) {
        for (auto& section : analog) {
            std::complex<double> const p = section.p;
            double const p_abs = std::abs(p);
            assert(p_abs > 0.0);

            double den_norm;
            std::complex<double> digital_p;
            if (std::abs(p.imag()) <= kIvantsovRealTolerance * std::max(1.0, p_abs)) {
                double const c = IvantsovMapReal(p, fs, sigma);
                den_norm = (1.0 + c) * (1.0 + c);
                digital_p = {-c, 0.0};
            }
            else {
                auto const mapped = IvantsovMapPair(p, fs, sigma);
                den_norm = mapped.norm;
                digital_p = mapped.root;
            }

            double num_norm;
            double num_const;
            std::complex<double> digital_z;
            if (!section.z) {
                double const phi0 = IvantsovPhi(0.0, sigma);
                num_norm = (1.0 + phi0) * (1.0 + phi0);
                num_const = 1.0;
                digital_z = {-phi0, 0.0};
            }
            else if (section.z->real() == 0.0 && section.z->imag() == 0.0) {
                num_norm = 1.0;
                num_const = fs * fs;
                digital_z = {1.0, 0.0};
            }
            else {
                std::complex<double> const z = *section.z;
                double const z_abs = std::abs(z);
                if (std::abs(z.imag()) <= kIvantsovRealTolerance * std::max(1.0, z_abs)) {
                    double const c = IvantsovMapReal(z, fs, sigma);
                    num_norm = (1.0 + c) * (1.0 + c);
                    digital_z = {-c, 0.0};
                }
                else {
                    auto const mapped = IvantsovMapPair(z, fs, sigma);
                    num_norm = mapped.norm;
                    digital_z = mapped.root;
                }
                num_const = std::norm(z);
            }

            section.p = digital_p;
            section.z = digital_z;
            section.k *= (num_const / std::norm(p)) * (den_norm / num_norm);
        }
    }

    /// 两参数重载: sigma 取 kDefaultIvantsovSigma, 与 Bilinear(analog, fs) 同形
    static void Ivantsov(std::span<ZPK> analog, double fs) {
        Ivantsov(analog, fs, kDefaultIvantsovSigma);
    }

    /**
     * @brief 数字域 ZPK 转成双二阶系数
     *
     * 每节映射为 b0 = k, b1 = -2*k*Re(z), b2 = k*|z|^2, a1 = -2*Re(p), a2 = |p|^2,
     * 也就是 H(z) = k(1 - z*z^-1)(1 - z'*z^-1) / ((1 - p*z^-1)(1 - p'*z^-1))。
     *
     * @param digital 数字域零极点节
     * @param biquad 输出的双二阶系数, 至少 digital.size() 个
     * @pre 每节都必须有有限零点(通常先调用 Bilinear, 无穷远零点会被写成 z = -1),
     *      否则解引用空的 optional 是未定义行为
     * @warning 系数按 float 存放: 高选择性/窄陷波设计的实测频响会与设计值有偏差,
     *          偏差量随极点靠近单位圆而变大
     * @note 高 Q/窄带级联请先用 @ref NormalizeSectionGains 重分配节增益,
     *       否则 TDF2 等直接型结构的状态范围可能达到 1e±N, 放大量化噪声
     */
    static void TfToBiquad(std::span<ZPK> digital, std::span<BiquadCoeff> biquad) {
        assert(biquad.size() >= digital.size());

        size_t num_filter = digital.size();
        for (size_t i = 0; i < num_filter; ++i) {
            const auto& z = digital[i];
            float k = static_cast<float>(z.k);
            float b0 = static_cast<float>(k);
            float b1 = static_cast<float>(-k * 2.0 * std::real(*z.z));
            float b2 = static_cast<float>(k * std::norm(*z.z));
            float a1 = static_cast<float>(-2.0 * std::real(z.p));
            float a2 = static_cast<float>(std::norm(z.p));

            auto& coeff = biquad[i];
            coeff.a1 = a1;
            coeff.a2 = a2;
            coeff.b0 = b0;
            coeff.b1 = b1;
            coeff.b2 = b2;
        }
    }

    /**
     * @brief 按级联 L∞ 峰值重新分配各 SOS 的增益项
     *
     * 对级联 ZPK 节逐级计算原始响应的峰值 P_i, 第 i 节的增益乘以
     * P_{i-1}/P_i (首节 1/P_0), 使每一级累计响应峰值都为 1。
     * 这样极点造成的巨大/微小节增益会被相邻级的零点/增益抵消, 避免
     * TDF2 等直接型结构出现 1e±N 的状态范围。
     *
     * 峰值在每节极点/零点角附近的小邻域内搜索(设计期近似); 近似只影响
     * 增益如何分配, 返回的 P_n 仍精确保持总传递函数。
     *
     * @param digital 数字域 ZPK 节(Bilinear 之后, 每节应有有限零点)
     * @return 级联末端应乘上的总增益 P_n(归一化后级联的峰值响应为 1)
     * @note 不改变总传递函数: H = P_n * (归一化级联); 输出端乘 P_n 即可还原
     * @note 节顺序会影响 P_i 与最终的 P_n, 但不会改变总传递函数
     */
    static double NormalizeSectionGains(std::span<ZPK> digital) {
        if (digital.empty()) {
            return 1.0;
        }

        // 候选频率: 0/pi + 每节极点角(带通/谐振峰的近似位置)。峰值只需
        // 近似用于分配增益, 总传递函数由返回的 P_n 精确保持, 因此不需要
        // 全局细网格。
        std::vector<double> candidates;
        candidates.reserve(2 + digital.size());
        candidates.push_back(0.0);
        candidates.push_back(pi);
        for (auto const& s : digital) {
            double const w0 = std::abs(std::arg(s.p));
            if (w0 > 0.0 && w0 < pi) {
                candidates.push_back(w0);
            }
        }

        std::vector<std::complex<double>> zi(candidates.size());
        for (size_t j = 0; j < candidates.size(); ++j) {
            zi[j] = std::polar(1.0, -candidates[j]);
        }

        // 先记录原始级联的累计峰值；后续缩放不能影响这些峰值
        std::vector<double> peaks(digital.size());
        std::vector<std::complex<double>> cumulative(candidates.size(), {1.0, 0.0});
        for (size_t i = 0; i < digital.size(); ++i) {
            auto const& s = digital[i];
            std::complex<double> const p_conj = std::conj(s.p);
            std::complex<double> const z = s.z ? *s.z : std::complex<double>{0.0, 0.0};
            std::complex<double> const z_conj = std::conj(z);
            double peak = 0.0;
            for (size_t j = 0; j < candidates.size(); ++j) {
                std::complex<double> num{1.0, 0.0};
                if (s.z) {
                    num = (1.0 - z * zi[j]) * (1.0 - z_conj * zi[j]);
                }
                auto const den = (1.0 - s.p * zi[j]) * (1.0 - p_conj * zi[j]);
                cumulative[j] *= s.k * num / den;
                peak = std::max(peak, std::abs(cumulative[j]));
            }
            peaks[i] = std::max(peak, 1e-300);
        }

        double previous_peak = 1.0;
        for (size_t i = 0; i < digital.size(); ++i) {
            double const scale = (i == 0) ? 1.0 / peaks[0] : previous_peak / peaks[i];
            digital[i].k *= scale;
            previous_peak = peaks[i];
        }
        return peaks.back();
    }

    /**
     * @brief 双线性变换的预畸变: 数字频率 -> 模拟角频率
     * @param freq 数字频率(Hz)
     * @param fs 采样率(Hz)
     * @return 模拟角频率(rad/sec), 即 2*fs*tan(pi*freq/fs)
     * @note 逆变换为 freq = fs/pi * atan(omega/(2*fs))
     */
    static double PrewarpBilinear(double freq, double fs) {
        return 2 * fs * std::tan(freq * pi / fs);
    }

    /**
     * @brief Ivantsov 变换的预畸变: 数字参考频率 -> 模拟角频率
     *
     * 由论文 (2.9) 的 F(omega) = freq 解出
     *
     *     omega = sqrt(sigma^2 + pi^2 cot^2(pi*freq/fs)),
     *
     * 再换成模拟角频率 2*pi*fs/omega。sigma = 0 时与 PrewarpBilinear 完全一致。
     *
     * @param freq 数字参考频率(Hz)
     * @param fs 采样率(Hz)
     * @param sigma 形状参数; 论文的幅度最优区间是 [2, pi*sqrt(2/3)]
     * @return 模拟角频率(rad/sec), 可直接用来缩放原型
     * @note freq > fs/2 时按 Ivantsov 的 omega = 2*pi/wc 近似, 返回 2*pi*freq
     */
    static double PrewarpIvantsov(double freq, double fs,
                                  double sigma = kDefaultIvantsovSigma) {
        double const wc = 2.0 * pi * freq / fs;
        double omega;
        if (wc > pi) {
            omega = 2.0 * pi / wc;
        }
        else {
            double const cot = pi / std::tan(0.5 * wc);
            omega = std::sqrt(sigma * sigma + cot * cot);
        }
        return 2.0 * pi * fs / omega;
    }

private:
    /// 判定"实重根"的相对阈值(实部/虚部比较用)
    static constexpr double kIvantsovRealTolerance = 1e-12;

    /// 二次因子的数字映射结果
    struct IvantsovQuad {
        double c1;   ///< z^-1 系数
        double c2;   ///< z^-2 系数
        double norm; ///< z = 1 处的值 1 + c1 + c2
        std::complex<double> root; ///< 上半平面的代表根
    };

    /// 论文 (2.6): (pi - sqrt(x^2 + sigma^2)) / (pi + sqrt(x^2 + sigma^2))
    static double IvantsovPhi(double x, double sigma) noexcept {
        double const value = std::sqrt(x * x + sigma * sigma);
        return (pi - value) / (pi + value);
    }

    /// 论文 (3.7) 的 phi1 / phi2; nu + kappa 在浮点舍入下可能微负, 截断到 0
    static void IvantsovPhi12(double x, double y, double sigma,
                              double& p1, double& p2) noexcept {
        double const x2 = x * x;
        double const y2 = y * y;
        double const s2 = sigma * sigma;
        double const nu = std::sqrt(x2 * x2 + 2.0 * x2 * s2 * (2.0 * y2 - 1.0) + s2 * s2);
        double const kappa = x2 * (2.0 * y2 - 1.0) + s2;
        double const root = std::sqrt(std::max(nu + kappa, 0.0));
        double const den = pi * pi + pi * std::numbers::sqrt2_v<double> * root + nu;
        p1 = (2.0 * pi * pi - 2.0 * nu) / den;
        p2 = (pi * pi - pi * std::numbers::sqrt2_v<double> * root + nu) / den;
    }

    /// 1 + c1*z^-1 + c2*z^-2 的上半平面代表根
    static std::complex<double> IvantsovRootOfQuad(double c1, double c2) noexcept {
        std::complex<double> const disc = std::sqrt(std::complex<double>{c1 * c1 - 4.0 * c2, 0.0});
        std::complex<double> const r1 = 0.5 * (-c1 + disc);
        std::complex<double> const r2 = 0.5 * (-c1 - disc);
        if (r1.imag() < 0.0) {
            return r2;
        }
        if (r2.imag() > r1.imag()) {
            return r2;
        }
        return r1;
    }

    /// 复共轭对 -> 数字二次因子; x = 2*pi*fs/|r|, y = -Re(r)/|r|
    static IvantsovQuad IvantsovMapPair(std::complex<double> r, double fs, double sigma) noexcept {
        double const abs_r = std::abs(r);
        assert(abs_r > 0.0);
        double const x = 2.0 * pi * fs / abs_r;
        double const y = -r.real() / abs_r;
        double p1;
        double p2;
        IvantsovPhi12(x, y, sigma, p1, p2);
        double c1;
        double c2;
        if (r.real() <= 0.0) {
            c1 = p1;
            c2 = p2;
        }
        else {
            assert(p2 != 0.0);
            c1 = p1 / p2;
            c2 = 1.0 / p2;
        }
        return {c1, c2, 1.0 + c1 + c2, IvantsovRootOfQuad(c1, c2)};
    }

    /// 实重根 -> 一次原子映射的 c(数字因子 (1 + c*z^-1)/(1 + c))
    static double IvantsovMapReal(std::complex<double> r, double fs, double sigma) noexcept {
        double const abs_r = std::abs(r);
        assert(abs_r > 0.0);
        double const x = 2.0 * pi * fs / abs_r;
        if (r.real() <= 0.0) {
            return IvantsovPhi(x, sigma);
        }
        return 1.0 / IvantsovPhi(x, sigma);
    }
};
} // namespace qwqdsp_filter
