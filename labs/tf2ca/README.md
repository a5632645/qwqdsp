# tf2ca — 数字 IIR 低通分解为两条全通链之和

本目录探索：把一个**奇数阶**数字 IIR 低通滤波器 `H(z) = B(z)/A(z)` 写成两条
全通滤波器链之和

```
H(z)  = 1/2 * ( A0(z) + A1(z) )        LP
Hc(z) = 1/2 * ( A0(z) - A1(z) )        HP（功率互补：|H|^2 + |Hc|^2 = 1）
```

其中每条链都是一串 1 阶 / 2 阶全通节点。这就是 MATLAB `tf2ca` / `ca2tf` 做的事，
也是 EMQF（Elliptic Minimal Q-Factor）滤波器「一个滤波器 + 一个加法」实现的基础。

## 结论速览

- **可分解的必要条件**：阶数 `n` 为奇数 + 分子 `B` 为镜像对称（`b[k] == b[n-k]`）+ 归一化 `H(1)=1`。
  `butter` / `cheby1` / `cheby2` / `ellip` 天然满足后两条，所以**这四族奇数阶低通都能分解**。
- **极点分组规则**（四族经典设计的工程规则）：把 `A` 的所有极点按**模长 |p| 升序**排列
  （1 个实极点 + `(n-1)/2` 个共轭对），**逐个节点交替**分到两条链。
  实极点所在链的阶数为奇数。
- **按「角度」交替要看是哪个角度**：Gazsi 1985 §2.2 说的是 **ψ 平面（= `arg(s)`）左半平面
  根交替**，明确覆盖 inverse Chebyshev（cheby2）；Vaidyanathan 1993 §3.6 把它重述成 **z 平面**
  极点角，那个读法对 cheby2 及部分极端规格失败。实测 `arg(s)` 与按 `|p|` 升序在 6020 例里
  分区完全相同，工程上用 `|p|`。
- **解析滤波器（Hilbert）**：把半带低通做**频率旋转** `z -> -jz` 得到解析滤波器。
  偶阶半带的旋转结果是「复系数两条全通链 + 45° 复权重 `alpha`」
  （`hilbert_even.py`/`.md`）；奇阶半带可写成「两组 `z^-2` 实全通链 + 延迟单元」，
  旋转后正是 `qwqdsp/include/qwqdsp/filter/iir_hilbert.hpp` 的
  `A_real(zeta) + j*z^-1*A_imag(zeta)` 形式（`hilbert_odd.py`/`.md`）。
  两者共用本目录的同一套半带设计与闭式 `Wn`。
- **偶数阶**：实系数两路全通做不到（Nyquist 奇偶性），但放开**复系数全通 + 复权重**后
  偶数阶同样能分解（`H = alpha*A1 + conj(alpha)*A2`，只算一条复链再取实部）。
  推导、数据与未验证边界见 **[even_order.md](even_order.md)**，脚本 `even_order.py`。
  ⚠️ 这条对**极点互异**的设计成立。

## 运行

```bash
# 默认 ellip 7 阶、cutoff=0.3（与 EMQF 文档里 MATLAB tf2ca 的例子同参）
python qwqdsp/labs/tf2ca/odd_order.py

# 指定滤波器
python qwqdsp/labs/tf2ca/odd_order.py --kind butter --order 7 --cutoff 0.3
python qwqdsp/labs/tf2ca/odd_order.py --kind cheby2 --order 9 --cutoff 0.25 --stop 60

# 批量校验表（四族 × 3/5/7/9/11 阶 × 多截止频率）
python qwqdsp/labs/tf2ca/odd_order.py --check

# 极点分组规则与 s 平面角验证
python qwqdsp/labs/tf2ca/split_rule.py
python qwqdsp/labs/tf2ca/arg_s_plane.py
python qwqdsp/labs/tf2ca/arg_s_stress.py --controls

# 偶数阶复系数分解
python qwqdsp/labs/tf2ca/even_order.py
python qwqdsp/labs/tf2ca/even_order.py --check
```

（`odd_order.py` 只跑**奇数阶**；偶数阶的**复系数**分解见 `even_order.py`，
结论摘要见 [even_order.md](even_order.md)。）

输出图片在 `output/`（本地生成）。`odd_order.py` 会打印每条全通链的 1 阶/2 阶节点系数，
可直接对照 `include/qwqdsp/filter/allpass.hpp` 里的 `AllpassOrder1` / `AllpassOrder2` 实现。

## 数学推导

设两条链为全通：`A0 = N0/D0`、`A1 = N1/D1`，其中 `N_i` 是 `D_i` 的**系数反序**
（即镜像多项式 `N_i(z) = z^{-d_i} D_i(1/z)`，保证 |N/D| ≡ 1）。代入并通分：

```
H = 1/2 (N0/D0 + N1/D1) = (N0*D1 + N1*D0) / (2*D0*D1)
```

于是必须有

```
A = D0 * D1
B = (N0*D1 + N1*D0) / 2
```

`B` 是「镜像多项式的对称部分」，因此**必然是镜像对称**的。

## 为什么工程上「按模长交替」能用

对 `butter/cheby1/cheby2/ellip` 这四族，正确的极点分组等于「按 |p| 升序交替」。
两组独立证据：

1. **MATLAB `tf2ca` 发布样例**（EMQF 文档，`ellip(7,2,40,0.3)`；输入与参考输出都只有
   4 位小数）：`validate_reference()` 用同一组系数分解，与参考值在 ~2e-3 内吻合
   （两条链的次序可互换）：
   ```
   官方 d0 = [1 -2.5163 3.3183 -2.2130 0.7457]   d1 = [1 -1.9550 1.8366 -0.6983]
   本目录   D1 = [1 -2.5164 3.3197 -2.2151 0.7469]  D0 = [1 -1.9549 1.8352 -0.6971]
   ```
2. **EMQF `apellip_du.m`**：它按 `beta = |pole|^2` 排序后**交替**把二阶节点分给 `p0`/`p1`，
   与「按 |p| 交替」等价。

### 反例：不能按数字幅角 `arg(p)` 交替

`cheby2` 9 阶、cutoff=0.3（rs=40 dB）时，正确分组按极点幅角（度）列出是

```
幅角(°):   0.00   47.10   49.80   54.92   59.09
归属:      D0     D0      D1      D0      D1      <- 不是交替
```

而按 `|p|` 升序排列的归属恰好交替（`D0,D1,D0,D1,D0`）。类似地 `cheby2` 7 阶
cutoff=0.3、`ellip` 5 阶 cutoff=0.7（rp=0.2、rs=40）也都不满足数字幅角交替。
所以 Lyons 文中「pole interlacing property（按角度交错）」**在数字域角度下**只对部分情形成立；
统一规则是模长（s 平面角见下节）。

### 文献核对：Vaidyanathan 1993 与 Gazsi 1985

**P. P. Vaidyanathan, *Multirate Systems and Filter Banks*, Prentice Hall 1993,
§3.6「IIR Filters Based on Two Allpass Filters」(pp. 88–89)** —— 原文可在
[CaltechAUTHORS 开放获取](https://authors.library.caltech.edu/records/rmhds-22q28)（分章 PDF）核对：

> Given an odd order elliptic transfer function H0(z) = P0(z)/D(z), what is the procedure to
> identify the allpass functions A0(z) and A1(z)? … Let the poles of H0(z) be z0, z1, …, with
> **pole angles** θ0, θ1, …. Let the numbering of poles be such that θ0 < θ1 < …. Then the poles
> of A0(z) are given by z_{2k} and those of A1(z) by z_{2k+1}. **This is called the pole interlace
> property [Gazsi, 1985].**

注意：书上写的是 **z 平面（数字域）的极点角 θ**，不是 s 平面；性质本身归给 Gazsi 1985。

**L. Gazsi, "Explicit Formulas for Lattice Wave Digital Filters", IEEE Trans. Circuits and Systems,
vol. 32, no. 1, pp. 68–88, Jan. 1985, DOI 10.1109/TCS.1985.1085595** —— 原始出处。该论文
**没有合法的开放版本**（OpenAlex：`is_oa: false`、`oa_status: "closed"`、任何仓库都无全文），
下面文字取自**用户复制的 Scribd 页面文本层**（第三方上传，扫描件 OCR 有瑕疵；符号 ψ 在文本层里
常被识别成 `4`/`$`/`#`，已按上下文还原）：

> §2.2 标题：**Alternating Distribution of Poles Among the Lattice Branches**
>
> The reference filter is designed in the **ψ-domain**, i.e., the complex frequency variable ψ is used
> instead of the usual variable p. The relation between ψ and p is given by ψ = tanh(pT/2).
>
> … Finally, solving (11) and selecting the roots of the left half-plane we have the zeros of
> g₁(ψ)g₂(ψ) occur at [15], for l = 1, 2, …, N (20). Comparing (18) and (19) to (20) we can conclude
> that for l odd and even, (20) gives the same values as (18) and (19), respectively, i.e., **the zeros
> of g₁(ψ) and g₂(ψ) will lie in alternating order in the left half-plane of the complex frequency**
> (see Fig. 2). Since the **inverse Chebyshev**, the Chebyshev, and also the Butterworth case can be
> derived as limiting cases of elliptic function prototype filters [17], it is clear that **this
> alternating property remains true also for these filters**.

要点：交替性是在 **ψ 平面（= 双线性变换后、数字域之前的「参考滤波器」复频率）** 上陈述的，
且明确覆盖 **inverse Chebyshev（cheby2）**。而 ψ 与本目录脚本的 `s` 只差一个**正实**因子
（ψ = (z−1)/(z+1)，`s = 2·fs·ψ`，脚本取 `fs = 2`），角度完全相同 —— 所以 Gazsi 说的就是
「按 `arg(s)` 交替」。

### 实测：`arg(s)` 与按 `|p|` 升序

| 脚本 | 覆盖 | 结果 |
|---|---|---|
| `arg_s_plane.py` | 4 族 × 奇数阶 3/5/7/9/11 × cutoff 0.1…0.5（100 例） | **0/100** 失败，分区与 `\|p\|` 全同，最差残差 1.418e-13 |
| `arg_s_stress.py` A–E | 四族 × 奇数阶 3…71 × cutoff 1e-4…0.499999 × rp 0.001–3 dB × rs 20–160 dB（6020 例） | **0/6020** 失败，分区分歧 0 例，最差残差 4.922e-09（TOL=1e-8） |
| `arg_s_stress.py --controls`（数字域 `arg(p)`） | 同一套件的 A/B/C（2700 例） | 失败 **196/2700**：cheby2 188/675、ellip 8/675、butter/cheby1 0/675 |

两组规则在测试范围内分区完全相同；排序裕度上，`|p|` 相邻间隔最小为 **8.26e-14**
（D 组 `ellip` 51 阶 / cutoff=0.0001），`arg(s)` 最小为 **1.295e-9 度**
（C 组 `ellip` 41 阶 / cutoff=0.3）——尽管 `|p|` 的排序裕度更小，6020 例中
两条规则都没有失败或分区分歧。数字域 `arg(p)` 的阳性对照说明这套件确实能抓出错误规则。

因此「按角度交替」的正确读法是 **s 平面极点角**，而工程实现直接用与它在测试范围内等价的
**`|p|` 升序交替**。

## 与仓库现有代码的关系

`include/qwqdsp/filter/parallel_allpass.hpp`：

- 四族（butter/cheby1/cheby2/ellip）都在此实现，系数由「奇数阶模拟原型 + 双线性变换」
  直接生成（`detail::*Prototype`），极点按 |p| 升序交替分配到两条链，**不求根**。
- 数值验证见 `tests/filter/parallel_allpass.cpp`（全通平坦度、功率互补、
  与各族解析幅频逐点对比、椭圆阻带边沿与传输零点个数、退化规格返回 false）。

## 数值注意

`split_by_radius` 仍通过 `np.roots` / `np.poly` 提取极点；窄带 / 高阶时极点聚集，
多项式求根的条件数会放大频响误差（`odd_order.py --check` 的 100 组里 92 组偏差 < 1e-7，
最差 3.8e-2 出现在 `ellip` 11 阶 cutoff=0.1）。真正要落地（如 C++）时应像 EMQF 那样
**直接由设计公式生成节点系数**，而不是先求根再回代。

## 文件

| 文件 | 说明 |
|------|------|
| `tf2ca.py` | 核心：按 `|p|` 交替的极点分组、还原、频响校验、节点拆分 |
| `odd_order.py` | 奇数阶（实系数）：设计→分解→校验→打印节点→对照 MATLAB 样例→出图；`--check` 批量校验 |
| `even_order.py` | 偶数阶（复系数复权重）：共轭分组枚举、最小二乘、逐极点判据、单链形式、实系数对照 |
| `even_order.md` | 偶数阶分解的研究总结（结论 / 推导 / 数据 / 未验证边界） |
| `split_rule.py` | 极点分配规则对照：`|p|` vs 模拟设计角 vs 数字域 `arg(p)` |
| `arg_s_plane.py` | s 平面角 `arg(s)` 与 `|p|` 规则的小规模对照（100 例） |
| `arg_s_stress.py` | `arg(s)` 规则压力扫描 A–E（6020 例）与数字域 `arg(p)` 阳性对照 |
| `hilbert_even.py` | 偶阶「解析滤波器 / Hilbert」构造：半带 → 复全通分解 → 旋转；`--header` 给头文件固定系数打分 |
| `hilbert_even.md` | 上面这条路线的研究总结（含"让数字极点在虚轴上"的三条设计条件与 `Wn` 闭式解） |
| `hilbert_odd.py` | 奇阶「解析滤波器 / Hilbert」构造：半带 → 两组 `z^-2` AP 链 + 延迟 → 旋转（= `iir_hilbert.hpp` 的形式） |
| `hilbert_odd.md` | 奇阶路线的研究总结（含"延迟单元 = 链 A1 上 `z=0` 的极点"的极点计数论证） |
| `output/`  | 生成的图片（本地，未纳入版本管理） |

## 参考

- MATLAB `tf2ca` / `ca2tf`（Coupled-Allpass decomposition）
- Lj. D. Milic, M. D. Lutovac, *Efficient Algorithm for the Design of High-Speed Elliptic IIR Filters*, AEU 57(4), 2003 —— EMQF / `apellip_du`
- https://github.com/vadkudr/EMQFfilters 及 http://vadkudr.org/Algorithms/EMQFdemo/EMQFdemo.html
- F. Harris, *A Most Efficient Digital Filter: The Two-Path Recursive All-Pass Filter*（researchgate 278320928）
- R. Lyons, *Reducing IIR Filter Computational Workload*（仓库 `parallel_allpass.hpp` 引用之一）
