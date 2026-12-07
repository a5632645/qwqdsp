# qwqdsp

存储我曾经使用过的东西（重复造轮子！），为了防止每次都要去仓库找代码复制，将它们全部打包到一起

> [!NOTE]
> 这不是什么正经的DSP库，里面存储了大量未优化和尝试的代码

> 贡献  
> 很乐意有人提交pull request（如果有的话就好）  

## 📦 依赖 (Dependencies)

- **C++20** 或更高版本。

| 依赖 | 开关 | 说明 |
|------|------|------|
| **Eigen3** | `QWQDSP_HAVE_EIGEN`（由外部定义） | 启用 `rls_filter`、`swift_f0` 等（外部提供 Eigen 并负责 include） |
| **PFFFT** | 默认 | 实数和复数 FFT 后端，由 CMake 目标 `qwqdsp` 自动链接 |
| **Intel IPP** | `QWQDSP_HAVE_IPP`（由外部定义） | 优先使用 IPP 后端（外部提供 IPP 并链接） |
| **Apple Accelerate** | `QWQDSP_HAVE_ACCELERATE`（由外部定义） | macOS 上优先使用 vDSP 后端（外部链接 Accelerate） |
| **SIMDe** | `QWQDSP_HAVE_SIMDE`（由外部定义） | 非 x86 平台模拟 SIMD（头文件直接 include `<x86/avx2.h>` / `<x86/sse4.1.h>`） |
| **raylib** | `QWQDSP_USE_RAYLIB=ON` | 构建 raylib 依赖的 GUI example（`example/gui`）与 `labs/playing` 实验；raylib 由外部提供 |
| **matplot++** | `QWQDSP_USE_MATPLOT=ON` | 无头 example 直接出图（如 `example/offline/adaptive`） |

构建前在仓库根目录运行 `git submodule update --init libs/pffft`。手动集成默认 FFT 后端时，需要提供 PFFFT 的头文件并链接其单精度库。

## files

- cmake
- example: 可运行的示例程序，不一定包含qwqdsp的头文件，分为gui和非gui(offline)
- include: 库里所有实现算法的类，纯头文件
- labs: 用于探索各种各样的dsp算法
- license: 引用仓库的许可证
- notebooks: 用于探索各种各样dsp算法，ipynb版本
- support
- tests: 关于各种库实现的测试项目
- tools: 用于生成算法依赖的系数
- work_dir: 音频资源的存储地点
