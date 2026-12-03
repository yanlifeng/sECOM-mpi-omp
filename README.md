# sECOM：CPU 上的 OpenMP 与 MPI 并行版

本仓库从原作者提供的 sECOM 源码和**台风天鸽澳门正压漫滩算例**出发，研究怎样在保留串行数值结果和输出格式的前提下，用多核 CPU 缩短运行时间、降低 MPI 进程内存。它是研究实现，不是上游官方并行发行版。

**[并行优化总报告（2026-12-03）](docs/SECOM_PARALLEL_RESULTS.md)**：各版改了哪些内核、加速比以谁为分母、哪些文件逐字节一致，以及原始边界为何限制了整场验证。

### 结果速览

p3 单节点；除特别注明外，都是同一个 **372 × 479** 网格、**4,800 个内模步**（模拟 80 分钟）的端到端墙钟中位数，含初始化和输出。

| 用途 | 版本与布局 | 实测结果 |
| --- | --- | --- |
| 单机共享内存 | OpenMP v44，32 线程；v46，64 线程 | **11.884 秒 / 10.712 秒**，分别为冻结原串行的 **27.39× / 30.39×**。两组不是同版本强扩展。 |
| 32 进程速度基线 | MPI r014，32 MPI × 1 线程 | **12.968 秒**（5 次）；对冻结原串行 **25.11×**，对同日重跑原串行 **24.12×**。 |
| 降低每进程内存（实验） | 分块 MPI r18，32 MPI × 1 线程 | 同批旧 MPI **13.034 → 12.467 秒**；普通进程峰值约 **254–265 → 35–40 MiB**，rank 0 仍约 **261 MiB**。不作为默认版。 |

**正确性范围：** 4,800 步窗口中，上述版本的六个输出文件均与对应原串行逐字节一致。延长到故障前一秒（第 41,339 步）时，p3 原串行已正常结束，r18 同窗口的六文件核对尚未完成。原始输入在第 41,340 步出现边界插值除零；没有把短算例成绩当成完整 71,712 步台风验证，也没有以串并一致代替观测精度。

### 从哪里开始

- **运行和复现：** [构建说明](BUILD.md) · [冻结的 24 个开发输入](case20m/input/) · [MPI 调用及适用条件](validationmpi/RUNTIME.md)。不要直接在输入模板目录运行。
- **选择代码：** 默认分支保留已验收的 MPI/OpenMP 实现，MPI 标签 `secom-mpi-v2-32`；纯 OpenMP 标签 `secom-omp-v46-64`，回退版 `secom-omp-v44-64`。r18 为单独研究线，本次只发布它的结果，不将其实验源码并入默认分支。
- **原始证据：** [OpenMP 32 核起点](validation/REPORT.md) · [后续 OpenMP 实验](validation/OMP64.md) · [MPI 配对计时及瞬态回归](validationmpi/RESULTS.md) · [r18 逐次耗时和全部 rank 的峰值](docs/evidence/macau-p3-20261203.json)。

English: CPU parallelization of the Macau Hato barotropic sECOM case. The default branch carries the accepted MPI/OpenMP code. The [results report](docs/SECOM_PARALLEL_RESULTS.md) separates end-to-end speed, per-rank memory and bytewise regression from full-storm or observational validation.
