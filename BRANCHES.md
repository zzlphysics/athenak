# 双黑洞 GRMHD 分支与标签指南

继续开发时选择下表中的分支。复现 B2 生产续算时使用 [`bbh-bhl-production-v1`](https://github.com/zzlphysics/athenak/tree/bbh-bhl-production-v1)，固定在 [`821f76d8`](https://github.com/zzlphysics/athenak/commit/821f76d82eb2d1bbfb083e296f924c44bf015074)。该标签保留生产用的源代码、输入配置和诊断工具。后续的分支整理只修改了文档和 Git 引用。

## 长期保留的三个分支

| 分支 | 用途 | 代表版本 |
|---|---|---|
| [`codex/level-subcycling`](https://github.com/zzlphysics/athenak/tree/codex/level-subcycling) | 原始基线。给定双洞度规、严格 2∶1 分层时间推进、移动 AMR 与 4PN 算例。用于复现显存优化前的行为。 | [`d95d9935`](https://github.com/zzlphysics/athenak/commit/d95d99352e3390756036f0a640730ef537cb688a) |
| [`codex/dynamic-field-capacity`](https://github.com/zzlphysics/athenak/tree/codex/dynamic-field-capacity) | 通用优化版。继承基线，包含三阶段显存优化、MPI-IO 修复和五点前瞻。适合原有 4PN 算例或派生新课题。 | [`3c59ec29`](https://github.com/zzlphysics/athenak/commit/3c59ec2964a31eb25ef282df0fd4dd7e6194f0c5) |
| [`codex/bbh-bhl-wind`](https://github.com/zzlphysics/athenak/tree/codex/bbh-bhl-wind) | 双洞来流研究。继承通用优化版，增加磁化来流 B2、零场对照 H0、局部三维输出和输运诊断。 | [`821f76d8`](https://github.com/zzlphysics/athenak/commit/821f76d82eb2d1bbfb083e296f924c44bf015074) · [差异](https://github.com/zzlphysics/athenak/compare/3c59ec2964a31eb25ef282df0fd4dd7e6194f0c5...821f76d82eb2d1bbfb083e296f924c44bf015074) |

`main` 是仓库默认分支。它与上述开发线从 [`2c75954c`](https://github.com/zzlphysics/athenak/commit/2c75954caaaef018e1e43e039ba964adeab48915) 分开。这条开发线单独移植了 MPI-IO 修复，尚未合并完整的 `main`。

## 五个固定标签

前四个标签替代原来的中间分支，均指向原分支最后一次提交。第五个标签固定生产版本，来流研究分支可继续向前开发。

| 标签 | 原分支或用途 | 固定提交 | 该阶段的变化 |
|---|---|---|---|
| [`memory-opt-stage1`](https://github.com/zzlphysics/athenak/tree/memory-opt-stage1) | `codex/subcycling-level-scratch` | [`9b7fbaf5`](https://github.com/zzlphysics/athenak/commit/9b7fbaf5e83b75289cd80dbf69dfebb54335cdeb) · [差异](https://github.com/zzlphysics/athenak/compare/d95d99352e3390756036f0a640730ef537cb688a...9b7fbaf5e83b75289cd80dbf69dfebb54335cdeb) | 按层复用 MHD 面通量、电场及 FOFC 试算数组。分层推进默认启用 `<time>/level_scratch`。 |
| [`memory-opt-stage1-mpi-io`](https://github.com/zzlphysics/athenak/tree/memory-opt-stage1-mpi-io) | `codex/subcycling-level-scratch-mpi-io` | [`88095ed2`](https://github.com/zzlphysics/athenak/commit/88095ed2aa4a88ba4495c9b7d60925a60e8ba89d) · [差异](https://github.com/zzlphysics/athenak/compare/9b7fbaf5e83b75289cd80dbf69dfebb54335cdeb...88095ed2aa4a88ba4495c9b7d60925a60e8ba89d) | 引入 [上游修复 #786](https://github.com/zzlphysics/athenak/commit/c8d5c33e39089f005e416bf839652f6796fa6e82)，用 `MPI_File_set_size` 集体截断文件。可单独检查输出和重启行为。 |
| [`memory-opt-stage2`](https://github.com/zzlphysics/athenak/tree/memory-opt-stage2) | `codex/subcycling-sparse-buffers` | [`361c4c3d`](https://github.com/zzlphysics/athenak/commit/361c4c3d8fbb3849c6bff54b7717c78abd96f4b5) · [差异](https://github.com/zzlphysics/athenak/compare/88095ed2aa4a88ba4495c9b7d60925a60e8ba89d...361c4c3d8fbb3849c6bff54b7717c78abd96f4b5) | 按邻居拓扑分配通信缓冲与跨层通量寄存器。`<time>/sparse_buffers` 与 `level_scratch` 可独立切换。 |
| [`bbh-amr-five-point`](https://github.com/zzlphysics/athenak/tree/bbh-amr-five-point) | `codex/five-point-bbh-amr` | [`0586e5e3`](https://github.com/zzlphysics/athenak/commit/0586e5e3d0641a17490df342cc7595771e5ac854) · [差异](https://github.com/zzlphysics/athenak/compare/361c4c3d8fbb3849c6bff54b7717c78abd96f4b5...0586e5e3d0641a17490df342cc7595771e5ac854) | `<problem>/refinement_lookahead_samples` 可取 3 或 5。它控制移动 AMR 的轨道前瞻，度规仍在每个 RK 子阶段求值。 |
| [`bbh-bhl-production-v1`](https://github.com/zzlphysics/athenak/tree/bbh-bhl-production-v1) | B2 生产续算 | [`821f76d8`](https://github.com/zzlphysics/athenak/commit/821f76d82eb2d1bbfb083e296f924c44bf015074) | 保留高频物理诊断、视界尺度测量、CT 磁场审计和[生产续算配置](inputs/dyngr/bbh_bhl_production.athinput)。 |

## 显存优化对照组

| 阶段 | 对照版本 | 优化版本 | 主要开关 |
|---|---|---|---|
| 一，跨层复用临时数组 | [`d95d9935`](https://github.com/zzlphysics/athenak/commit/d95d99352e3390756036f0a640730ef537cb688a) | `memory-opt-stage1` | `<time>/level_scratch` |
| 二，稀疏通信缓冲和寄存器 | `memory-opt-stage1-mpi-io` | `memory-opt-stage2` | `<time>/sparse_buffers` |
| 三，常驻物理场动态扩容 | `bbh-amr-five-point` | [`3c59ec29`](https://github.com/zzlphysics/athenak/commit/3c59ec2964a31eb25ef282df0fd4dd7e6194f0c5) · [差异](https://github.com/zzlphysics/athenak/compare/0586e5e3d0641a17490df342cc7595771e5ac854...3c59ec2964a31eb25ef282df0fd4dd7e6194f0c5) | `<mesh_refinement>/dynamic_field_capacity` |

对比时固定网格、分区和每个 MPI 进程的块数上限。也可以在同一版本中只改变一个开关。第三阶段在 AMR 同步时刻扩容，`max_nmb_per_rank` 仍是上限。动态扩容要求分层推进、动态 AMR 和给定动态 ADM 度规的 MHD 算例，不支持 Z4c。

## 算例入口

* **轨道跟踪**　[4PN 基准输入](inputs/dyngr/effective_bbh_4pn_128_five_sample.athinput)采用 ±1024 M 模拟域、128³ 根网格、31 M 的 L6 加密半径和 M/32 的最细网格。需要单独提供输入指定的轨道表。改动前瞻采样或根步长后，用 [预加密检查工具](scripts/audit_bbh_amr_preseed.py)复核初始覆盖。
* **双洞来流**　参阅[算例与诊断说明](inputs/dyngr/README.bbh_bhl.md)。新算例从 [输入生成器](scripts/generate_bbh_wind.py)开始。H0 对照须从零磁场初始条件开始。[生产续算配置](inputs/dyngr/bbh_bhl_production.athinput)继承已有检查点的网格和输出定义，不能单独用于冷启动。

## 来流研究的五个代码版本

| 提交 | 增量 |
|---|---|
| [`6322271d`](https://github.com/zzlphysics/athenak/commit/6322271d9d466f79e57a5056b550f9c4787a293e) | 圆轨道双洞来流初边值、随动球面积分与初始网格生成。 |
| [`024dd391`](https://github.com/zzlphysics/athenak/commit/024dd391fdeab7e2a56176276a53161cda23cd2e) | 同步子步上的双洞高频历史和近洞、质心三维快照。 |
| [`46faf1db`](https://github.com/zzlphysics/athenak/commit/46faf1db82851f15b9c2e30d4542abd6a01f8c23) | 大型 AMR 检查点参数头的读取与物理场位置对齐。 |
| [`214bd01a`](https://github.com/zzlphysics/athenak/commit/214bd01a38e8432249de5a4c00e75ff0a63b3d29) | H0 零场对照、外侧输运、尾迹与切除区覆盖诊断。 |
| [`821f76d8`](https://github.com/zzlphysics/athenak/commit/821f76d82eb2d1bbfb083e296f924c44bf015074) | 视界尺度的单边估计、质量与应力通量分解、共享面磁场审计和生产续算配置。 |

在给定叠加度规下，分量半径 2mᵢ 只代表视界尺度。分析时同时保留外侧参考面和切除区覆盖信息。相关检查见 [球面积分](scripts/check_bbh_horizon.py)、[原生三维快照](scripts/check_bbh_horizon_dump.py)和 [CT 面心磁场](scripts/check_bbh_horizon_ct.py)。

## 查看差异与复现

以下命令使用固定版本，分支继续开发后仍可复查。切换前先保存工作区改动。

```sh
git fetch origin --tags
git diff --stat d95d9935..memory-opt-stage1
git diff --stat memory-opt-stage1-mpi-io..memory-opt-stage2
git diff --stat bbh-amr-five-point..3c59ec29
git switch --detach bbh-bhl-production-v1
git submodule update --init --recursive
```

复现时同时记录输入文件、外部轨道表或检查点的校验值、编译选项、Kokkos 子模块版本及 MPI 进程数。
