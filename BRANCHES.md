# 双黑洞 GRMHD 分支指南

**双洞来流研究**使用 `codex/bbh-bhl-wind`。[算例与诊断说明](inputs/dyngr/README.bbh_bhl.md)覆盖初始网格、运行参数、磁通与能流定义、质量收支及数据复核。复现启动生产续算时的代码可固定到 [`821f76d8`](https://github.com/zzlphysics/athenak/commit/821f76d82eb2d1bbfb083e296f924c44bf015074)。

**原有 4PN 双洞算例**可从 `codex/dynamic-field-capacity` 开始。它包含全部三阶段显存优化和五点轨道前瞻。需要严格复现旧结果时，使用下表对应的提交及原始输入。

## 版本关系

以下七个分支按开发顺序排列。每一行都继承前一行，差异链接固定到相邻的代码版本。最后一行列出生产用代码提交，分支随后增加了本指南。

| 分支 | 代码提交 | 相对前一阶段的变化 | 用途和开关 |
|---|---|---|---|
| [`codex/level-subcycling`](https://github.com/zzlphysics/athenak/tree/codex/level-subcycling) | [`d95d9935`](https://github.com/zzlphysics/athenak/commit/d95d99352e3390756036f0a640730ef537cb688a) | 基线。给定双洞度规、严格 2∶1 分层时间推进、移动 AMR 与 4PN 算例。 | 用于复现优化前的行为，或比较第一阶段的显存变化。 |
| [`codex/subcycling-level-scratch`](https://github.com/zzlphysics/athenak/tree/codex/subcycling-level-scratch) | [`9b7fbaf5`](https://github.com/zzlphysics/athenak/commit/9b7fbaf5e83b75289cd80dbf69dfebb54335cdeb) · [差异](https://github.com/zzlphysics/athenak/compare/d95d99352e3390756036f0a640730ef537cb688a...9b7fbaf5e83b75289cd80dbf69dfebb54335cdeb) | 显存优化第一阶段。跨层复用 MHD 计算阶段的临时数组。 | 复用面通量、电场和 FOFC 试算数组。分层推进默认启用 `<time>/level_scratch`。 |
| [`codex/subcycling-level-scratch-mpi-io`](https://github.com/zzlphysics/athenak/tree/codex/subcycling-level-scratch-mpi-io) | [`88095ed2`](https://github.com/zzlphysics/athenak/commit/88095ed2aa4a88ba4495c9b7d60925a60e8ba89d) · [差异](https://github.com/zzlphysics/athenak/compare/9b7fbaf5e83b75289cd80dbf69dfebb54335cdeb...88095ed2aa4a88ba4495c9b7d60925a60e8ba89d) | 在第一阶段上单独引入上游 MPI-IO 集体截断修复 #786。 | 写模式下集体调用 `MPI_File_set_size`。用这一版隔离文件截断行为对重启及输出的影响。 |
| [`codex/subcycling-sparse-buffers`](https://github.com/zzlphysics/athenak/tree/codex/subcycling-sparse-buffers) | [`361c4c3d`](https://github.com/zzlphysics/athenak/commit/361c4c3d8fbb3849c6bff54b7717c78abd96f4b5) · [差异](https://github.com/zzlphysics/athenak/compare/88095ed2aa4a88ba4495c9b7d60925a60e8ba89d...361c4c3d8fbb3849c6bff54b7717c78abd96f4b5) | 显存优化第二阶段。按邻居拓扑分配边界通信缓冲和跨层通量寄存器。 | `<time>/sparse_buffers` 与 `level_scratch` 可独立切换。比较时固定网格、分区和每个进程的块数上限。 |
| [`codex/five-point-bbh-amr`](https://github.com/zzlphysics/athenak/tree/codex/five-point-bbh-amr) | [`0586e5e3`](https://github.com/zzlphysics/athenak/commit/0586e5e3d0641a17490df342cc7595771e5ac854) · [差异](https://github.com/zzlphysics/athenak/compare/361c4c3d8fbb3849c6bff54b7717c78abd96f4b5...0586e5e3d0641a17490df342cc7595771e5ac854) | 移动 AMR 的五点轨道前瞻及 128³ 根网格的 4PN 基准。 | `<problem>/refinement_lookahead_samples` 可取 3 或 5。只改变网格跟踪的采样时刻，度规仍在每个 RK 子阶段求值。 |
| [`codex/dynamic-field-capacity`](https://github.com/zzlphysics/athenak/tree/codex/dynamic-field-capacity) | [`3c59ec29`](https://github.com/zzlphysics/athenak/commit/3c59ec2964a31eb25ef282df0fd4dd7e6194f0c5) · [差异](https://github.com/zzlphysics/athenak/compare/0586e5e3d0641a17490df342cc7595771e5ac854...3c59ec2964a31eb25ef282df0fd4dd7e6194f0c5) | 显存优化第三阶段。常驻物理场按需分配和动态扩容，适合通用双洞算例。 | `<mesh_refinement>/dynamic_field_capacity = true` 启用。扩容发生在 AMR 同步时刻，`max_nmb_per_rank` 仍是上限。 |
| [`codex/bbh-bhl-wind`](https://github.com/zzlphysics/athenak/tree/codex/bbh-bhl-wind) | [`821f76d8`](https://github.com/zzlphysics/athenak/commit/821f76d82eb2d1bbfb083e296f924c44bf015074) · [差异](https://github.com/zzlphysics/athenak/compare/3c59ec2964a31eb25ef282df0fd4dd7e6194f0c5...821f76d82eb2d1bbfb083e296f924c44bf015074) | 当前 B2/H0 双洞来流研究。含三阶段显存优化、子步输出、近洞输运与磁通审计。 | 含磁化来流 B2、零场对照 H0、双洞随动测量面、局部三维数据、重启修复和分析工具。 |

`main` 是仓库默认分支。它和上述开发线从 [`2c75954c`](https://github.com/zzlphysics/athenak/commit/2c75954caaaef018e1e43e039ba964adeab48915) 分开。MPI-IO 版本单独移植了 [上游修复 #786](https://github.com/zzlphysics/athenak/commit/c8d5c33e39089f005e416bf839652f6796fa6e82)。这条开发线没有合并完整的 `main`。

## 选择对照组

* **显存对比**　第一阶段对比第 1、2 行，第二阶段对比第 3、4 行，第三阶段对比第 5、6 行。要隔离单一开关的影响，可在同一版本上更改对应输入参数，保持其他设置一致。动态扩容适用于启用分层推进、动态 AMR 和给定动态 ADM 度规的 MHD 算例，不支持 Z4c。
* **轨道跟踪**　[4PN 基准输入](inputs/dyngr/effective_bbh_4pn_128_five_sample.athinput)采用 ±1024 M 模拟域、128³ 根网格、31 M 的 L6 加密半径和 M/32 的最细网格。需要单独提供输入指定的轨道表。改动前瞻采样或根步长后，用 [预加密检查工具](scripts/audit_bbh_amr_preseed.py)复核初始覆盖。
* **双洞来流**　新算例从 [输入生成器](scripts/generate_bbh_wind.py)开始。H0 对照须从零磁场初始条件开始。[生产续算配置](inputs/dyngr/bbh_bhl_production.athinput)继承已有检查点的网格和输出定义，不能单独用于冷启动。

## 来流研究的五个代码版本

| 提交 | 增量 |
|---|---|
| [`6322271d`](https://github.com/zzlphysics/athenak/commit/6322271d9d466f79e57a5056b550f9c4787a293e) | 圆轨道双洞来流初边值、随动球面积分与初始网格生成。 |
| [`024dd391`](https://github.com/zzlphysics/athenak/commit/024dd391fdeab7e2a56176276a53161cda23cd2e) | 同步子步上的双洞高频历史和近洞、质心三维快照。 |
| [`46faf1db`](https://github.com/zzlphysics/athenak/commit/46faf1db82851f15b9c2e30d4542abd6a01f8c23) | 大型 AMR 检查点参数头的读取与物理场位置对齐。 |
| [`214bd01a`](https://github.com/zzlphysics/athenak/commit/214bd01a38e8432249de5a4c00e75ff0a63b3d29) | H0 零场对照、外侧输运、尾迹与切除区覆盖诊断。 |
| [`821f76d8`](https://github.com/zzlphysics/athenak/commit/821f76d82eb2d1bbfb083e296f924c44bf015074) | 视界尺度的单边估计、质量与应力通量分解、共享面磁场审计和生产续算配置。 |

在给定叠加度规下，分量半径 2mᵢ 只代表视界尺度。分析时同时保留外侧参考面和切除区覆盖信息。相关检查见 [球面积分](scripts/check_bbh_horizon.py)、[原生三维快照](scripts/check_bbh_horizon_dump.py)和 [CT 面心磁场](scripts/check_bbh_horizon_ct.py)。

## 查看与复现

在已经取得上述远端分支的克隆中，可直接查看两次升级的文件差异，或固定到生产代码。切换到指定提交前先保存工作区改动。

```sh
git diff --stat origin/codex/subcycling-level-scratch-mpi-io..origin/codex/subcycling-sparse-buffers
git diff --stat origin/codex/five-point-bbh-amr..origin/codex/dynamic-field-capacity
git switch --detach 821f76d82eb2d1bbfb083e296f924c44bf015074
git submodule update --init --recursive
```

复现时同时记录输入文件、外部轨道表或检查点的校验值、编译选项、Kokkos 子模块版本及 MPI 进程数。同一分支可以运行多种网格和输出频率。
