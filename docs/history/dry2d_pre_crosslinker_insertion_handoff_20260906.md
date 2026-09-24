# xpoly dry2d 交联剂插入前流程交接

## 1. 文档目的与严格边界

本文件用于把 xpoly 当前已经验证过的 dry2d 前半段流程交给另一个
Codex 窗口。范围不是单独讲解 LAMMPS soft 势，而是从已经完成的化学与
力场包开始，依次完成：

1. 运行进入制膜前的参数覆盖检查；
2. 生成与 RTP 一致的 PolyConf 残基模板；
3. 用 PolyConf 构建一条完整的未交联高分子链；
4. 将若干条完整链严格装入 dry 2D box；
5. 为未交联膜建立 GROMACS 拓扑；
6. 对未交联干膜执行 EM、11 ns 模拟退火和退火后 EM；
7. 从松弛后的膜上生成并筛选 balanced 2D crosslink candidates；
8. 输出确定的交联端点对，然后停止。

**停止位置是交联剂真正插入之前。** 在这个阶段：

- 不把 normal residue 改成 branch/product residue；
- 不删除离去原子或被取代的氢；
- 不移动或插入任何 crosslinker；
- 不运行 reacted `specbond.dat`/`pdb2gmx`；
- 不加入交联产生的 Cl- 对离子；
- 不运行 InterMol/LAMMPS soft cleanup；
- 不运行交联后的 GROMACS 退火。

LAMMPS soft cleanup 是交联剂插入并完成 reacted topology 之后的步骤，详见
`docs/lammps_soft_overlap_handoff_20260906.md`。

交联、cleanup 和首次正式交联后退火完成后，连续多轮搜索更低能膜结构的
方法见 `docs/adaptive_multicycle_annealing_handoff_20260907.md`。该后处理
不改变本文档“在交联剂插入前停止”的执行边界。

## 2. 权威实现与参考资料

执行前必须读取实际文件，不依赖对旧对话的记忆：

- 当前主流程：`xpoly_mainline/dry2d_integrated.py`
- PolyConf 模板、单链和装箱：`xpoly_mainline/polyconf_dry_builder.py`
- balanced selector 适配层：`xpoly_mainline/v5_balanced_selector.py`
- CU/state 到 selector 的映射：`xpoly_mainline/membrane_builder.py`
- 未交联 EM：`configs/first_dry_opt.mdp`
- 11 ns 未交联退火：`configs/first_dry_annealing_11ns.mdp`
- selector 行为清单：`configs/v5_selector_behavior_inventory.json`
- v5/xpoly 对照：`configs/v5_to_xpoly_selector_crosswalk.json`
- 冻结说明：`baselines/dry2d-v1.0.0-20260820/README.md`
- 成熟原流程说明：
  `../dry_2d_crosslink_script_handoff_20260815/HOW_THE_DRY_2D_CROSSLINK_WORKFLOW_WORKS.md`
- 被固定哈希的 v5 算法：
  `../Algorithms_for_building_2D_membrane/xlink_full_pipeline_v5.py`

不要修改 `baselines/`、`Algorithms_for_building_2D_membrane/`、历史 run 或
旧版本 mainline。所有实验输出必须写入新的 run 目录。

## 3. 进入本流程前必须满足的条件

化学 package 至少应已经具有：

- `normalized_chemical_input.json`
- `chemical_input_audit.json`
- `residue_state_plan.json`
- `cu_state_resp_fit_audit.json`，且 `production_ready=true`
- `cu_state_residue_charge_table.csv`
- `cu_state_projected_atom_types.csv`
- `generated_forcefield/<name>.ff/`
- start、normal、end 以及需要的 branch/product residue 定义
- 可审计的 polymer continuation ports 和 crosslink attachment atom

首先重新运行 `run_dry2d_bonded_coverage_gate()`。它调用
`write_cu_state_bonded_coverage()`，必须在任何昂贵的干膜动力学之前拒绝
缺失或有歧义的 bond、angle、proper 和 improper 参数。

对于 LigParGen-full package，还必须保留它的显式 topology gate；不得让
stock GROMACS `ffbonded.itp` 静默补齐本应来自 LigParGen 的 bonded 项。

## 4. 阶段 A：生成 PolyConf-compatible residue templates

入口为：

```python
materialize_uncrosslinked_chain_source(
    package_dir,
    system=system_label,
    cus_per_chain=cus_per_chain,
)
```

实现要点：

1. 原子清单和顺序以活动 force-field 中的 `aminoacids.rtp` 为准。
2. 几何优先来自匹配的成熟模板；否则来自该 CU/state 已完成的 RESP/QM
   优化结构。
3. 每个模板包含真实原子和 PolyConf 所需的 continuation guide atoms。
4. 通用端口按元素命名，例如碳为 `CPL/CPR`，氮为 `NPL/NPR`，氧为
   `OPL/OPR`；不得把某个具体聚合物名称写死在通用模板逻辑里。
5. PolyConf 内部可临时使用 `C1/C2/Cx/Cy` 别名，但输出链必须恢复 RTP
   中的真实 atom names。
6. 化学等价、RESP cap 等价且 state 等价的 CU 可以共享一个 residue/RTP
   和一个模板；CU 的位置编号本身不是拆分 residue type 的理由。

模板硬门槛：

- PDB 与 RTP 的真实原子名称集合完全相同；
- 输出模板的真实原子顺序与 RTP `[ atoms ]` 顺序相同；
- 左右 continuation atom 各自唯一且连接方向明确；
- guide atoms 只服务于 PolyConf 构链，不得残留在最终真实链中；
- 模板、RTP 和来源几何均有 SHA256/JSON 审计。

主要输出位于：

```text
package/uncrosslinked_chain_source/
  source.json
  templates/*.pdb
  template_generation_audit.json
  chain.pdb
  chain.audit.json
```

## 5. 阶段 B：用 PolyConf 构建完整未交联单链

当前实现调用 `build_polyconf_chain()`：

- 按 target architecture 展开准确的 CU sequence；
- 第一项使用 START residue，最后一项使用 END residue，中间使用 NORMAL
  residues；
- 相邻 residue 按右 continuation atom 到左 continuation atom连接；
- 先尝试 dense random PolyConf 构象；若 bulky side groups 使求解困难，
  回退到 pseudolinear + sparse folds，再运行 clash/dihedral solver；
- clash cutoff 当前为 0.9 A。

单链必须通过：

- residue 数严格等于 `cus_per_chain`；
- 每个 residue 的 atom names 和 atom order 与其 RTP 相同；
- 每个相邻 residue junction 都存在 CONECT bond；
- junction distance 在 1.2--1.8 A；
- 单链为一个连通分量；
- 输出中 `Cx/Cy` guide atom 数为 0。

不要把 CU 数和 CRU 数混淆。`--cus-per-chain` 表示每条链中的 CU 总数；
对于普通重复 CRU，它应满足 architecture 约束，或在无显式 architecture 时
是每个 CRU 所含 CU 数的整数倍。

## 6. 阶段 C：将完整链严格装入 dry 2D box

当前 `dry2d-build` 通过 `build_uncrosslinked_dry_membrane()` 调用：

```python
pack_uncrosslinked_chains(
    chain_pdb=...,
    chain_count=chains,
    cus_per_chain=cus_per_chain,
    box_nm=(34.643224, 34.643224, 12.0),
    minimum_interchain_distance_nm=0.25,
    maximum_trials_per_chain=500_000,
    random_seed=42,
)
```

装箱算法只对完整链做刚体旋转和平移，不能拉伸、切断或逐原子重组链：

1. 将单链坐标移到自身质心附近；
2. 生成随机刚体旋转；
3. 根据旋转后链的 z 范围计算允许的平移区间；
4. 若整条链无法同时位于 `0 <= z <= Lz`，立即拒绝该姿态；
5. x/y 坐标按周期盒处理；z 不 wrap；
6. 用 xy minimum-image 距离检查与已有链的最小原子间距；
7. 写到 GRO 的 0.001 nm 精度后再次检查 overlap；
8. 直到插入准确的链数，或达到每条链的最大尝试数。

这里必须正确理解 `insert_molecule_gro.py` 所代表的成熟规则：每条被插入
高分子链的所有原子都不能高于盒顶或低于盒底。它不是在 z 方向裁切或
wrap 越界链的工具。

装箱硬门槛：

- atom count = 单链 atom count x `chains`；
- residue count = `chains` x `cus_per_chain`；
- 每条源链只有一个连通分量；
- 所有 z 坐标在盒内；
- interchain minimum distance >= 0.25 nm；
- 刚体装箱引入的最大 bond-length deviation <= 0.002 nm；
- 此阶段 Cl residue 数必须为 0；
- 此阶段 crosslinker residue 数必须为 0。

主要输出：

```text
package/uncrosslinked_dry_membrane/
  uncrosslinked_dry_membrane.gro
  uncrosslinked_dry_membrane.pdb
  uncrosslinked_residue_inventory.csv
package/uncrosslinked_dry_build_audit.json
```

## 7. 阶段 D：未交联拓扑与第一次 dry relaxation

入口为：

```python
write_first_relaxation_plan(
    package_dir,
    unlinked_audit=uncrosslinked_build_audit,
    execute=True,
    gmx_executable=resolved_gmx,
    request_gpu=True,
)
```

### 7.1 未交联 topology gate

1. 设置 `GMXLIB=package/generated_forcefield`；
2. 对 packed PDB 执行 `gmx pdb2gmx -water none`；
3. 将装箱审计中的真实 box 写回 `uncrosslinked_pdb2gmx.gro`；
4. 检查 topology-coordinate atom order；
5. 检查所有相邻 residue 的 polymer bonds；
6. 检查总电荷和每条链电荷；
7. 对 LigParGen-full topology 检查显式 bonds、angles、propers、impropers
   和 1-4 pairs；
8. 若 package 具有 effective central-bond parameter spec，仅安装对未交联
   topology 实际适用的项目，并写审计；
9. 只有 `pdb2gmx`、LigParGen gate 和 effective-parameter gate 全部通过，
   才可进入 `grompp`/`mdrun`。

### 7.2 EM 和 11 ns 退火

当前冻结的首次干膜流程为：

```text
uncrosslinked_pdb2gmx.gro
  -> first_dry_em
  -> first_dry_annealing_11ns
  -> first_dry_post_em
```

EM 使用 `configs/first_dry_opt.mdp`：

- steepest descent；
- `emtol = 500 kJ mol-1 nm-1`；
- `pbc = xy`，`periodic_molecules = yes`；
- z 方向使用两面 12-6 walls；
- PME + slab correction (`ewald-geometry = 3dc`)。

11 ns 退火使用 `configs/first_dry_annealing_11ns.mdp`：

- `dt = 0.001 ps`，`nsteps = 11,000,000`；
- 温度时间点（ps）：`0 2000 3000 5000 6000 8000 9000 11000`；
- 温度（K）：`300 1500 1500 300 300 1500 1500 300`；
- V-rescale thermostat；
- semiisotropic Berendsen barostat，xy 可压缩而 z compressibility 为 0；
- `pbc = xy`、两面 z walls、PME slab correction；
- h-bond constraints。

GROMACS 调用必须通过 xpoly 的 runtime resolver；不要假设用户一定通过
`module load GROMACS` 提供 `gmx`。优先检查 `XPOLY_GMX`、受管环境和
`runtime_executables_audit.json`。GPU 不可用时允许 CPU 回退，但要记录。

退火支持 checkpoint 恢复，但只在以下条件同时满足时复用：输入 PDB hash
不变、MDP hash 不变、已有 EM 已收敛、topology 与参数安装审计有效、CPT
时间大于 0。输入发生变化时，旧阶段移入 `stale_stage_archive/`，不得把旧
结果冒充为新输入结果。

通过条件：退火后 EM 成功，且可解析时 `Fmax < 500`。在交联模式中，
selector 的权威结构输入是：

```text
package/first_dry_relaxation/first_dry_post_em.gro
```

首次松弛配套：

```text
package/first_dry_relaxation/topol.top
package/first_dry_relaxation_audit.json
```

禁止从 raw packed box 直接选择交联位点。这里不执行 adaptive multicycle
annealing，因为未交联状态只是交联模式的中间结构，而不是最终膜产物。

## 8. 阶段 E：balanced 2D crosslink candidate selection

使用通用的 `write_membrane_plan()`。旧的
`write_system181_membrane_plan()` 只保留为兼容别名；生产路径的映射是
metadata-driven，不能写死 system181 的 residue/atom names。
实际 selector 为 `v5_balanced_selector.run_selector()`，并验证
`xlink_full_pipeline_v5.py` 的固定 SHA256；参考脚本变化时必须显式拒绝，
不能静默使用未审计的新算法。

### 8.1 从化学 metadata 识别 eligible sites

- `branching_indices` 决定哪些 CU state 可反应；
- precursor residue name、product residue name 和 attachment atom 均来自
  residue-state/specbond metadata；
- 不能写死 `2R`、`N2`、`2CU/2CD`、`2C5` 等旧体系名称；
- chain identity 和 sequence index 来自装箱时的 residue inventory；
- 每个 eligible residue 中必须恰好找到一个 attachment atom。

### 8.2 候选距离和二维周期性

- x/y 使用 minimum-image convention；
- z 使用直接坐标差，绝不通过 z PBC 连接上下表面；
- 默认候选距离窗口为 10--50 A；该三维距离的 x/y 分量经过 MIC，z 分量
  保持直接距离；
- 默认 candidate pool 为 8000；
- source GRO、candidate pool 和 selector config 均写 SHA256/JSON。

### 8.3 必须保留的 v5 平衡目标

不能退化成“选择最近的若干对”。必须保留：

- 仅 interchain links；
- 每个 endpoint 只能使用一次；
- 每条链获得完全相同的 endpoint quota；
- 最大 chain-pair 重复次数；
- chain-pair coverage；
- 每条链的 partner diversity；
- 同一链上已选位点的最小 sequence separation；
- 每条链各 sequence bins 的占用限制；
- xy spatial-bin balance；
- z endpoint/crosslink balance；
- local center separation 和 cluster penalty；
- z-bin availability-aware targets 与候选池增强；
- 固定 seed 下结果可重复。

当前 10 chains、120 crosslinks 的默认有效参数包括：

```text
expected endpoints per chain = 24
min_sequence_separation       = 3 CUs
sequence_bin_size             = 30 CUs
xy_bins                       = 5 x 5
z_bins                        = 6
max_sequence_per_chain_bin    = 7
max_pair_count                = 5
min_pair_coverage             = 40
min_partner_degree            = 7
quota_trials                  = 80
seed                          = 1009179 + 104729*candidate_index
```

当前 selector 的硬 topology gates 是：

- selected links 精确等于目标 crosslink 数；
- unique endpoints 精确等于 `2 * crosslinks`；
- same-chain link 数为 0；
- duplicate endpoint 数为 0；
- 每条链 endpoint 数精确等于 quota，因此 `chain_endpoint_cv = 0`；
- `chain_pair_coverage >= 40`；
- `min_partner_degree >= 7`；
- `chain_pair_max <= 5`；
- minimum selected sequence spacing >= 3；
- `pbc_dimensions = xy` 且 `z_periodic_crosslinks_allowed = false`。

xy/z bins 在当前 v5 配置中参与候选增强、加权优化和完整报告；硬的
`max_xy_per_bin/max_z_per_bin/min_z_per_bin` 默认值为 0，即未启用固定绝对
bin cap。不要把“空间分布参与选择与审计”误写成“每个 bin 当前都有统一
硬阈值”。交联后的膜厚度和密度均匀性属于后续 final membrane QC。

### 8.4 selector 输出

主要文件位于：

```text
package/pinned_v5_selector/candidate_XX/
  eligible_sites.csv
  candidate_pool_audit.json
  selector_config_effective.json
  selected_pairs.csv
  xlink_selection_report.csv
  xlink_balance_summary.csv
  selector_audit.json

package/membrane_endpoint_plan.csv
package/crosslink_selection_report.csv
package/crosslink_balance_summary.json
package/membrane_build_audit.json
```

`selected_pairs.csv` 是下一阶段 reaction application 的不可变输入。在本
交接任务中，只生成和审计它，不消费它。

## 9. 当前 CLI 的重要限制

截至 2026-09-06，公开的 `dry2d-build` CLI 没有 `--stop-after` 开关。
`run_one_system()` 的真实顺序是：

```text
bonded coverage
-> PolyConf source and packing
-> first dry relaxation
-> balanced selector
-> build_all_atom_membrane(...)
```

因此 selector 通过后，它会立即进入 residue-state replacement 和
crosslinker insertion。若任务要求严格停在插入前：

1. 不要直接运行完整 `dry2d-build`；
2. 在新的非覆盖 run/package 中依次调用已有的：
   `run_dry2d_bonded_coverage_gate()`、
   `build_uncrosslinked_dry_membrane()`、
   `write_first_relaxation_plan(execute=True)`、
   `write_membrane_plan()`；或
3. 在活动 mainline 中增加通用的
   `--stop-after balanced-selector`，并添加测试证明该模式不会生成任何
   crosslinker、counterion 或 reacted topology。

推荐第 3 种作为长期用户界面；推荐第 2 种用于当前一次性交接执行。新增
CLI 时必须保持默认完整 `dry2d-build` 行为不变。

## 10. 插入前完成标准

只有全部满足才可向用户报告 pre-insertion stage 完成：

- bonded coverage gate accepted；
- PolyConf template generation accepted；
- 单链 atom/residue/junction/connectivity audit accepted；
- packed dry box atom/residue/chain count exact；
- packed box 中无 Cl、无 crosslinker、无 z 越界原子；
- uncrosslinked `pdb2gmx` 和 parameter gates accepted；
- 11 ns first-dry annealing 与 post-EM accepted；
- selector 读取已通过 11 ns first-dry annealing/post-EM 的
  `first_dry_post_em.gro`；
- selector 所有 topology hard gates accepted；
- `selected_pairs.csv` 行数精确等于目标 crosslinks；
- 输出目录中不存在已插入的 crosslinker residue；
- 输出目录中不存在新增 Cl-；
- 没有运行 reacted topology、LAMMPS cleanup 或 post-crosslink annealing；
- 每个阶段均有 JSON/CSV、命令、hash 和输入输出路径审计。

## 11. 失败时的处理原则

- 参数覆盖失败：停止在动力学之前，报告具体 interaction 和来源缺口。
- PolyConf 模板/RTP 不匹配：修模板生成或 atom-name mapping，不手工重排
  一个具体 run 来掩盖通用问题。
- 单链不收敛：先检查 ports、junction geometry 和模板立体结构，再调整
  PolyConf 构象策略。
- 装箱失败：检查链的 z extent、box 高度、minimum distance 和 random
  seed；不得允许 z 越界或截断链。
- `pdb2gmx/grompp` 失败：先检查 RTP、跨残基项、电荷和 force-field
  provenance，不能用大量 `-maxwarn` 越过。
- 退火中断：只在 input/MDP/topology hash 一致时从 CPT 恢复。
- selector 无解：保留 hard topology requirements，尝试新的 candidate
  index/seed 或经过审计的 candidate-pool 参数；不要取消 no-z-PBC、唯一
  endpoint 或 per-chain quota。

## 12. 可直接交给另一个 Codex 窗口的提示词

```text
请先读取
/path/to/xpoly-workspace/xpoly_mainline_20260902/docs/dry2d_pre_crosslinker_insertion_handoff_20260906.md，
并反复核对其中列出的当前 xpoly 代码、MDP、v5 selector 配置、冻结 baseline
和 Algorithms_for_building_2D_membrane 参考实现。你的任务是严格执行并审计
dry2d 的“交联剂插入前”主线：先做 bonded-parameter coverage gate；从已完成
的 chemistry/RESP/force-field package 生成与 RTP 原子名称和顺序一致的
PolyConf residue templates；构建一条完整未交联链；将指定数量的完整链以
xy periodic、z direct/no-wrap 方式装入 dry 2D box；建立未交联 GROMACS
topology；完成 first dry EM、正式 11 ns annealing 和 post-EM；只从
first_dry_post_em.gro 运行 pinned v5 balanced 2D selector，并输出通过硬门槛
的 selected_pairs.csv。交联模式的未交联中间结构不运行能量饱和多轮退火；
该流程只在最终产物阶段使用。必须停在真正修改 residue state 和插入 crosslinker
之前：不得插入交联剂、不得加入交联产生的 Cl-、不得运行 reacted
specbond/pdb2gmx、不得运行 InterMol/LAMMPS cleanup 或交联后退火。不要直接
使用当前会在 selector 后自动插入交联剂的完整 dry2d-build 路径；请在新的
非覆盖 run/package 中按现有阶段函数执行，或者先增加并测试通用的
--stop-after balanced-selector。所有结果必须有 JSON/CSV、hash、命令和
输入输出路径审计；不要修改历史 run、冻结 baseline 或旧工作流。
```
