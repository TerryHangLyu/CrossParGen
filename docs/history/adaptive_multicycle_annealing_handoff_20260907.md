# xpoly 干膜自适应多轮退火交接

## 1. 目的和适用阶段

本文件用于教另一个 Codex 窗口如何对 xpoly 工作流的最终膜产物连续执行
多轮模拟退火，并从所有有效轮次中选出能量最低的膜结构。

每条工作流只对其最终产物执行一次 adaptive energy-saturation search：

```text
ordinary/non-crosslinked mode:
  未交联链和 dry 2D box
  -> first-dry relaxation
  -> adaptive multicycle annealing of the final uncrosslinked membrane
  -> best_observed_minimum
  -> final geometry/uniformity QC

crosslinked mode:
  未交联链和 dry 2D box
  -> one established first-dry 11 ns relaxation
  -> balanced crosslink selection
  -> reaction application / crosslinker insertion
  -> reacted topology + counterions
  -> InterMol/LAMMPS/GROMACS cleanup
  -> formal post-crosslink annealing + post-EM
  -> adaptive multicycle annealing of the final crosslinked membrane
  -> best_observed_minimum
  -> final geometry/uniformity QC
```

交联剂插入前部分见：
`docs/dry2d_pre_crosslinker_insertion_handoff_20260906.md`。
LAMMPS soft cleanup 见：
`docs/lammps_soft_overlap_handoff_20260906.md`。

不要在同一条交联流程中运行两次 energy-saturation search。交联位点选择前
的未交联结构只执行已经建立的 first-dry 11 ns relaxation；因为它只是中间
结构，不是该分支的最终产物。只有当用户选择 ordinary/non-crosslinked mode
时，未交联膜才是最终产物并需要多轮退火。

## 2. 科学目标的准确表述

本步骤的目标不是证明已经找到数学意义上的全局最小值，而是：

- 连续执行标准化退火循环；
- 每轮末态都经过相同的普通 EM 淬火；
- 只比较有效、可比的淬火后势能；
- 保存本次搜索中发现的 `best_observed_minimum`；
- 当连续若干轮未找到显著更低能量时，报告
  `annealing_energy_saturated=true`。

禁止将结果表述为 `global_minimum_found`。

膜厚、xy 密度、交联点分布和 `inplane_ratio` 不参与退火停轮判断。它们在
最低能结构确定后单独计算。这样不会因为某个较高能结构看起来更均匀，就
静默替换真正的最低能候选。

## 3. 权威实现

执行前读取：

- `xpoly_mainline/annealing_energy_search.py`
- `xpoly_mainline/dry2d_integrated.py`
- `docs/annealing_cycle_sufficiency_charter.md`
- `xpoly_mainline/cli.py` 中的 `annealing-energy-search` 和
  `--anneal-until-energy-saturated`
- `tests/test_dry2d_adaptive_cli.py`
- `tests/test_dry2d_candidate_gates.py`

不要根据旧对话重新手写一套退火脚本。优先调用当前 xpoly 的
checkpointed segmented runner 和 energy-search 审计实现。

## 4. 运行前输入门槛

交联膜的标准 standalone 输入目录为：

```text
<candidate>/package/formal_annealing/
```

默认要求其中存在：

```text
topol.top
formal_annealing.gro
formal_annealing.cpt
formal_post_em.gro
formal_post_em.log
```

开始前必须确认：

- 结构已经完成交联，而不是未交联 packed box；
- crosslink 数和预期完全一致；
- 要求的 counterions 已加入，总电荷正确；
- `missing_params=0`，不存在未解析的 special bond；
- cleanup/final geometry 输入门槛已通过；
- `bond_fail=0`、`piercing=0`；
- polymer + crosslinker（排除 Cl-）是预期的连通网络；
- baseline `formal_post_em.log` 明确显示 EM 收敛且 `Fmax < 500`；
- topology、force field、原子数和化学连接在所有轮次中保持不变。

较低能量不能覆盖 topology 破坏、NaN、LINCS fatal error、墙体逃逸或断键。
无效轮次不得参加最低能结构竞争。

ordinary/non-crosslinked mode 的最终未交联膜对应输入是：

```text
<candidate>/package/first_dry_relaxation/topol.top
<candidate>/package/first_dry_relaxation/first_dry_annealing_11ns.gro
<candidate>/package/first_dry_relaxation/first_dry_annealing_11ns.cpt
<candidate>/package/first_dry_relaxation/first_dry_post_em.gro
<candidate>/package/first_dry_relaxation/first_dry_post_em.log
```

此时必须额外确认用户请求的是非交联最终产物，结构中 crosslinker 数为 0、
新增 counterion 数为 0，且每条 polymer chain 的 residue sequence、跨残基
连接和电荷均正确。该入口不得用于交联模式的 selector 前中间结构。

## 5. 每个追加退火循环

每轮总长 6 ns，由四个连续 GROMACS TPR 构成：

| phase | duration | timestep | temperature |
|---|---:|---:|---:|
| `phase_01_heat` | 2 ns | 1 fs | 300 -> 1500 K |
| `phase_02_high_hold` | 1 ns | 1 fs | 1500 K |
| `phase_03_cool` | 2 ns | 1 fs | 1500 -> 300 K |
| `phase_04_300k_hold` | 1 ns | 2 fs | 300 K |

必须注意：曾经实际测试过 1500 K、2 fs，高温保持阶段发生 LINCS 发散，
GPU CUDA error 只是该数值不稳定在 GPU 上的表现。因此升温、高温保持和
降温均固定为 1 fs；只有 300 K 保持阶段使用 2 fs。

四阶段共同设置包括：

- V-rescale thermostat；
- semiisotropic C-rescale barostat；
- 交联最终产物搜索的默认面内目标压力为 100 bar；非交联最终产物搜索应
  保持 first-dry 致密化协议的 280 bar，除非另行建立并审计新的压力方案；
- `compressibility = 4.5e-5 0.0`，只允许 xy 面积响应，z 不压缩；
- `pbc = xy`；
- 两面 z walls；
- PME slab correction，`ewald-geometry = 3dc`；
- `constraints = h-bonds`；
- `periodic_molecules = yes`。

每个 phase 通过 checkpoint 向下一 phase 传递坐标、速度、thermostat 和
barostat 状态。不得只把 GRO 坐标当成完整连续状态。

## 6. 每轮统一 EM 和能量定义

每轮四阶段结束后：

1. 保留 annealed endpoint GRO/CPT，供下一轮继续；
2. 对该轮末态的副本执行同一套无位置约束普通 EM；
3. 从 `quench_em.log` 读取最终 Potential Energy 和 Fmax；
4. 只有日志明确显示 `converged to Fmax < ...`、数值有限且
   `Fmax < 500 kJ mol-1 nm-1`，该轮能量才有效。

定义：

```text
E_n      = cycle n 末态经过统一 EM 后的 Potential Energy
e_n      = E_n / N_atoms
E_best   = 之前所有有效轮次中被接受的新低能
Delta_n  = E_best_before - E_n
epsilon  = energy_tolerance_per_atom * N_atoms
```

仅当：

```text
Delta_n > epsilon
```

才视为显著改善，并更新 `best_observed_minimum.gro`。默认
`energy_tolerance_per_atom = 0.001 kJ mol-1 atom-1`。该阈值是当前工程默认
值；严谨研究中应通过相同输入重复 EM 估计数值重复误差，再校准阈值。

## 7. 停止规则

当前默认：

```text
completed_cycles = 2
min_cycles       = 3
max_cycles       = 10
patience         = 2
```

含义：

- 将原 formal annealing/post-EM 视为已经完成两轮后的 baseline；
- 至少推进到 cycle 3；
- 每次显著发现新低能时，将 `no_improvement_streak` 清零；
- 没有显著改善时加一；
- 达到最少轮数后，连续 2 轮无显著改善才停止；
- 在上述默认下，最早能在 cycle 4 正式停止；
- 若到 cycle 10 仍不满足 patience，状态为 `max_cycles_reached`，不得报告
  energy saturated。

每轮都从上一轮 annealed endpoint 继续，而最终结构从所有有效淬火结构中
选择。**最后执行的轮次不一定是最低能轮次。**

## 8. 独立 CLI 运行方法

已经完成 formal post-crosslink annealing 的候选可运行：

```bash
cd /path/to/xpoly_mainline_20260902
conda activate xpoly-gpu-20260902
set -o pipefail

/usr/bin/time -v xpoly-mainline annealing-energy-search \
  --source-dir <candidate>/package/formal_annealing \
  --run-dir <candidate>/annealing_energy_search \
  --completed-cycles 2 \
  --min-cycles 3 \
  --max-cycles 10 \
  --patience 2 \
  --energy-tolerance-per-atom 0.001 \
  --pressure-bar 100 \
  --high-temperature 1500 \
  --ntomp 8 \
  --execute \
  2>&1 | tee <candidate>/annealing_energy_search.console.log
```

`<candidate>` 必须替换成新的、非覆盖 run 路径。

不加 `--execute` 只生成计划。若使用 `--topology`、`--seed-gro`、
`--seed-cpt`、`--baseline-em-log` 或 `--baseline-em-gro` 显式覆盖默认文件，
必须同时记录这些文件的 hash 和选择理由。

### 8.1 非交联最终膜的独立运行

当前 energy-search engine 可以处理 ordinary/non-crosslinked 最终膜，但必须
显式告诉它不同的 seed/baseline 文件名：

```bash
xpoly-mainline annealing-energy-search \
  --source-dir <candidate>/package/first_dry_relaxation \
  --run-dir <candidate>/package/first_dry_energy_search \
  --topology <candidate>/package/first_dry_relaxation/topol.top \
  --seed-gro <candidate>/package/first_dry_relaxation/first_dry_annealing_11ns.gro \
  --seed-cpt <candidate>/package/first_dry_relaxation/first_dry_annealing_11ns.cpt \
  --baseline-em-log <candidate>/package/first_dry_relaxation/first_dry_post_em.log \
  --baseline-em-gro <candidate>/package/first_dry_relaxation/first_dry_post_em.gro \
  --completed-cycles 2 \
  --min-cycles 3 \
  --max-cycles 10 \
  --patience 2 \
  --energy-tolerance-per-atom 0.001 \
  --pressure-bar 280 \
  --high-temperature 1500 \
  --ntomp 8 \
  --execute
```

输出的：

```text
<candidate>/package/first_dry_energy_search/best_observed_minimum.gro
```

是该非交联工作流的最终最低能候选，随后应直接进入 ordinary membrane 的
geometry/uniformity QC 和最终打包，不运行 selector、reaction application、
counterion insertion 或 post-crosslink cleanup。

这里使用 280 bar 是为了与当前 `first_dry_annealing_11ns.mdp` 的面内目标
压力一致；barostat 从 first-dry 的 Berendsen 改为后续标准循环的 C-rescale。
交联最终产物的 energy search 仍使用已经验证的 100 bar。这是两条互斥工作
流的参数，不是在同一个膜上先后执行的两组循环。

## 9. 在完整 dry2d-build 中一体化运行

完整交联干膜命令同时加入：

```text
--execute-formal-annealing
--anneal-until-energy-saturated
```

即可在 formal annealing 之后自动运行本流程。可调整：

```text
--annealing-min-cycles
--annealing-max-cycles
--annealing-patience
--annealing-energy-tolerance-per-atom
--annealing-pressure-bar
--annealing-high-temperature
--annealing-ntomp
--annealing-maxh-per-segment
```

`--anneal-until-energy-saturated` 未同时提供
`--execute-formal-annealing` 时，xpoly 必须 fail closed。

### 9.1 当前 ordinary/non-crosslinked mode 的集成缺口

截至 2026-09-07，现有一体化开关只控制交联最终产物的 energy search。
`run_one_system()` 在 ordinary mode 中完成 `first_dry_relaxation` 后直接调用
`_complete_ordinary_dry2d()` 返回，并将
`anneal_until_energy_saturated=False`。因此普通未交联最终膜尚未自动进入
多轮退火。

另一个 Codex 窗口需要将现有 energy-search engine 接到 ordinary mode 的
最终阶段：

1. 保持交联模式的 first-dry -> selector 顺序不变，不在 selector 前新增
   energy-saturation search；
2. ordinary mode 的 first-dry 11 ns/post-EM 通过后，以其 GRO/CPT/topology
   和 baseline EM 显式启动独立 `first_dry_energy_search/`；
3. 将结果标记为 `ordinary_final_membrane_energy_search`，而不是
   `uncrosslinked_selector_source`；
4. 对 ordinary `best_observed_minimum.gro` 重新执行适用的 topology、bond、
   angle、piercing、chain connectivity 和 dry-uniformity QC；
5. ordinary final package 使用最低能结构，不使用原 first-dry 终点或最后
   执行轮次；
6. 普通模式始终跳过 selector、crosslinker、counterion、reacted topology、
   LAMMPS post-reaction cleanup 和 post-crosslink annealing；
7. `dry2d_completion_audit.json` 明确记录工作流分支、energy-search audit、
   最佳轮次和最终结构 hash；
8. 为普通模式启用/停用多轮退火和交联模式“不在 selector 前多轮退火”添加
   回归测试。

## 10. 断点续算和配置一致性

运行中断后，用完全相同的命令重新运行。xpoly 应从当前 phase 的 CPT 继续，
而不是从整轮开头重复。

允许复用的前提：

- source GRO/CPT hash 不变；
- topology hash 不变；
- GROMACS 可执行文件解析到同一个实际路径；
- 四阶段 schedule、压力、温度、min/max cycles、patience、energy threshold
  不变；
- 已完成 phase 的输出和 checkpoint 有效。

如果科学配置改变，必须使用新的 `--run-dir`。不要删除旧 audit 后强行在同
一目录继续，这会混合不可比能量。仅仅改变 GROMACS 的发现来源，例如从
`XPOLY_GMX` 改为显式相同路径，不应被误判为科学配置变化。

## 11. 关键输出

```text
annealing_energy_search/
  annealing_energy_saturation_audit.json
  annealing_cycle_energy.csv
  best_observed_minimum.gro
  cycle_03/
    phase_01_heat.*
    phase_02_high_hold.*
    phase_03_cool.*
    phase_04_300k_hold.*
    quench_em.*
  cycle_04/
  ...
```

最终必须读取 `annealing_energy_saturation_audit.json`，不能只因命令退出码为
0 就声称成功。完成标准为：

- `status = saturated`；
- `accepted = true`；
- `annealing_energy_saturated = true`；
- `best_observed_minimum.gro` 存在；
- 每个纳入比较的 cycle 都有有效、收敛的 quench EM；
- topology、atom count 和 chemistry invariant 未变；
- 最低能结构重新通过 bond、angle、piercing、connectivity 和 membrane
  geometry QC；
- 最终打包使用最低能结构，不使用最后一轮结构。

对于 ordinary/non-crosslinked 最终产物，最后两项相应改为：

- ordinary final package 使用 `best_observed_minimum.gro`；
- source 中没有 crosslinker 和新增 counterion；
- 重新检查 chain connectivity、bond/angle/piercing、z-wall 和膜均匀性；
- 不运行 selector 或任何 reaction/post-crosslink 阶段。

## 12. 181 candidate00 的真实验证证据

已验证审计：

```text
../xpoly_mainline_20260828/runs/
181_adipate_b3lyp_v3_dry2d_retry_20260830/
annealing_energy_search/annealing_energy_saturation_audit.json
```

该体系有 32,360 atoms，结果为：

| cycle | quenched potential energy (kJ/mol) | significant new minimum |
|---:|---:|:---:|
| 2 baseline | -449561.78 | yes |
| 3 | -447572.69 | no |
| 4 | -450054.25 | yes |
| 5 | -449860.56 | no |
| 6 | -442921.69 | no |

cycle 4 比此前 best 低 492.47 kJ/mol，大于该体系默认总阈值
`0.001 * 32360 = 32.36 kJ/mol`。cycle 5 和 6 连续两轮没有显著改善，因此
cycle 6 后状态为 saturated；最终的 `best_observed_minimum.gro` 来自 cycle 4
的 `quench_em.gro`，不是 cycle 6。

本次真实搜索耗时约 2:10:55。最低能结构的后续均匀性重新检查显示多项指标
较原候选改善；但这些指标没有参与能量停轮决策。

## 13. 可直接交给另一个 Codex 窗口的提示词

```text
请读取
/path/to/xpoly-workspace/xpoly_mainline_20260902/docs/adaptive_multicycle_annealing_handoff_20260907.md，
并核对 xpoly_mainline/annealing_energy_search.py、
docs/annealing_cycle_sufficiency_charter.md 和 dry2d_integrated.py 的实际实现。
请按最终产物类型选择且只执行一次标准化连续多轮退火。ordinary/non-crosslinked
mode 在 first-dry 11 ns annealing/post-EM 后进入多轮退火并直接生成最终未交联
膜；crosslinked mode 不在 selector 前做多轮退火，而是在交联剂插入、
counterion 中和、reacted topology、cleanup 和首次正式交联后退火全部通过后，
对最终交联膜做多轮退火。每轮必须是 2 ns 300->1500 K/1 fs、1 ns 1500 K/1 fs、2 ns
1500->300 K/1 fs、1 ns 300 K/2 fs，并通过 CPT 连续传递状态。每轮末态均
使用同一普通 EM 淬火，只比较通过收敛与 topology/geometry 有效性门槛的
Potential Energy。至少完成 3 轮，默认最多 10 轮；以
0.001 kJ mol^-1 atom^-1 为显著改善阈值，连续 2 轮没有显著新低能才报告
annealing_energy_saturated。始终保留所有有效轮次中的
best_observed_minimum.gro，不能把最后一轮自动当成最佳结构，也不能宣称找到
数学上的全局最小值。中断后仅在 source、topology、GROMACS 实际路径和科学
配置 hash 一致时从 checkpoint 续算；参数改变必须使用新 run 目录。饱和后
ordinary 最终膜循环保持当前 first-dry 面内目标压力 280 bar；交联最终膜循环
使用已验证的 100 bar。对选定的 best_observed_minimum 重新运行适用的 bond、
angle、piercing、connectivity、膜厚、xy 密度和 inplane_ratio QC，并确保相应
final membrane package 使用它。所有命令、MDP、CPT、能量、
Fmax、hash、每轮判断和最终选择都写入 JSON/CSV 审计，不覆盖历史结果。
```
