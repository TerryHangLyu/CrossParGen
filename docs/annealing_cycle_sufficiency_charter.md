# CrossParGen 基于能量的退火轮次充分性判断章程

版本：0.2-draft
日期：2026-09-01
适用范围：CrossParGen 构建的固定化学拓扑、全原子二维未交联或交联干膜。

## 1. 目标

本章程只回答：增加退火循环是否还能找到更低能量的结构。

该判断在每条 dry2d 工作流中只应用于最终产物：ordinary/non-crosslinked
mode 的最终产物是 first-dry 后的未交联膜；crosslinked mode 的最终产物是
完成反应、中和、cleanup 和正式交联后退火的交联膜。交联模式中用于
balanced selector 的未交联中间结构不执行本多轮流程。

当前普通未交联最终膜搜索保持 first-dry 的面内目标压力 280 bar；交联最终
膜搜索使用已验证的 100 bar。这是两条互斥工作流的设置，不是在同一个膜上
连续执行的两组搜索。

退火阶段的唯一优化目标是每轮结束后、经统一普通能量最小化得到的势能。膜厚、面内密度、交联点分布、取向和其他均匀性指标不参与退火停轮决策；它们在最低能结构选出后单独分析。

有限次模拟退火不能数学上证明获得了全局最小值。因此正式表述使用：

- `best_observed_minimum`：本次搜索找到的最低能量结构；
- `annealing_energy_saturated`：继续退火已连续若干轮未找到显著更低的能量；
- 不使用未经证明的 `global_minimum_found`。

### 1.1 单轮温度程序与时间步长

每个后续自适应循环保持 6 ns 总时长：

| 阶段 | 时长与步长 | 温度程序 |
|---|---:|---|
| 升温 | 2 ns，`dt=1 fs` | 300 -> 1500 K |
| 高温保持 | 1 ns，`dt=1 fs` | 1500 K |
| 降温 | 2 ns，`dt=1 fs` | 1500 -> 300 K |
| 末端保持 | 1 ns，`dt=2 fs` | 300 K |

由于 GROMACS 单个 TPR 不能在运行中改变 `dt`，CrossParGen 将每轮写成四个连续 TPR，并通过 checkpoint 传递坐标、速度、thermostat 和 barostat 状态。

300 K 的 2 fs 保持阶段要求 `constraints=h-bonds`，并保留严格的 LINCS、NaN 和异常力检查。实测表明本体系在 1500 K、2 fs 下会发生约束发散，因此升温、高温保持和降温全部固定使用 1 fs；失败轮次不得用于能量比较。

## 2. 每轮能量的统一定义

对每个完整退火循环 `n`：

1. 保留该轮结束时的 checkpoint、坐标和盒子；
2. 复制末态，不修改仍用于续跑的 checkpoint；
3. 对副本执行完全相同的普通 GROMACS EM；
4. EM 不使用位置约束，以相同 integrator、cutoff、PME、邻居表和收敛标准运行；
5. 要求 EM 达到相同的 `emtol`，不能把“达到 `nsteps` 但未力收敛”与已收敛结果直接比较；
6. 从 EM 日志记录最终 `Potential Energy`、`Fmax`、步数、盒子和原子数。

定义：

```text
E_n      = 第 n 轮末态经过统一 EM 后的 Potential Energy
e_n      = E_n / N_atoms
E_best,n = min(E_1, ..., E_n)
Delta_n  = E_best,n-1 - E_best,n
```

固定体系原子数相同，但同时保留 `e_n` 可使不同规模体系的审计阈值可比较。

如果不同轮次的 xy 盒面积发生变化，仍报告 `E_n`，同时审计面积和 `U+pV`。当前停轮目标按用户要求只使用 `E_n`；`U+pV` 作为诊断，避免压力耦合异常或非物理盒子收缩制造伪低能结果。

## 3. 能量结果有效性门槛

以下检查不用于评价膜是否均匀，只用于确认能量可以比较：

- GROMACS 退火和 EM 均正常结束；
- EM 真正达到统一 `Fmax` 门槛；
- 原子数、交联剂数和化学拓扑不变；
- `missing_params=0`；
- 无 NaN、LINCS fatal error、墙体逃逸或断键；
- `bond_fail=0`、`piercing=0`，且不存在明显非物理结构；
- 所有轮次使用同一套力场、MDP 和精度设置。

无效轮次不得因为报告了较低势能而成为候选最低能结构。

## 4. 能量改善阈值

停止阈值不能小于 EM 本身的数值重复误差。CrossParGen 应先选取至少一个结构，在相同设置下重复 EM，估计每原子能量重复性 `sigma_repeat`。

建议定义：

```text
epsilon_e = max(5 * sigma_repeat, user_energy_tolerance_per_atom)
epsilon_E = epsilon_e * N_atoms
```

仅当 `Delta_n > epsilon_E` 时，才认为第 `n` 轮找到了显著更低的能量。默认 `user_energy_tolerance_per_atom` 必须通过当前力场、体系规模和 EM 设置的重复性测试确定，不把未经校准的固定数值宣称为普适标准。

## 5. 停轮规则

建议初始工程规则：

1. 至少执行 3 个完整循环；
2. 每轮均生成统一 EM 能量；
3. 更新并保留 `best_observed_minimum`；
4. 连续 2 轮没有出现 `Delta_n > epsilon_E` 的改善时，标记 `annealing_energy_saturated=True`；
5. 默认最多执行 10 轮；
6. 到达 10 轮仍持续出现显著降能，标记 `annealing_energy_not_saturated`，不得把最后一轮自动声明为充分。

这里的“连续 2 轮未改善”是可校准的 patience 参数。发表级验证建议增加不同初速度种子的独立退火副本；若多个副本得到相近最低能量，对“已充分搜索”的支持会更强。

PolyPal 的经验同样表明所需退火轮数依赖具体高分子：部分体系两轮后密度稳定，另一些需要更多轮，并允许最多重复十轮。这支持自适应停轮，而不是对所有体系固定两轮。

## 6. 当前 candidate00 的处理

当前 11 ns 轨迹包含两次高温循环，但尚未保存“每轮末态经同一 EM 淬火”的能量序列，因此目前不能判断两轮是否足够。

建议：

1. 提取第一轮降温结束时约 5 ns 的坐标；
2. 使用第二轮结束时 11 ns 的坐标；
3. 分别用同一普通 EM 配置最小化，得到 `E_1` 和 `E_2`；
4. 从当前 checkpoint 再运行第三轮，随后同样得到 `E_3`；
5. 若第三轮显著降能，则继续；若没有，则还需要下一轮确认连续两轮无改善；
6. 根据 patience=2，最早可在第 4 轮后正式停止，而不是第 2 轮。

现有第一轮和第二轮的低温保持安排不完全相同，因此 `E_1/E_2` 可用于当前诊断。今后的正式工作流应使每个退火循环完全相同。

## 7. 最低能结构选定后的分析

确定 `best_observed_minimum` 后，再对该结构执行：

- 普通 final EM 和完整 geometry QC；
- 面内密度均匀性；
- 交联点 xy/z 分布；
- 膜厚和 `thickness_cv`；
- `inplane_ratio`；
- 连通分量、chain-pair coverage 和 endpoint balance；
- 必要的 300 K 平衡与生产模拟。

均匀性不反向参与“哪个退火轮次能量最低”的选择，但必须如实报告。如果最低能结构的均匀性不满足膜模型要求，应报告能量目标与形貌目标之间的冲突，而不是静默改选能量更高的结构。

## 8. 审计输出

每轮生成：

- `cycle_XX_endpoint.gro`；
- `cycle_XX_quench_em.mdp/.tpr/.log/.edr/.gro`；
- `cycle_XX_energy_audit.json`；
- 汇总 `annealing_cycle_energy.csv`；
- 最终 `annealing_energy_saturation_audit.json`。

汇总表至少记录：

```text
cycle, E_total, E_per_atom, Fmax, em_converged, xy_area,
U_plus_pV, delta_from_previous_best, significant_improvement,
no_improvement_streak, valid_candidate
```

## 9. 参考依据

- GROMACS simulated annealing 温度程序：<https://manual.gromacs.org/documentation/2024.4/user-guide/mdp-options.html>
- PolyPal 多循环高分子退火实践：<https://doi.org/10.1021/acs.jctc.5c00254>
- C-rescale 方法：<https://doi.org/10.1063/5.0020514>

## 10. CrossParGen CLI

已经完成两轮正式退火和末端 EM 的 candidate 可直接进入自适应能量搜索：

```bash
crosspargen annealing-energy-search \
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
  --execute
```

不加 `--execute` 时只生成并审计计划。运行被中断后，使用完全相同的命令即可从当前循环的 GROMACS checkpoint 恢复；修改参数时必须使用新的 `--run-dir`，防止混合不可比结果。

该命令自动解析激活的 CrossParGen 环境所管理的 GPU GROMACS。每轮退火使用一个 GPU 和八个 CPU 线程；每轮末态普通 EM 使用 `-nb gpu -pme cpu -bonded cpu`。最低能结构持续更新至 `best_observed_minimum.gro`。

### 10.1 `dry2d-build` 一体化执行

生产流程不再要求用户手工运行第二条命令。向原来的完整 dry2d 命令同时加入：

```bash
  --execute-formal-annealing \
  --anneal-until-energy-saturated
```

即可在 11 ns formal annealing 之后自动执行上述能量搜索。默认仍采用：

- `min_cycles=3`；
- `max_cycles=10`；
- `patience=2`；
- `energy_tolerance_per_atom=0.001 kJ mol^-1 atom^-1`；
- 面内目标压力 `100 bar`；
- 最高温度 `1500 K`；
- 每个 GROMACS 任务 `8` 个 OpenMP 线程。

这些参数可分别通过 `--annealing-min-cycles`、
`--annealing-max-cycles`、`--annealing-patience`、
`--annealing-energy-tolerance-per-atom`、`--annealing-pressure-bar`、
`--annealing-high-temperature` 和 `--annealing-ntomp` 覆盖。指定
`--anneal-until-energy-saturated` 而没有指定
`--execute-formal-annealing` 会被 fail-closed 拒绝。

搜索饱和后，CrossParGen 对 `best_observed_minimum.gro` 重新执行 bond、angle、
piercing、膜几何和 dry-uniformity QC。最终候选门控及
`make_membrane_crosslinked/selected_dry_crosslinked_membrane.gro` 使用该最低能
结构，而不是最后一轮结构或原 11 ns formal 终点。完整来源记录在：

- `annealing_energy_search_integration_audit.json`；
- `annealing_energy_search_post_qc.json`；
- `annealing_energy_search/annealing_energy_saturation_audit.json`；
- `candidate_pareto_selection.json`；
- `dry2d_completion_audit.json`。
