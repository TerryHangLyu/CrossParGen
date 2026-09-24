# CrossParGen 二维交联干膜模拟退火与平衡收敛章程

> 本文档主要规定退火后的 300 K 平衡与统计平稳性判断。关于“已经执行的高温退火轮次是否足够”，请使用独立的 `annealing_cycle_sufficiency_charter.md`，不要混用两类判据。

版本：0.1-draft
日期：2026-09-01
适用范围：CrossParGen 构建的全原子二维交联干膜，包含上下墙、xy 周期性、z 非周期跨膜交联禁止、固定交联拓扑的 GROMACS 退火和平衡流程。

## 1. 目的

本章程用于回答三个不同问题：

1. 模拟退火是否按预定温度程序完整运行；
2. 退火后的体系是否在目标温度和压力条件下达到可操作的统计稳定状态；
3. 该稳定状态能否在独立重复模拟中再现。

固定模拟时长、`mdrun` 正常退出、能量最小化收敛或单张最终结构通过几何 QC，均不能单独证明平衡收敛。

## 2. 术语与状态

### 2.1 `annealing_completed`

温度程序完整执行，GROMACS 正常结束，未出现数值不稳定、约束错误、拓扑改变或墙体逃逸。

该状态只证明退火程序完成，不表示体系已平衡。

### 2.2 `geometry_qc_passed`

退火后结构通过缺失参数、键长、键角、穿环、盒外原子、z 跨界键及最终 Fmax 检查。

该状态只证明结构可用于后续模拟，不表示轨迹具有平稳统计性质。

### 2.3 `stationary_single_run`

一个独立 300 K 平衡轨迹通过本章程规定的自动平衡起点、相关时间、有效样本数、分块漂移和慢结构指标检查。

这是单轨迹的操作性平稳判断，不等同于已经证明全局热力学平衡。

### 2.4 `replica_reproducible`

至少三个采用不同初速度种子的独立退火/平衡副本均达到 `stationary_single_run`，且关键统计量在不确定度范围内一致。

### 2.5 `production_ready`

同时满足：

- `annealing_completed`；
- `geometry_qc_passed`；
- `stationary_single_run`；
- `replica_reproducible`；
- 最终空间、拓扑和化学完整性硬门槛。

## 3. 科学依据

GROMACS 的 simulated annealing 通过分段线性改变 thermostat 的参考温度实现，实际体系温度不会瞬时等于参考温度；如果模拟时间超过最后一个 annealing point，才会继续保持最后的参考温度。因此，把最后一个降温点与模拟终点设为同一时刻不能提供末端恒温平衡区间。[GROMACS 2024.4 MDP options](https://manual.gromacs.org/documentation/2024.4/user-guide/mdp-options.html)

最终 300 K 阶段使用 `C-rescale`。GROMACS 文档指出 Berendsen barostat 不能产生正确的 NPT 涨落，而 stochastic cell rescaling 可用于平衡和生产；C-rescale 原始论文也验证了正确体积涨落及其在膜体系中的各向异性版本。[GROMACS molecular dynamics documentation](https://manual.gromacs.org/documentation/2024-current/reference-manual/algorithms/molecular-dynamics.html)，[Bernetti and Bussi, J. Chem. Phys. 153, 114107 (2020)](https://doi.org/10.1063/5.0020514)

自动平衡检测采用 Chodera 方法的思想：选择一个丢弃初始非平衡段的时间 `t0`，使余下轨迹中的有效独立样本数最大，而不是凭肉眼选定 burn-in。[Chodera, JCTC 12, 1799-1805 (2016)](https://doi.org/10.1021/acs.jctc.5b00784)

时间序列存在自相关，原始帧数不能当作独立样本数。误差估计应使用统计低效因子、相关时间、有效样本数及 block averaging。GROMACS `gmx analyze -ee` 提供 block-averaging error estimate。[GROMACS `gmx analyze`](https://manual.gromacs.org/current/onlinehelp/gmx-analyze.html)

高分子体系中，势能和压力可能比链构象更早表现稳定，因而必须同时监测链级和介观结构量。高分子模拟综述明确强调链内距离等慢变量的重要性。[Webb et al., Macromolecules 52, 2019](https://doi.org/10.1021/acs.macromol.8b01836)

单轨迹的平稳性不能证明充分采样。独立重复模拟是评估不确定度与可重复性的关键证据。[Grossfield and Zuckerman, Annu. Rep. Comput. Chem. 5, 23-48 (2009)](https://pmc.ncbi.nlm.nih.gov/articles/PMC2865156/)，[Lyman and Zuckerman, JPCB 111, 12876-12882 (2007)](https://doi.org/10.1021/jp073061t)

## 4. CrossParGen 标准流程

### 4.1 退火搜索阶段

退火阶段用于跨越局部能垒和松弛构建伪影，不在变温区间内执行平稳性判断。

当前 11 ns 两循环程序可以保留为初始搜索程序，但第二次降温后必须增加独立的恒定 300 K 平衡阶段。

退火完成硬门槛：

- GROMACS return code 为 0；
- checkpoint 到达计划终点；
- 无 LINCS、NaN、domain-decomposition 或 wall escape fatal error；
- 温度实际值能合理跟随参考温度，不出现持续失控；
- 交联拓扑和分子连通分量保持不变；
- 不以变温阶段的势能斜率判断平衡。

### 4.2 末端 300 K 平衡阶段

建议 MDP 核心设置：

```ini
integrator              = md
dt                      = 0.001
tcoupl                  = V-rescale
ref_t                   = 300
pcoupl                  = C-rescale
pcoupltype              = semiisotropic
ref_p                   = 1.0 1.0
compressibility         = 4.5e-5 0.0
annealing               = no
continuation            = yes
gen_vel                 = no
nstlog                  = 1000
nstenergy               = 1000
nstxout_compressed      = 5000
```

保持现有上下墙。x/y 同步缩放，z 方向盒长固定。具体 `tau_t`、`tau_p`、邻居表和非键参数继续继承经过验证的 CrossParGen/GROMACS 配置并写入审计。

不得在每个平衡区块之间执行 EM；EM 会中断动力学连续性。只有在平衡接受后，才为交付最终结构执行一次普通 EM。平衡统计必须来自 EM 前轨迹。

### 4.3 自适应运行长度

CrossParGen 工程默认值如下，这些不是普适物理常数，必须在更多体系上校准：

- 每个平衡区块：2 ns；
- 最早开始判断：累计 6 ns；
- 每增加 2 ns 重新判断一次；
- 至少连续三次检查全部通过，才接受 `stationary_single_run`；
- 默认最大累计平衡时间：20 ns；
- 达到 20 ns 仍不通过：标记 `not_converged`，不得静默接受。

用户可以增加最大时长，但不能降低审计透明度。

## 5. 必须采集的时间序列

### 5.1 热力学与盒子量

- 实际温度和参考温度；
- potential energy 和主要能量分项；
- xy pressure 的区块均值及不确定度；
- Box-X、Box-Y 和 xy area；
- 面密度。

瞬时压力涨落很大，不作为单点硬门槛。由于体系包含 z 真空/墙体空间，禁止直接把全盒体积密度当作膜密度；应使用面密度或基于膜 slab 厚度的有效密度。

### 5.2 膜介观结构量

- 膜平均厚度、`thickness_cv`、最薄和最厚区域；
- `inplane_ratio`；
- polymer xy density CV；
- 交联点 xy 和 z 分布；
- 上下半膜质量或原子数不平衡；
- 墙体与膜表面的间隙。

交联点 xy 均匀性必须采用周期平移稳健的多网格相位统计，至少报告 median、mean、10%-90% quantile 和完整范围。禁止选择最有利的单个网格相位。

### 5.3 高分子慢变量

- 链或交联节点间子链的 `R_g`；
- 子链端到端距离；
- 沿 contour separation 的 mean-squared internal distance；
- 链取向 nematic 指标；
- 适用于固定交联网络的局部构象或二面角状态占比。

完整链质心扩散不适合作为交联网络的主要收敛标准，因为链被永久交联限制。

### 5.4 完整性不变量

- 交联剂数目；
- 聚合物连通分量数；
- 每链 endpoint 数；
- chain-pair coverage、partner degree 和 pair maximum；
- missing parameters、bond/angle failure、piercing 和 z-crossing bond。

这些量不应随固定拓扑 MD 改变；一旦改变立即判定为失败，而不是等待“收敛”。

## 6. 单轨迹统计判据

### 6.1 自动选择平衡起点

对每个主要标量分别运行 automated equilibration detection，得到：

- `t0`；
- statistical inefficiency `g`；
- effective sample size `N_eff`。

最终分析起点取所有必要慢变量 `t0` 的最大值。若该起点之后剩余数据不足，则继续模拟。

### 6.2 有效样本数默认门槛

以下为可校准的 CrossParGen 默认值：

- 热力学/盒子主要量：每项 `N_eff >= 50`；
- 慢结构主要量：每项 `N_eff >= 10`；
- 若相关时间已接近剩余轨迹长度，直接判定证据不足。

不得用高度相关的每 1 ps 帧数冒充独立样本数。

### 6.3 分块平稳性

在最近至少三个等长 2 ns 区块中同时检查：

1. 线性斜率及其 95% confidence interval；
2. 第一块与最后一块均值之差；
3. block-averaged standard error；
4. 相邻区块是否持续单向变化。

接受原则：斜率与零在统计上相容，首末区块差异不超过合并不确定度和下列工程容差中较宽松者。

建议初始结构容差：

| 指标 | 首末区块允许差异 |
|---|---:|
| xy area | <= 1% |
| 平均膜厚 | <= 2% |
| `thickness_cv` | <= 0.01 absolute |
| polymer xy phase-robust CV | <= 0.02 absolute |
| crosslink xy phase-robust CV | <= 0.03 absolute |
| `inplane_ratio` | <= 0.01 absolute |
| nematic order | <= 0.03 absolute |
| 势能 | <= 2 倍首末区块合并标准误 |

这些容差用于判断时间稳定性，不取代最终膜质量硬门槛。

### 6.4 三次连续通过

一次通过可能来自统计涨落。只有在连续三个检查点全部通过，才能标记 `stationary_single_run`。任何必要指标在后续检查中重新失败，连续计数归零。

## 7. 独立副本判据

发表或生产级结论至少使用三个独立副本：

- 相同化学组成、交联拓扑和力场；
- 不同初速度随机种子；
- 每个副本独立完成退火和 300 K 自适应平衡；
- 禁止只保留最有利的副本。

副本间比较至少包括 xy area、膜厚、势能/原子、polymer xy CV、crosslink xy phase-robust CV、nematic order 和子链构象指标。报告副本均值、标准差、置信区间和离群副本，不只报告一个 selected structure。

如果各副本分别平稳但均值明显不一致，应标记 `stationary_but_not_reproducible`，说明可能存在多个长寿命亚稳态。

## 8. 续跑与重新退火决策

### 8.1 继续 300 K 平衡

适用于：温度正常，几何完整，但面积、厚度、能量或慢结构指标仍有单向漂移。

动作：从 checkpoint 继续增加 2 ns，不重新生成速度，不做中间 EM。

### 8.2 再增加一个高温退火循环

适用于：300 K 指标已经形成稳定平台，但最终空间均匀性仍不合格，或不同副本稳定在明显不同的亚稳态。

动作：保留原结果，生成新的 annealing branch；完成新循环后重新进入完整 300 K 收敛流程。不能只比较两张 EM 后结构。

### 8.3 更换交联网络候选

适用于：多个退火副本均稳定，但同一拓扑持续不能满足空间均匀性；或结构缺陷反复出现。

动作：保持同一 first-dry membrane，选择新的 deterministic crosslink candidate。

### 8.4 失败终止

以下情况立即失败：

- 参数缺失或拓扑变化；
- 持续 LINCS/NaN/domain decomposition 错误；
- 穿环、严重键角异常或多个连通分量；
- 超过最大平衡时长仍不能获得足够有效样本；
- 通过修改统计网格原点或挑选单帧规避硬门槛。

## 9. 审计文件

每个候选必须输出：

```text
annealing_completion_audit.json
equilibration_timeseries.csv
equilibration_detection.json
block_statistics.csv
structural_convergence.csv
grid_phase_uniformity.json
replica_comparison.csv
equilibration_convergence_audit.json
```

`equilibration_convergence_audit.json` 至少记录：

- GROMACS 版本、MDP hash、拓扑 hash、起始结构 hash；
- 所有随机种子；
- 实际运行区块和总时长；
- 每项 `t0`、`g`、`N_eff`、斜率和 block error；
- 每项门槛、结果和失败原因；
- 是否继续平衡、重新退火或更换候选；
- `annealing_completed`、`stationary_single_run`、`replica_reproducible` 和 `production_ready` 的独立状态。

## 10. 对 candidate 00 的当前结论

当前 candidate 00 已证明：

- 退火计划完整运行；
- 最终普通 EM 和几何 QC 通过；
- 拓扑均匀性良好；
- 固定原点 5x5 交联点 CV 未通过，但该指标具有明显网格相位敏感性。

当前不能证明：

- 第二轮降温后的 300 K 状态已达到平稳；
- 该结构在独立副本中可再现；
- 追加退火一定会产生真实而非网格统计上的改善。

原因是现有 11 ns 程序在第二次降温到 300 K 时立即结束，没有末端恒温轨迹；现有 MDP 的 `nstenergy=0` 也不适合作为今后的标准输出设置。candidate 00 应保留，并从退火末态启动新的 C-rescale 300 K 分块平衡与收敛审计。

## 11. 章程维护

本章程中的统计方法和状态定义为强制要求。2 ns 区块、6/20 ns 时间界限、有效样本数和结构容差属于初始工程默认值，应通过 181、271、361 及其他基准体系持续校准。任何阈值修改必须保留版本、理由和回归结果，不得为了使特定候选通过而临时放宽。
