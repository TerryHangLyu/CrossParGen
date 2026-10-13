# xpoly/CrossParGen 证据分层最终综合报告与 Benchmark 优先级

日期：2026-10-13

## 1. Executive summary

本报告综合 ChatGPT 分十批生成的 96 条候选记录、1920 个逐字段证据单元、1063 个 unresolved 项，以及
Codex 独立 DOI 和高影响技术结论复核。它回答两个不同问题：

1. 是否值得继续开发 xpoly/CrossParGen？
2. 下一步应优先把哪些文献体系真正转化为可执行 benchmark？

结论如下。

- **值得继续开发。** 当前候选覆盖 19 个应用标签和 31 个主链标签，包括离子膜、水凝胶、天然高分子、
  聚烯烃、电缆、弹性体、硅氧烷、多孔材料和热固性树脂。虽然标签粒度尚未标准化，这一覆盖面已经说明
  通用全原子交联构建器不是只服务于少数相似体系。
- **96 是候选记录数，不是已验证可构建数。** 96/96 DOI 的题名和年份通过独立元数据核验，但只有
  229/1920（11.9%）字段达到原始正文或反应图式直接验证。
- **严格的软件覆盖仍是零。** 当前新增体系中，完整 atom-mapped chemistry contract 为 0，完成
  CrossParGen 端到端代码验证的体系为 0。现有 PYRIDINE/LigParGen/RESP 工作流只能作为软件能力基线，
  不能自动证明其他化学体系已经受支持。
- **最合理的研发路线不是一次实现 96 个体系。** 应先完成 5 个 Tier 1 benchmark 的化学 dossier，
  再实现反应合同和力场后端；随后扩展到不同反应机制、网络生成模式和动态/离子边界。

因此，最准确的总体判断是：**文献空间足以支持开发和发表 general all-atom crosslinked-polymer
builder，但当前数据的价值是定义经过分层的研发队列，而不是宣称已有 96 个可运行模板。**

## 2. 输入、规范层和审计口径

本报告以以下文件为输入：

- `xpoly_landscape_verified_v2.json`
- `xpoly_evidence_matrix_v2.xlsx`
- `xpoly_unresolved_queue_v2.xlsx`
- `xpoly_verification_checkpoint.json`
- `xpoly_verification_changelog.md`
- `docs/xpoly_landscape_independent_reaudit_20261013.md`
- `docs/xpoly_landscape_independent_corrections_20261013.json`

发生冲突时采用以下优先级：

1. Codex 独立修正覆盖层；
2. `field_level_evidence_matrix` 的字段值和状态；
3. `verified_records` 的记录级状态；
4. `reviewed_records.proposed_record` 只作为历史提议，不作为最终事实。

特别是所有记录的软件状态统一为：

```text
software_compatibility_not_code_verified
```

旧的 `current mode directly suitable`、`modest extension` 和
`new force-field backend needed` 只能视为早期路线判断。

## 3. 候选基线与五层证据模型

### L0：候选发现

文献检索发现一个可能相关的 polymer-crosslinker/cure pair。此层允许结构和类别尚未解决，不应进入
软件覆盖统计。

### L1：书目身份核验

DOI、题名、年份和论文身份一致。本数据集达到：

- 96/96 DOI 可解析；
- 96/96 题名无实质冲突；
- 96/96 年份匹配。

### L2：pair identity 核验

原始来源明确命名 polymer 和 crosslinker/cure system。数据集记录级标记为 89 true、7 false；但 89
仍主要来自摘要审计，不等同于全部经过第二次独立全文核验。明确 false 的是 A36、A50、B02、B06、
B15、B18、D01 的原始 pair 表述。

### L3：反应机制和局部产物核验

必须确定反应位点、交联剂反应位点、局部产物、删除/释放原子和净电荷。当前逐字段证据显示：

- `postreaction_product`：12 个字段由 primary text/scheme 直接支持；
- `deleted_released`：5 个字段由 primary text/scheme 直接支持；
- `charge_counterion`：8 个字段由 primary text/scheme 直接支持；
- 没有任何记录的七项核心 chemistry-contract 字段全部达到 primary text/scheme。

因此当前完整 L3/L4 反应合同数仍为 0。

### L4：可执行 atom-mapped chemistry contract

除 L3 外，还必须包含：

- 完整反应物和产物原子映射；
- ordinary/terminal/branch residue states；
- 每种允许价态和转化次数；
- formal charge、partial-charge 策略和 counterion 计量；
- 副反应、悬挂端、环和不完全转化的处理策略；
- 力场原子类型、键角二面角和非键参数；
- 可复现的最小拓扑探针。

当前达到 L4：**0**。

### L5：CrossParGen 端到端验证

至少需要在固定测试输入上通过：参数覆盖、拓扑生成、grompp/引擎预检、目标交联数、连通性、几何
修复、bond/angle/piercing QC、固定盒子语义和可移植包复现。

当前新增体系达到 L5：**0**。

## 4. 证据状态总览

| 状态 | 字段数 | 占比 | 含义 |
| --- | ---: | ---: | --- |
| `not_resolved` | 520 | 27.1% | 来源不足或尚未解析 |
| `inferred_from_source` | 494 | 25.7% | 合理推导，但不是原文明确陈述 |
| `abstract_only` | 444 | 23.1% | 只到摘要层 |
| `verified_primary_text` | 213 | 11.1% | 原始正文直接支持 |
| `inaccessible_primary_source` | 106 | 5.5% | 找到来源但未能查看关键内容 |
| `verified_bibliographic_only` | 96 | 5.0% | 只验证书目信息 |
| `contradicted_by_source` | 31 | 1.6% | 原始来源与旧记录冲突 |
| `verified_primary_scheme` | 16 | 0.8% | 原始反应图式直接支持 |

这个分布说明目前最强的是“版图发现和书目清理”，最弱的是“原子级反应合同”。下一阶段资源应主要投入
全文/SI、原子映射和最小实现，而不是继续无限扩展候选数量。

## 5. 三套分类统计

### 5.1 原始检索基线

checkpoint 保存的初始分类为：

- A：55
- B：18
- C：16
- D/E：7

这套数字用于保留检索历史，不应作为最终证据支持统计。

### 5.2 审计后的 provisional labels

记录级 provisional 分类为：

| 标签 | 数量 |
| --- | ---: |
| A | 36 |
| A，保留来源限制 | 18 |
| A，当前引用不支持 | 1 |
| B | 8 |
| B，产物不唯一 | 10 |
| B，保留来源限制 | 1 |
| C | 15 |
| D | 4 |
| E | 3 |

这些仍然是候选类别，不是 chemistry-contract completion 状态。例如 A14 的 strict-A 身份被原始来源
否定，A36 引用不支持旧 pair，A50 也不能由共享 DOI 中的其他交联剂替代证明。

### 5.3 软件覆盖统计

| 状态 | 数量 |
| --- | ---: |
| 候选记录 | 96 |
| 书目身份核验 | 96 |
| 数据集标记 pair directly named | 89 |
| 完整 atom-mapped contract | 0 |
| 力场和电荷端到端就绪 | 0 |
| CrossParGen 新体系代码验证 | 0 |

这是后续论文、README 和项目申请中应采用的主统计表。

## 6. 应用空间

原数据使用 19 个应用标签和 31 个 backbone 标签。标签尚有重复粒度，例如 Hydrogels、
Hydrogels/biomedical 和 Hydrogels/polyionic 应在发表前统一；但覆盖面的事实不会因此消失。

记录最多的应用标签包括：

- natural/semi-synthetic：16
- ion/proton-exchange membranes：13
- polyolefins/cable：12
- hydrogels/biomedical：7
- styrenics/porous：6
- separation membranes：6
- elastomers：6

记录最多的 backbone 标签包括：

- polysaccharide：13
- polyolefin：7
- polyimide：6
- vinyl heteroaromatic、vinyl alcohol、polysulfone、diene elastomer、methacrylate：各 5
- styrenic、glycosaminoglycan、polybenzimidazole、epoxy thermoset：各 4

代表性反应机制包括 N-alkylation/quaternization、urethane formation、epoxide ring opening、
Friedel-Crafts alkylation、hydrosilylation、siloxane condensation、peroxide/coagent cure、sulfur bridge、
radical copolymerization、epoxy-amine cure、ionic coordination 和 disulfide exchange。

## 7. Benchmark 选择原则

优先级不是“哪篇论文最著名”，而是以下六项的组合：

1. pair identity 和局部化学证据；
2. 与现有 product-state 工作流的距离；
3. 是否增加新的反应机制；
4. 是否增加新元素、永久电荷或 counterion；
5. 是否存在原子级模型或可比较实验量；
6. 完成后能否成为其他体系的可复用模板。

每个 benchmark 在进入编码前必须通过 chemistry dossier gate；进入正式支持前必须通过 L5 gate。

## 8. 推荐的 15 项 benchmark ladder

### Tier 1：优先形成第一个多化学后端版本

| 优先级 | ID | 体系 | 选择理由 | 编码前主要缺口 |
| ---: | --- | --- | --- | --- |
| 1 | A03 | P4VP + 1,4-dibromobutane | 与现有吡啶季铵化经验最接近，同时检验永久电荷和 Br- | 双端转化、branch state、Br- 计量和原子映射 |
| 2 | A44 | HTPB + IPDI | 已有 fully atomistic 和 OPLS-AA 先例，能验证 polyurethane 后端 | 完整 SI 参数、反应 H 转移、端基/支链状态 |
| 3 | A10 | PVA + HDI | 原始正文直接支持 urethane 局部产物，可与 A44 交叉验证 | PVA 水解/序列分布、双端转化和电荷参数 |
| 4 | A32 | PBI + DBX | 原始/相关 scheme 支持 N-benzyl bridge，适合离子膜 | 2015 体系精确状态、Br- 数量、掺杂/质子化分离 |
| 5 | A31 | PEI + EGDE | 引入多胺与 epoxide ring opening，是重要通用机制 | primary/secondary/tertiary amine 状态、区域选择和环氧副反应 |

Tier 1 的目标不是同时做五套生产模拟，而是先完成五份 atom-mapped chemistry dossier，再选择证据最
完整的 2--3 套实现。A03 应作为第一个移植 benchmark；A44/A10 应共享 urethane reaction-state 设计。

### Tier 2：扩大元素、主链和直接固化机制

| 优先级 | ID | 体系 | 新增能力 | 编码前主要缺口 |
| ---: | --- | --- | --- | --- |
| 6 | A01 | PS + p-bis(chloromethyl)benzene | Friedel-Crafts、芳环位点异构、副产 HCl | 邻/间/对位规则、催化剂不入拓扑的语义、HCl 原子平衡 |
| 7 | A13 | PAA + 1,4-butanediol diglycidyl ether | carboxyl/epoxide 和部分中和聚合物 | ester/ether竞争、Na+、悬挂端和水解状态 |
| 8 | A19 | cellulose + BDDE | 天然高分子、多 OH 位点和立体化学 | C2/C3/C6 位点选择、双端/水解状态、糖环参数 |
| 9 | A47 | vinyl-PDMS + tetrakis(dimethylsiloxy)silane | hydrosilylation 与 Si/O 力场后端 | explicit-H 分辨率、Si 参数、残余 Si-H/vinyl 状态 |
| 10 | B16 | SBR + sulfur bridge | direct cure、可变硫桥和弹性体 | 反应位点、Sx 长度分布；首版只允许明确 S3 模型 |

### Tier 3：扩展网络生成范式和适用边界

| 优先级 | ID | 体系 | 研发角色 | 必须保持的边界 |
| ---: | --- | --- | --- | --- |
| 11 | C10 | NIPAM + BIS | simultaneous copolymerization；已有 all-atom 局部四臂结点 | 文献只验证局部受约束子单元，不能宣称 bulk gel 已复现 |
| 12 | C14 | VIM + bis-vinylimidazolium | 带电多官能单体、Br- 和不完全双端转化 | 需要 polymerization-template mode，不是预存链后交联 |
| 13 | C13 | styrene/VBC/DVB HCP | Polymatic、多孔网络和二阶段 hypercrosslink | 必须分开 DVB 共聚与 VBC Friedel-Crafts 两个阶段 |
| 14 | D04 | DGEBA + MXDA | REACTER atom-map 与 one-bond 近似的直接对照 | 属于 future reaction-template mode，不计入当前 product-state 覆盖 |
| 15 | E01 | alginate + Ca2+ | ionic/coordination 边界和动态配位 QC | 不生成固定共价 bond；应作为独立 dynamic/coordination 模式 |

D02（DGEBA-D400/PACM）是 D04 的首选替代 thermoset benchmark；E02/E03 分别作为 ionic gelation 和
dynamic covalent 的后续边界测试。它们不应挤占当前固定共价 product-state 主线的验收资源。

## 9. 每个 benchmark 的统一验收合同

### Gate A：证据 dossier

- DOI、版本和 SI 固定；
- CRU/CU、交联剂和所有反应位点可机器读取；
- reactant/product atom map 完整；
- 删除、释放、迁移的原子守恒；
- formal charge、counterion 和 protonation 明确；
- 不确定副反应明确排除或作为独立 state 建模。

### Gate B：参数化

- ordinary/terminal/branch/linker residue 参数齐全；
- RESP 或明确记录的替代电荷方案；
- bonded/nonbonded coverage=100%；
- 同一元素/原子类型命名无冲突；
- 单反应和双反应小分子探针通过能量与拓扑检查。

### Gate C：网络构建

- 目标交联数准确；
- endpoint 唯一性和价态正确；
- 连通分量、环和悬挂端均审计；
- 分子/反应模式适用相应 selector，不把距离限制当作化学可达性的唯一替代；
- 固定 seed 可复现。

### Gate D：几何与引擎

- bond fail=0、angle fail=0、piercing=0；
- 盒子/PBC/墙语义正确；
- GROMACS 或目标引擎预处理通过且 missing parameters=0；
- 原力场 EM 可完成；
- 不通过放宽 QC 或忽略 lost atoms 获得结果。

### Gate E：科学验证

至少选择与文献可比的密度、Tg、模量、溶胀、扩散、离子传导或吸附量之一，并同时报告有限尺寸、
交联度和网络缺陷的影响。通过构建 QC 只证明模型内部一致，不证明化学模型正确。

### Gate F：可移植性

- 自动生成不可变 `.cpgpkg`；
- 不包含远端绝对路径或历史盒长默认值；
- 输入、反应合同、力场、结构和审计均有 SHA256；
- 在第二台机器重复构建并通过 doctor 和最小 smoke test。

## 10. 实施路线图

### Phase 0：冻结证据规范

将 evidence matrix 和独立 correction overlay 合并为只读 canonical view。保留原始 96 条历史记录，
但所有统计从 canonical view 生成。

### Phase 1：五份 Tier 1 chemistry dossier

优先获取全文/SI，绘制原子映射并完成守恒检查。任何 dossier 不完整的体系不得进入生产代码。

### Phase 2：通用 reaction contract schema

至少支持：两端离散 linker、每端多步转化、formal-charge delta、counterion generation、atom deletion/
transfer、多种 branch state 和 force-field overlay。

### Phase 3：实现 A03，再实现 A44/A10

A03 最大限度复用现有吡啶/离子工作流；A44/A10 用来验证同一 urethane abstraction 能否跨不同主链
复用。若每套仍需完全独立硬编码，则“通用构建器”的架构目标尚未达到。

### Phase 4：A31/A32 和 Tier 2

引入环氧多状态、PBI 电荷、天然聚合物位点和 Si/S 后端。每增加一种机制都必须新增最小 reaction-unit
fixture、网络 fixture 和 portable-package fixture。

### Phase 5：新生成范式

将 C 类 simultaneous polymerization、D 类 thermoset reaction templates、E 类 dynamic/coordination
network 分成显式模块，不用大量条件分支塞入当前 product-state builder。

## 11. 推荐的论文/项目表述

### 可以使用

> We curated 96 literature candidate records spanning 19 application labels and 31 backbone labels. All DOI
> identities were independently checked; field-level evidence and unresolved chemistry were retained. These
> records define a staged benchmark landscape rather than 96 implemented systems.

> CrossParGen currently provides an audited product-state workflow and a roadmap for extending discrete-linker,
> direct-cure, copolymerization, thermoset-template, and dynamic-network modes.

### 不应使用

- “CrossParGen currently supports 96 crosslinking chemistries.”
- “All 96 reactions were verified from primary literature.”
- “All atomistic papers use explicit-hydrogen all-atom force fields.”
- “Category A means directly runnable.”
- “A valid topology proves the reaction chemistry is experimentally correct.”

## 12. 最终判断

xpoly/CrossParGen 的开发价值不是由“候选数量大”单独决定，而是由候选在化学机制、主链、元素、带电
状态、网络生成方式和应用领域上的跨度决定。当前数据已经充分支持继续开发，也支持设计一篇以可审计
反应合同和跨机器可复现构建为核心的方法论文。

但下一阶段的成功指标必须从“又找到多少篇论文”切换为：

1. 完成多少份 atom-mapped chemistry dossier；
2. 有多少套体系通过 L4 可执行合同；
3. 有多少套通过 L5 端到端代码验证；
4. 同一通用机制实现是否能在不同主链上复用；
5. 是否能与至少一个实验性质进行定量或趋势验证。

按这一口径，A03、A44/A10、A32、A31 构成最有信息量的第一阶段；Tier 2 和 Tier 3 则用于检验项目
是否真正从“一个体系的工作流”成长为“多反应范式的通用构建平台”。

