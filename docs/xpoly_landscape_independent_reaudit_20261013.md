# xpoly/CrossParGen 文献版图独立复核（2026-10-13）

## 1. 目的和边界

本报告独立复核以下累计产物，而不覆盖或改写这些原始文件：

- `xpoly_verification_checkpoint.json`
- `xpoly_unresolved_queue_v2.xlsx`
- `xpoly_verification_changelog.md`
- `xpoly_evidence_matrix_v2.xlsx`
- `xpoly_landscape_verified_v2.json`

复核目标不是重新做一次宽泛检索，而是检查最容易导致错误结论的四个层级：

1. DOI、题名和年份是否对应真实论文；
2. 文献是否明确支持所列 polymer-crosslinker pair；
3. 文献是否足以确定可编码的反应前后局部结构；
4. 该体系是否已经过 CrossParGen 代码和力场后端验证。

本轮没有逐一取得 96 篇论文的全部正文和 SI，也没有把任何候选转换为原子映射反应合同。因此，本报告是对高影响结论的对抗性复核，不是对 1920 个字段的第二次完整原始证据核验。

## 2. 可复现的总体检查

### 2.1 数据完整性

- 候选记录：96
- reviewed records：96
- 字段证据单元：1920（每条 20 字段）
- evidence source objects：98
- unresolved queue：1063
- 完整 atom-mapped chemistry contract：0
- CrossParGen 代码兼容验证：0

### 2.2 DOI 元数据

将全部 96 个 DOI 独立提交 Crossref 解析后：

- 96/96 DOI 均能解析；
- 96/96 注册题名与数据集题名没有发现实质冲突；
- 96/96 注册年份与数据集年份一致。

因此，当前数据集的**书目层**可信度较高。这不能自动证明每个技术字段、交联反应归属或软件适用性正确。

### 2.3 证据等级

| verification status | 数量 | 占比 |
| --- | ---: | ---: |
| `not_resolved` | 520 | 27.1% |
| `inferred_from_source` | 494 | 25.7% |
| `abstract_only` | 444 | 23.1% |
| `verified_primary_text` | 213 | 11.1% |
| `inaccessible_primary_source` | 106 | 5.5% |
| `verified_bibliographic_only` | 96 | 5.0% |
| `contradicted_by_source` | 31 | 1.6% |
| `verified_primary_scheme` | 16 | 0.8% |

只有 229/1920（11.9%）字段达到 `verified_primary_text` 或 `verified_primary_scheme`。没有字段标为 `verified_SI`。因此“96 条都 reviewed”只能解释为逐字段完成了状态登记，不能解释为 96 套化学体系均已由原文完整验证。

## 3. 数据内部的一项关键冲突

`reviewed_records[*].proposed_record` 中仍有十条旧软件适用性标签：

- `current mode directly suitable`：A01、A03、A12、A25、A31、A32、A42、A44
- `new force-field backend needed`：A47
- `modest extension`：A49

但是同一 JSON 的 `field_level_evidence_matrix` 已将这十条及其余记录统一标为：

```text
CrossParGen_applicability = software_compatibility_not_code_verified
verification_status = not_resolved
```

这两组值不能同时作为最终结论。后续程序应以逐字段 evidence matrix 为当前规范层，或者显式应用本次修正覆盖层；不能直接汇总 `proposed_record` 中的旧 applicability 文本。

## 4. 重点原始来源复核

以下结论由本轮重新查看出版商页面、正文或作者稿得到。

### 4.1 明确支持 pair identity 的代表记录

- A03：P4VP 与 1,4-dibromobutane 的季铵交联由出版商摘要明确支持。
- A05/A06/A07：同一论文摘要分别明确列出 PVBC-piperazine、PVBC-DABCO 和 P4VP-alpha,alpha'-dichloro-p-xylene；按不同 pair 拆成三行是合理的。
- A10：PVA 与 hexamethylene diisocyanate 形成 urethane crosslinks 得到明确支持。
- A12：PVA 与 ethylene glycol diglycidyl ether 得到明确支持。
- A13：PAA 与 1,4-butanediol diglycidyl ether 得到明确支持。
- A15：chitosan 分别与 glutaraldehyde 和 epichlorohydrin 交联得到明确支持。
- A31：PEI 与 EGDE 得到明确支持。
- A32：PBI 与 dibromoalkane crosslinker 得到明确支持。
- A42/A43：同一 CMPSf 论文确实列出 BMP、TMHDA 和 DABCO 多种交联剂，按不同交联剂拆分在 pair 层面合理。

上述“pair identity 确认”仍不等同于删除原子、局部产物、残基状态和电荷迁移已经全部解析。

### 4.2 全原子建模表述需要收紧

- A44 HTPB-IPDI：论文明确构建 fully atomistic network；出版商 SI 还明确提供 OPLS-AA 参数。这是当前候选中较强的固定产物和全原子先例。数据集的 force-field 字段可从未解析升级为“OPLS-AA，由 publisher SI 支持”。
- C10 PNIPAM-BIS：正文模拟的是一个无缺陷局部网络子单元，即一个 BIS 连接四条 12-mer PNIPAM，并以端部约束保持四面体几何；不应写成已经构建了无限或体相 PNIPAM-BIS 凝胶网络。
- B17 sulfur-crosslinked cis-polyisoprene：论文使用“atomistic”措辞，但相关模型把 CH、CH2、CH3 作为 united sites；在未核实完整方法前，不应归为 strict explicit-H all atom。
- A47 end-linked PDMS：动态建网研究真实存在，但公开实现信息显示可能使用 CH3 united sites；可称 atomistic network，explicit-H 分辨率仍需正文方法确认。
- C11 PNIPAM-EGDMA：GROMOS96 united-atom + SPC/E，不是显式氢全原子反应建模。原数据集对此修正是正确的。
- C13 hypercrosslinked polymer：正文支持 Polymatic 原子级建模以及孔结构/吸附验证；普通 DVB 共聚和后续 Friedel-Crafts hypercrosslink 仍需分别建立反应合同。

### 4.3 原数据集已经正确识别的重要纠错

- A36：所引 DOI 与声称的 BPPO-TMHDA 结论不匹配。
- A50：该来源不支持 p-phenylenediamine 这一具体 pair。
- A14：起始材料已经是网络，不能严格归入 pre-existing linear clear-CRU 类。
- A27：来源对 PEG/PPG diglycidyl ether 的身份存在内部不一致。
- B02：不能继续写成 DCP；来源中的 peroxide identity 已被修正。
- B11：是 gamma irradiation + TAIC，不是 peroxide cure。
- B13：sulfur 在该来源中是 peroxide-cured EPDM 的 coagent，而非独立 sulfur cure。
- B15：是低分子模型化合物，不能直接充当 pre-existing EPDM network 的证据。
- D01：实际体系是 DGEBA-DETA，不是 PACM；力场也不是 GAFF。

### 4.4 类别边界

- D01-D04 是无预存 clear-CRU 线型链的 epoxy thermoset，适合作为 future reaction-template mode benchmark，不应计入当前 product-state 模式直接覆盖数。
- E01 alginate-Ca2+、E02 chitosan-TPP 是可逆离子/配位网络，不属于固定共价网络核心统计。
- E03 包含可逆 disulfide-thiol exchange，属于动态共价网络；可以保存某一时刻固定拓扑，但不能把动力学过程等同于唯一固定产物。

## 5. 重复 DOI 的解释

下列组共享 DOI：A05/A06/A07、A16/A17、A19/A20、A39/A40、A42/A43、A49/A50/A51、A52/A53、B09/B10、C15/C16。

共享 DOI 本身不等于重复记录：一篇论文可以包含多个不同 polymer-crosslinker pair。计数时必须逐组确认论文是否明确命名每个组合。

- A05/A06/A07 和 A42/A43 已在摘要层明确支持多个 pair。
- A49/A50/A51 中 A50 不受来源支持，不能作为有效 pair 计数。
- C15/C16 的摘要同时提到多个聚合物和 dibromoalkane，但不能仅凭摘要证明每一种具体配对、双端转化和 counterion 计量；应保持 unresolved。

## 6. 可以和不可以得出的结论

### 6.1 当前可以支持

1. clear-CRU 聚合物交联的文献空间横跨多种主链、反应机制、元素和电荷状态，开发通用构建器具有明确研究价值。
2. 96 条记录可作为候选 landscape 和继续核验的工作队列。
3. 其中有一批文献明确支持 polymer-crosslinker pair identity，并有少数可信的原子级建模先例。
4. 当前证据足以制定分层 benchmark ladder，但不足以直接批量生成 96 套生产模型。

### 6.2 当前不能支持

1. “96 套均已验证可构建”。
2. “十条标为 directly suitable 的体系已经由 CrossParGen 跑通”。
3. “文献称 atomistic 就必然是 explicit-H all atom”。
4. “同一 DOI 拆出的每一行都已由摘要证明其具体化学合同”。
5. “已有 96 个完整的 branch-state-linker-branch-state 反应模板”。

最准确的统计表达是：**96 个经书目核验并完成逐字段状态登记的候选记录；0 个完整 atom-mapped chemistry contract；0 个完成 CrossParGen 代码兼容验证的新增体系。**

## 7. 建议的 benchmark 顺序

优先级同时考虑证据质量、反应机制差异和对 CrossParGen 架构的增量价值：

1. A44 HTPB-IPDI：已有 fully atomistic + OPLS-AA 先例，优先建立完整 product-state contract。
2. A03 P4VP-1,4-dibromobutane：明确季铵化、永久电荷和 counterion 生命周期。
3. A10 PVA-HDI：覆盖 urethane 成键和小分子氢迁移/删除语义。
4. A31 PEI-EGDE：覆盖多胺支化位点与 epoxide ring opening，但必须先解决区域选择和 branch-state 数量。
5. A32 PBI-dibromoalkane：覆盖碱性杂环和带电桥连状态。
6. A47 PDMS end-linking：覆盖 Si/O 后端和不同原子分辨率，需先明确 force-field representation。
7. A01/A02 PS Friedel-Crafts：适合测试位点异构和副产物，但 atom mapping 与位点分布仍需原始反应方案。
8. D01-D04：仅在 reaction-template mode 中作为热固性树脂 benchmark。
9. E01-E03：分别进入 ionic/coordination 或 dynamic-network 扩展，不进入固定共价核心验收。

每个体系进入实现前至少应补齐：反应物和产物的可靠结构、原子映射、删除/释放原子、净电荷变化、counterion、允许的多种局部状态、力场元素覆盖，以及一个最小端到端构建测试。

## 8. 规范读取建议

在生成最终统计或软件路线图时：

1. 以 `field_level_evidence_matrix` 为逐字段状态来源；
2. 应用 `xpoly_landscape_independent_corrections_20261013.json` 中的覆盖项；
3. `proposed_record` 仅保留为历史提议，不作为软件适用性最终值；
4. 将 pair existence、chemistry contract completeness、force-field readiness 和 code validation 分列统计；
5. unresolved 不得按默认值补齐，也不得因“化学上看起来合理”而关闭。

## 9. 本轮查阅的代表性原始来源

- P4VP/1,4-dibromobutane: <https://academic.oup.com/bcsj/article-abstract/49/12/3498/7355866>
- PVA/EGDE: <https://pubmed.ncbi.nlm.nih.gov/12043460/>
- PEI/EGDE: <https://www.sciencedirect.com/science/article/pii/S0045653519323616>
- PBI/dibromoalkane: <https://www.sciencedirect.com/science/article/pii/S0376738815300223>
- HTPB/IPDI: <https://pubs.acs.org/doi/abs/10.1021/acs.macromol.1c00228>
- PNIPAM-BIS local subunit: <https://pubs.rsc.org/en/content/articlehtml/2019/cp/c8cp07601d>
- Hypercrosslinked polymer/Polymatic: <https://www.sciencedirect.com/science/article/pii/S0032386116305572>
- Sulfur-crosslinked cis-polyisoprene: <https://journals.aps.org/prb/abstract/10.1103/PhysRevB.96.054110>
- DGEBA-DETA protocol: <https://pubs.acs.org/doi/abs/10.1021/acsapm.4c04208>
- DGEBA/PACM and DGEBA/D400: <https://www.nature.com/articles/s41524-021-00634-1>
- DGEBA/MXDA: <https://www.tandfonline.com/doi/full/10.1080/08927022.2025.2611025>
- Alginate/Ca2+ egg-box: <https://www.sciencedirect.com/science/article/pii/0014579373807707>
- Chitosan/TPP ionic gelation: <https://onlinelibrary.wiley.com/doi/abs/10.1002/%28SICI%291097-4628%2819970103%2963%3A1%3C125%3A%3AAID-APP13%3E3.0.CO%3B2-4>
- BAC/MBAA dynamic network: <https://onlinelibrary.wiley.com/doi/abs/10.1002/pola.29539>

