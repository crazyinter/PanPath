# PanPath R10 双审意见逐条修改清单

> 整理日期：2026-12-28  
> 输入文件：
> 1. `PanPath_NC_二轮审稿意见_R9.md`（下称“二轮 Markdown 报告”，R1–R13）
> 2. `PanPath_R9_Nature_Communications_投稿前复审意见.pdf`（下称“PDF 复审报告”，23 项）
>
> 本清单只整理修改内容、证据位置、处理方式和验收条件，不代表所有数值已重新计算。涉及折分配、整数溢出、标签计数和 Source Data 映射的项目，必须先跑独立核验脚本，再改正文。

---

## 0. 总体判断

两份报告的大多数意见成立，且互补：

- Markdown 报告更偏向 **R9 稿件内部一致性、SI 图注、Source Data/Zenodo、作者元数据**。
- PDF 报告更偏向 **主分析分母、跨模型折分配、集成结果解释、KP 分组、MEM667 归因和图表可见错误**。
- 两份报告在“摘要是否应改用 canonical 重训结果”上存在明确分歧，需要先确定 R10 主分析口径，再批量修改摘要、正文、图注、Cover letter 和回复信。

已现场确认：

- `PanPath_SourceData_R9.zip` 实际存在于 `data/05_results/wp24_p0_controls/`，大小约 6.02 MB；二审 Markdown 报告“目录中无 R9 包”可能是只检查了 `paper/` 或旧发布目录。
- `PanPath_R9_code.zip` 实际存在，最终含 450 个文件，大小约 682 KB。
- `p0_12_kp_strict/global_folds.csv` 共 355 行，其中 22 行 ST 为 `-`，其余 333 行属于 105 个已知 ST；当前正文“106 known-ST or untyped-singleton groups”表述不准确。
- `p0_13_same_protocol_summary.json` 自称复用 P0-7 folds，但 PDF 报告的逐行折号比较未通过；在完成 fold hash/row-key 核验前，不能继续保留“exactly the same folds”的强表述。

---

## 1. 必须先拍板的主分析口径

### D1【决策门】摘要、Table 1、Fig. 2、S48 使用哪一套主结果

**冲突来源**

- Markdown R1 推荐方案 A：摘要和 Cover letter 回退到冻结主表口径 `0.575 → 0.791`、`+0.216`、ST 区间 `[+0.196,+0.239]`。
- PDF 第 01–03 项推荐方案 C：把 P0-7/P0-13 的规范化标签结果正式设为修订后主分析，即 `0.5773 → 0.7990`、`+0.2217`、区间 `[+0.1827,+0.2635]`，并同步摘要、表、图、方法和逐药附表。
- 当前 R9 正文处于混合状态：摘要使用 canonical 数字，Table 1/Fig. 2/L53/L153 使用冻结数字，L161 又说明 canonical 是另一次重训。

**三套候选口径**

| 方案 | 修改范围 | 优点 | 主要成本/风险 |
|---|---|---|---|
| A. 冻结矩阵为主 | 摘要、Cover letter 改回 0.575/0.791/+0.216；删除“rigorously resolved”；S48 明确为独立敏感性分析 | 与 Table 1、Fig. 2、大量 P0 机制分析和旧折完全一致，改动最小 | 近重复药名和标签清洗仍只能作为敏感性分析，审稿人可能继续追问主标签未规范化 |
| B. 双口径显式并存 | 摘要保留 canonical，但明确写为“strict canonical-label refit with regenerated folds”；Table 1 加冻结口径说明 | 不需要立即重绘所有旧图 | 摘要主结果与主表仍不同源，编辑可能认为主分析不唯一；只能作为过渡方案 |
| C. canonical 提升为主分析 | 替换/重算 Table 1、Fig. 2、逐药结果、CI、Source Data，并决定 Fig. 3/P0-10/P0-11 等机制分析是否同步迁移 | 标签清洗最彻底，和 P0-7/P0-13 分母一致 | 工作量最大；分区、维度匹配、传播、参考预算等旧分析均基于冻结矩阵，需要大量口径标注或重跑 |

**建议**

- 若目标是最快消除编辑可见的“摘要—主表不一致”并保持 R10 可追溯，优先选 **A**。
- 若决定按 PDF 意见把标签规范化作为 R10 的核心修订，则选 **C**；不建议长期停留在 B。
- 该选择会影响后续所有回复信、Source Data manifest、GitHub release 和 Zenodo 版本，应在文字批量修改前确定。

### D2【随 D1 一起修改】“33 个终点”和标签清洗漏斗必须解释到统计单位

**来源**：PDF 02、03；Markdown R1、R8、M9。

需要独立复核并写成一张口径对照表：

1. 原始 AST 记录：266,659 条。
2. 无可用二分类表型：154,075 条。
3. 中间/其他结果：4,069 条。
4. 歧义药物—二分类记录：13 条。
5. 可解析二分类记录：108,502 条。
6. canonical genome–drug keys：103,214 个。
7. 硬冲突：158 个；严格规则排除后保留：103,056 个非冲突 key。
8. 多数投票口径：103,164 个 key。
9. 旧冻结 Methods 还出现：103,094 binary groups、9,413 isolates、90,185 endpoint–isolate pairs、9,412 isolates。
10. canonical/P0-7 口径为 91,037 个有效配对、9,412 株、33 个终点。

必须明确每行数字的单位是：原始记录、genome–drug key、isolate–drug pair、endpoint column 还是 isolate。

还需解释“合并同义词后为什么仍是 33 个终点”：

- `amoxycillin_clavulanic_acid` 与 `amoxicillin/clavulanic acid` 等是拼写/组合名归一。
- canonical 表纳入旧表未列的 colistin（PDF 统计为 492 条，246 R/246 S），并新增/恢复 cephalothin、methicillin、萘啶酸等记录。
- 净增配对数不等于新增终点数；必须给出“旧列 → canonical 终点”的完整映射表作为 Source Data。
- 在冻结口径下，不得写“33 rigorously resolved phenotypes”；应写“33 frozen endpoint columns; canonical-label refit in Table S48”。

---

## 2. P0：影响结论正确性或投稿一致性的问题

### P0-1 跨模型比较是否真的同折：P0-13/S55

**来源**：PDF 04；Markdown R12 相关统计清单。

**问题**

- `p0_13_same_protocol_summary.json` 声称复用 P0-7 folds。
- PDF 报告逐行比较称 91,037 行中有 75,024 行折号不同；穷举每终点 120 种折编号排列后，仍有 52,540 行不同，涉及全部 33 个终点。
- 仅凭相同随机种子、相同分组算法或“五折”不能证明折分配一致。

**处理方案（二选一）**

1. **严格配对方案**：以 P0-7 的 canonical row key、endpoint、fold assignment 为唯一基准，重跑或重新归集 XGBoost 预测；按相同 endpoint、相同 OOF 行和相同 ST 簇重算 `XGB−LR` 差值与区间。
2. **降级表述方案**：若不重跑，删除“exactly the same folds / 完全同折 / paired nonlinear interaction”表述，改为“two model classes under the same endpoint design and grouped-CV protocol, with implementation-specific fold realizations”；不得把 `+0.0757` 全部归因于非线性交互。

**验收**

- 输出 fold hash、row-key 对齐率、每终点样本数和折分配一致性 JSON。
- 正文 L143、Methods L275、SI S55、Cover letter 和回复信口径一致。

### P0-2 S43 集成结果不能解释成单个 4,128 列模型

**来源**：PDF 05；Markdown M3/R8。

**问题**

- 现有 `+0.0041` 和 `+0.0885` 等差值可能来自 20 组折外概率平均后的集成/聚合结果，而不是单个随机子集模型。
- PDF 复核给出的单模型均值与集成 AP 不同：
  - 随机子集：单模型 `0.7481 ± 0.0153`，20 模型集成 `0.7894`，全矩阵减单模型均值 `+0.0454`。
  - 分区/频率匹配子集：单模型 `0.6649 ± 0.0176`，集成 `0.7050`，差值 `+0.1286`。
  - 完整矩阵 AP 为 `0.79346`。

**修改动作**

- 重新运行或读取 `p0_2_3_aggregate.py`、`p0_2_3_macro_summary.csv`、`p0_2_3_paired_drug_deltas.csv`，确认 AP 是“先平均概率再算 AP”还是“每模型算 AP 后平均”。
- SI/正文分列：单模型均值±SD、集成 AP、完整矩阵 AP、配对差值和 bootstrap 单位。
- 删除或限定“随机取 4,128 列即可接近完整矩阵”的表述；该结论若依赖集成，只能描述为 ensemble aggregation。
- 明确“matched”是按分区、频率和维度做随机匹配，不是与 MG1655 坐标一一确定性配对。

### P0-3 KP“106 个 ST/单例组”表述错误

**来源**：PDF 09；Markdown M11/R2 相关跨物种部分。

**已核验事实**

- `global_folds.csv`：355 株、5 折各 71 株。
- 22 株 ST 为 `-`；其余 333 株属于 105 个已知 ST。
- 当前正文 L131/L241 写“106 known-ST or untyped-singleton groups”，容易被理解为 105 个 ST 加 1 个单例，或 106 个独立 singleton。

**处理方案**

1. **不重算折分（推荐，若当前设计是有意把未分型样本集中）**：改为“105 known STs plus one pooled collection of 22 untyped isolates, giving 106 grouping units”；同步修改 SI S54、图注、Methods 和脚本注释。
2. **若要坚持“每株未分型均为 singleton”**：应改为 127 个组并重新生成 lineage-disjoint folds、重跑 P0-12 五折参考重建和全部区间；不能只改文字。
3. 补充说明第 2 折 cloud 节点明显较低的构建变异，但不得在无归因实验时断言原因。

### P0-4 Fig. S5 coverage 数字冲突

**来源**：Markdown R3；PDF 21 部分相关。

**冲突**

- 正文 L53 将 `99.48%/84.37%` 和 cloud `74.08%/0.12%` 指向 Fig. S5。
- SI Fig. S5 图注写的是静态可见节点空间 `82.6%/18.4%`。
- Table 2/Methods 还有 mask 下 mean genome coverage `0.641–1.000`。

**修改动作**

建立四类 coverage 定义表，并在正文或 SI 中交叉引用：

1. 静态 node-space visibility：`82.6%/18.4%`。
2. 分区 read-derived coverage：persistent/shell/cloud，其中 cloud `74.08% vs 0.12%`。
3. 模拟 reads 下总体 node coverage：`99.48%/84.37%`。
4. Table 2 的 isolate-level mean genome coverage under mask：`0.641/0.924/1.000`。

必须追溯每个数字的脚本和输入 JSON/CSV；若 `99.48/84.37` 实际来自另一张图或统计文件，改正文图号引用。Fig. S5 图注需补“simulated-read/reference-coverage statistics, not clinical mapping yield”。

### P0-5 SI Figure S11 仍保留旧 KP mask 图注

**来源**：Markdown R2、m6；PDF 10。

**问题**

正文 Fig. 5 和 SI Fig. S11 指向同一 `fig_s6_species.png`，但 SI L69–73 仍称 Panel c 是旧的 partial-induction/all-minus-persistent 分析，与正文 P0-12 strict fold-specific PS−P 表述互斥。

**修改动作**

- 将 SI Fig. S11 图注替换为与正文一致的口径：
  - E. coli：P0-10 固定冻结流程的 PS−P；
  - S. aureus：严格逐折重建，8 个药物，直接计数输入；
  - K. pneumoniae：P0-12 每折从 284 个训练基因组重建，10 个药物；
  - 旧 cohort-wide KP mask 仅作为 leakage/masking audit，见 S30/S40。
- 明确三面板只支持“方向一致”，不是相同药物数、输入编码、折实现和区间单位下的效应量排序。
- 删除“error-free bar heights”这类含糊措辞，改为“Bars show macro endpoint effects; no within-drug error bars are encoded; intervals are reported in Tables S33 and S54”。
- 正文 L129 中“E. coli canonical P0-10”需核实：PDF 认为 P0-10 是旧 90,185 条、二值输入、固定参考结果；若未重跑 canonical，应删除“canonical”。

### P0-6 S37 监督排序是否真为折内结果

**来源**：Markdown R4、M5。

**问题**

- 正文 L85 和 Methods L247 声称 univariate/CARD 排序在 outer training folds 内完成。
- S37 数值与旧 R5 表高度一致，且 S49 明确说未生成 curated external gene-set selection result。
- “Known AMR annotation”列的来源和脚本输出目录不清。

**处理方案**

1. 若能找到折内排序脚本和逐折输出：在 S37 表注写明 ranking scope、CARD 先验、OOF pooling、k 网格、脚本和结果文件，并说明 S37 与 S49 的关系。
2. 若 S37 是旧的全队列标签排序：将其明确标为“descriptive cohort-wide ordering, not leakage-controlled feature selection”，或从正文引用中移除，正文只引用 S49。
3. 不得用文字声明替代可复现输出。

### P0-7 S41 最近邻距离可能存在整数溢出

**来源**：PDF 07。

**问题**

`m7_lineage_leakage.py` 使用 uint8 稀疏矩阵相乘；交集计数超过 255 时可能溢出，进而影响最小 Jaccard 距离 `0.948` 和“无近重复构建基因组”的判断。

**处理方案**

- 将交集计数 dtype 改为足够宽的整数（如 int64）或先转浮点后计算，重跑距离统计。
- 若无法恢复完整矩阵或验证数值类型，删除 `0.948/mean 0.957` 的近重复排除结论，仅保留可核验的 accession/BioSample 标识符审计。
- 明确只有 4,261 株可比对 BioSample，其余 5,151 株无法通过该途径去重；不能声称已排除所有泄漏。

### P0-8 旧 KP mask 测试不能证明注入信号被完全消除

**来源**：PDF 12。

**问题**

旧测试中指定列清零前后 AP 为 `0.9992/0.9977`，但高 AP 本身不能证明私有列注入信号消失，也不能证明测试基因组未影响共享泛基因组构建。

**修改动作**

- 将该段降级为“prediction-time masking implementation sanity check”。
- 删除“removed the injected signal / 证明信号消除”等推断。
- 保留“P0-12 严格逐折重建才是跨物种主证据；旧分析仅说明预测时 mask 行为”的限定。

---

## 3. P1：数值口径、统计解释和文字一致性

### P1-1 统一列数、活跃列和矩阵宽度

**来源**：PDF 06；Markdown R8。

需要解释并统一：

- MG1655 映射到 4,340 个 CDS；
- 主模型保留 4,128 个 presence 列；
- 与 22,319 维全图矩阵比较时，单参考结果可能被 padding 到 22,319 列；
- “非零列/活跃列”“原始序列数”“过滤后特征数”“padding 后矩阵宽度”不是同一概念。

建议在 Methods 或 SI 增加从原始 CDS → mapping → homology/QC filtering → binary matrix → padding 的计数流。

### P1-2 建立 AP 批次与求解器对照表

**来源**：Markdown R8；PDF 01。

至少区分以下数值，避免读者误认为同一主分析的微小波动：

| 分析 | 样本/配对 | 标签 | 折/种子 | 求解器/特征 | 代表 AP |
|---|---:|---|---|---|---:|
| 冻结主表 | 90,185 pairs，9,412 株 | 原始 33 列 | 冻结 ST 五折，seed 20261218 | sklearn LR | 0.79055 / 0.57495，Δ +0.21560 |
| P0-2/P0-3 同求解器重拟合 | 90,185 | 旧标签 | 冻结折 | CUDA/同 solver | 0.79346 / 0.57282，Δ +0.22064 |
| P0-5 k=308 重建基准 | 冻结 33 终点 | 旧标签 | 旧折；legacy simulation batch | 重建参考 | 0.79077 |
| P0-7 canonical | 91,037 pairs | 规范化 33 终点 | 新生成 ST 折，seed 20261218 | CUDA LR | 0.79902 / 0.57730，Δ +0.22173 |
| P0-13 XGBoost | 91,037 | canonical | 折一致性待 P0-1 核验 | XGB 3.4.2 | 0.87476 / 0.62719 |

表中还应列出 P0-5 的 k=10/40/150 重建结果 `0.76994/0.78646/0.78612`，并注明 k=308 是旧模拟批次；k=40 对 k=308 区间为 `[-0.00858,-0.00006]`，只有 12/21 个终点更高，不能宣称统计等价或普遍效率最优。

### P1-3 同一 `+0.2156` 的两类区间必须命名

**来源**：PDF 17；Markdown M8。

当前至少有：

- 全队列 1,010 个 ST/分组共同抽样的 ST-cluster interval：`[+0.196,+0.239]`，保留跨药物样本关联。
- 药物内分组 bootstrap 后再对药物平均的 endpoint/drug interval：`[+0.2020,+0.2285]` 或其他脚本输出。
- isolate、endpoint、broad drug-class、hierarchical drug-within-ST 区间。

需要在表注中逐项写明：重采样单位、是否先药内后药间、是否保留跨药相关性、次数、种子、是否配对。S42 中 95 个缺失表型列不能写“仅 ST 缺失”。

### P1-4 分区贡献、Shapley 和构建顺序一起报告

**来源**：PDF 18；Markdown M4/R10。

固定 persistent→shell→cloud 顺序下 shell 份额 `94.7%` 是顺序依赖结果；应与以下结果同段或同表呈现：

- 旧 308 株固定顺序 shell 份额：94.7%。
- greedy k=40 重建参考：约 69.8%。
- 5 个随机 k=40 参考：约 64.9%，跨参考 SD 6.4 pp。
- Shapley 平均分配：persistent 0.024、shell 0.177、cloud 0.160。
- 最后加入 cloud 仍有条件增量。

不得把 94.7% 写成唯一、顺序无关的因果贡献。

### P1-5 机制分析保持探索性措辞

**来源**：PDF 19；Markdown M8。

- 30 个获得性耐药决定因子 vs 3 个染色体突变终点；置换检验 `p=0.133`，应写“descriptive difference”，不能写机制得到统计证明。
- 增益异质性模型的留一法 \(R^2=0.360\) 与 S31 中 `0.3758` 需分别标注：full-model in-sample/LOO、baseline-only、bootstrap 均值或其他定义。
- 25 个仅有内部数据的任务应标为“not externally evaluated”，“moderate”不是校准后的部署概率。

### P1-6 MEM666/MEM667 变化需拆分“补一株”和“评分版本变化”

**来源**：PDF 14、15；Markdown R9/M10。

**必须拆分的比较**

1. 冻结 MEM666、旧二值复算：约 `0.407972`。
2. 同一批 666 株、使用 S53 新分数/新版本：约 `0.412614`。
3. 加入 C28 后的 MEM667：`0.412557`。

因此不能把 MEM667 相对 MEM666 的变化归因于“补回 C28 一株”；其中包含评分实现、特征分数或外部折/计数变化。应在同一批 666 株上列出版本对比，并将 C28 增量单独列出。

S53 中需分列：

- 原始直接 AP；
- 重采样分布均值 `graph_ap_mean`；
- 中位数/CI；
- 缺失 ST 被当作单例的敏感性结果。

不能把原始 AP `0.412557` 与 bootstrap 均值 `0.447413` 放在同一列直接比较。

### P1-7 真实 reads、模拟 reads 和计数扰动的单位必须分开

**来源**：PDF 11、13、16；Markdown R9、M1。

需要明确：

- 300,000 是确定性抽取的 **read pairs**，不是 300,000 条单端 reads，也不等于相同测序深度。
- C28 原始数据为 167,064,933 source pairs，抽至 300,000 pairs。
- P0-5、P0-6、P0-12 的 wgsim 模拟单位和覆盖度不能与真实 FASTQ 深度混用。
- P0-4c 是已分配节点计数的二项 thinning 和单一弱比对粪便背景，不是 FASTQ 级重比对、物理混合、宿主 DNA 稀释或多队列临床验证。
- 真实测序证据目前仅覆盖 meropenem 单药、富集病例对照队列。

摘要建议加入限制性数值：默认 0.5 阈值敏感度仅 `0.075`（120 R 中识别 9 个）；内部锁定高敏阈值外部敏感度约 `0.833`、PPV 约 `0.230`。不得表述为可直接用于连续患者诊断或用药决策。

题目中“read depths”偏强，可选：

- `... across reference designs and validation designs`
- `... across reference designs and a real-read depth case study`
- 或采用 PDF 建议的 `Reference design and the stability of pangenome-based bacterial resistance benchmarks`。

### P1-8 图表与正文可见冲突

**来源**：PDF 20、21；Markdown R10。

需要逐项打开图片核对并修改：

1. Fig. 2 实际若为分组柱状图，正文/图注不能写成每药散点对角线图；若要散点图，应重新生成。
2. Fig. 6 若为双面板，图注需说明两个面板；当前图注只描述单幅外部 AP 图。
3. SI S9–S11 若复用正文旧图，应删除重复图或替换为新增分析面板。
4. M155 引用的 S25b 若实际是嵌套正则化/种子分析，不能写成第七个种子图；需补正确图或修正引用。
5. S34 删除 persistent+shell 区间与完整库区间的“overlap”推断，优先报告配对差值区间。
6. S1/S32 中头孢他啶/克拉维酸 `0.466` 与 `0.46874` 等差异需注明四舍五入、数据集或模型版本；超出误差解释时标注来源。
7. S33 区间含零时使用“no clear benefit/difference detected”，不要写绝对无差异。
8. M225 跳传播拓扑：保留非零矩阵密度差异（约 9.31 千万/1.459 亿），README 中关于图拓扑的一般性判断收窄为“固定滤波、固定图和当前矩阵密度下”的结果。

### P1-9 SI 历史修订痕迹和旧术语清理

**来源**：Markdown R10、m13/m17/m18/m20。

至少修改：

- SI S4 表注删除“The earlier values 0.49 and 0.09 were inconsistent...”。
- S14 表注删除“does not re-verify the remaining endpoints or model version”等修订痕迹，保留标准敏感性分析说明。
- S35 表注删除“not a post-hoc power justification”。
- S22 中“The linear view”改为“the MG1655 single-strain linear reference”。
- S1 表头 `Graph AUPRC / Linear AUPRC` 改为与正文一致的“species-wide family library / MG1655 single-strain workflow”。
- 正文 L77、L139、L187、L227 可进一步压缩“do not/does not/should not”长句；详细限定移入 Notes，但影响有效性的边界不能完全删除。

### P1-10 Supplementary Notes 索引和文献审计

**来源**：Markdown R11、R12。

- 正文 L28 当前只写 `Supplementary Notes N2–N10`，应补为 `N1–N11` 或按实际引用列出。
- 确认 NC 投稿系统允许独立 Supplementary Notes；若不允许，将其合并为 SI 的一个编号章节。
- N3、N9 中引用的 S28–S31、S36、S50、S30、S40、S54 表号需在最终重编号后再次校验。
- Crossref 低匹配项 [22] DataCat、[49] 软件/标准类、[52] wgsim 等属于文献类型导致的自动匹配局限；人工核对作者、版本、DOI/URL、访问日期即可，不按标题相似度直接判错。

---

## 4. P2：投稿交付物与发布一致性

### P2-1 Reporting Summary 仍是旧题目和旧漏斗

**来源**：Markdown R6。

更新 `ncomms_reporting_summary.md`：

- R10 最终题目；
- 9,412 株、冻结/canonical 口径选择、90,185 或 91,037 配对；
- 266,659→108,502→103,214→103,056/103,164 漏斗；
- MEM666/MEM667 真实 reads、C28、P0-12 KP 严格重建、P0-13 树模型；
- 统计单位、bootstrap、阈值限制、外部富集病例对照设计；
- 作者和通讯信息（依赖 P2-3）。

### P2-2 Source Data 与每个 display item 的对应关系

**来源**：Markdown R5；PDF 23。

R9 Source Data 压缩包已存在，但还需证明“一一对应”：

- 主图 1–6、主表 1–4；
- SI Figure S1–S12；
- SI Table S1–S56 及 S6b/S21b/S25b/S25c；
- 每个文件的原始数据、绘图脚本、生成脚本、种子、输入 JSON/CSV、输出图表。
- 将 `R9_crossref_check.json`、`R9_citation_map.json`、`R9_reference_audit.json/.csv` 纳入 `paper_audit/`。
- 生成最终 `R10_source_data_manifest.csv`，字段至少包括：display item、标题、源文件、脚本、结果目录、统计口径、是否含 bootstrap、对应稿件版本。
- 若 D1 选择 canonical 主口径，受影响的 Source Data 必须重新生成，不能只替换正文数字。

### P2-3 作者、单位、ORCID、基金、CRediT、致谢

**来源**：Markdown R7；PDF 23。

当前正文 A.B./C.D.、Cover letter 通讯作者、Reporting Summary 均为占位符。必须由作者提供：

- 全部作者姓名、顺序、单位、地址；
- 通讯作者邮箱和 ORCID；
- CRediT 贡献；
- 基金号、计算资源、致谢；
- 利益冲突；
- Zenodo 作者元数据。

不得编造。

### P2-4 GitHub、Release、Zenodo 版本必须指向同一代码快照

**来源**：Markdown R5/m9；PDF 23。

当前状态和动作：

- GitHub 远端：`https://github.com/crazyinter/PanPath`。
- 已推送 `master` 和 tag `v0.5.0-r9`，并创建 GitHub Release。
- 但新增 `publish_zenodo_r9.py` 是在 tag 创建后提交；Release 上传的 zip 与 tag 自动源码快照可能不完全一致。
- R10 修改后应创建新的最终 tag（建议 `v0.6.0-r10` 或投稿系统要求的版本号），重新生成代码包并上传 Release，避免移动已发布 tag。
- README 仍有 R8 表述，需更新到 R10：P0-12/P0-13、R9/R10 审计脚本、Zenodo 状态、`PANPATH_ROOT`。
- `environment/requirements-lock.txt` 需显式核对/锁定 XGBoost、PyTorch、CUDA 相关版本；PDF 报告指其未列出 XGBoost 和 PyTorch 确切版本。
- Zenodo 尚未产生 R9/R10 DOI；旧 DOI `10.5281/zenodo.25590180` 只能称为旧版本。完成新 deposit 后，再替换正文 L293 和 Cover letter 中的占位句。

### P2-5 图片、GenAI 和投稿系统合规文件

**来源**：PDF 23；此前期刊 GenAI 披露要求。

- Fig. 1 若使用 Seedream 5.5 生成，需按 NC 图片政策记录模型、版本、用途、提示词、人工核验和作者责任。
- 删除图片/正文中的内部任务编号、模板提醒和编辑备注。
- 将可选注释分支、预测输入分离说明；非核心模块移至 SI。
- 在 Methods/Acknowledgements/Cover letter/投稿系统中保持 GenAI 工具名称、版本、使用范围和作者审核表述一致。

---

## 5. P3：可选增强实验

以下不是两份报告共同认定的接收前必改项，但可提升审稿抗质疑能力：

1. **同协议外部方法基准**：KMA/ARIBA、CARD/RGI、PanKA-style gene presence + 调优树模型，使用同样本、同终点、同折和 AP 定义。
2. **construction-genome bootstrap**：对 308 个构建基因组重采样并重建参考，量化 94.7% shell 份额、饱和点和节点数的构建不确定性。
3. **MG1655 侧 padding 与收敛诊断**：补齐 22,319 维 padding、正则路径、solver tol、迭代次数和收敛警告。
4. **prior-shift AUPRC 与结构化标签噪声模型**：回应富集病例对照、外部阈值和 disk–MIC 不一致。
5. **严格同折 XGBoost 重算**：若 P0-1 选择严格配对方案，这是最优先的计算项。
6. **KP 未分型 singleton 重折**：仅当不接受“22 株合并为一个未分型组”的文字方案时执行。

---

## 6. 建议执行顺序

1. **确定 D1 主口径**：A（冻结主表）或 C（canonical 提升为主）。
2. 运行只读核验脚本：标签漏斗、KP 分组、P0-7/P0-13 fold hash、S41 dtype、coverage 数字来源、MEM666/667 分数版本。
3. 按核验结果修改 R10 主稿、SI、Supplementary Notes 和 Cover letter。
4. 重绘/修正 Fig. 2、Fig. 5c、Fig. 6、Fig. S5、Fig. S11 等存在图文冲突的图。
5. 重建 R10 Source Data manifest 和压缩包。
6. 更新 Reporting Summary、Response-to-Reviewers 和内部符合性矩阵。
7. 生成最终代码包、新 GitHub tag/release、Zenodo 新版本。
8. 作者信息到位后统一填入正文、Cover letter、Reporting Summary 和 Zenodo 元数据。

---

## 7. 明确无需修改或不能直接按报告改的项目

- 二轮 Markdown 报告 2.3 已更正：此前“正文 L176 文本截断”是读取工具显示限制，不是稿件残句。
- Crossref 对软件、数据集、标准、会议论文的低标题相似度不能直接判定为参考文献错误。
- PDF 中关于折分配、整数溢出、MEM 分数版本和 coverage 来源的判断，应先用原始结果和脚本复核；复核成立后再改数值或删除结论。
- 作者姓名、单位、ORCID、邮箱、基金和 Zenodo 作者元数据不能由助手补造。
