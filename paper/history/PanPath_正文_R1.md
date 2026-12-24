# 泛基因组与单一参考工作流在大肠杆菌基因组抗菌耐药预测中的统一比较

> 目标物种：*大肠杆菌（Escherichia coli）*
> 文章类型：方法学研究论文（正文）
> 正文展示项：图 1–6、表 1–3；补充材料见《PanPath 补充信息》（图 S1–S8、表 S1–S27，表 S6 后另含表 S6b、表 S25 后另含表 S25b）；参考文献编号 [1]–[43]。

---

## 摘要

当用测序读段预测细菌耐药时，参考应当如何构建？我们在 9,412 株大肠杆菌构成的集合上，采用按序列分型（ST）分组的交叉验证，在同一固定协议下比较两套参考工作流。在代表 32 种药物的 33 个表型任务上，扩展的物种级家族工作流给出的折外平均精度高于锚定单一 MG1655 菌株的工作流（0.791 对 0.575；配对差值 +0.216）。分类器使用家族存在、不使用图的边；在一个八任务子集上追加固定的一跳、两跳邻域特征没有带来均值改善，而一项 LightGBM 敏感性分析——在相同的存在矩阵、折划分和标签下，先做折内特征选择再做梯度提升——保持了两套工作流的排序。在 0.5 的固定阈值下，扩展工作流达到 0.778 的平衡准确率中位数。同一工作流在一个英国单中心集合的八个纸片扩散终点上给出更高的精确率–召回面积，第二物种中的种内比较也显示相同方向。这一比较并未把参考库范围与工作流之间的其他差异孤立开来。混合样本中的物种级预测仍属探索性。

---

## 引言

参考基因组是解读测序读段的坐标系统，而这些坐标能够延伸多远，决定了能从样本中读出多少信息。二十多年来，这一系统一直锚定在单一代表性菌株上。在大肠杆菌这类开放泛基因组物种中，许多决定耐药性的附属基因库都位于单一参考之外：模式菌株 MG1655 编码约 4,300 个基因，而该物种在物种层面拥有两万多个基因，其多出的部分主要由质粒、基因组岛和前噬菌体携带，与耐药、毒力和环境适应密切相关。

这一局限的代价是具体的，因为它与全球抗菌耐药负担相交。一项覆盖 204 个国家和地区的系统分析显示，2019 年有 495 万人的死亡与细菌耐药相关，其中 127 万人可直接归因于耐药，耐第三代头孢菌素和耐氟喹诺酮的大肠杆菌均属高负担的病原体–药物组合 [41]。随着药敏判定从培养转向测序，携带参考中缺失决定因子的读段要么被丢弃，要么被强行匹配到旁系同源位点，误差便从不完整的基因谱传递到错误的表型。

泛基因组是自然的回应：它把众多菌株的变异整合起来，使保守区域形成共同骨架、可变区域形成备选路径、附属基因作为节点被保留而非被丢弃。参考的单位由此从一个菌株转向一个物种的基因空间。在人类遗传学中，这一转变伴随着对其收益的明确测量——人类泛基因组草案新增了 1.19 亿个碱基对，并使短读段变异发现错误减少 34% [42]。微生物学中对应的问题是定量的，而非架构层面的：当一个泛基因组改善了耐药预测时，究竟是泛基因组的哪一项属性在起作用？

有两项属性常被混为一谈。其一是**参考库范围**，即参考库所包含基因的数量与多样性，它决定一个耐药决定因子是否可被观测；其二是**图拓扑**，即连接各节点的边与路径，原则上允许模型在相邻节点间聚合信息。泛基因组图同时提供了两者，但它们支撑的是不同的主张。范围是参考库的属性，由包含相同基因序列的扁平、无拓扑集合即可提供；拓扑则是这些序列如何连接的属性。区分二者之所以重要，是因为一个只接收节点存在特征、且其拟合模型不使用边的图预测器，无法把其性能归因于拓扑。但这一观察本身并不足以孤立范围，因为从一个菌株转向物种级家族库，同时改变了代表性序列、家族映射和特征空间。

这一区分构成了 PanPath 的设计框架。我们构建了一套双尺度泛基因组表示——minigraph 碱基级序列图与 PPanGGOLiN 基因邻接图——同时构建一个显式扁平、无边的参考库，包含相同的 22,319 条代表性基因家族序列。随后我们保持数据、划分和评价协议固定，比较两套参考工作流，报告其总体性能差异，而不把差异在范围、代表性序列和映射规则之间分配。按序列分型分组的交叉验证防止同一克隆谱系同时出现在训练集与测试集中，以避免随机划分带来的乐观偏差。我们还补充了固定阈值操作特性、独立外部队列、第二物种中的种内比较以及标签打乱的阴性对照，并把混合物种推断视为探索性，而非已验证的临床能力。

证据指向一个明确的结论。在 33 个耐药表型上，扩展参考工作流相对单一菌株工作流使精确率–召回面积均值提高 0.216；分类器读取家族存在、不使用边，追加固定图平滑也没有正向增量。由于两套工作流同时改变了若干组件，所测差异是它们的联合效应，而非孤立的范围效应；图在该任务中的价值在于组织并使一个更宽的参考库可追溯，而不在于其拓扑改善了基于存在的预测。

---

## 结果

### 表型分类器读取家族存在而非边

PanPath 的读段锚定使用每个基因家族一条代表性序列，表型分类器是接收家族存在指示、不使用任何边或路径信息的逻辑回归。为核对输入形式、而非引入一项独立测量，我们另外写出一个扁平表示，包含相同的 22,319 条序列、移除全部边与路径，并将其与分类器实际读取的矩阵核对：两者是同一个家族存在矩阵。这一核对确立了分类器不依赖边；它不构成独立预测实验，因为扁平矩阵派生自同一批家族调用。

表 1 在同一固定协议下比较两套参考方案。两个节点计数不是同一种量：4,340 是映射进家族坐标空间的 MG1655 编码序列数，而 22,319 是扩展库中物种级基因家族的数量。两行之间的差异因此是两套参考工作流的总体差异，而非孤立的拓扑效应。

**表 1. 两套参考方案在全队列上的性能（33 个表型列的均值）**

| 参考方案 | 参考单位 | AUROC 均值 | AUPRC 均值 | F1 均值 |
|---|---|---|---|---|
| 单一菌株 MG1655 | 4,340 个映射 CDS | 0.681 | 0.575 | 0.563 |
| 扩展的物种级家族库 | 22,319 个家族 | 0.845 | 0.791 | 0.739 |

无论是否保留边，扩展库都是同一个输入，因为分类器只读取家族存在。图作为家族得以导出、坐标得以追溯的结构仍然有用，但预测本身取决于参考库包含哪些基因家族，而非这些家族如何连接。

### 扩展工作流暴露更大的节点空间

扩展库与 MG1655 的首要差异在于它能观测到什么。在七个比较基因组上，扩展参考的总体节点覆盖率为 99.48%，单一菌株为 84.37%，差异集中在附属基因组：两者在持久核心上几乎持平（100% 对 99.43%），而单一菌株仅能找回 0.12% 的云基因，扩展参考为 74.08%（图 2；分区细节见图 S5）。这些是同一节点空间上的覆盖描述，而非独立的留出测试；七个基因组都包含在完整构建矩阵中。单一参考所缺失的覆盖，正是携带获得性耐药的附属基因库。

![图 2 扩展参考与单一菌株在七个比较基因组上的节点覆盖](../data/05_results/figures/wp3_coverage.png)

在全队列 9,412 株的序列分型分组交叉验证下，这一覆盖在全部 33 个抗生素上转化为一致的表型优势（图 3）。扩展库的 AUPRC 均值为 0.791，MG1655 为 0.575，配对差值为 0.216；AUROC 均值为 0.845 对 0.681。扩展库在每一项比较中都胜出，绝对优势最大的是庆大霉素、亚胺培南和头孢他啶；即便在最稀有的标签美罗培南（100 株耐药）上，仍保持约四倍的 AUPRC 优势（0.231 对 0.058）。

![图 3 扩展库与单一菌株在全部 33 个抗生素上的分组交叉验证 AUPRC](../data/05_results/figures/wp4_33antibiotics.png)

### 追加固定邻域特征不提高平均精度

如果在分类前传播邻居信息，图仍可能通过拓扑产生贡献。我们在 2,000 株、八个代表性抗生素上应用一个固定的对称归一化图滤波器，每次传播后截断小值。一跳条件保留原始家族存在矩阵并追加一组邻居特征；两跳条件再追加第二组。滤波器本身不引入可学习权重，但下游线性探针可用的系数数目随新增列增长。同一线性探针分别拟合到每种输入。

**表 2. 在八抗生素子集上追加固定邻域特征**

| 输入 | 特征列数 | AP 均值 | 相对家族直接存在的配对差 |
|---|---|---|---|
| 映射到家族坐标的 MG1655 | 22,319 | 0.4546 | −0.2617 |
| 家族直接存在 | 22,319 | 0.7163 | 基准 |
| 家族存在 + 一跳特征 | 44,638 | 0.7078 | −0.0085 |
| 家族存在 + 一跳、两跳特征 | 66,957 | 0.7007 | −0.0156 |

两种追加邻域特征的方式都降低了平均精度，均值配对差分别为 −0.0085 和 −0.0156。逐任务配对差在一跳时从 −0.02270 到 −0.00299、两跳时从 −0.04317 到 −0.00525（表 S21b）。分解文件只保存这些分支的任务级汇总、没有逐株预测，因此八个相关任务不能作为独立重复处理，也没有逐株配对区间，数值以描述方式报告。这一比较针对该八抗生素子集和所用固定滤波器，不排除带可学习传播的图架构。

### LightGBM 敏感性分析保持工作流排序

主比较使用逻辑回归。为评估两套工作流的排序对建模流程变化的稳健性，我们在保持存在矩阵、标签和折划分固定的前提下运行第二套方案：在每折内选取卡方检验最强的 2,000 个特征，再拟合 LightGBM 分类器（300 棵树、学习率 0.05、31 个叶节点、类不平衡加权）。特征选择在每折内部重复进行，测试折信息不进入该步骤。这是在相同 22,319 家族存在输入上的敏感性分析，并非对完整 PanKA 流程的复现——后者建立在独立的 PanTA 与 Prokka 工具链和三类异构特征之上，若不重新注释全部 9,412 个基因组，无法在冻结的存在预测上配对。

第二套方案提高了两套工作流的均值平均精度，但没有改变其排序。扩展工作流从逻辑回归下的 0.791 升到 LightGBM 下的 0.857，单一参考工作流从 0.575 升到 0.618；LightGBM 下的宏差值为 0.239，逻辑回归下为 0.216。两套方案下扩展工作流都在全部 33 个任务上得分更高。在固定的扩展对单一比较下，LightGBM 在 33 个扩展库任务中的 31 个、33 个单一参考任务中的 28 个上高于逻辑回归，两套工作流之差在 21 个任务上变大、12 个任务上变小。两套方案因此在工作流比较的方向上一致，逐任务数值见表 S27。

### 固定阈值操作特性与统计推断

排序指标本身并不能描述在可用判定点上的表现。在留出概率以 0.5 为固定阈值时，扩展库在 33 个抗生素上的平衡准确率中位数为 0.778，敏感度中位数为 0.775、特异度中位数为 0.878（图 4）。完整的逐药混淆计数见表 S26。

![图 4 33 个抗生素在固定阈值下的敏感度、平衡准确率与特异度](../data/05_results/figures/fig4_fixed_threshold.png)

800 次重采样（种子 20261220）的配对 bootstrap 给出配对差值的百分位 95% 置信区间，这是主要推断量。AUPRC 差值区间在 33 列中有 32 列上界位于零以上；最小的列（amoxycillin_clavulanic_acid，n = 345）区间 [−0.017, 0.111] 跨越零，而 AUROC 区间在全部 33 列上界均位于零以上。我们同时报告非正差值的单侧重采样计数，不称其为双侧检验。原始计数在 32 列上为 800 次中的 0 次、在最小列上为 800 次中的 61 次；对分子和分母各加一后，分别成为 801 次中的 1 次和 801 次中的 62 次（0.0774）。33 个终点共享菌株，构成一组相关的比较，而非 33 个相互独立的实验。

在队列层面，对 1,010 个序列分型单位（915 个已知 ST 加 95 个单株组）做 2,000 次有效重采样（种子 20261222），得到均值 AUPRC 差值的百分位 95% 区间 [+0.1963, +0.2388]。它反映固定预测下组间抽样变异，不含重训或重折带来的不确定性。

为检验优势是否依赖评估集合，我们在同一批冻结折外预测的嵌套子集上重算均值 AUPRC 差值，对整个序列分型单位做 2,000 次重采样（种子 20261222），未知 ST 的菌株各自形成单株组。优势在每个分层上都成立，而在可独立审计的子集上有所收窄（表 3）。

**表 3. 嵌套评估分层上的均值 AUPRC 差值**

| 评估分层 | 任务数 | 均值 AP 差值 | ST 组数 | 95% 区间 |
|---|---|---|---|---|
| 全队列，全部任务 | 33 | +0.2156 | 1,010 | [+0.1963, +0.2388] |
| 全队列，共同任务 | 32 | +0.2201 | 1,010 | [+0.1998, +0.2425] |
| BioSample 可审计子集 | 32 | +0.1731 | 631 | [+0.1531, +0.1950] |
| 仅已知 ST 菌株 | 33 | +0.2166 | — | 仅点估计 |

两个共同任务行排除头孢噻吩（cephalothin），它在可审计子集中只剩 101 个耐药标签，因此全队列和子集估计使用相同的 32 个任务。可审计子集在 4,261 株上包含 45,753 个标签配对；较小的差值反映子集选择，并不构成泄漏，训练数据也未重新定义。在 9,412 株中，4,261 株携带非空 BioSample，4,322 株有基因组标识但无 BioSample，829 株没有匹配的登录号；与构建侧 BioSample 的零重叠只对这 4,261 株可审计菌株成立。

所报告的精确率–召回面积采用阶梯式平均精度定义，即把每个阈值处的精确率对召回增量求和。在同一曲线上做梯形插值，使扩展工作流的面积最多改变 0.0047、单一参考工作流最多改变 0.0059，因此精确率–召回口径不改变结论。

### 点突变为喹诺酮增加队列内的强判别能力

基因存在对驱动喹诺酮耐药的靶点突变不敏感。在有环丙沙星标签的菌株中，gyrA 第 83 位在耐药株中的频率为 0.933、敏感株为 0.109，parC 第 80 位为 0.896 对 0.026；仅点突变特征的 AUPRC 即达 0.954，高于存在特征的 0.861。在机制优先融合下结合二者，AUROC 升至 0.984、AUPRC 升至 0.970，但 F1 从仅突变的 0.945 变为融合的 0.936（图 5）。融合改善了排序，却在固定阈值上付出小幅代价，这一权衡如实报告而非隐藏。

![图 5 环丙沙星在存在、点突变及其融合下的判别能力](../data/05_results/figures/wp5_full_fusion.png)

突变数量与耐药之间的关联很强，但属于观测性。观测到的耐药率从无突变位点的 0.019，经一个位点的 0.189，升至三、四个位点的 0.978–0.990，Spearman 相关为 0.888。这是在所记录队列中的分级关联，并非对单个突变的因果估计，也不确立治疗阈值或预测联合治疗的效果。

### 富集单中心队列的外部验证

我们把在全内部数据上训练、未再调参的模型应用于利物浦大学的馆藏 [28]。各阶段分母不同、分别说明。馆藏共 762 株，均有基因组序列。736 株有纸片记录，排除 1 株纸片结果全部为中间或缺失的菌株后，735 株可评估。另有 736 株携带已分配的序列分型（696 个共享、40 个新 ST）、26 株未分型；这 736 株有 ST 的菌株与 736 株有纸片记录的菌株不是同一集合。该队列按药敏表型选取、对罕见表型过采样，因此评估的是分布变化下的相对性能，而非连续就诊人群中的患病率。在八个直接解读的纸片扩散抗生素上，扩展库的 AUPRC 均值为 0.772，单一菌株为 0.526，均值配对差为 +0.2461，序列分型组重采样的 95% 区间为 [+0.1945, +0.2692]、株重采样区间为 [+0.2193, +0.2680]（AUROC 均值 0.838 对 0.640；图 6）。MIC 转换的琼脂稀释分析在补充信息（S14）中报告；它与纸片面板共享四个任务，并非独立的第二组终点，因此这里不单独报告宏均值，两类标签也不合并。

![图 6 外部队列中扩展库与单一菌株的 AUPRC 及内部–外部比较](../data/05_results/figures/wp10_external_validation.png)

MLST 把收集时的 736 株已测序菌株分为 696 个共享 ST、40 个新 ST 和 26 个未分型；735 株可评估菌株中对应为 673、39、23。新类型分层因此覆盖 39 株，每个抗生素仅 31–39 株、最少一类只有 3 株；在这一较小分层上扩展库 AUPRC 均值为 0.774 对 0.635，属探索性结果，而非熟悉谱系无关紧要的证据。固定阈值结果暴露了具体任务的弱点：美罗培南外部敏感度为 8.3%（120 株耐药检出 10 株），而特异度达 98.35%，平衡准确率仅 0.533；头孢西丁 AUPRC 从内部的 0.786 降到外部的 0.393。完整逐任务计数与区间见补充信息。外部表型预测使用从外部组装序列模拟的读段；另外对 76 株真实原始读段的核查用于量化输入一致性，并非全队列临床验证。

### 第二物种中的种内比较

在*肺炎克雷伯菌*中，我们在分组交叉验证下，于十个抗生素上比较物种级全家族库与其持久家族子集。全部 355 个评估基因组都属于该物种的建库矩阵，因此分析在预测前使用全队列无标签家族空间，具转导性，而非冻结的独立参考。它是一项种内比较，不是重建的端到端流程，参考定义也不允许与大肠杆菌直接比较效应量。全家族库（33,687 节点）AUPRC 均值为 0.851，持久子集为 0.638（AUROC 均值 0.862 对 0.662），在全部十个种内比较中全家族库更高。在这第二物种内，使用完整家族空间优于持久家族；该结果作为独立的验证设计呈现，不主张独立重复或跨物种迁移。

### 混合物种推断仍属探索性

上述分析针对菌株与参考库；而从混合宏基因组样本中恢复物种级表型这一进一步主张，建立在额外、更弱的证据之上。在可控模拟群落中，特异节点的读段比例与真实丰度线性相关，精度优先的归属达到 0.98 的节点精度，而约束优化的替代方案以精度换召回，并未提高表型准确率。在真实背景的真实读段上，正确的表型判定集中在较高丰度水平、错误出现在较低水平，且没有独立的、具临床代表性的混合样本验证。因此我们不把固定丰度阈值报告为临床可靠界限。混合样本结果作为探索性可行性研究放在补充信息中，包括背景特异节点的定义和归属权衡，不主张已验证的临床性能。

### 与近年方法的基准比较

在统一的数据、划分和指标上，我们在每个阶段与一组既有及当代方法比较。图构建阶段在基于聚类的 Roary 和 Panaroo、群体图基因调用器 ggCaller、渐进式 PanTA、特征网络工具包 PGAP2 与 PPanGGOLiN 之间测量家族数、分区和资源占用；注释阶段在相同节点和标签上比较 k-mer、固定 GCN、ESM-MLP 和路径感知模型，并对照残基图 PhiGnet、结构注意力 GAT-GO、语言模型适配器 FunGeneTyper 以及耐药基因分类器 HMD-ARG 和 DeepARG；推理阶段把学习模型与直接耐药基因命中、冗余读段比对器 KMA、长读段重叠方法 Argo、株级 PanTax 和 Hi-C 分箱方法 MetaCC 比较。三个阶段的排序一致——更完整的参考坐标、学习权重和蛋白质语言模型先验解释了所测性能，而图传播本身并未带来增益。无法在本地复现的方法，其文献值连同原始数据集和协议在单独的补充表中报告，不混入统一测量；Davies 等人的短读段基准作为方法比较处理，而非临床准确率来源。与既往大肠杆菌耐药预测研究（含 Moradigaravand 等人和 PanKA）的同终点比较见补充信息（表 S24–S25），并明确说明各方法能观测到哪些输入以及参考–队列重叠。

---

## 讨论

核心问题是参考设计如何影响一个泛基因组预测器，答案在输入形式核对、平滑比较和外部队列中保持一致。分类器读取家族存在、不使用边；固定的一跳、两跳图平滑没有正向增量；扩展参考工作流相对单一菌株工作流产生了 0.216 这一较大且可复现的精确率–召回均值优势。由于两套工作流同时改变了代表性序列、家族映射和特征空间，这一优势是它们的联合差异，而非孤立的参考库范围效应。它对交叉验证的克隆分组稳健，在新序列类型和外部单中心队列上得以保持，第二物种的种内比较也指向相同方向，但不做跨物种效应量比较。它不应被描述为图拓扑的收益。

在所测试的固定操作内，图消息传递没有可测价值。对单基因功能分类，蛋白质语言模型的序列先验已经承载了所测判别力，路径感知模型在冻结节点上没有增量；对基于存在的表型预测，节点存在已经足够，邻居平均轻微降低估计。这些发现针对所测试的具体固定滤波器和基于存在的设计，而非泛指所有可学习图架构。图仍有两个真实作用。作为参考结构，它提供更完整、覆盖物种的基因空间和稳定坐标；在集合与区域层面，其拓扑编码功能相关基因的邻接与共现，支持检索与追溯，即便它不改变留出分类得分。把贡献定位在这两个作用上，符合测量事实，并直接促成使用简单线性探针而非在线图网络的工程选择。

突变分析补充了一条互补经验。队列内的机制层面证据——决定喹诺酮耐药的靶点突变——本身就有很强判别力，机制优先融合改善排序的同时，在固定阈值上付出小幅 F1 代价。突变数量与耐药之间的分级关联虽有信息量，仍是观测性的：它不是单个变异的因果估计，也不支撑治疗阈值或联合治疗主张。同样的克制适用于更广泛的证据。外部队列按选定表型富集、由熟悉谱系主导，因此它支持分布变化下的相对性能，而非人群层面的泛化；混合样本实验确立了可行性，却没有独立的临床验证，我们不主张固定的临床丰度界限。

本研究宜作为回顾性、统一的方法比较来读。其实践贡献是关于参考设计对基因型到表型预测带来什么的一个有测量支撑的陈述，加上可复现的流程和对各方法能观测哪些输入的明确交代。三个局限界定了其范围。转导式路径上未注释节点的生物学验证尚不完整，反向互补和重组关系仅预留而未充分使用；两个图尺度通过固定坐标和线性探针耦合，而非单一可学习架构；验证覆盖两个肠杆菌科的短读段数据，外加一次长读段收敛实验。向更远缘类群和常规长读段工作流的部署，需要更多队列。

---

## 方法

### 总体框架

PanPath 由三个共享同一套节点标识的连接模块组成（图 1）。第一个构建双尺度泛基因组表示；第二个执行节点编码与功能注释；第三个把测序读段锚定到代表性基因家族序列，并通过两层证据框架输出目标检测、丰度和耐药表型。扁平库与图库使用相同的 22,319 条代表性序列，因此二者唯一差异是边与路径的有无。

![图 1 PanPath 总体框架：三个共享统一节点坐标的连接模块](../data/05_results/figures/panpath_framework.png)

### 泛基因组构建

*序列变异图。* minigraph 0.21 以 `-x ggs` 预设从完整大肠杆菌基因组构建碱基级图；节点为保守序列段，边为变异连接。该版本不写 walk 行，单倍型路径通过 `-x asm -c --vc` 把每个基因组映射回来重建。

*基因邻接图。* PPanGGOLiN 2.3.3 用 MMseqs2 聚类蛋白质，以基因家族为节点、物理邻接为边，并按频率把家族分为持久、壳和云三组；其 `rgp` 和 `spot` 命令识别可塑性区域和插入热点。在 308 株构建集上，1,467,892 个基因聚类为 22,319 个家族，含 45,385 条无向边（持久 3,277、壳 6,082、云 12,960）。两个尺度通过 contig 坐标连接，形成从碱基段、单倍型路径到注释位点和家族节点的可追溯链。每个家族一条代表性 CDS，构成同时作为锚定索引输入的无拓扑扁平库。

### 节点编码与注释

每个家族节点组合三个通道：1,280 维 ESM-2（650M）蛋白质语言模型嵌入、512 维反向互补归一化的 6-mer 哈希谱，以及七个结构统计量。各通道投影到 256 维并以 softmax 门控结合。关系路径感知模型在骨架邻接和共现边上执行多头消息传递，配合由 30 基因滑动窗口构建的单倍型超图。多标签训练使用 focal loss，它降低已良好分类（简单）样本的权重，把学习集中在困难的稀有标签样本上。原始正 PPMI 共现对低支持对过度加权；稳健构建要求支持数至少四、超几何富集 p ≤ 10⁻⁴、排除近核心基因、Jaccard 权重至少 0.5，每个节点保留前十个邻居。

### 锚定与突变提取

在高冗余下，直接对全部原始编码序列建索引会失去判别力。PanPath 改用 minimap2 以 `-k15 -w10` 对 22,319 条代表性 CDS（19 MB）建索引；锚定使用 `-N 30 --secondary=yes`，并把每条读段分配给匹配碱基数最多的节点。MG1655 对照使用相同引擎和参数。点突变方面，CARD 蛋白质变异模型定义 gyrA、parC 和 parE 中的耐药位点；contig 经映射、链调整和翻译，在读框检查后读取靶点位点。

### 两层证据与归属

九个背景物种完整锚定，把节点分为目标特异和分类模糊两类。群落层保留全部命中节点，输出未过滤耐药组；归属层硬分配特异节点，并以带同一性裕度调整的全局丰度后验为模糊节点打分。约束优化归属额外求解有界资源分配问题，使共享节点分配在匹配目标读段预算的同时贴近局部后验，采用带乘数二分的 KKT 闭式解。深度归一化在应用标准模型前，把节点计数二项式降采样到固定训练深度。

### 数据与评价协议

内部队列来自 BV-BRC 实验室药敏记录。清洗漏斗从 266,659 条原始记录出发。丢弃 154,075 条表型缺失记录后剩 112,584 条；丢弃 4,069 条中间或其他非二分类记录后剩 108,515 条二元记录。随后把同一株–药对的重复测量合并为 103,249 个组，再排除 155 个组内携带硬 R/S 冲突的组，剩 103,094 个耐药/敏感组，覆盖 9,413 株至少携带一个干净标签的菌株。选取耐药和敏感各至少 100 株的终点，得到 33 个抗生素标签任务、90,185 个有标签配对，覆盖 9,412 株；1 株在所选面板上没有标签，被移除。阿莫西林/克拉维酸的两种记录名称指同一药物，但保留为两个独立的预测任务（n = 4,406 和 n = 345，菌株零重叠），因此面板在 33 个标签任务上覆盖 32 种不同药物，宏均值对 33 个任务等权计算。每株由 300,000 条 1% 错误率的 150 bp 模拟 R1 读段表示；相对 5.191 Mb 的平均基因组，这对应约 8.7 倍名义深度，而非 16 倍。主结果采用 Achtman 序列分型分组交叉验证，使谱系不跨折，使用平衡类权重，以精确率–召回面积为主要标准。

### 外部队列与标签类型

外部队列是公开的利物浦大学 762 株集合，按表型选取、罕见表型过采样。纸片扩散终点在移除中间标签后直接给出 R/S，构成主要分析。琼脂稀释 MIC 按 EUCAST v15.0 断点转换为 R/S，移除中间带和与之不同的技术不确定性区域（ATU）；这是携带断点版本假设的次级分析。两类标签不合并。外部队列在任何阶段都不进入训练、特征选择或阈值设定。

### 统计分析

图与单一菌株视图共享菌株和折，构成配对设计，通过配对差异分析。内部评价为五折序列分型分组交叉验证：重采样单位是 ST 组，未知 ST 的菌株各自形成单株组，谱系不跨折。800 次重采样的配对株 bootstrap（种子 20261220）给出逐任务配对差值的百分位 95% 置信区间，这是主要推断量。队列层面区间对整个 ST 组重采样：内部 1,010 个组重采样 2,000 次，外部队列 170 个 ST 组（735 株）重采样 5,000 次（种子 20261222），组顺序确定性固定，使区间在不同进程间逐位相同；外部株级区间对 735 株重采样 5,000 次。在区间之外，我们同时报告单侧重采样比例 \((1+\#\{d^{(b)}\le0\})/(1+B)\)，它计数非正配对差值、不按双侧检验解读，最小可达值为 1/(B+1) = 1/801。原始分子是 B 次中满足 \(\#\{d^{(b)}\le0\}\) 的次数，加一校正前在 32 列上为 800 次中的 0 次、在最小列上为 800 次中的 61 次。精确率–召回面积采用阶梯式平均精度定义 \(\sum_n (R_n-R_{n-1})P_n\)，梯形插值作为核对。校准用期望校准误差和 Brier 分数，Platt 缩放仅在训练折拟合。所有随机步骤使用固定种子，重采样、聚类 bootstrap 和指标计算在 Python 中用 NumPy 与 scikit-learn 实现。

---

## 数据可用性

内部药敏记录和基因组登录号来自 BV-BRC。外部队列及其文档来自利物浦大学 DataCat [28]，MIC 转换使用 EUCAST v15.0 断点表。逐药指标、混淆矩阵、bootstrap 区间和数据清洗漏斗以 CSV/JSON 随稿提供，展示项源数据见补充信息。

## 代码可用性

PanPath 库、工作流脚本、环境配置以及审计和复现脚本以 MIT 许可发布于 https://github.com/<org>/PanPath，版本化存档位于 https://doi.org/<zenodo-doi>。仓库 README 把每个工作流映射到其复现的图表。

## 致谢

所用计算资源和软件见补充信息。

## 作者贡献

A.B. 设计研究、构建流程并完成分析。C.D. 指导工作、解释结果并与 A.B. 共同撰写手稿。所有作者批准最终版本。

## 利益竞争

作者声明不存在利益竞争。

## 伦理批准

本研究使用公开、去标识的基因组和药敏数据，无需新的伦理批准。

---

## 参考文献

[1] Li H, et al. The design and construction of reference pangenome graphs with minigraph. *Genome Biology*. 2020;21:265.
[2] Gautreau G, et al. PPanGGOLiN: depicting microbial diversity via a partitioned pangenome graph. *PLoS Computational Biology*. 2020;16:e1007732.
[3] Steinegger M, Söding J. MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets. *Nature Biotechnology*. 2017;35:1026–1028.
[4] Lin Z, et al. Evolutionary-scale prediction of atomic-level protein structure with a language model. *Science*. 2023;379:1123–1130.
[5] Li H. Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics*. 2018;34:3094–3100.
[6] Li H, et al. wgsim: simulated sequencing reads from a reference genome. GitHub repository.
[7] Alcock B F, et al. CARD 2023: expanded curation, support for machine learning, and resistome prediction. *Nucleic Acids Research*. 2023;51:D690–D699.
[8] The UniProt Consortium. UniProt: the Universal Protein Knowledgebase in 2023. *Nucleic Acids Research*. 2023;51:D523–D531.
[9] Chen L, et al. VFDB: a reference database for bacterial virulence factors. *Nucleic Acids Research*. 2005;33:D325–D328.
[10] Jia B, et al. CARD 2017: expansion and model-centric curation. *Nucleic Acids Research*. 2017;45:D566–D573.
[11] Garrison E, et al. Variation graph toolkit improves read mapping by representing genetic variation in the graph. *Nature Biotechnology*. 2018;36:875–879.
[12] Sirén J, et al. Pangenomics enables genotyping of known structural variants in 5202 diverse genomes. *Science*. 2021;374:abg8871.
[13] Eizenga J M, et al. Pangenome graphs. *Annual Review of Genomics and Human Genetics*. 2020;21:139–162.
[14] Armstrong J, et al. Progressive Cactus: aligning multiple genomes. *Nature*. 2020;582:181–186.
[15] Pedregosa F, et al. Scikit-learn: machine learning in Python. *Journal of Machine Learning Research*. 2011;12:2825–2830.
[16] Paszke A, et al. PyTorch: an imperative style, high-performance deep learning library. *NeurIPS*. 2019.
[17] Fey M, Lenssen J E. Fast graph representation learning with PyTorch Geometric. *ICLR Workshop*. 2019.
[18] Vaswani A, et al. Attention is all you need. *NeurIPS*. 2017.
[19] Lin T Y, et al. Focal loss for dense object detection. *IEEE Transactions on Pattern Analysis and Machine Intelligence*. 2020;42:318–327.
[20] Buitinck L, et al. API design for machine learning software: the scikit-learn project. *ECML PKDD Workshop*. 2013.
[21] Wattam A R, et al. PATRIC, the bacterial bioinformatics database and analysis resource. *Nucleic Acids Research*. 2014;42:D581–D591.
[22] Olson R D, et al. Introducing the Bacterial and Viral Bioinformatics Resource Center (BV-BRC). *PLoS Biology*. 2023;21:e3002180.
[23] Camacho C, et al. BLAST+: architecture and applications. *BMC Bioinformatics*. 2009;10:421.
[24] Zhang W, Liu Y, Li G, et al. Strain-level metagenomic profiling using pangenome graphs with PanTax. *Genome Research*. 2026. DOI:10.1101/gr.280858.125.
[25] Chen X, Yin X, Xu X, Zhang T. Species-resolved profiling of antibiotic resistance genes in complex metagenomes through long-read overlapping with Argo. *Nature Communications*. 2025;16:1744. DOI:10.1038/s41467-025-57088-y.
[26] Du Y, Sun F. MetaCC allows scalable and integrative analyses of both long-read and short-read metagenomic Hi-C data. *Nature Communications*. 2023;14:6231.
[27] European Committee on Antimicrobial Susceptibility Testing. Breakpoint tables for interpretation of MICs and zone diameters, version 15.0. EUCAST. 2025. https://www.eucast.org.
[28] Liverpool E. coli clinical isolate collection with paired phenotypic and genomic data. University of Liverpool Data Catalogue. DOI:10.17638/datacat.liverpool.ac.uk/3008.
[29] Page A J, Cummins C A, Hunt M, et al. Roary: rapid large-scale prokaryote pan genome analysis. *Bioinformatics*. 2015;31:3691–3693.
[30] Tonkin-Hill G, MacAlasdair N, Ruis C, et al. Producing polished prokaryotic pangenomes with the Panaroo pipeline. *Genome Biology*. 2020;21:180.
[31] Horsfield S T, Tonkin-Hill G, Croucher N J, Lees J A. Accurate and fast graph-based pangenome annotation and clustering with ggCaller. *Genome Research*. 2023;33:1622–1637.
[32] Le D Q, Nguyen T A, Nguyen S H, et al. Efficient inference of large prokaryotic pangenomes with PanTA. *Genome Biology*. 2024;25:209.
[33] Bu C, Zhang H, Zhang F, et al. PGAP2: a comprehensive toolkit for prokaryotic pan-genome analysis based on fine-grained feature networks. *Nature Communications*. 2025;16:9865.
[34] Jang Y J, Qin Q Q, Huang S Y, et al. Accurate prediction of protein function using statistics-informed graph networks (PhiGnet). *Nature Communications*. 2024;15:6601.
[35] Lai B, Xu J. Accurate protein function prediction via graph attention networks with predicted structure information (GAT-GO). *Briefings in Bioinformatics*. 2022;23:bbab502.
[36] Zhang G, Wang H, et al. Highly accurate classification and discovery of microbial protein-coding gene functions using FunGeneTyper. *Briefings in Bioinformatics*. 2024;25:bbae319.
[37] Li Y, Xu Z, Han W, et al. HMD-ARG: hierarchical multi-task deep learning for annotating antibiotic resistance genes. *Microbiome*. 2021;9:40.
[38] Arango-Argoty G, Garner E, Pruden A, et al. DeepARG: a deep learning approach for predicting antibiotic resistance genes from metagenomic data. *Microbiome*. 2018;6:23.
[39] Davies T J, Swann J, Sheppard A E, et al. Discordance between different bioinformatic methods for identifying resistance genes from short-read genomic data, with a focus on Escherichia coli. *Microbial Genomics*. 2023;9:mgen001151.
[40] Clausen P T L C, Aarestrup F M, Lund O. Rapid and precise alignment of raw reads against redundant databases with KMA. BMC Bioinformatics. 2018;19:307.
[41] Antimicrobial Resistance Collaborators (Murray C J L, Ikuta K S, Sharara F, et al.). Global burden of bacterial antimicrobial resistance in 2019: a systematic analysis. *The Lancet*. 2022;399(10325):629–655. DOI:10.1016/S0140-6736(21)02724-0.
[42] Liao W W, Asri M, et al. A draft human pangenome reference. *Nature*. 2023;617(7960):312–324. DOI:10.1038/s41586-023-05896-x.
[43] Moradigaravand D, et al. Prediction of antibiotic resistance in Escherichia coli from large-scale pan-genome data. *PLoS Computational Biology*. 2018;14:e1006258.
[44] Do V H, et al. PanKA: leveraging population pangenome to predict antibiotic resistance. *iScience*. 2024;27:110623.
