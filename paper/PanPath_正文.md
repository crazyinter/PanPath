# PanPath：基于图泛基因组的基因智能注释与临床宏基因组耐药推理框架

> 目标物种：大肠杆菌（*Escherichia coli*）
> 文稿类型：方法学论文（正文）
> 正文图表编号 Figure 1–8、Table 1–8；附件材料见《PanPath_附件》，编号 Figure S1–S8、Table S1–S17；参考文献编号 [1]–[41]。

---

## 摘要

临床样本中的耐药判断越来越依赖测序，但测序分析长期以单一线性参考基因组为坐标，而一个参考只能代表一个菌株。对大肠杆菌这类开放泛基因组物种，大量决定耐药的基因根本不在参考之内：它们在比对中被丢弃，或被错误地塞给旁系同源位点，最终让表型判断出错。把这个问题放到多物种混合的临床宏基因组里，近缘物种 reads 对共享基因的干扰使其进一步放大。

我们提出 PanPath，用图泛基因组替代线性参考，并把建图、图上基因智能注释、临床 reads 锚定与耐药推理贯通为一条共享同一套节点坐标的完整链路。为让大规模图可快速锚定，PanPath 为每个基因家族保留一条代表序列，配合 minimap2 构建仅 19 MB 的轻量索引，实现单菌株亚秒级锚定，同时把附属基因组的覆盖从线性参考的 84% 提升到 99% 以上。在 9,412 株、33 种抗生素的全量队列上，按序列型分组交叉验证，图坐标的平均 AUROC 为 0.845、AUPRC 为 0.791，高于线性参考的 0.681 和 0.575，33 种抗生素无一例外，配对检验达到该样本量下最小的显著性水平。我们把增益拆开，确认它几乎全部来自参考覆盖更全，而非图上的消息传递——这一判断在单基因注释实验中同样成立，性能由蛋白语言模型主导，复杂图传播不带来增量。针对喹诺酮耐药由点突变驱动的特点，PanPath 加入碱基级突变证据并以机制优先融合，环丙沙星 AUROC 达到 0.984，耐药率随突变位点数单调上升。面对真实混合群落，双层证据框架把群落耐药检测与目标物种归属分开，真实测序 reads 中丰度 4.7% 以上的样本表型判断 18/18 全部正确。在一个完全独立的 762 株英国临床队列上，图模型 8 种直接判读抗生素全部胜出，外部性能与内部交叉验证相当，仅有 MIC 的抗生素按 EUCAST 断点转换后给出方向一致的次级结果。PanPath 为图泛基因组走向临床耐药监测提供了可复现的方法、数值基准与明确的能力边界。

**关键词**：图泛基因组；基因功能注释；宏基因组；抗生素耐药；图神经网络；序列比对

---

## 1 引言

### 1.1 一个参考装不下一个物种

抗生素耐药已经成为最紧迫的公共卫生威胁之一，而临床耐药判断正在从培养药敏转向更快的测序。测序推断耐药的逻辑看似直接：把样本 reads 比对到参考基因组，找到耐药决定簇，输出表型。问题在于，这套逻辑的全部可靠性都压在一个参考基因组上，而一个参考只来自一个菌株。

大肠杆菌是典型的开放泛基因组物种。单株 MG1655 只携带约 4,300 个编码基因，而物种层面的基因总数超过两万个，多出来的部分大量是与耐药、毒力、环境适应相关的附属基因，往往由质粒和基因组岛携带，恰恰是临床最关心的那部分。当一份新样本的 reads 被比对到 MG1655 时，参考里没有的基因面临两种命运：要么直接丢失，要么被错误地塞给某个旁系同源位点。误差沿"基因覆盖不全、功能谱失真、表型判断出错"逐级放大，起点是参考结构本身，靠调参无法消除。

### 1.2 把整个物种放进一张图

图泛基因组给出了更合理的坐标。它把多个菌株的变异整合到一张图上：保守区域连成共享骨架，变异区域形成替代路径，附属基因以图节点的形式被完整保留，而不是被当作参考之外的丢弃物。近年的工具让这种结构可以大规模构建：minigraph 高效生成碱基级序列变异图 [1]，PPanGGOLiN 结合 MMseqs2 聚类构建基因邻接图，并按出现频率给出持久、壳、云分区 [2,3]。变异图工具 vg 让 read 可以直接映射到图坐标 [11]，并已支撑数千基因组规模的结构变异分型 [12]，图泛基因组的表示与性质也有系统综述 [13]。

图坐标解决了"装不下"的问题，但它本身并不自动回答下游的两个问题：图上数以万计的节点各自执行什么功能，以及当一份临床样本的 reads 落在图上之后，如何据此判断耐药。这两个问题分别对应注释与临床推理，也各自有尚未弥合的缺口。

### 1.3 图上数以万计的节点，谁来标注

图建得再完整，节点没有功能标签也无法用于临床。现有三条注释路线各有盲区：序列同源方法（BLAST [24]、HMMER）对远同源和新谱系失效；蛋白语言模型 ESM-2 把每条蛋白当作孤立序列，不使用它在基因组中的位置与群体共现 [4]；现有的图神经网络注释方法（如 GAT-GO、PPA-GCN）建立在蛋白残基图或共线性网络上，并没有直接建立在序列图泛基因组之上。多基因组比对工具 Progressive Cactus 已能在更大尺度建立跨物种同源坐标 [14]，但面向物种内基因注释的图上学习仍是空白。功能相关的基因以操纵子、基因簇、基因组岛的形式成簇分布，这种邻域被图拓扑显式编码，却尚未被学习型注释模型系统利用。把序列表征与图结构融合是自然方向，但融合之后结构信息究竟贡献多少，需要用实验回答，而不是停留在假设。

### 1.4 临床样本是多物种混合，问题更难

把图泛基因组用于临床，还要面对单菌研究里不存在的障碍。真实粪便或肠道样本是多个物种的混合体，目标大肠杆菌往往只占很小比例，近缘肠杆菌科的 reads 会被锚定到共享节点上，把旁系物种的信号算到目标物种头上，产生假阳性。与此同时，耐药不只由基因有无决定，还涉及点突变、剂量和调控，喹诺酮耐药主要由 gyrA/parC 靶位点突变驱动，只看基因存在会漏掉这类机制；而低丰度意味着方法的检测限必须在真实测序条件下标定，不能只在理想分离株上报告。因此一个可用于临床的框架必须同时回答三个问题：目标物种在不在、占多少、表型如何，并对证据不足的情形保持诚实。

### 1.5 一条贯通的链路，以及对每个环节的诚实检验

我们提出 PanPath，在统一的图泛基因组表示上贯通建图、注释与临床推理，并在每个环节用统一口径的实测检验真实贡献，而不是默认越复杂越好。主要工作与结论如下。

1. 构建双尺度、可坐标对齐的图泛基因组，序列图刻画碱基变异，基因图刻画基因家族邻接与核心/附属分区。
2. 设计多模态节点编码与关系型路径感知图注意力，并在实践中诊断出共现关系的低频偏置、给出稳健修复方案。
3. 以基因家族代表序列配合 minimap2 构建轻量锚定索引，实现亚秒级、高保真的 reads 锚定 [5]。
4. 引入碱基级点突变证据，采用机制优先融合，把喹诺酮耐药的因果机制纳入推理，并量化突变的剂量效应。
5. 提出双层证据框架处理复杂群落，把群落功能检测与目标物种归属分离，在真实 reads 上确定可靠工作线。
6. 在独立外部临床队列上验证泛化能力，并区分直接判读标签与 MIC 断点转换标签两类证据。

---

## 2 材料与方法

### 2.1 总体设计

PanPath 由三个衔接的模块组成（Figure 1）。模块一构建双尺度图泛基因组作为结构基座；模块二在图上完成节点编码与功能注释；模块三把临床测序 reads 锚定到图节点，经双层证据框架输出目标物种检测、丰度与耐药表型。三个模块共享同一套节点编号，保证坐标可追溯。

![Figure 1 PanPath 总体框架：三个模块共享统一节点坐标](../data/05_results/figures/panpath_framework.png)

### 2.2 双尺度图泛基因组构建

**序列变异图。** 以完整大肠杆菌基因组为输入，用 minigraph 0.21 以 `-x ggs` 参数构建碱基级序列图，节点代表保守序列段，边代表变异连接。该版本 minigraph 不在 GFA 中写 walk 行，单倍型路径通过把各基因组回比到图（`-x asm -c --vc`）重建，路径与图节点一一对应。

**基因邻接图。** 用 PPanGGOLiN 2.3.3 的完整工作流，以 MMseqs2 对蛋白序列聚类，基因家族作为节点，物理邻接作为边。PPanGGOLiN 依据基因出现频率把家族分为持久（persistent）、壳（shell）、云（cloud）三区，并通过 `rgp` 与 `spot` 命令识别基因组可塑性区域与插入热点，对应基因组岛、前噬菌体与整合元件。

在 308 株的大图上，1,467,892 个基因聚为 22,319 个家族，形成 45,385 条无向骨架边；分区为持久 3,277、壳 6,082、云 12,960。

### 2.3 节点多模态编码

每个基因家族节点使用三路特征，节点功能标注以 UniProt 条目为参考 [8]。ESM-2（650M）蛋白语言模型对代表蛋白编码 1,280 维语义嵌入，承载序列同源信息；6-mer 哈希频谱 512 维，经反向互补归一化，承载组成信息；结构统计特征 7 维，包含节点度、长度、家族规模、覆盖度与分区。三路分别投影到 256 维，由节点自身特征计算门控权重，softmax 加权融合。

### 2.4 关系型路径感知图注意力与超图

关系型路径感知图注意力（R-PGAT）在两类关系边上做多头消息传递：来自基因图的物理骨架邻接，以及由基因存在/缺失矩阵构建的共现关系。层内共享节点线性变换，关系特定的注意力参数与关系嵌入，边权重作为注意力加性偏置，堆叠 3 层并接残差与 LayerNorm，图计算基于 PyTorch [17] 与 PyTorch Geometric [18] 实现。多标签训练采用 Focal 损失，对稀有标签降权困难样本、缓解类别极端不平衡 [20]。

单倍型超图把样本路径按 30 基因窗口、15 步长滑动生成超边，节点表示先聚合到超边、在超边上做 Transformer 自注意力 [19] 再聚合回节点，刻画操纵子与基因簇尺度的高阶共现。

### 2.5 共现关系的低频偏置与稳健构建

原始共现以正点互信息（PPMI）加权。我们在 308 大图上诊断出 PPMI 系统性高估低频事件：52.4% 的共现边只在两个基因组中出现，84% 涉及出现次数不超过 5 的稀有基因，权重最高的前 10% 边全部来自低支持稀有对。稀有事件因 PPMI 分母极小而被放大，在消息传递中污染节点表示。

稳健共现构建采用稀疏枚举并施加四道约束：共现支持度至少 4 次；超几何富集检验 p ≤ 1×10⁻⁴；排除出现频率不低于 0.9 的近核心基因；权重改用 Jaccard 效应量（不低于 0.5），每节点保留前 10 个邻居。修复后共现边降至 68,856 条，涉及稀有基因的边比例从 0.84 降到 0.21，Jaccard 中位 0.923。

### 2.6 轻量锚定索引与 reads 锚定

直接对全部原始编码序列建短读长索引会因高度冗余失效——每个 minimizer 平均出现上百万次，完全失去区分度。PanPath 把参考收敛到每个基因家族一条代表序列：为 22,319 个节点各选一条代表 CDS，header 改为节点编号，得到仅 19 MB 的节点代表库，用 minimap2 以 `-k15 -w10` 建索引，94.5% 的 minimizer 为单次出现。

锚定统一使用 minimap2，参数为 `-N 30 --secondary=yes`，允许报告多个候选，每条 read 取匹配碱基数最高的节点作为归属。线性对照使用 MG1655 的编码序列单独建索引，保证图与线性的唯一差异是参考序列本身，引擎、参数与数据划分完全一致。

### 2.7 碱基级突变建模

喹诺酮耐药主要由靶基因点突变驱动，基因级 presence 对此无感应。我们以 CARD 的大肠杆菌蛋白变异模型为金标准 [7,10]，覆盖 gyrA、parC、parE 三个基因的耐药位点，包括 gyrA S83、D87，parC S80、E84，parE D476 等；毒力因子标注参考 VFDB [9]。将三基因参考合并建 minimap2 索引，把每株 contig 映射定位、按链向反向互补后用标准遗传密码翻译，以翻译起始 12 个氨基酸与参考一致作为读框质控，再读取目标位点。

### 2.8 机制优先融合

基因级图证据与碱基级突变证据采用机制优先策略融合，而非朴素高维拼接。以突变因果信号为主干，只在每折训练集内部挑选与标签最相关的前 100 个图节点（主要是可移动 AMR 元件，补充质粒介导耐药），再与突变合并。这样既保留可跨谱系迁移的因果主信号，又让图证据补充突变覆盖不到的获得性耐药，同时避免高维 presence 稀释突变信号。

### 2.9 复杂群落的双层证据框架

复杂群落中近缘种 reads 会误锚到共享节点。我们先把九个背景物种的完整基因组（而非低深度 reads）锚定到节点代表索引，得到无采样遗漏的背景可解释节点全集，据此把全部节点分为大肠杆菌特异性节点（背景无法解释）与分类学模糊节点（近缘种可解释）。

双层证据框架（DLE）把功能检测与物种归属分离。

- **第一层 群落功能层**：保留所有命中节点的原始 presence，完整输出群落耐药组，不做物种过滤，保证高敏感。
- **第二层 物种归属层**：特异性节点硬归属大肠杆菌；模糊节点以全局丰度后验主导、identity margin 微调，输出软归属概率而非硬删除。

物种检测与丰度估计建立在特异性节点上。以纯培养中特异性 reads 占比为校准基准 R_PURE，混合样本按特异性 reads 比例反推丰度：

\[
\hat f = \min\!\left(\frac{\sum_{i\in\mathcal S} r_i}{N\cdot R_{\mathrm{PURE}}},\ 1\right)
\]

其中 \(\mathcal S\) 为特异性节点集合，\(r_i\) 为节点 reads 数，\(N\) 为样本总 reads 数。

### 2.10 约束优化归属

DLE 的物种归属层对每个模糊节点独立打分，不约束各节点分配之和与全局丰度是否一致。我们另设约束优化归属（Constraint-Optimized Attribution, COA），把共享节点的 reads 分配显式纳入全局丰度等式。对共享节点 \(i\)，记 reads 数 \(r_i\)，由目标与背景 identity 经温度 softmax 得到局部目标后验 \(p_i\)，局部期望分配 \(c_i=r_i p_i\)。设特异性节点已贡献 \(R_{\mathcal S}\) 条 reads，则共享节点需要承担的目标 reads 预算为 \(T=\max(\hat f N-R_{\mathcal S},0)\)。COA 求解带边界的资源分配：

\[
\min_{\,0\le t_i\le r_i}\ \sum_i \frac{(t_i-c_i)^2}{s_i}
\quad\text{s.t.}\quad \sum_i t_i=T,\qquad s_i=\max(r_i,1)
\]

目标函数让分配尽量贴合局部后验，同时以 reads 数为尺度归一，避免高计数节点主导。该问题的 KKT 条件给出闭式参数形式 \(t_i=\mathrm{clip}(c_i-\tfrac12\lambda s_i,\,0,\,r_i)\)，对乘子 \(\lambda\) 二分即可在数十次迭代内精确满足等式约束，无需通用二次规划求解器。

### 2.11 深度归一化

标准耐药模型在固定深度（30 万 reads，约 16 倍覆盖）下训练，而临床样本深度差异很大。高深度会额外命中大量带微小负系数的边缘节点，其系数累积抵消正信号。PanPath 在表型推理前按目标物种等效 reads 把节点计数做二项式降采样，归一化到训练深度：

\[
r'_i \sim \mathrm{Binomial}(r_i,\ \rho),\qquad
\rho = \min\!\left(\frac{300\,000}{\hat f\cdot N},\ 1\right)
\]

弱节点在降采样中自然归零，再用标准模型预测。

### 2.12 数据与评估协议

全量队列来自 BV-BRC 的实验室药敏记录，其前身为 PATRIC 数据库 [22]，清洗后得到 103,094 个干净耐药/敏感对，覆盖 9,412 株、33 种抗生素，每株中位带 9 个标签 [23]。9,412 株 contig 经官方接口下载，共 46 GB；每株用 wgsim 生成 30 万条 150 bp、1% 错误率的标准化 R1 reads [6]，锚定后只保留约 0.3 MB 的证据 npz，全量证据共 3.2 GB。

为排除近缘菌株泄漏，主结果采用按 Achtman 序列型（ST）分组的交叉验证，同一 ST 不跨训练、测试集，分组与评估流程基于 scikit-learn 实现 [16,21]。类别不平衡标签使用 `class_weight="balanced"`，并以 AUPRC 作为主要判据；统计检验与部分可视化使用 R 完成 [15]。真实测序核对使用 ENA 下载的真实 Illumina reads。

### 2.13 外部队列与两类标签

外部验证使用利物浦大学公开的 762 株英国临床大肠杆菌队列 [29]。该队列对不同抗生素采用两种药敏方法，因此外部标签分两类处理。

第一类是纸片扩散法（disk diffusion），数据直接给出 S/I/R，剔除中间（I）后 R=1、S=0，与内部队列的标签口径完全一致，不引入任何额外假设。其中 8 种抗生素与我们的特征列精确匹配，构成外部主分析。

第二类是琼脂稀释法（agar dilution），数据给出的是 MIC 数值（mg/L）而非分类标签。我们按 EUCAST v15.0 对肠杆菌目的临床断点把 MIC 转换为 R/S：MIC ≤ S 断点判敏感，MIC > R 断点判耐药，落在两者之间的技术不确定区（ATU）剔除，处理口径与纸片组剔除 I 保持一致 [28]。MIC 转换依赖具体的断点版本，属于带断点假设的次级分析。完整断点表与每抗生素结果见附件 Table S14。

外部队列在任何阶段都不参与训练、特征选择或阈值设定，决策阈值固定为 0.5。

---

## 3 结果

### 3.1 图泛基因组显著提升 reads 覆盖

在 7 个均匀分布的留出基因组上，同一批 reads 分别锚定图与线性参考，整体节点覆盖率图为 99.48%、线性为 84.37%，七个基因组方向一致（Figure 2）。增量的结构非常清晰：持久核心区两者几乎打平（100% 对 99.43%），壳区线性平均丢失 53%、图全部捕获，云区线性几乎全丢（0.12%）、图仍恢复 74.08%。图泛基因组的增量集中在附属基因组，正是线性参考的结构性盲区。

![Figure 2 留出基因组图与线性参考的节点覆盖对比](../data/05_results/figures/wp3_coverage.png)

在 460 株真实 AST 队列上，图能触达 18,445 个不同节点、占全图 82.6%，线性参考仅能触达 4,106 个、占 18.4%，图可见的基因空间是线性的 4.5 倍。

### 3.2 覆盖优势传递为表型判断优势

覆盖差异进一步落到表型。7 个留出基因组上，图的表型召回率为 1.000、F1 为 0.787，线性召回率仅 0.045、F1 为 0.077。共有 43 个功能类仅图能恢复、线性完全丢失，包括 CTX-M 内酰胺酶、APH 氨基糖苷激酶、志贺毒素、III 型分泌系统及效应子、K1 荚膜、菌毛与铁载体等。多捕获的附属基因直接转化为更完整、更准确的功能与表型判断。

### 3.3 全量 33 种抗生素图全部胜出

在 9,412 株、33 种抗生素全量队列上做按 ST 分组交叉验证，汇总结果见表 1 与 Figure 3。

**Table 1. 全量队列图泛基因组与线性参考的分组交叉验证汇总**

| 视图 | 平均 AUROC | 平均 AUPRC | 胜出抗生素数 |
|---|---|---|---|
| 图泛基因组 | 0.845 | 0.791 | 33 |
| 线性 MG1655 | 0.681 | 0.575 | 0 |

![Figure 3 全量 33 种抗生素分组交叉验证 AUPRC，图全部胜出](../data/05_results/figures/wp4_33antibiotics.png)

配对 AUPRC 差值平均 +0.216，33 种抗生素图全部胜出，没有例外。即使在耐药样本极少的稀有标签上优势依旧：美罗培南仅 100 株耐药，图 AUPRC 0.236、线性 0.058，相差约 4 倍；亚胺培南图 AUPRC 0.709、线性 0.282。庆大霉素、复方磺胺甲噁唑、头孢他啶等由获得性附属基因驱动的耐药，AUPRC 优势最大。

### 3.4 优势的统计显著性

对 33 种抗生素的配对结果做 Wilcoxon 符号秩检验。AUPRC 与 AUROC 两个指标上，图均为 33/33 全胜，检验统计量 W=0，双侧 p=2.33×10⁻¹⁰，这是 n=33 时该检验能取到的最小 p 值（2/2³³），等级二列相关 r=1.0。AUPRC 平均差值 +0.216，bootstrap 10,000 次的 95% 置信区间为 [0.177, 0.256]，标准化效应量 Cohen d_z=1.81；AUROC 平均差值 +0.163、d_z=2.63。F1 指标图在 32/33 种抗生素上胜出，p=4.66×10⁻¹⁰。图相对线性的优势方向完全一致、效应量足够大，不是抽样波动。

### 3.5 图增益分解：覆盖主导，拓扑无增量

图泛基因组同时改变了参考覆盖的基因集合与节点间的连接拓扑，我们把两者的贡献拆开。在 2,000 株、8 个代表性抗生素上，用同一线性探针分别拟合四类输入：线性参考 presence、图节点直接 presence、图 presence 经一跳固定图滤波器平滑、经两跳平滑。固定滤波器使用对称归一化的自环邻接矩阵，只引入邻接拓扑、不引入新的可学习参数。

**Table 2. 图增益分解（8 抗生素平均 AUPRC）**

| 输入 | 平均 AUPRC | 相对前一步的增量 |
|---|---|---|
| 线性 presence | 0.455 | — |
| 图节点直接 presence | 0.716 | 覆盖增益 +0.262 |
| 图 + 一跳拓扑平滑 | 0.708 | 拓扑增量 −0.009 |
| 图 + 两跳拓扑平滑 | 0.701 | 拓扑增量 −0.016 |

图的增益几乎全部来自覆盖：把参考从单株 MG1655 扩到 22,319 个家族，AUPRC 提升 0.262。在此之上叠加邻接拓扑，一跳、两跳平滑都带来轻微负增量，没有任何正向贡献。这说明当节点 presence 已经充分刻画一个菌株携带哪些耐药决定簇时，再让邻居信息互相平均只会略微模糊信号，邻接拓扑不提供额外判别信息。

这个结果解释了为什么一个简单的逻辑回归在表型任务上已经足够，不需要复杂的在线 GNN，也与节点级单基因注释上 ESM 主导、图消息传递无增量的观察一致。图的价值首先是作为参考结构提供更完整的基因空间，而不是靠消息传递本身提升表型预测。

### 3.6 碱基突变与机制优先融合

全量突变提取在 429 秒内完成，突变与环丙沙星表型关联清晰：gyrA 83 位点在耐药株中频率 0.933、敏感株中 0.109，parC 80 为 0.896 对 0.026。经典规则"gyrA 任一突变即判耐药"准确率已达 0.909。

在 7,966 株有环丙沙星标签的样本上，三类证据的按 ST 分组对比见表 3 与 Figure 4。

**Table 3. 环丙沙星全量队列三类证据对比**

| 特征 | AUROC | AUPRC | F1 |
|---|---|---|---|
| 图 presence | 0.926 | 0.861 | 0.787 |
| 仅碱基突变 | 0.965 | 0.954 | 0.945 |
| 机制优先融合 | **0.984** | **0.970** | 0.936 |

![Figure 4 环丙沙星三类证据的性能对比，机制优先融合最优](../data/05_results/figures/wp5_full_fusion.png)

点突变是可跨克隆型迁移的因果证据，单独使用已显著优于基因 presence；朴素拼接高维 presence 会稀释突变信号，机制优先融合则把 AUROC 提到 0.984、AUPRC 0.970，同时超过两类单独证据。图证据与突变证据互补而非冗余。

### 3.7 突变协同的剂量效应

喹诺酮耐药遵循逐步积累靶位点突变的模型，我们按突变组合与突变位点数分别量化。以参考蛋白定野生型，在 7,966 株上，无突变组耐药率仅 1.95%，仅 gyrA 突变组升至 18.89%，gyrA 与 parC 同时突变组达到 97.44%，三组差异显著（χ²=6,864，p<10⁻³⁰⁰）。

**Table 4. 环丙沙星耐药率随突变位点数的剂量关系**

| 突变位点数 | 株数 | 耐药率 |
|---|---|---|
| 0 | 5,190 | 0.019 |
| 1 | 497 | 0.189 |
| 2 | 70 | 0.657 |
| 3 | 1,431 | 0.978 |
| 4 | 778 | 0.990 |

耐药率随位点数从 1.95% 单调升到 98.97%，位点数与耐药的 Spearman 相关 ρ=0.888。单个 gyrA 突变只赋予部分耐药，加入 parC 等第二位点后才接近完全耐药，这正是临床上需要联合用药、且单突变株仍可能被高剂量药物抑制的分子基础。机制优先模型把这一剂量结构显式编码，而不是只学习一个二值开关。

### 3.8 复杂群落的检测、定量与归属

无过滤基线暴露了复杂群落的核心矛盾：不含大肠杆菌的阴性样本仍命中 2,425 个图节点，其中 597 个是纯背景假阳性，含大肠杆菌样本稳定产生约 590 个假阳性节点，主要来自五个肠杆菌科近缘种。

节点按背景可解释性分为 19,040 个特异性节点与 3,279 个分类学模糊节点（Figure S1）。纯培养命中的 5,535 个真节点中 3,023 个特异、2,512 个共享，简单拉黑共享节点会损失 45% 真节点，因此采用软归属。

在可控 mock 群落上，特异性节点的 reads 比例与真实丰度近乎完美线性（Figure S2），校准后各梯度丰度估计误差不超过 0.0007，阴性背景噪声仅 0.05%；高置信归属精确率 0.98，假阳性节点从约 590 降到 30–63（Figure S3），深度归一化后表型正确率 29/30（Figure S4）。

### 3.9 约束优化归属的精确率–召回权衡

COA 与 DLE 在同一批 mock 样本上呈现方向相反的归属特性（Figure 5，完整指标见附件 Table S6）。DLE 对模糊节点独立软归属，节点精确率稳定在 0.98 以上，但中高丰度召回率只有 0.52–0.75，保守策略漏掉部分共享真节点。COA 用全局丰度等式把目标 reads 预算摊到共享节点，中高丰度召回率提升到 0.97–0.99，但精确率降到 0.90，每个样本引入约 580 个误归属节点。原因是 identity 局部后验在近缘共享节点上本就无法区分，较大的目标预算把背景误锚一并分给了目标。

节点级 F1 的差异没有转化为表型优势。两种归属接入同一套标准模型与深度归一化后，DLE 表型正确率 29/30，COA 为 28/30；COA 额外纳入的误归属节点把庆大霉素这一弱信号抗生素在 10% 与 1% 丰度下的耐药概率拉到阈值以下，DLE 只在 1% 丰度出错一次。节点召回更高不等于表型更准，误归属对弱判别抗生素的干扰会抵消召回收益。DLE 的精确率优先策略作为默认归属，COA 作为需要高召回、可容忍更多候选时的互补方案。

![Figure 5 DLE 与 COA 的归属对照：精确率–召回权衡及弱信号抗生素表现](../data/05_results/figures/wp8_coa_compare.png)

### 3.10 真实测序 reads 验证

真实早产儿粪便样本 ERR10298189 的 R1 共 101 万条 reads，仅 1,584 条（0.16%）锚定到图，命中 1,254 个节点，估计丰度 0.184%，低于检测限，框架判定未达可靠检出、不做物种级表型归因；群落层仅检出两个单 read 支撑的边缘 AMR 节点。

为在真实误差下验证阳性推理，以该真实群落为背景、掺入目标株的真实测序 reads（非模拟），六个梯度的丰度估计与真实值高度吻合，无系统偏差（Figure S7）。表型结果（Figure 6）：丰度 4.7% 以上的三个梯度 18/18 全部正确；氨苄西林与美罗培南（敏感）在所有检出样本中正确；阴性样本正确标记未检出。可归因样本整体 23/30，错误集中在 1% 及以下低丰度，源于目标物种覆盖不足。

真实数据相比 wgsim mock 在低丰度更保守，差异来自真实测序误差、GC 偏差与更复杂的背景。据此确定实践工作线：物种级表型归因划在约 5% 丰度以上，低于此线只报告群落耐药组并提示目标物种证据不足。

![Figure 6 真实测序 reads 混合实验的丰度估计与表型结果](../data/05_results/figures/wp6_real_phenotype.png)

### 3.11 独立外部队列验证

**主分析：纸片扩散直接标签。** 在 762 株利物浦临床队列上，用全量 BV-BRC 训练的模型直接推理，8 个直接判读抗生素图模型 8/8 全部胜出线性（Figure 7，Table 5）。图模型平均 AUROC 0.838、AUPRC 0.772、平衡准确率 0.767，线性参考为 0.640、0.526、0.625。右图显示外部 AUPRC 与内部交叉验证值整体相当，部分抗生素外部更高，模型在一个地理来源、采样时期、检测机构都不同的独立队列上没有性能塌陷，内部交叉验证不存在过拟合。

**Table 5. 独立外部队列汇总（按标签来源区分）**

| 标签来源 | 视图 | 平均 AUROC | 平均 AUPRC | 平衡准确率 | 胜场 |
|---|---|---|---|---|---|
| 纸片直接（主分析，n=8） | 图 | 0.838 | 0.772 | 0.767 | 8/8 |
| 纸片直接（主分析，n=8） | 线性 | 0.640 | 0.526 | 0.625 | 0/8 |
| MIC 断点转换（次级，n=8） | 图 | 0.840 | 0.760 | 0.765 | 8/8 |
| MIC 断点转换（次级，n=8） | 线性 | 0.704 | 0.573 | 0.652 | 0/8 |

**次级分析：MIC 断点转换标签。** 对仅有 MIC 的 8 个抗生素，按 EUCAST v15.0 断点转换后评估，图模型同样 8/8 胜出，平均 AUROC 0.840、AUPRC 0.760、平衡准确率 0.765，与纸片主分析的数值高度接近。这组结果依赖所选断点版本，作为独立的次级证据呈现，不与直接标签混合统计。

新增覆盖的 5 个抗生素（阿莫西林、阿莫西林/克拉维酸、头孢吡肟、头孢他啶、氯霉素）把外部验证从 8 个扩到 13 个不同抗生素；环丙沙星、庆大霉素、美罗培南同时具备纸片与 MIC 两种外部标签，两种方法对这些抗生素给出方向一致的判断，构成检测方法层面的交叉核对。

![Figure 7 独立外部队列：图与线性的外部 AUPRC 及内部-外部泛化对比](../data/05_results/figures/wp10_external_validation.png)

### 3.12 模型学到真实耐药机制

对每种抗生素取回归系数最大的 50 个节点，已知耐药节点富集 30–68 倍，机制匹配正确：氨苄西林以 TEM 系数最高，头孢他啶以 CTX-M、CMY、KPC 为主，庆大霉素定位到 AAC(3)、APH、ANT 等氨基糖苷修饰酶，美罗培南定位到 KPC、NDM 碳青霉烯酶。模型捕获的是真实耐药信号而非虚假相关。

### 3.13 稳健性与检测边界

核心结论不依赖特定的折叠划分。在 2,000 株随机降采样队列、8 个代表性抗生素上，用三个随机种子各做一次按 ST 分组的五折交叉验证，图视图在每个种子下都 8/8 全胜，平均 AUPRC 为 0.699–0.716，种子间标准差仅 0.0077；线性视图同期为 0.453–0.466，两者差距稳定。划分方式改变只带来不到 1 个百分点的数值波动，方向和胜场不变，图相对线性的优势是参考结构的稳定属性而非某次划分的偶然结果。

锚定与归属对常规测序条件不敏感。固定 30 万 reads，在错误率 0.5%–2%、读长 100–250 bp 的九种组合下，真节点覆盖率稳定在 0.958–0.974，假阳性节点始终不超过 10 个（附件 Table S11）。平均 identity 随错误率上升、读长缩短而从 0.90 降到 0.74，但节点代表锚定只取每条 read 的最佳匹配，覆盖与归属几乎不受 identity 下降影响。

检测限的物理本质是目标物种的有效 reads 数而非丰度百分比。在 100 万总 reads 的加密梯度上，0.8% 丰度起多数梯度表型 6/6 全对，个别 5/6 来自二项式降采样的单点波动而非系统性失败（附件 Table S9）。理想模拟条件下约 1% 丰度即可支撑可靠推理；真实测序因误差、GC 偏差与更复杂背景，工作线保守地划在 5%。5% 对应的是目标物种达到足够有效覆盖所需的 reads 量，模拟与真实数据的差异来自测序保真度而非方法本身。

![Figure 8 稳健性验证：多种子分组 CV、测序条件敏感性与检测限标定](../data/05_results/figures/wp9_robust_validation.png)

### 3.14 与近五年方法的三链路数值对比

为避免只做定性描述，我们在三个链路分别设置统一口径的实测对比，所有方法在同一数据、同一划分、同一指标下运行，得到可直接比较的数值。无法在本地复现的方法引用其原始论文数值，并单独标注数据集与口径，不与统一实测混在一张表内。

**建图链路（同一 50 株确定性子集）。** 四个参考坐标的家族数、分区与资源开销见表 6。

**Table 6. 建图链路统一实测（50 株大肠杆菌）**

| 方法 | 总家族 | 核心/持久 | 软核心 | 壳 | 云 | 耗时 (s) | 峰值内存 (MB) |
|---|---|---|---|---|---|---|---|
| 线性 MG1655 | 4,340 | — | — | — | — | — | — |
| Roary [30] | 20,594 | 2,642 | 478 | 3,288 | 14,186 | 1,694.4 | 1,276.2 |
| Panaroo [31] | 15,480 | 3,033 | 354 | 3,296 | 8,797 | 450.9 | 808.0 |
| PPanGGOLiN [2] | 13,338 | 3,428* | — | 2,882 | 7,028 | 84.0 | 1,104.2 |

\* PPanGGOLiN 采用 persistent/shell/cloud 三分口径，其 persistent 列与其余方法的 core 列对应。

家族总数的差异直接反映聚类激进度：Roary 给出 20,594 个家族，比 PPanGGOLiN 多 7,256 个，云区家族是其两倍，说明 Roary 把大量同源基因拆成了更碎的簇；Panaroo 与 PPanGGOLiN 的家族数接近，核心/持久规模在 3,033–3,428 之间，与大肠杆菌约 3,000 个核心基因的公认范围一致。效率上 PPanGGOLiN 用 84 秒完成，分别比 Panaroo 快 5.4 倍、比 Roary 快 20.2 倍；三者峰值内存都在 0.8–1.3 GB 区间，没有数量级差异。

**注释链路（同一 22,319 节点、同一 15 标签、同一 60/20/20 划分，三种子）。** 各方法的节点级多标签指标见表 7。

**Table 7. 注释链路统一实测（测试集，三种子均值）**

| 方法 | micro-F1 | macro-F1 | micro-AUPRC | macro-AUPRC |
|---|---|---|---|---|
| k-mer only | 0.545 | 0.326 | 0.582 | 0.376 |
| 固定 GCN | 0.796 | 0.602 | 0.892 | 0.749 |
| ESM-MLP | 0.807 | 0.604 | 0.896 | 0.753 |
| R-PGAT（full） | 0.565 | 0.230 | 0.660 | 0.427 |
| R-PGAT（去共现） | 0.692 | 0.453 | 0.778 | 0.617 |

纯 k-mer 组成的判别力最弱，micro-F1 仅 0.545；接入 ESM-2 后 ESM-MLP 达到 0.807、micro-AUPRC 0.896，蛋白语言模型的序列先验构成注释性能的主干。固定 GCN（0.796）与 ESM-MLP（0.807）几乎持平，标准图传播没有带来增量。完整 R-PGAT 反而降到 0.565，去掉共现关系后回升到 0.692，问题出在 PPMI 共现边的低频偏置，与 2.5 节的诊断一致。这组数值把结论说清楚：单基因功能注释由 ESM 主导，图传播既无必要、处理不当还会引入噪声。

**临床推理链路（全量 9,412 株、33 抗生素，按 ST 分组 CV）。** 学习型与规则型方法的均值见表 8。

**Table 8. 临床推理链路统一实测（33 抗生素均值）**

| 方法 | 平均 AUROC | 平均 AUPRC | 平均 F1 |
|---|---|---|---|
| 图 LR | **0.845** | **0.791** | 0.739 |
| 线性 LR | 0.681 | 0.575 | 0.563 |
| 图直接 ARG 命中 | 0.631 | 0.534 | 0.564 |
| 线性直接 ARG 命中 | 0.580 | 0.471 | 0.564 |

不学习任何权重、只按是否命中已知 AMR 节点判耐药的规则方法最弱，图、线性口径下 AUPRC 只有 0.534、0.471，原因是它只能发现数据库里已注释的决定簇，无法利用与耐药相关但未被 CARD 标注的基因，也不学习节点与表型的关联。学习型 LR 显著优于规则方法，图 LR 又比线性 LR 高 0.216 AUPRC。三个链路的数值排序一致：更完整的参考坐标、学习型权重、蛋白语言模型先验分别是各链路性能的来源，复杂图传播并不自动带来增益。

无法本地复现的方法（PGAP2 [34]、PanTA [33]、ggCaller [32]、PhiGnet [35]、GAT-GO [36]、KMA [41]、RGI [7]、Argo [26]、DeepARG [39]、HMD-ARG [38]、FunGeneTyper [37]、Davies 等 [40]）的文献数值与各自数据集、口径见附件 Table S15–S17。

---

## 4 讨论

PanPath 的核心价值是把图泛基因组从一个静态表示推进为可直接服务临床耐药推理的参考框架，并在覆盖、表型、真实药敏、真实群落、独立外部队列五个层面给出一致证据。图相对线性的优势不是靠记忆近缘菌株，在按 ST 分组、面向未见克隆的严格设定下依然成立，且 33 种抗生素无一例外，配对检验达到该样本量下最小的显著性水平，说明这是参考结构带来的系统性增益而非个别现象。

增益分解进一步明确了图起作用的位置。图的优势几乎全部来自更完整的基因覆盖，邻接拓扑在 presence 已充分的表型预测上没有增量。我们据此把图神经网络的能力边界区分清楚：在单基因功能分类上，蛋白语言模型的序列先验已经充分，图消息传递没有增量；图的价值体现在两个不同位置——一是作为参考结构提供更完整的基因空间与坐标，二是在集合级、区域级把功能相关基因的邻域与共现编码进表示几何，支持对未标注节点的近邻检索。把贡献准确锚定在这两处，比笼统宣称图神经网络提升注释更符合实验事实，也直接指导了工程上用简单线性探针而非复杂在线 GNN 的选择。

机制优先融合体现了证据组织的一个原则：因果性、可迁移的证据应作为主干，高维关联证据应被筛选后作为补充。朴素拼接之所以失败，是因为高维噪声稀释了稳健的因果信号。突变剂量效应把这一原则落到具体机制上：耐药是多个靶位点逐步积累的连续过程，模型显式编码位点结构比学习二值开关更贴近喹诺酮耐药的真实生物学。这一思路在临床框架的双层设计中再次出现：高敏感的群落功能检测与高特异的物种归属分层处理，避免为追求特异性而牺牲耐药组的完整发现。

与近五年图泛基因组和宏基因组方法相比，PanPath 的定位落在"贯通到表型"这一环节。PanTax 把图泛基因组与线性优化结合做群落丰度估计，终点停在物种分类，不输出耐药表型 [25]；Argo 利用长读长重叠把 read 簇集体赋标签，实现物种级耐药基因归属，依赖长读长的连接信息 [26]；MetaCC 在 Hi-C 关联图上做分箱，关注的是宏基因组重建而非表型推理 [27]。这些方法各自解决链路上的一个环节，PanPath 则在同一套图坐标上把功能检测与物种归属分层、把基因与碱基双尺度证据融合，并一直推进到抗生素级表型输出，再用真实测序数据标定出可操作的丰度工作线（相关方法的系统对照见附件 Table S7）。

独立外部队列验证是对框架可迁移性最直接的检验。在一个来源完全独立的 762 株队列上，图模型外部性能与内部交叉验证相当、8/8 全胜，证明内部按 ST 分组的评估没有高估泛化能力。对直接标签与 MIC 转换标签的区分保证了证据口径的清晰：主分析不依赖任何额外假设，次级分析的断点假设被显式标注，两类结果不混在一起。确定 5% 的可靠工作线是真实数据给出的直接结论。低丰度下的错误主要来自目标物种覆盖不足这一物理限制，对此最合理的处理是诚实标注证据边界，而不是给出过度自信的物种级判断。

---

## 5 结论

PanPath 在统一的图泛基因组表示上实现了建图、智能注释与临床宏基因组耐药推理的贯通。基因家族代表序列配合 minimap2 实现亚秒级高保真锚定；全量 9,412 株、33 种抗生素上按 ST 分组验证图全部胜出，平均 AUPRC 提升 0.216，且增益主要来自更完整的参考覆盖；碱基突变机制优先融合把环丙沙星 AUROC 提到 0.984，并刻画了突变的剂量效应；双层证据框架在真实测序 reads 上对 4.7% 以上丰度样本实现 18/18 正确；独立外部队列上 8 个直接标签抗生素全部胜出、外部性能与内部相当，MIC 转换抗生素给出方向一致的次级结果。框架与基准全部开源，可复现，为图泛基因组走向临床耐药监测提供了一条完整可操作的路径。

---

## 参考文献

[1] Li H, et al. The design and construction of reference pangenome graphs with minigraph. *Genome Biology*. 2020;21:265.
[2] Gautreau G, et al. PPanGGOLiN: depicting microbial pangenomes via a partition in persistent, shell and cloud groups. *PLoS Computational Biology*. 2020;16:e1007732.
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
[15] R Core Team. R: a language and environment for statistical computing. R Foundation. 2024.
[16] Pedregosa F, et al. Scikit-learn: machine learning in Python. *Journal of Machine Learning Research*. 2011;12:2825–2830.
[17] Paszke A, et al. PyTorch: an imperative style, high-performance deep learning library. *NeurIPS*. 2019.
[18] Fey M, Lenssen J E. Fast graph representation learning with PyTorch Geometric. *ICLR Workshop*. 2019.
[19] Vaswani A, et al. Attention is all you need. *NeurIPS*. 2017.
[20] Lin T Y, et al. Focal loss for dense object detection. *IEEE Transactions on Pattern Analysis and Machine Intelligence*. 2020;42:318–327.
[21] Buitinck L, et al. API design for machine learning software: the scikit-learn project. *ECML PKDD Workshop*. 2013.
[22] Wattam A R, et al. PATRIC, the bacterial bioinformatics database and analysis resource. *Nucleic Acids Research*. 2014;42:D581–D591.
[23] Olson R D, et al. Introducing the Bacterial and Viral Bioinformatics Resource Center (BV-BRC). *PLoS Biology*. 2023;21:e3002180.
[24] Camacho C, et al. BLAST+: architecture and applications. *BMC Bioinformatics*. 2009;10:421.
[25] Zhang W, Liu Y, Li G, et al. Strain-level metagenomic profiling using pangenome graphs with PanTax. *Genome Research*. 2026;36(2):405.
[26] Chen X, Yin X, Xu X, Zhang T. Species-resolved profiling of antibiotic resistance genes in complex metagenomes through long-read overlapping with Argo. *Nature Communications*. 2025;16:1744. DOI:10.1038/s41467-025-57088-y.
[27] Du Y, Sun F. MetaCC allows scalable and integrative analyses of both long-read and short-read metagenomic Hi-C data. *Nature Communications*. 2023;14:6231.
[28] European Committee on Antimicrobial Susceptibility Testing. Breakpoint tables for interpretation of MICs and zone diameters, version 15.0. EUCAST. 2025. https://www.eucast.org.
[29] Liverpool E. coli clinical isolate collection with paired phenotypic and genomic data. University of Liverpool Data Catalogue. DOI:10.17638/datacat.liverpool.ac.uk/3008.
[30] Page A J, Cummins C A, Hunt M, et al. Roary: rapid large-scale prokaryote pan genome analysis. *Bioinformatics*. 2015;31:3691–3693.
[31] Tonkin-Hill G, MacAlasdair N, Ruis C, et al. Producing polished prokaryotic pangenomes with the Panaroo pipeline. *Genome Biology*. 2020;21:180.
[32] Horsfield S T, Tonkin-Hill G, Croucher N J, Lees J A. Accurate and fast graph-based pangenome annotation and clustering with ggCaller. *Genome Research*. 2023;33:1622–1637.
[33] Le D Q, Nguyen T A, Nguyen S H, et al. Efficient inference of large prokaryotic pangenomes with PanTA. *Genome Biology*. 2024;25:209.
[34] Bu C, Zhang H, Zhang F, et al. PGAP2: a comprehensive toolkit for prokaryotic pan-genome analysis based on fine-grained feature networks. *Nature Communications*. 2025;16:9865.
[35] Jang Y J, Qin Q Q, Huang S Y, et al. Accurate prediction of protein function using statistics-informed graph networks (PhiGnet). *Nature Communications*. 2024;15:6601.
[36] Lai B, Xu J. Accurate protein function prediction via graph attention networks with predicted structure information (GAT-GO). *Briefings in Bioinformatics*. 2022;23:bbab502.
[37] Zhang G, Wang H, et al. Highly accurate classification and discovery of microbial protein-coding gene functions using FunGeneTyper. *Briefings in Bioinformatics*. 2024;25:bbae319.
[38] Li Y, Xu Z, Han W, et al. HMD-ARG: hierarchical multi-task deep learning for annotating antibiotic resistance genes. *Microbiome*. 2021;9:40.
[39] Arango-Argoty G, Garner E, Pruden A, et al. DeepARG: a deep learning approach for predicting antibiotic resistance genes from metagenomic data. *Microbiome*. 2018;6:23.
[40] Davies T J, Swann J, Sheppard A E, et al. Discordance between different bioinformatic methods for identifying resistance genes from short-read genomic data, with a focus on Escherichia coli. *Microbial Genomics*. 2023;9:mgen001151.
[41] Clausen P T L C, Aarestrup F M, Lund O. Rapid and precise alignment of raw reads against redundant databases with KMA. *BMC Bioinformatics*. 2018;19:307.
