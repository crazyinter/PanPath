# PanPath：基于图泛基因组的基因智能注释与临床宏基因组耐药推理框架

> 目标物种：大肠杆菌（*Escherichia coli*）
> 文稿类型：方法学论文（正文）
> 正文图表编号 Figure 1–6、Table 1–2；附件材料见《PanPath_附件》，编号 Figure S1–S7、Table S1–S7；参考文献编号 [1]–[27]。

---

## 摘要

单一线性参考基因组只能代表一个菌株，无法覆盖物种内部广泛存在的附属基因与结构变异，这一限制在临床宏基因组的耐药分析中被进一步放大。我们提出 PanPath，一个建立在图泛基因组之上的统一计算框架，把序列图与基因图构建、图上基因智能注释、临床测序 reads 锚定与耐药表型推理贯通为一条完整链路。PanPath 以每个基因家族一条代表序列构建轻量锚定索引，配合 minimap2 实现单菌株亚秒级锚定，同时保留对附属基因组的高覆盖。在 9,412 株大肠杆菌、33 种抗生素的全量队列上，按序列型分组交叉验证，图泛基因组的平均 AUROC 为 0.845、AUPRC 为 0.791，分别高于线性参考的 0.681 和 0.575，33 种抗生素图全部胜出。针对喹诺酮耐药主要由点突变驱动的特点，PanPath 引入碱基级突变证据并采用机制优先融合，环丙沙星全量 AUROC 达到 0.984、AUPRC 0.970。面向真实临床样本的复杂群落，我们设计双层证据框架，把群落耐药功能检测与目标物种归属分离，在真实测序 reads 混合实验中，目标物种丰度 4.7% 以上的样本表型判断 18/18 全部正确，对未达检测限的样本如实标记而非强行归因。PanPath 为图泛基因组走向临床耐药监测提供了可复现的方法与基准。

**关键词**：图泛基因组；基因功能注释；宏基因组；抗生素耐药；图神经网络；序列比对

---

## 1 引言

### 1.1 线性参考的结构性局限

微生物基因组学长期以单一参考基因组为坐标。对大肠杆菌这类开放泛基因组物种，单株 MG1655 只携带约 4,300 个编码基因，而物种层面的基因总数超过两万个，其中大量是与环境适应、耐药、毒力相关的附属基因。当一份新样本的 reads 被比对到单一参考时，参考中不存在的基因要么丢失，要么被错误地比对到旁系同源位点。这个问题在三个层面逐级显现：基因覆盖不全、功能谱失真、最终的表型判断出错。

### 1.2 图泛基因组带来的表示变化

图泛基因组把多个菌株的变异整合到一张图上：保守区域形成共享骨架，变异区域形成替代路径，附属基因以图节点的形式被完整保留。近年的建图工具使大规模序列图与基因图的构建趋于成熟，minigraph 能高效构建碱基级序列变异图 [1]，PPanGGOLiN 结合 MMseqs2 聚类构建基因邻接图并给出核心、壳、云分区 [2,3]。图结构把物种内部的变异从"参考之外的丢弃物"变成"图上的一等公民"，为下游分析提供了更完整的坐标。

### 1.3 现有功能注释路线的缺口

基因功能预测的三条主流路线各有盲区。序列同源方法（BLAST、HMMER）对远同源和新谱系失效；蛋白语言模型（如 ESM-2）把每条蛋白当作孤立序列，不使用它在基因组中的位置与群体共现上下文 [4]；现有的图神经网络注释方法（如 GAT-GO、PPA-GCN）建立在蛋白残基图或共线性网络上，没有直接建立在序列图泛基因组之上。功能相关的基因以操纵子、基因簇、基因组岛的形式成簇分布，这种邻域信息被图泛基因组的拓扑显式编码，却尚未被学习型注释模型系统利用。

### 1.4 临床宏基因组的额外挑战

把图泛基因组用于临床样本，还要面对单菌研究不存在的问题。真实粪便或肠道样本是多个物种的混合体，目标大肠杆菌往往只占很小比例，近缘肠杆菌科物种的 reads 会被锚定到共享节点上产生假阳性。因此一个可用于临床的框架必须同时回答三个问题：目标物种在不在、占多少、表型如何，并对证据不足的情形保持诚实。

### 1.5 本文工作

我们提出 PanPath，在统一的图泛基因组表示上贯通建图、注释与临床推理，主要工作与结论如下。

1. 构建双尺度、可坐标对齐的图泛基因组，序列图刻画碱基变异，基因图刻画基因家族邻接与核心/附属分区。
2. 设计多模态节点编码与关系型路径感知图注意力，并在实践中诊断出共现关系的低频偏置、给出稳健修复方案。
3. 以基因家族代表序列配合 minimap2 构建轻量锚定索引，实现亚秒级、高保真的 reads 锚定 [5]。
4. 引入碱基级点突变证据，采用机制优先融合，把喹诺酮耐药的因果机制纳入推理。
5. 提出双层证据框架处理复杂群落，把群落功能检测与目标物种归属分离，在真实 reads 上确定可靠工作线。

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

每个基因家族节点使用三路特征。ESM-2（650M）蛋白语言模型对代表蛋白编码 1,280 维语义嵌入，承载序列同源信息；6-mer 哈希频谱 512 维，经反向互补归一化，承载组成信息；结构统计特征 7 维，包含节点度、长度、家族规模、覆盖度与分区。三路分别投影到 256 维，由节点自身特征计算门控权重，softmax 加权融合。

### 2.4 关系型路径感知图注意力与超图

关系型路径感知图注意力（R-PGAT）在两类关系边上做多头消息传递：来自基因图的物理骨架邻接，以及由基因存在/缺失矩阵构建的共现关系。层内共享节点线性变换，关系特定的注意力参数与关系嵌入，边权重作为注意力加性偏置，堆叠 3 层并接残差与 LayerNorm。

单倍型超图把样本路径按 30 基因窗口、15 步长滑动生成超边，节点表示先聚合到超边、在超边上做 Transformer 自注意力再聚合回节点，刻画操纵子与基因簇尺度的高阶共现。

### 2.5 共现关系的低频偏置与稳健构建

原始共现以正点互信息（PPMI）加权。我们在 308 大图上诊断出 PPMI 系统性高估低频事件：52.4% 的共现边只在两个基因组中出现，84% 涉及出现次数不超过 5 的稀有基因，权重最高的前 10% 边全部来自低支持稀有对。稀有事件因 PPMI 分母极小而被放大，在消息传递中污染节点表示。

稳健共现构建采用稀疏枚举并施加四道约束：共现支持度至少 4 次；超几何富集检验 p ≤ 1×10⁻⁴；排除出现频率不低于 0.9 的近核心基因；权重改用 Jaccard 效应量（不低于 0.5），每节点保留前 10 个邻居。修复后共现边降至 68,856 条，涉及稀有基因的边比例从 0.84 降到 0.21，Jaccard 中位 0.923。

### 2.6 轻量锚定索引与 reads 锚定

直接对全部原始编码序列建短读长索引会因高度冗余失效——每个 minimizer 平均出现上百万次，完全失去区分度。PanPath 把参考收敛到每个基因家族一条代表序列：为 22,319 个节点各选一条代表 CDS，header 改为节点编号，得到仅 19 MB 的节点代表库，用 minimap2 以 `-k15 -w10` 建索引，94.5% 的 minimizer 为单次出现。

锚定统一使用 minimap2，参数为 `-N 30 --secondary=yes`，允许报告多个候选，每条 read 取匹配碱基数最高的节点作为归属。线性对照使用 MG1655 的编码序列单独建索引，保证图与线性的唯一差异是参考序列本身，引擎、参数与数据划分完全一致。

### 2.7 碱基级突变建模

喹诺酮耐药主要由靶基因点突变驱动，基因级 presence 对此无感应。我们以 CARD 的大肠杆菌蛋白变异模型为金标准，覆盖 gyrA、parC、parE 三个基因的耐药位点，包括 gyrA S83、D87，parC S80、E84，parE D476 等。将三基因参考合并建 minimap2 索引，把每株 contig 映射定位、按链向反向互补后用标准遗传密码翻译，以翻译起始 12 个氨基酸与参考一致作为读框质控，再读取目标位点。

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

全量队列来自 BV-BRC 的实验室药敏记录，清洗后得到 103,094 个干净耐药/敏感对，覆盖 9,412 株、33 种抗生素，每株中位带 9 个标签。9,412 株 contig 经官方接口下载，共 46 GB；每株用 wgsim 生成 30 万条 150 bp、1% 错误率的标准化 R1 reads [6]，锚定后只保留约 0.3 MB 的证据 npz，全量证据共 3.2 GB。

为排除近缘菌株泄漏，主结果采用按 Achtman 序列型（ST）分组的交叉验证，同一 ST 不跨训练、测试集。类别不平衡标签使用 `class_weight="balanced"`，并以 AUPRC 作为主要判据。真实测序核对使用 ENA 下载的真实 Illumina reads。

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

### 3.4 碱基突变与机制优先融合

全量突变提取在 429 秒内完成，突变与环丙沙星表型关联清晰：gyrA 83 位点在耐药株中频率 0.933、敏感株中 0.109，parC 80 为 0.896 对 0.026。经典规则"gyrA 任一突变即判耐药"准确率已达 0.909。

在 7,966 株有环丙沙星标签的样本上，三类证据的按 ST 分组对比见表 2 与 Figure 4。

**Table 2. 环丙沙星全量队列三类证据对比**

| 特征 | AUROC | AUPRC | F1 |
|---|---|---|---|
| 图 presence | 0.926 | 0.861 | 0.787 |
| 仅碱基突变 | 0.965 | 0.954 | 0.945 |
| 机制优先融合 | **0.984** | **0.970** | 0.936 |

![Figure 4 环丙沙星三类证据的性能对比，机制优先融合最优](../data/05_results/figures/wp5_full_fusion.png)

点突变是可跨克隆型迁移的因果证据，单独使用已显著优于基因 presence；朴素拼接高维 presence 会稀释突变信号，机制优先融合则把 AUROC 提到 0.984、AUPRC 0.970，同时超过两类单独证据。图证据与突变证据互补而非冗余。

### 3.5 复杂群落的检测、定量与归属

无过滤基线暴露了复杂群落的核心矛盾：不含大肠杆菌的阴性样本仍命中 2,425 个图节点，其中 597 个是纯背景假阳性，含大肠杆菌样本稳定产生约 590 个假阳性节点，主要来自五个肠杆菌科近缘种。

节点按背景可解释性分为 19,040 个特异性节点与 3,279 个分类学模糊节点。纯培养命中的 5,535 个真节点中 3,023 个特异、2,512 个共享，简单拉黑共享节点会损失 45% 真节点，因此采用软归属。

在可控 mock 群落上，特异性节点的 reads 比例与真实丰度近乎完美线性，校准后各梯度丰度估计误差不超过 0.0007，阴性背景噪声仅 0.05%；高置信归属精确率 0.98，假阳性节点从约 590 降到 30–63，深度归一化后表型正确率 29/30。

### 3.6 约束优化归属的精确率–召回权衡

COA 与 DLE 在同一批 mock 样本上呈现方向相反的归属特性（Figure 6，完整指标见附件 Table S6）。DLE 对模糊节点独立软归属，节点精确率稳定在 0.98 以上，但中高丰度召回率只有 0.52–0.75，保守策略漏掉部分共享真节点。COA 用全局丰度等式把目标 reads 预算摊到共享节点，中高丰度召回率提升到 0.97–0.99，但精确率降到 0.90，每个样本引入约 580 个误归属节点。原因是 identity 局部后验在近缘共享节点上本就无法区分，较大的目标预算把背景误锚一并分给了目标。

节点级 F1 的差异没有转化为表型优势。两种归属接入同一套标准模型与深度归一化后，DLE 表型正确率 29/30，COA 为 28/30；COA 额外纳入的误归属节点把庆大霉素这一弱信号抗生素在 10% 与 1% 丰度下的耐药概率拉到阈值以下，DLE 只在 1% 丰度出错一次。节点召回更高不等于表型更准，误归属对弱判别抗生素的干扰会抵消召回收益。DLE 的精确率优先策略作为默认归属，COA 作为需要高召回、可容忍更多候选时的互补方案。

![Figure 6 DLE 与 COA 的归属对照：精确率–召回权衡及弱信号抗生素表现](../data/05_results/figures/wp8_coa_compare.png)

### 3.7 真实测序 reads 验证

真实早产儿粪便样本 ERR10298189 的 R1 共 101 万条 reads，仅 1,584 条（0.16%）锚定到图，命中 1,254 个节点，估计丰度 0.184%，低于检测限，框架判定未达可靠检出、不做物种级表型归因；群落层仅检出两个单 read 支撑的边缘 AMR 节点。

为在真实误差下验证阳性推理，以该真实群落为背景、掺入目标株的真实测序 reads（非模拟），六个梯度的丰度估计与真实值高度吻合，无系统偏差。表型结果（Figure 5）：丰度 4.7% 以上的三个梯度 18/18 全部正确；氨苄西林与美罗培南（敏感）在所有检出样本中正确；阴性样本正确标记未检出。可归因样本整体 23/30，错误集中在 1% 及以下低丰度，源于目标物种覆盖不足。

真实数据相比 wgsim mock 在低丰度更保守，差异来自真实测序误差、GC 偏差与更复杂的背景。据此确定实践工作线：物种级表型归因划在约 5% 丰度以上，低于此线只报告群落耐药组并提示目标物种证据不足。

![Figure 5 真实测序 reads 混合实验的丰度估计与表型结果](../data/05_results/figures/wp6_real_phenotype.png)

### 3.8 模型学到真实耐药机制

对每种抗生素取回归系数最大的 50 个节点，已知耐药节点富集 30–68 倍，机制匹配正确：氨苄西林以 TEM 系数最高，头孢他啶以 CTX-M、CMY、KPC 为主，庆大霉素定位到 AAC(3)、APH、ANT 等氨基糖苷修饰酶，美罗培南定位到 KPC、NDM 碳青霉烯酶。模型捕获的是真实耐药信号而非虚假相关。

### 3.9 图表示对未标注节点的检索增益

节点级单基因分类上，ESM-2 序列先验已足够强，图消息传递不带来额外增量，这一结论在 308 大图真实标签下确定。但图结构把邻接与共现信息融入表示几何：对带标签节点做最近邻检索，完整图表示的 R@1 为 0.642、R@5 为 0.766，分别高于 ESM-only 的 0.599 和 0.711。功能相关节点在图表示空间中更靠近，这对没有标签的节点借助近邻补全功能具有实际意义。

---

## 4 讨论

PanPath 的核心价值是把图泛基因组从一个静态表示推进为可直接服务临床耐药推理的参考框架，并在覆盖、表型、真实药敏、真实群落四个层面给出一致证据。图相对线性的优势不是靠记忆近缘菌株，在按 ST 分组、面向未见克隆的严格设定下依然成立，且 33 种抗生素无一例外，说明这是参考结构带来的系统性增益而非个别现象。

我们对图神经网络的能力边界保持清晰区分。在单基因功能分类上，蛋白语言模型的序列先验已经充分，图消息传递没有增量；图的价值体现在两个不同位置——一是作为参考结构提供更完整的基因空间与坐标，二是在集合级、区域级把功能相关基因的邻域与共现编码进表示几何。把贡献准确锚定在这两处，比笼统宣称图神经网络提升注释更符合实验事实。

机制优先融合体现了证据组织的一个原则：因果性、可迁移的证据应作为主干，高维关联证据应被筛选后作为补充。朴素拼接之所以失败，是因为高维噪声稀释了稳健的因果信号。这一思路在临床框架的双层设计中再次出现：高敏感的群落功能检测与高特异的物种归属分层处理，避免为追求特异性而牺牲耐药组的完整发现。

与近五年图泛基因组和宏基因组方法相比，PanPath 的定位落在"贯通到表型"这一环节。PanTax 把图泛基因组与线性优化结合做群落丰度估计，终点停在物种分类，不输出耐药表型 [25]；Argo 利用长读长重叠把 read 簇集体赋标签，实现物种级耐药基因归属，依赖长读长的连接信息 [26]；MetaCC 在 Hi-C 关联图上做分箱，关注的是宏基因组重建而非表型推理 [27]。这些方法各自解决链路上的一个环节，PanPath 则在同一套图坐标上把功能检测与物种归属分层、把基因与碱基双尺度证据融合，并一直推进到抗生素级表型输出，再用真实测序数据标定出可操作的丰度工作线（相关方法的系统对照见附件 Table S7）。

确定 5% 的可靠工作线是真实数据给出的直接结论。低丰度下的错误主要来自目标物种覆盖不足这一物理限制，对此最合理的处理是诚实标注证据边界，而不是给出过度自信的物种级判断。

---

## 5 结论

PanPath 在统一的图泛基因组表示上实现了建图、智能注释与临床宏基因组耐药推理的贯通。基因家族代表序列配合 minimap2 实现亚秒级高保真锚定；全量 9,412 株、33 种抗生素上按 ST 分组验证图全部胜出，平均 AUPRC 提升 0.216；碱基突变机制优先融合把环丙沙星 AUROC 提到 0.984；双层证据框架在真实测序 reads 上对 4.7% 以上丰度样本实现 18/18 正确，并对证据不足的样本如实标记。框架与基准全部开源，可复现，为图泛基因组走向临床耐药监测提供了一条完整可操作的路径。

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
[26] Chen X, Yin X, Xu X, Zhang T. Species-resolved profiling of antibiotic resistance genes in complex metagenomes through long-read overlapping with Argo. *Nature Communications*. 2025;16. DOI:10.1038/s41467-025-57088-y.
[27] Du Y, Sun F. MetaCC allows scalable and integrative analyses of both long-read and short-read metagenomic Hi-C data. *Nature Communications*. 2023;14:6231.
