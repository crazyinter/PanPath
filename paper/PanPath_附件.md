# PanPath 附件材料

> 本附件收录正文之外的补充图、补充表与方法细节。补充图编号 Figure S1–S7，补充表编号 Table S1–S7，编号与正文引用一一对应。

---

## 一、补充图

### Figure S1 节点按背景可解释性的结构划分

全图 22,319 个节点中，19,040 个为大肠杆菌特异性节点（九个背景物种基因组无法解释），3,279 个为分类学模糊节点（可被肠杆菌科近缘种解释）。特异性节点是物种检测与丰度估计的可靠载体，模糊节点采用软归属处理。

> 对应图件：data/05_results/figures/wp6_structure.png

### Figure S2 特异性节点 reads 比例与真实丰度的线性关系

七个 mock 丰度梯度上，特异性节点 reads 比例与真实大肠杆菌丰度在对数坐标下近乎完美贴合 y=x，校准后各梯度丰度估计误差不超过 0.0007，阴性背景噪声约 0.05%。

> 对应图件：data/05_results/figures/wp6_abundance.png

### Figure S3 假阳性节点：无过滤基线与 DLE 归属对比

无过滤基线在每个样本稳定产生约 590 个假阳性节点，DLE 归属后降到 30–63 个，降幅约 90%，且真节点召回在中高丰度保持 0.97 以上。

> 对应图件：data/05_results/figures/wp6_fp.png

### Figure S4 mock 群落表型推理热图

深度归一化后，可归因样本表型正确率 29/30，5% 以上丰度全部正确，唯一错误为 1% 丰度庆大霉素（目标物种覆盖不足），阴性与 0.1% 样本标记 n/a，不做错误归因。

> 对应图件：data/05_results/figures/wp6_phenotype.png

### Figure S5 图与线性参考的三分区覆盖及节点覆盖

七个留出基因组上，图与线性在持久区几乎打平，壳区与云区图大幅领先；图可见节点空间占全图 82.6%，线性仅 18.4%。

> 对应图件：data/05_results/figures/wp3_coverage.png、wp3_partition.png、wp35_coverage.png

### Figure S6 已知耐药节点富集与功能检索

各抗生素 top-50 系数节点对 CARD 已知耐药节点富集 30–68 倍；图表示的功能最近邻检索 R@1 为 0.642、R@5 为 0.766，高于 ESM-only，支持未标注节点的近邻补全。

> 对应图件：data/05_results/figures/wp35_interpretation.png

### Figure S7 真实群落丰度估计与真实值的吻合

以真实早产儿粪便群落为背景、掺入目标株真实测序 reads，六个梯度的估计丰度与真实丰度贴合 y=x，无系统偏差，说明特异性 reads 校准在真实测序误差与 GC 偏差下依然成立。

> 对应图件：data/05_results/figures/wp6_real_abundance.png

---

## 二、补充表

### Table S1 全量 33 种抗生素分组交叉验证 AUPRC 完整数据

按 ST 分组，全部 33 种抗生素图泛基因组 AUPRC 均高于线性参考。

| 抗生素 | 样本数 | 耐药数 | 图 AUPRC | 线性 AUPRC |
|---|---|---|---|---|
| ciprofloxacin | 7966 | 2410 | 0.863 | 0.726 |
| gentamicin | 7934 | 1219 | 0.840 | 0.331 |
| ceftazidime | 7633 | 1205 | 0.768 | 0.386 |
| cefotaxime | 7269 | 1751 | 0.878 | 0.497 |
| ampicillin | 7177 | 4270 | 0.957 | 0.780 |
| piperacillin/tazobactam | 6406 | 504 | 0.484 | 0.163 |
| meropenem | 6471 | 100 | 0.236 | 0.058 |
| trimethoprim/sulfamethoxazole | 4741 | 1900 | 0.889 | 0.617 |
| cefuroxime | 4678 | 712 | 0.631 | 0.319 |
| amoxicillin/clavulanic acid | 4406 | 1481 | 0.673 | 0.435 |
| imipenem | 2307 | 138 | 0.709 | 0.282 |
| nalidixic acid | 1769 | 734 | 0.895 | 0.726 |
| aztreonam | 1756 | 618 | 0.777 | 0.600 |
| cefepime | 1742 | 491 | 0.670 | 0.464 |
| cefoxitin | 1720 | 486 | 0.785 | 0.471 |
| tobramycin | 1666 | 383 | 0.759 | 0.394 |
| tetracycline | 1550 | 1105 | 0.952 | 0.812 |
| chloramphenicol | 1326 | 752 | 0.920 | 0.694 |
| amoxicillin | 1241 | 767 | 0.928 | 0.717 |
| trimethoprim | 1225 | 540 | 0.857 | 0.538 |
| ertapenem | 1098 | 234 | 0.723 | 0.378 |
| ceftriaxone | 1051 | 499 | 0.918 | 0.745 |
| cefazolin | 987 | 827 | 0.951 | 0.867 |
| streptomycin | 973 | 736 | 0.919 | 0.796 |
| levofloxacin | 959 | 768 | 0.910 | 0.866 |
| ampicillin/sulbactam | 725 | 507 | 0.874 | 0.777 |
| kanamycin | 600 | 477 | 0.914 | 0.846 |
| doxycycline | 556 | 440 | 0.935 | 0.815 |
| cefotaxime/clavulanic acid | 540 | 295 | 0.614 | 0.511 |
| ceftazidime/clavulanic acid | 539 | 136 | 0.468 | 0.318 |
| cephalothin | 441 | 302 | 0.964 | 0.893 |
| sulfamethoxazole | 388 | 199 | 0.828 | 0.595 |
| amoxycillin/clavulanic acid | 345 | 185 | 0.601 | 0.553 |

### Table S2 碱基级突变位点分布（全量 9,412 株）

| 位点 | 野生型 | 野生型株数 | 主要突变（株数） | 不可读数 |
|---|---|---|---|---|
| gyrA 83 | S | 6198 | L 3122、A 66、V 8 | 16 |
| gyrA 87 | D | 6919 | N 2303、Y 111、G 36、H 14 | 16 |
| parC 80 | S | 6917 | I 2422、R 44 | 27 |
| parC 84 | E | 8486 | V 791、G 90、K 11 | 27 |
| parE 476 | D | 9382 | I 1、N 1 | 28 |

### Table S3 复杂群落九个背景物种清单

| 键名 | 物种 | 基因组编号 | contig 数 | 长度（bp） |
|---|---|---|---|---|
| Kpneumoniae | Klebsiella pneumoniae | 573.97486 | 23 | 5086217 |
| Pmirabilis | Proteus mirabilis | 584.3545 | 1 | 4111346 |
| Ecloacae | Enterobacter cloacae | 550.4936 | 4 | 4923695 |
| Salmonella | Salmonella enterica | 28901.40972 | 2 | 4738931 |
| Smarcescens | Serratia marcescens | 615.636 | 1 | 5140918 |
| Btheta | Bacteroides thetaiotaomicron | 818.2206 | 1 | 6611797 |
| Blongum | Bifidobacterium longum | 216816.107 | 1 | 2290145 |
| Efaecalis | Enterococcus faecalis | 1351.13415 | 3 | 2932174 |
| Cperfringens | Clostridium perfringens | 1502.467 | 1 | 3291135 |

### Table S4 308 大图基因家族分区统计

| 分区 | 家族数 | 出现频率均值 | 生物学含义 |
|---|---|---|---|
| persistent | 3277 | 0.99 | 核心管家基因，骨架稳定 |
| shell | 6082 | 0.49 | 中等频率，环境适应 |
| cloud | 12960 | 0.09 | 稀有基因，多为近期获得 |

### Table S5 真实 reads 混合样本完整结果

| 样本 | 真实丰度 | 估计丰度 | 检测 | 图节点 | 线性节点 | 正确数 |
|---|---|---|---|---|---|---|
| mix_1000000 | 0.4969 | 0.4908 | 是 | 5698 | 3713 | 6/6 |
| mix_200000 | 0.1649 | 0.1636 | 是 | 5603 | 3704 | 6/6 |
| mix_50000 | 0.0471 | 0.0480 | 是 | 5310 | 3626 | 6/6 |
| mix_10000 | 0.0098 | 0.0113 | 是 | 4064 | 2890 | 3/6 |
| mix_3000 | 0.0030 | 0.0048 | 是 | 2599 | 1853 | 2/6 |
| mix_0 | 0 | 0.0018 | 否 | 1254 | 880 | n/a |

### Table S6 DLE 与 COA 归属的节点级指标完整对照

DLE 精确率高、召回保守；COA 召回高、中高丰度精确率下降。两者在纯培养与极低丰度下趋同，差异集中在 1%–50% 丰度区间。

| 样本（真实丰度） | DLE 精确率 | DLE 召回 | DLE F1 | COA 精确率 | COA 召回 | COA F1 |
|---|---|---|---|---|---|---|
| ecoli_1（1.0） | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| ecoli_0.5（0.5） | 0.985 | 0.746 | 0.849 | 0.904 | 0.991 | 0.946 |
| ecoli_0.1（0.1） | 0.989 | 0.528 | 0.688 | 0.903 | 0.981 | 0.941 |
| ecoli_0.05（0.05） | 0.988 | 0.520 | 0.681 | 0.901 | 0.973 | 0.936 |
| ecoli_0.01（0.01） | 0.988 | 0.475 | 0.642 | 0.983 | 0.610 | 0.753 |
| ecoli_0.001（0.001） | 0.977 | 0.226 | 0.367 | 0.969 | 0.296 | 0.454 |
| ecoli_0（0） | 0.543 | 0.007 | 0.014 | 0.726 | 0.026 | 0.050 |

接入同一套标准模型与深度归一化后，DLE 表型正确率 29/30、COA 28/30，节点 F1 优势未转化为表型优势。

### Table S7 近五年相关方法与 PanPath 的定位对照

| 方法 | 年份/出处 | 核心思路 | 终点任务 | 与 PanPath 的关键差异 |
|---|---|---|---|---|
| PanTax | 2026 Genome Research | 图泛基因组 + 线性优化做菌株级丰度 | 物种分类与定量 | PanTax 不做耐药表型；PanPath 贯通到抗生素级表型 |
| Argo | 2025 Nature Communications | 长读长重叠给 read 簇集体赋标签 | 物种级 ARG 归属 | Argo 依赖长读长；PanPath 面向短读长临床样本并做表型推理 |
| TaxVAMB | 2024（半监督 VAE） | 双峰变分自编码器 + 半监督分箱 | 宏基因组分箱 | 停在重建，不输出表型，无图泛基因组坐标 |
| MetaCC | 2023 Nature Communications | Hi-C 关联图归一化 + Leiden 分箱 | 宏基因组分箱 | 依赖 Hi-C 接触数据，关注基因组重建 |
| PanKA | 2024（LightGBM） | 多特征梯度提升预测耐药 | 菌株耐药预测 | 不处理混合群落归属，无图坐标 |
| unitig-cDBG | 2024 CSBJ | 紧凑 de Bruijn unitig 关联 | 耐药关联 | 线性 unitig 表示，无基因家族分区与双层归属 |
| PhiGnet | 2024 Nature Communications | 统计信息图网络 | 噬菌体宿主预测 | 任务不同，不覆盖细菌耐药表型 |
| DA-HGL | 2025 Briefings in Bioinformatics | 双注意力超图学习 | 宏基因组表征 | 侧重表示学习，无完整建图—归属—表型链路 |
| ProtFun | 2025（GAT+PLM） | 蛋白语言模型 + 图注意力 | 蛋白功能注释 | 单基因注释，不涉及临床 reads 与表型 |

---

## 三、方法细节补充

### 锚定参数

所有 minimap2 锚定统一使用 `-N 30 --secondary=yes`，保留多候选并对每条 read 取最佳匹配；节点代表索引以 `-k15 -w10` 构建。线性对照使用相同引擎与参数，唯一差异为参考序列。

### 标签清洗

获得性耐药标签仅保留 CARD 蛋白同源模型，要求 identity ≥ 0.9、query 覆盖 ≥ 0.9、target 覆盖 ≥ 0.8，按具体 AMR 基因家族聚合，剔除在半数以上基因组出现的核心超家族。清洗后获得性耐药 33 个家族、附属毒力 91 个因子，每个正标签可溯源到具体 ARO 或 VFG 条目。

### 计算环境

建图与锚定在 WSL Ubuntu 的 conda 环境 panpath-graph 中运行，含 minigraph、PPanGGOLiN、MMseqs2、minimap2、seqkit；模型训练在 panpath-ml 环境运行，含 PyTorch、scikit-learn、SciPy、Matplotlib，GPU 为 24 GB 显存。
