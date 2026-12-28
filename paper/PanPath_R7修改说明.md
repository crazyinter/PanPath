# PanPath R7 修改说明：参考文献核对、去防御性写作、代码与数据公开归档

本轮完成投稿前收尾工作：①联网核对参考文献与编号交叉引用；②清除正文与附件的防御性写作，非核心声明并入《补充声明.txt》；③建立真实 GitHub 仓库并公开；④用 Seedream 5.5 重绘英文图摘要与整体框图；⑤建立真实 Zenodo 存档并取得可解析 DOI。在此基础上，又完成投稿前六项硬问题修订（见第七部分）：摘要压至 150 词、修正 S33–S35 口径、清理发布包、修复全部硬编码路径、独立 Source Data 包、科学表述范围限定。以下逐条说明实施内容、定量结果与位置。

## 一、参考文献与编号交叉引用核对

- 通读英文正文完整 48 条文献，对 2024–2026 年较新、易错条目分批联网核实，共核验 16 条，确认并修正 3 处实质错误（中英文同步）：
  - **[7] CARD**：第一作者首字母误写 "Alcock B. F."，原文为 Brian P. Alcock，改为 "Alcock B. P."（NAR 51, D690–D699 本身正确）。
  - **[14] Progressive Cactus**：整条张冠李戴。旧写 "Progressive Cactus: aligning multiple genomes. Nature 582, 181–186 (2020)"，正确为 "Progressive Cactus is a multiple-genome aligner for the thousand-genome era. Nature 587, 246–251 (2020)"，DOI 10.1038/s41586-020-2871-y。
  - **[36] FunGeneTyper**：补全原文副标题 ": an extensible deep learning framework"（Brief. Bioinform. 25, bbae319 正确）。
- 其余核验条目（Argo、PanTA、PGAP2、PhiGnet、ggCaller、GAT-GO、Panaroo、Roary、HMD-ARG、DeepARG、KMA、PanKA 等）卷期、文章号、DOI 均与原文匹配。
- 编号交叉引用：图 S1–S11、表 S1–S35（含 S6b/S21b/S25b）中英文连续无缺号；正文引用的全部补充项在附件中均存在、无悬空引用。修正中英文正文开头展示说明 "Tables S1–S33" 为 S1–S35；英文附件开头补回 S21b；表 5 补显式引用。

## 二、清除防御性写作

- 区分"必要科学限定"（非显著、适用域、统计口径）与"防御性元话语"，保留前者、删除后者。
- 英文正文重写 4 处：删除 "rather than asserting them from point estimates" 等迂回表述，改为直接陈述；删除重复的图架构免责，改为肯定结论 "fixed propagation gives no increment"；讨论部分删除 "positive principle, not merely a negative result" "not foreclosed" 等元话语，边界改为客观陈述；"best read as" 改为 "establishes"。
- 英文附件处理 4 处：删除重复的临床报告与临床阈值免责，阴性对照段的两句辩解合并为客观检验范围陈述。
- 中文正文与附件逐条同步。
- 仍有参考价值的非核心声明并入《补充声明.txt》新增第七部分"结论边界与非检验范围"（5 条）。正文与附件不出现任何指向该文档的提示语，无"详见声明""另附说明"等字样。

## 三、GitHub 真实仓库

- 建立真实仓库 https://github.com/crazyinter/PanPath 并推送全部历史；为满足 Zenodo 集成要求已转为 **PUBLIC**。
- 新增标准 MIT LICENSE（与正文声明一致）；重写英文 README 为复现导向，含中心命题、目录布局、安装、PANPATH_ROOT 说明、脚本到图表的映射表、外部数据来源与引用方式。
- 版本号统一为 0.4.0（pyproject.toml 与 src/panpath/__init__.py）。
- .gitignore 已排除全部原始数据、reads、索引与模型权重；仓库工作体积约 16 MB，无超 5 MB 文件。

## 四、Seedream 5.5 重绘英文图

- 用 Seedream 5.5 重绘两张 16:9 图并提升信息密度，满足 Nature style、flat 2D scientific illustration、white background、clean lines、no extra shadows、accurate labels；逐字核对全部英文标签与数字，无错别字、无占位符。
- **fig_framework.png（整体框图，置于正文 Figure 1 并在正文引用）**：完整呈现五个流水线阶段——①输入数据（308 个 E. coli 构建基因组；全队列 9,412 株、33 个抗生素任务）；②泛基因组构建（minigraph 序列变异图 + PPanGGOLiN/MMseqs2 基因邻接图，22,319 家族、45,385 边，Persistent/Shell/Cloud 三色图例）；③受控库设计（图库有边对扁平库无边，共享同一节点存在矩阵以隔离拓扑变量）；④编码与锚定（ESM-2 1280 维 + 6 聚体 512 维 + 结构特征 → 256 维；minimap2 索引代表 CDS 并映射读段）；⑤预测（节点存在逻辑回归，输出 33 个抗生素耐药表型）；底部第 6 条带汇总分析与验证套件（25 点缩放、逐折归纳交叉验证、bootstrap 95% 区间、facility-location 选择、三物种、762 株外部队列）。
- **graphical_abstract.png（图摘要）**：以"问题→关键发现→普适性与结论"叙事，左侧单参考 MG1655（macro AP 0.575、附属覆盖有限）；中间三张卡片量化呈现缩放（shell 承载 94.7% 增益、cloud 中性 5.3%、30–40% 节点饱和、P 0.506→P+S 0.775→all 0.791）、原则性选择（次模 facility-location、1−1/e 保证、40/308 基因组达 99.8% 性能与 73% 节点覆盖）、拓扑检验（1/2 跳传播无增益 −0.009/−0.016、扁平与图库存在矩阵相同）；右侧三物种与外部队列（AP 0.772 对 0.526），并以结论句"Coordinate completeness, not topology, drives antimicrobial-resistance prediction"收束。
- 中英文正文 Figure 1 图注同步更新为五阶段结构；旧图文件 panpath_framework.png、framework_diagram.png 保留未删。

## 五、Zenodo 真实存档与 DOI

- 通过 Zenodo–GitHub 自动集成，重新发布 v0.4.0 触发 webhook，生成并已正式发布（published）存档。
- 真实 DOI：**10.5281/zenodo.25590180**，链接 https://doi.org/10.5281/zenodo.25590180；已联网核验状态为 published、公开可访问，含 11.5 MB 的 v0.4.0 快照，MIT 许可。
- 中英文正文 Code availability 的 Zenodo 占位符已替换为该真实 DOI 并提交推送；发布包 README 与数据清单的占位符同步更新。

## 六、仍需作者亲自完成（账户与署名操作，无法代做）

1. 在 Zenodo 记录页 Edit 补全元数据：作者真实姓名与单位、规范英文标题、描述、关键词与学科（当前作者显示为账号名 crazyinter）。
2. 替换正文 Author A.B./C.D. 署名占位符，确定作者列表与排序。
3. 后续若发布新版本，按 GitHub release 触发 Zenodo 自动归档，DOI 保持不变、版本号递增。

## 七、投稿前六项硬问题修订

### 1. 摘要压缩至 Nature Communications 上限

- 原英文摘要约 337 词，超出 NC checklist 的 150 词硬上限。经多轮精简定稿为 **150 词**（逐词计数），中文摘要同步。
- 保留全部核心信息：参考坐标系限定学习范围；9,412 株大肠杆菌、33 个耐药任务、ST 分组交叉验证；物种级坐标把平均精度 0.575→0.791；25 点缩放显示 shell 贡献约 95%、cloud 很小、三分之一到一半节点饱和；facility-location 的 40/308 基因组保留 99.8% 性能；金葡逐折归纳复现 shell 主导；以范围限定句收束。

### 2. 表 S33–S35 两处口径修正

- 回读 `data/08_saureus/sa_mlst.tsv` 统计确认：金葡 400 株中 **370 株有分型、30 株未分型（"-"），共 81 个不同已知 ST，谱系组为 81+30=111**。原中英文正文误写 "82 known sequence types" 已全部改为 **81**。
- 图 5c 回读两个肺炎克雷伯菌结果 JSON，确认 KP 只有 full/persistent 两档、无纯 shell（P+S）值，无法用数据统一口径。改在图上明确标注：`plot_s1_s5_s6.py` 面板标题改为 "Accessory gain over persistent baseline"，KP 柱加斜纹、数值星号（+0.213*）与脚注；中英文 Figure 5 图注同步说明两口径差异。

### 3. 发布包旧稿与占位符清理

- 16 个历史文件（旧正文 4、英文回复 4、中文回复 4、修改说明 3、消融表 1）用 `git mv` 移入新建 **`paper/history/`**，目录内建 README 说明其为历史归档、含历史占位符，不删除。
- 根 README Citation 段更新为真实 GitHub 与 Zenodo 链接。全包确认 `<org>`、`<zenodo-doi>` 仅存在于 history 目录。正文 Author contributions 的 A.B./C.D. 占位保留，待真实姓名提供后替换，不编造。

### 4. 硬编码路径全面修复，统一支持 PANPATH_ROOT

- 新建共享 helper `src/scripts/_paths.py`：`project_root()` 优先读取 `PANPATH_ROOT` 环境变量，否则按脚本位置上溯推断仓库根，零硬编码。
- 分三层清除全部写死路径：① 21 个 `G:\` 反斜杠文件手动改可移植写法；② 196 个含 `/mnt/g`（WSL 正斜杠）文件（143 py + 53 sh）经迁移脚本注入 `_ROOT`/`ROOT` 块并替换字面量；③ 非 conda 的 `/root` scratch 路径重定向到 `_WORK`/`WORK`（环境变量 `PANPATH_WORK`，默认 `<root>/.work`，已 git-ignore），conda 工具路径 `/root/miniforge3` 保留不动。
- 最终验证：非 conda `/root`、`/mnt/g`、`G:\` 三类硬编码残留均为 **0**；**272 个 Python 全通过 py_compile、89 个 shell 全通过 `bash -n` 且全部为 LF 行尾**；位置推断与环境变量覆盖两种方式均正确解析。新增 `.gitattributes` 固化 `*.sh eol=lf` 等行尾规则。README 重写复现段，文档化 PANPATH_ROOT 与 PANPATH_WORK。

### 5. 独立 Source Data 压缩包

- 新建 **PanPath_SourceData_R7.zip**（2.82 MB，57 个条目），按 Figure 1–7、Table 1–6、Table S28–S35 共 21 个目录组织，每个目录含 `CONTENTS.txt` 标注每个文件对应的面板或列；顶层 README 含版本号 v0.4.0、完整图表映射表、文件格式说明、两处口径提示与复现指引。

### 6. 科学表述范围限定与保证区分

- **1−1/e 与预测收益分开**：英文 Results 与 Methods、中文对应两处均明确"贪心次序针对节点覆盖目标带有 1−1/e 近似保证，该保证不延伸到预测性能；AUPRC 收益由经验评估确立"。
- **拓扑结论加范围限定**：英文引言加 "in the models tested here"，中文同步加"在所检验的模型中"；Discussion 本就含完整限定（固定滤波、presence-based 设计；可学习图架构属另一问题）。
- 新建 **`paper/cover_letter.md`** 投稿信草稿，写入上述两处区分表述与真实 GitHub/Zenodo 链接；作者姓名、单位、日期、标题用方括号占位待填，不编造。
