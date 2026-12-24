# PanPath R7 修改说明：参考文献核对、去防御性写作、代码与数据公开归档

本轮完成投稿前五项收尾工作：①联网核对参考文献与编号交叉引用；②清除正文与附件的防御性写作，非核心声明并入《补充声明.txt》；③建立真实 GitHub 仓库并公开；④用 Seedream 5.5 重绘英文图摘要与整体框图；⑤建立真实 Zenodo 存档并取得可解析 DOI。以下逐条说明实施内容、定量结果与位置。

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

- 用 Seedream 5.5 生成两张 16:9 图，满足 Nature style graphical abstract、flat 2D scientific illustration、white background、clean lines、no extra shadows、accurate labels；逐字核对全部英文标签无错别字、无占位符。
- **fig_framework.png**：整体框图，四阶段 Input / Pangenome / Two libraries / Anchoring，含 22,319 families 与 Persistent/Shell/Cloud 分区。
- **graphical_abstract.png**：图摘要，Single reference 0.575 → species-wide coordinates（饱和曲线、shell 95%、facility-location 40 genomes）→ 跨三物种结论。
- 中英文正文 Figure 1 引用由旧 panpath_framework.png 改为新 fig_framework.png；旧图文件保留未删。

## 五、Zenodo 真实存档与 DOI

- 通过 Zenodo–GitHub 自动集成，重新发布 v0.4.0 触发 webhook，生成并已正式发布（published）存档。
- 真实 DOI：**10.5281/zenodo.25590180**，链接 https://doi.org/10.5281/zenodo.25590180；已联网核验状态为 published、公开可访问，含 11.5 MB 的 v0.4.0 快照，MIT 许可。
- 中英文正文 Code availability 的 Zenodo 占位符已替换为该真实 DOI 并提交推送；发布包 README 与数据清单的占位符同步更新。

## 六、仍需作者亲自完成（账户与署名操作，无法代做）

1. 在 Zenodo 记录页 Edit 补全元数据：作者真实姓名与单位、规范英文标题、描述、关键词与学科（当前作者显示为账号名 crazyinter）。
2. 替换正文 Author A.B./C.D. 署名占位符，确定作者列表与排序。
3. 后续若发布新版本，按 GitHub release 触发 Zenodo 自动归档，DOI 保持不变、版本号递增。
