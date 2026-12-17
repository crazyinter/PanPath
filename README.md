# PanPath：路径感知的图泛基因组智能注释与临床 reads 推理

PanPath 是一个**统一的大研究项目**，围绕一个核心命题展开：在同一张图泛基因组上，融合蛋白序列语义与群体基因组上下文，贯通"基因智能注释 → 临床宏基因组 reads 功能与疾病推理"。

## 核心科学问题

如何在统一的图泛基因组表示上，融合蛋白序列语义与群体基因组上下文，实现从图上基因的智能功能注释到临床宏基因组 reads 的功能与疾病推理的贯通？

## 三个工作包

| 工作包 | 名称 | 角色 |
|---|---|---|
| **WP1** | 图泛基因组构建 | 结构基座：基因级异质图 + 碱基级序列图，双尺度对齐 |
| **WP2** | PanPath 路径感知智能注释 | 核心引擎：R-PGAT + 单倍型超图 Transformer + 自监督 + 多标签微调 |
| **WP3** | 临床宏基因组 reads 推理 | 价值出口：graph-VEP + 临床任务对齐 + 疾病预测验证 |

## 目录导航

```
PanPath/
├── docs/            # 研究方案、WBS、数据清单、环境指南
├── configs/         # 配置与数据注册表
├── data/            # 01_raw / 02_interim / 03_processed / 04_external
├── graphs/          # 构建出的图（GFA 等）
├── src/panpath/     # 源码：wp1_graph / wp2_annotation / wp3_clinical / features / utils
├── tests/           # 测试
├── notebooks/       # 探索与分析
├── results/         # 实验结果与图表
└── environment/     # 环境定义
```

## 文档索引

- 研究总方案：`docs/00_研究总方案.md`
- 分段任务工作分解（执行蓝图）：`docs/01_WBS分段任务.md`
- 数据资源清单：`docs/02_数据资源清单.md`
- 环境搭建指南：`docs/03_环境搭建指南.md`

## 快速开始

```powershell
# 1. 创建环境（见 docs/03_环境搭建指南.md）
# 2. 安装包
pip install -e .
# 3. 运行测试
pytest
```

## 研究状态

- [x] WP0 项目骨架与蓝图
- [ ] WP1 图泛基因组构建
- [ ] WP2 PanPath 智能注释
- [ ] WP3 临床 reads 推理
