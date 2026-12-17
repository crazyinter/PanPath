"""WP1 图泛基因组构建。

职责：
    - 物种界定与基因组遴选（species_selection）
    - 基因级异质图：PPanGGOLiN / Panaroo（gene_graph）
    - 碱基级序列图：Minigraph-Cactus / PGGB（sequence_graph）
    - 双尺度对齐与图质控（dual_scale, qc）

外部工具通过 subprocess 调用，封装为可复现脚本，见 src/scripts。
"""
