"""WP2 PanPath 路径感知智能注释（核心引擎）。

待实现组件：
    - rpgat.py        关系型路径感知图注意力（多关系边 + 路径共现 PMI 偏置）
    - hypergraph.py   单倍型超图 Transformer（路径→超边，高阶共现）
    - dual_scale.py   基因级↔碱基级跨层消息传递（U-Net 式池化/反池化）
    - ssl.py          自监督预训练：掩码节点 / 路径生成 / 对比学习
    - multilabel.py   多标签功能头：focal loss + 本体 DAG 约束
    - model.py        PanPath 统一模型，串联上述组件
"""
