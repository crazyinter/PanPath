"""WP3 临床宏基因组 reads 推理。

已实现：
    - pipeline.py  reads 锚定与样本表型聚合（参数化核心函数）
    - 命令行入口见 panpath.cli（anchor / infer 子命令）

预留组件：
    - graph_vep.py    等位功能后果头（图版变异效应预测）
    - task_align.py   临床任务对齐与端到端训练
    - validate.py     跨队列分型与表型验证
"""
