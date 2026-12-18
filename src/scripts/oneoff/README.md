# oneoff 一次性脚本

本目录存放用于特定诊断、结果重建与过程等待的一次性脚本，不属于主流程管线，保留以保证实验结论可追溯、可复现。

- `diagnose_ppmi.py`：诊断 PPMI 共现关系的低频偏置，输出共现计数分布与高权重边来源统计，是稳健共现修复的依据。
- `diagnose_wp2.py`：WP2 训练过程的辅助诊断。
- `rebuild_full_results.py`：从已完成的节点级实验数值重建 308 节点消融汇总。
- `rebuild_set_results.py`：从已完成的集合级实验数值重建 6 配置集合消融汇总。
- `wait_and_show.sh`、`wait_robust.sh`：训练轮询与结果查看的等待辅助脚本。
