# P0-3 遗传反馈阶段 2

本阶段在六个遗传反馈处理下运行四个固定种子，目标时域为 100 代。前置验证、运行、审计及统计记录如下。

- [阶段 1 参考记录](stage1_reference.md)
- [预登记](execution_plan.md)、[设计](design.json)和[实验配置](experiment.yaml)
- [完成记录](execution.md)和[逐运行清单](run_manifest.csv)
- [独立审计](audit/README.md)和[审计汇总](audit/summary.json)
- [统计预登记](analysis/analysis_plan.md)和[分析报告](analysis/results/report.md)

## 复现运行

在仓库根目录安装项目（`python -m pip install -e .`）并按仓库 README 配置 SLiM 5.2。
原运行使用 Python 3.13.5、NumPy 2.3.3、pandas 2.3.3 和 SLiM 5.2。下列命令运行同一
种子及处理的两阶段。省略 `--seed` 和 `--case` 时会依次执行全部 24 条。可用这两个参数
在资源充足时隔离子批。

```bash
python docs/validation/p03-stage2/run_experiment.py --stage 1 --out codex/validation/p03-repro-stage1 --seed 20261102 --case E1
python docs/validation/p03-stage2/run_experiment.py --stage 2 --out codex/validation/p03-repro-stage2 --seed 20261102 --case E1
```

各分片写入输出根目录的 `runs/seed-<种子>/<处理>/attempt-01/`。已发布的分片会被复用。
先确认原进程已退出，再用 `--retry-incomplete` 从同一初始种子启动下一次尝试。工具调用
仓库内的批处理与逐代账本发布流程。原运行使用独立的资源监督器并留存暂存文件。
仓库保存预登记、汇总和复现代码，完整逐代账本由运行生成。

源文件和输入字节哈希取决于 Git 检出采用的行尾格式。应在同一检出的源码和输入上生成并审计
本地复现批次。
