# 阶段二独立审计

[整体结果](summary.json)和[逐重复结果](per-run.csv)覆盖全部 24 次运行。22 次到达 g100，另两次在 g50 和 g94 全物种灭绝。它们均通过完整性审计，共有的 g0–g5 记录也均通过核验。表中的 `horizon_reached` 单独表示是否达到目标代数，`biological_terminal` 表示全物种灭绝，`technical_truncation` 表示技术中断。

逐代读法按原独立审计方程从 G0 重放，连续使用同一随机流。逐代比对事件与基因型传递，用分块 SHA-256 核验原文件，并核验同处理同种子的公共 CSV 前缀、快照、NPZ 成员、输入表及创始库。原始输出保持只读。两个读法的阶段一 24 次结果、历史 15 代技术截断、零状态上限和提前全灭绝均逐字段一致，并拒绝相同的六个篡改样本。 [等价验证记录](reader-equivalence.json)

## 复核一个重复

先用[实验复现入口](../README.md)生成同种子同处理的阶段一与阶段二档案。使用生成两个档案的同一套 EvoSim 源码，准备一个新审计输出目录。复核历史档案时使用其原始冻结包，源码哈希对应执行时的文件字节。

```powershell
$env:PYTHONPATH = (Resolve-Path "<evo_sim 的上级目录>").Path
python docs/validation/p03-stage2/audit/audit_stage2.py `
  --source $env:PYTHONPATH `
  --stage1 "<阶段一输出根目录>" `
  --attempt "<阶段二输出根目录>/runs/seed-20261104/E4/attempt-01" `
  --report "<新审计输出目录>"
```

报告包含该次运行的 `result.json`、`integrity_audit.json` 和 `stage1-prefix.json`。输入目录对应实际发布完成的单次运行。公开文件清单对应 Git 中的 LF 字节。 [公开文件哈希](SHA256SUMS.txt)

将本机重新审计后的报告归集在同一目录，生成分析使用的索引。该索引记录本次运行的实际路径。

```powershell
python docs/validation/p03-stage2/audit/collect_audit_index.py `
  --reports "<本机逐次审计报告根目录>" --out "<新的本机审计索引.csv>"
```
