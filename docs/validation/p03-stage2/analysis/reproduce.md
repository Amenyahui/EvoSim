# 统计复现

分析以独立审计通过且阶段 1 公共前缀通过的运行作为输入。长账本按代分块流读。完整模型运行、作者工作目录和原始账本不随本页分发。公开派生表包含各重复终点、统计对比、按代轨迹、分槽诊断、表型和宿主互作。全位点的逐代等位频率可使用保存的原始账本重建。

从仓库根目录运行。将下列路径设为实际验证批次、该批正式运行清单、新运行生成的独立审计结果目录及输出目录。审计清单的 attempt 路径须指向本机同一条运行记录。输出目录须尚未创建。审计执行入口和结果目录格式见[独立审计说明](../audit/README.md)。

~~~powershell
$analysis = 'docs/validation/p03-stage2/analysis'
$auditTools = 'docs/validation/p03-stage2/audit'
python "$auditTools/collect_audit_index.py" --reports $auditReports --out $audits
python "$analysis/analyze.py" $execution $output --horizon 100 --run-manifest $manifest --audit-index $audits
python "$analysis/report.py" $output
~~~

程序交叉核验两份清单中的处理、种子、attempt 与运行目录，并记录本次输入的哈希。公开版去除了原主机绝对路径，其中运行目录用相对标识表示。阶段 1 回放检查了 24 个重复中的 240 条丰度记录、240 条出生／招募记录和 168,712 个等位频率单元，均与原有汇总一致。另使用实际 100 代审计通过的运行检查长账本读取，并检验技术截断后真实已知灭绝与未知结局能分开报告。
