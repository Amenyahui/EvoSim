# v0.1.14 基于剂量反应数据的幼虫取食与招募

本次科学修改要求独立标定拒食和营养招募。默认入口继续执行已发布的
v0.1.13。v0.1.14 要求两条曲线的拟合参数和数据出处。
[主 YAML](../evo_sim/models/plant_insect/config.yaml) 的 `pieris_brassicae_oenin` 方案
保存拒食曲线的运行字段。实验单位下的拟合结果记录在参数表。模型 PSM 轴和浓度换算尚缺，招募参数也未标定。
拟合条件和准确出处见[参数表](parameters.md#v0114-拒食与招募标定)。

## 拒食与摄入

借用 [Ritz 等（2015），式 2](https://doi.org/10.1371/journal.pone.0146021)
的对数逻辑斯蒂剂量反应。在上下渐近值分别为 1 和 0 的设定下，
有参考摄入量 M 的幼虫对经标定的一个 PSM 轴 C 的取食需求为
`d = M / (1 + (C / EC50)^b)`。EC50 和 C 使用同一模型轴单位，b 必须为正。
浓度归零时 d=M。同株比例分配给出实际摄入 x，植物消费和化学剂量按 x 计算。

用均质、充足的处理食物和对照食物，在固定窗口内进行无选择试验，测量
实际摄入并拟合相对摄入。可参考 [Díaz 等的摄食抑制指标与剂量系列](https://doi.org/10.3390/molecules28030975)
和[南方黏虫的无选择试验](https://www.scielo.cl/scielo.php?pid=S0718-34292015000400009&script=sci_arttext)。
选择试验只提供测量方法的先例。单轴曲线适用于已验证的化合物、虫群和背景条件。
推断两个化合物的混合效应需要相应的混合处理数据。

## 营养与按期招募

在无额外受试 PSM、营养组成固定的限食试验中，记录固定窗口实际摄入及
是否在规定日期前羽化。用相同的对数逻辑斯蒂函数族拟合递增曲线
`N = upper / (1 + (midpoint / (x/M))^slope)`，零摄入时取曲线极限 0。
midpoint 为半最大营养招募所对应的参考摄入比例，upper 为拟合上限。
[Gols 等（2022）](https://doi.org/10.1111/eea.13192) 的限食研究支持这一生物路径。
[Legault 与 Kingsolver（2020）](https://doi.org/10.1086/709503) 的发育模型
提供固定期限内发育是否完成的机制依据。这两篇文献提供机制依据，
曲线形状来自 Ritz 等的统计模型，具体参数需要匹配的羽化时间和实际摄入数据。
摄入后毒性和抗营养可用实际摄入匹配的含 PSM 和无 PSM 处理独立估计。
v0.1.14 对非零化学存活惩罚要求提供拟合该惩罚及其剂量模型的实证来源。
只标定了取食和营养时，将两组化学惩罚权重设为零。

## 配置与验证

在继承现有配置的实验文件中指定 `parameters.model_version: 0.1.14`，
将 `chemical_processing.nutrition_exponent` 设为空值，并提供以下拟合结果：

- `chemical_processing.feeding_response.antifeedant` 包含 `axis`（PSM1 或 PSM2）、
  `ec50`、`slope` 和 `source`（可追溯的 HTTPS 论文或数据链接）。
- `chemical_processing.feeding_response.recruitment` 包含 `midpoint`、`slope`、
  `upper` 和 `source`。拟合数据应与模拟虫群、取食窗口和参考摄入定义匹配。
- 启用非零 `toxicity_weights` 或 `antinutrition_weights` 时，设置
  `chemical_processing.provenance.kind: empirical_fit` 及实证拟合的 `source` 链接。
  仅运行已标定的取食和营养曲线时，两组权重均设为 `[0, 0]`。

无限资源反事实仍以拒食后需求为摄入量。创始个体按单只幼虫与实际植物库存计算。
生产和审计使用同样的输入，各自计算并核验实际摄入、招募和固定寄主参考面板。
旧草案的数值及参数无法归入本版，旧验证记录不用于证明新机制。
