# v0.1.12 参数、输入与证据

本版参数为理论假设，未按自然系统标定，也未按模拟共存、专化或成种结果拟合。
方程、适用范围见[模型](model.md)，科学修改理由见[设计](model.md#ecology-v0112-design)。
原0.1.11逐字段表及文档完整保存于Git提交fd9ba73和冻结源码包；当前[参数清单](parameter_inventory.csv)
从当前默认配置展开，包含新参数、单位、来源、证据地位和完整输入CSV的哈希；
其他配置的差异以各YAML及其继承关系为准。

## 输入与遗传

默认 `configs/current.yaml`：十植物类型各20株、200只H1、五轮、有虫与无虫各4重复，
双方突变关闭；`current_base.yaml`保留启用突变与关闭突变的对照；
`review_diagnostics.yaml`是300轮独立设计，配置存在不表示已运行。

输入CSV位于 `inputs/current/`。植物顺序PSM1/PSM2/Z/VOC1/VOC2（5维），
昆虫顺序EI1/EI2/muI1/muI2/EA1/EA2/muA1/muA2/G1raw/G2raw（10维）。
CSV effect/target/mutation_mean/mutation_sd均有10列，植物只填前5列，其余留空。
原位点ID `plant_x_N_*`、`plant_x_S_*`、`plant_x_V_*`分别作用PSM1、PSM2、VOC2，
沿用ID不代表旧三轴映射；新增Z、VOC1及G位点有明确名称。
默认每轴2QTL、同轴0/10cM、轴间独立；targets可包含多个轴，不强制遗传相关。

| 参数 | 当前值 | 单位/意义 | 证据地位 |
| --- | --- | --- | --- |
| phenotype_map.effect_scale | 0.5 | 等位效应到归一化坐标的缩放 | 理论假设 |
| phenotype_map.bounds | [0,1] | 原发坐标边界 | 理论假设 |
| background | plant五个0、insect十个0 | 加性背景 | 理论假设 |
| 各位点mutation_rate | 0.01 | 每传递QTL拷贝、每出生后代 | 理论假设，非核苷酸率 |
| mutation_mean / mutation_sd | 0 / 0.02 | 目标坐标等位效应增量 | 理论假设 |
| 新Z、VOC1、G原始中心 | 0.5 | 归一化原发坐标 | 理论假设 |
| 创始频率、效应偏差 | 各0.5，中心/2±0.025 | 每轴两QTL、独立抽拷贝 | 理论假设 |
| G功能权重 | 2*raw-1 | [-1,1]综合接触响应 | 理论假设，非GR表达 |

保留旧PSM1/PSM2、VOC2和八个昆虫坐标的输入效应中心，没有根据新模拟结果反向调整。
SLiM 5.2双亲遗传及标记重组算法不变；新增位点导致抽样和轨迹不与旧协议相同。

## 摄入与化学处理

| 配置项 | 当前值 | 单位与含义 | 来源/限制 |
| --- | --- | --- | --- |
| chemical_processing.dose_scale | [1,1] | 抽象化学负荷/可食资源量；与归一化PSM相乘 | theoretical_placeholder |
| processing_scale | [1,1] | 每处理表型、每窗口的抽象负荷容量 | theoretical_placeholder |
| toxicity_weights | [1,1] | 每轴残余负荷的逆单位危害系数 | theoretical_placeholder |
| antinutrition_weights | [0.1,0.1] | 每轴摄入负荷的逆单位危害系数 | theoretical_placeholder |
| nutrition_exponent | 1 | 正摄入的g指数；0为移除营养不足对照 | theoretical_placeholder |
| contact_response.intercept | 0 | 接触logit截距，无量纲 | theoretical_placeholder |
| contact_response.slope | 1 | 签名接触权重与归一化PSM的logit缩放 | theoretical_placeholder |

剂量为x*PSM*dose_scale，已处理负荷为min(dose,I*processing_scale)。
抗营养作用按全部摄入负荷计算，不默认被处理模块消除。不同轴可独立指定权重。
所有上述数值均要求非负有限值（接触截距允许负值），provenance必须声明理论来源。
相关生理实验只支持区分终点，不标定此处数值，参考文献及解释见模型文档。

### v0.1.14 拒食与招募标定

<a id="antifeedant-recruitment-design"></a>

#### 剂量反应模型与配置

本次科学修改要求独立标定拒食和营养招募。默认入口继续执行已发布的
v0.1.13。v0.1.14 要求两条曲线的拟合参数和数据出处。
[主 YAML](../evo_sim/models/plant_insect/config.yaml) 的 `pieris_brassicae_oenin` 方案
保存拒食曲线的运行字段。实验单位下的拟合结果记录在参数表。模型 PSM 轴和浓度换算尚缺，招募参数也未标定。

##### 拒食与摄入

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

##### 营养与按期招募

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

##### 配置与验证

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

## 植物与成本

| 配置项 | 当前值 | 单位/解释 | 证据地位 |
| --- | --- | --- | --- |
| background_mortality_rate | 0.01005033585350145 | 每昆虫代背景危害 | 理论假设 |
| defoliation_mortality_rate | 0.13862943611198905 | 每昆虫代、单位实际损伤的附加危害 | 数字保留，定义改为X/B_before，未标定 |
| resource_recovery_rate | 0.6931471805599453 | Z=0或无取食时每代基础恢复率 | 理论假设，数值保留 |
| tolerance_recovery_rate | 0.6931471805599453 | 每代、单位Z与消费容量比例X/K乘积的恢复率增量 | 理论假设，数值保留 |
| newborn_resource_fraction | 0.25 | 新生株初始资源/K | 理论假设 |
| plant_cost | 0.125 | 每单位PSM合成投入的母源折减 | 理论假设 |
| voc_cost | 0.05 | 每单位VOC合成投入的母源折减，两轴均收费 | 理论假设 |
| insect_cost / sensory_cost | 0.125 / 0.05 | 处理表达/嗅觉表达母源成本 | 理论假设 |
| 耐受固定成本、额外处理成本 | 无 | 不自动收费，不重复收费 | 本版范围 |

取食前资源、取食后资源和恢复后资源分开记录；恢复后资源进入当轮植物繁殖。
无食害的低资源新株只受背景死亡，不被误判为食害；Z不直接改变存活或PSM。
恢复率为 r0+rZ*Z*(X/K)，死亡危险率仍为 mu0+muD*(X/B_before)。
两个损伤尺度不能互换；本次未改变任何系数数值或增加参数。

## 保留的人口、空间与实现参数

默认十类型K=10、dmax=1，单位为归一化可食干生物量/幼虫窗口；
基准CSV的双植物小示例K=1。植物lambda=2提案/合格幸存母株/轮，
昆虫lambda=4潜在卵/有配偶雌虫/轮。10×10周期网格、当前十类型情景每格10个建立位点（共1000个；原300位点作为历史基线，双植物基础配置仍为每格3个）、
寄主搜索/交配半径2、植物/昆虫扩散半径1、候选上限8、性别概率0.5，均为理论设置。
扩大建立位点是用户批准的空间容量对照，用于考察原300位点限制的作用；不是实测容量或按共存结果拟合的参数。
嗅觉宽度及处理宽度0.25、idle=.1、sensory_half=.2、valence=[1,-1]，仍为固定功能近似。
资源容量、配偶资格、建立抽签、无移民/种子库及世代重叠规则保留。
max_individuals=5000、max_alleles=100000、基因型缓冲值4000000是计算保护，不是生态密度调节。批次运行逐代提交完整记录后重置缓冲计数；直接调用内存模拟接口时仍使用累计记录预算。数值保持不变。
历史结果不重算、不覆盖；参数改变须更新配置、本文及对应测试。
