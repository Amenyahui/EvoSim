# v0.1.13 参数、输入与证据

本版参数为理论假设，未按自然系统标定，也未按模拟共存、专化或成种结果拟合。
方程、适用范围见[模型](model.md)，本次科学修改理由见[非重叠世代设计](model.md#nonoverlapping-generations)。
v0.1.12 的化学、遗传、识别、摄入和耐受参数保持，旧版本完整保存在冻结源码中。
原0.1.11逐字段表及文档完整保存于Git提交fd9ba73和冻结源码包；当前[参数清单](parameter_inventory.csv)
包含默认方案的参数、单位、证据地位，以及各输入方案的来源和源表哈希。
[主 YAML](../evo_sim/models/plant_insect/config.yaml) 保存输入表路径、运行参数、方案覆盖值和分析阈值。固定生活史、调度规则和旧接口所需字段由模型协议在载入时补齐。
运行时从 `scenarios` 选择方案，`extends` 引用同一文件内的父方案。

## 实验方案

空间环境采用理论上的 10×10 周期网格，未标定格子的实地长度。下表中的重复数按每个处理计。

| 方案 | 实验目的与处理 | 代数 | 重复 |
| --- | --- | --- | --- |
| current_base | 两种植物各 40 株、40 只昆虫，检查遗传性状表达和调谐。对照开启与关闭双方突变。 | 5 | 1 |
| ten_plant_types | 十种植物各 20 株、200 只昆虫，比较有虫和无虫，突变关闭。 | 30 | 4 |
| current | 十种植物的短期开发检查，比较有虫和无虫。 | 5 | 4 |
| current_200gen | 十种植物与多幼虫的 200 代验证，比较有虫和无虫。 | 200 | 4 |
| current_single_ancestor | 单一植物兼容群，40 株、40 只昆虫。对照开启与关闭双方突变，用于检查遗传和重组。 | 3 | 1 |
| demographic_sensitivity | 十种植物，单株资源容量为 10。比较基准、关闭或减半食害死亡、减半或加倍基础恢复、竞争半径为 0、无虫。 | 200 | 4 |
| initial_conditions | 检查初始空间、种群与资源。植物总数为 20、60 或 100，分别与有虫和无虫处理组合。20 株另设 6 只昆虫组，其余有虫组为 60 只。 | 0 | 4 |
| review_diagnostics | 十种植物的有限期诊断。包括突变开关和无虫对照。空间对照分别把寄主搜索、昆虫交配、昆虫扩散半径增至 5，每组只改一项半径。全局寄主搜索仍最多抽取 8 株候选。 | 300 | 4 |

## 输入与遗传

主 YAML 的 `input_files` 按方案选择以下 CSV，路径相对于主 YAML。表格定义基准值，有虫、无虫等处理对基准值的覆盖留在 YAML。

| 表 | 每行内容 |
| --- | --- |
| species | 一个植物或昆虫类型的基准数量、资源容量或最大取食需求，以及繁殖系数 |
| competition | 一个受体类型与竞争者类型组合的竞争系数 |
| loci | QTL 位点、连锁群、遗传位置、目标性状与突变参数 |
| alleles | 一个等位基因的编号、所属位点和各性状效应 |
| founder_frequencies | 一种初始类型在某个位点、某个等位基因上的频率 |
| reference_traits | 观测参考面板中的编号和五个植物性状坐标 |

每个重复保存实际解析的 CSV 原字节和 SHA-256。参数表另有源表路径和按 LF 换行计算的参考摘要。
植物坐标顺序为PSM1/PSM2/Z/VOC1/VOC2（5维），
昆虫顺序为EI1/EI2/muI1/muI2/EA1/EA2/muA1/muA2/G1raw/G2raw（10维）。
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

### P0-1 植物竞争对照

`plant_competition.mode` 默认为 `maternal_label`，使用植物母源标签的竞争矩阵。
`homogeneous` 对所有标签组合使用同一系数。该模式仅用于理论对照。选择
`alpha0_source: fixed` 时显式填写 `alpha0`。选择 `alpha0_source: founder_exposure` 时，
系数由创始状态的总竞争暴露除以总邻居计数确定，邻居含焦点植株。输入矩阵和实际使用的
系数均记录在运行元数据中。

### P0-3 遗传反馈实验

省略 `genetic_feedback` 时采用常规双亲遗传，有昆虫时对应 E1。显式声明处理时，填写下表的
`protocol_id`、`plant`、`insect`，并设置 `panel_source: founder_snapshot` 和非空的
`provenance` 研究来源。YAML 中的 `'on'`、`'off'` 应加引号。E1–E4 要求初始昆虫总数大于零，
E5–E6 要求初始昆虫总数为零，例如 `insect_sizes: [0]`。

| protocol_id | plant | insect | 初始昆虫 |
| --- | --- | --- | --- |
| E1 | on | on | 有 |
| E2 | on | off | 有 |
| E3 | off | on | 有 |
| E4 | off | off | 有 |
| E5 | on | na | 无 |
| E6 | off | na | 无 |

`genetics.mutation_enabled` 独立控制替换前 SLiM 传递中的突变。关闭遗传反馈的类群进入实际选择的
基因型来自创始库，替换过程中被丢弃的突变仍在审计原账中保留。试验解释及记录格式见
[冻结创始库协议](model.md#founder-genetic-feedback)。

## 摄入与化学处理

下表记录 v0.1.13 的参数。v0.1.14 的拟合参数和来源字段见[拒食和招募](#antifeedant-recruitment-design)。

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

原始数据来自 J. J. A. van Loon（1988），第 6 章，第 157 页表 4，实验 2。实验将大菜粉蝶
（*Pieris brassicae*）五龄幼虫单独饲喂 96 小时，在半合成饲料中添加 0、1、2.5 或 6.25 mM
oenin（锦葵色素-3-O-葡萄糖苷氯化物）。每组 9 只。干物质摄入是原作者用重量法估算的，
计算考虑了呼吸消耗。拟合按原表的组均值标准误加权，采用 Ritz 等（2015）式 2 的对数逻辑斯蒂模型。[摄入原始表](https://edepot.wur.nl/206170#page=157) · [拟合函数](https://doi.org/10.1371/journal.pone.0146021)

| 参数 | 拟合值或状态 | 单位与范围 |
|---|---|---|
| 无添加 oenin 时的参考摄入 | 348.1972 | mg 干物质/只/96 h。用于解释实验拟合 |
| 实验 EC50 | 5.50805 | mM，近似 95% CI 为 4.21288–7.20139 mM。实测范围 0–6.25 mM |
| 拒食曲线斜率 | 1.07084 | 无量纲，近似 95% CI 为 0.81097–1.41397 |
| 模型 PSM 轴、模型单位下的 EC50 | 待标定 | 缺少 oenin 的 mM 浓度与模型坐标的对应关系 |
| 招募半效摄入比例、斜率、上限及来源 | 待标定 | 缺少匹配虫群的实际摄入和按期羽化配对数据 |

参数表保留实验单位的拟合值、置信区间和出处。模型轴、模型单位下的 EC50 及招募参数仍为空。主 YAML 只列可运行的方案。

<a id="antifeedant-recruitment-design"></a>

#### 剂量反应模型与配置

本次科学修改要求独立标定拒食和营养招募。默认入口继续执行已发布的
v0.1.13。v0.1.14 要求两条曲线的拟合参数和数据出处。
oenin 的实验拟合结果记录在参数表。模型 PSM 轴和浓度换算尚缺，招募参数也未标定。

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

在外部实验 YAML 中用 `extends: current` 继承内置方案，并指定 `parameters.model_version: 0.1.14`，
将 `chemical_processing.nutrition_exponent` 设为空值，并提供以下拟合结果：

- `chemical_processing.feeding_response.antifeedant` 包含 `axis`（PSM1 或 PSM2）、
  `ec50`、`slope` 和 `source`（可追溯的 HTTPS 论文或数据链接）。
- `chemical_processing.feeding_response.recruitment` 包含 `midpoint`、`slope`、
  `upper` 和 `source`。拟合数据应与模拟虫群、取食窗口和参考摄入定义匹配。
- 启用非零 `toxicity_weights` 或 `antinutrition_weights` 时，设置
  `chemical_processing.provenance.kind: empirical_fit` 及实证拟合的 `source` 链接。
  仅运行已标定的取食和营养曲线时，两组权重均设为 `[0, 0]`。

保存实验文件后，使用 `python -m evo_sim --config experiment.yaml --out results/experiment` 运行。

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
| plant_competition_alpha 同组/异组 | 0.02 / 0.005 | 局部个体数的倒数；矩阵行受体、列竞争者 | 用户选择恢复v0.1.7理论值，非实测 |
| spatial.competition_radius | 1 | 周期Chebyshev格距，含焦点株、每格一次 | 恢复v0.1.7理论值 |
| plant_cost | 0.125 | 每单位PSM合成投入的母源折减 | 理论假设 |
| voc_cost | 0.05 | 每单位VOC合成投入的母源折减，两轴均收费 | 理论假设 |
| insect_cost / sensory_cost | 0.125 / 0.05 | 处理表达/嗅觉表达母源成本 | 理论假设 |
| 耐受固定成本、额外处理成本 | 无 | 不自动收费，不重复收费 | 本版范围 |

植物和昆虫均非重叠世代，植物亲本存活只表示存活到当代繁殖，不表示跨代保留。
每代取食前植物资源=K，移除 `newborn_resource_fraction` 和 `microsites_per_cell`，
不把前版的0.25或每格位点数继续解释为当前参数。局部竞争CSV为
`competition.csv`、`single_competition.csv`、`ten_plants_competition.csv`，要求完整矩阵。
新增参数来源、单位与标签依赖限制见修改设计；本轮不调整lambda、危害、恢复、
表达成本、毒性/抗营养系数、遗传效应、突变率或传播半径来保证种群存续。

取食前资源、取食后资源和恢复后资源分开记录；恢复后资源进入当轮植物繁殖。
无食害的低资源新株只受背景死亡，不被误判为食害；Z不直接改变存活或PSM。
恢复率为 r0+rZ*Z*(X/K)，死亡危险率仍为 mu0+muD*(X/B_before)。
两个损伤尺度不能互换；本次保留这些系数数值，仅恢复所选的局部密度参数。

## 保留的人口、空间与实现参数

默认十类型K=10、dmax=1，单位为归一化可食干生物量/幼虫窗口；
基准CSV的双植物小示例K=1。植物lambda=2提案/合格幸存母株/轮，
昆虫lambda=4潜在卵/有配偶雌虫/轮。10×10周期网格，局部竞争半径1，不设建立位点硬容量；
寄主搜索/交配半径2、植物/昆虫扩散半径1、候选上限8、性别概率0.5，均为理论设置。
此前每格3/10个建立位点仅属于冻结v0.1.12的历史对照，不能作为当前容量参数使用。
嗅觉宽度及处理宽度0.25、idle=.1、sensory_half=.2、valence=[1,-1]，仍为固定功能近似。
资源容量、配偶资格、无移民/种子库保持；当前为双方非重叠世代，不再执行建立抽签。
max_individuals=5000、max_alleles=100000、基因型缓冲值4000000是计算保护，不是生态密度调节。批次运行逐代提交完整记录后重置缓冲计数；直接调用内存模拟接口时仍使用累计记录预算。数值保持不变。
历史结果不重算、不覆盖；参数改变须更新配置、本文及对应测试。
