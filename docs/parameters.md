# v0.1.13 参数、输入与证据

本版参数为理论假设，未按自然系统标定，也未按模拟共存、专化或成种结果拟合。
方程、适用范围见[模型](model.md)，本次科学修改理由见[非重叠世代设计](nonoverlapping_generations.md)。
v0.1.12 的化学、遗传、识别、摄入和耐受参数保持，旧版本完整保存在冻结源码中。
原0.1.11逐字段表及文档完整保存于Git提交fd9ba73和冻结源码包；当前[参数清单](parameter_inventory.csv)
从当前默认方案展开，包含参数、单位、来源、证据地位和源表哈希。
所有方案、共享模型参数、来源及分析阈值都集中在[主 YAML](../evo_sim/models/plant_insect/config.yaml)。
运行时从 `scenarios` 选择方案，`extends` 引用同一文件内的父方案。

## 输入与遗传

默认方案 `current` 有十种植物类型各20株、200只H1、五轮，有虫与无虫各4重复，双方突变关闭。
`current_base` 保留启用与关闭突变的对照，`review_diagnostics` 是300轮设计。

物种、竞争系数、QTL 位点、等位效应、创始频率和参考性状均直接写入 YAML。
`input_sources` 中的仓库相对路径和按 LF 换行计算的 SHA-256 用于追溯 `inputs/current/` 的原始表格。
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

## 摄入与化学处理

下表记录 v0.1.13 的参数。v0.1.14 的拟合参数和来源字段见[拒食和招募](psm_antifeedant_design.md)。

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

在[主 YAML](../evo_sim/models/plant_insect/config.yaml) 的 `pieris_brassicae_oenin` 方案中，
实验拟合值使用原单位记录。运行时由 YAML 的 `parameters.chemical_processing.feeding_response`
提供取食与招募参数。原始观测和拟合结果 CSV 用于复核，模拟与独立审计均从配置读取参数。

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
