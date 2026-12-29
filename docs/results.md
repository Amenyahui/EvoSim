# 输出、审计与绘图

当前协议为模型0.1.13 / slim-qtl-6 / expression-tuning-contact-3 / nonoverlapping-dose-tolerance-lifecycle-3。
原始文件名及个体/事件/阶段键保留，但下述列的科学意义已经修改；
旧0.1.11/0.1.12结果须使用冻结源码解释，不能以新读者重算；本次设计见[非重叠世代说明](model.md#nonoverlapping-generations)。
[模型](model.md)、[参数](parameters.md)和[科学修改设计](model.md#ecology-v0112-design)给出定义。

## 运行、审计和汇总

```powershell
python -m evo_sim --scenario current
python -m evo_sim.models.plant_insect.audit --input <batch> --require-success --min-transitions 1
python -m evo_sim.models.plant_insect.analysis.summarize_lifecycle --input <batch> --sensitivity
python -m evo_sim.models.plant_insect.analysis.summarize_qtl_run --input <batch>
```

开发输出默认创建全新的 `codex/validation/v0.1.13/run<N>/`，不覆盖已有路径。
正式科研实验仅在用户明确安排时写results/。原始记录由审计独立重建后用于分析，
汇总位于data/summary，不修改metadata或原始文件。完成执行、达到期限、有限期限存续和
稳定共存是不同判断；计算保护中止之后保持unknown，不能填零当作灭绝。

### 输入表快照

每次重复目录下的 `inputs/` 含该方案所选输入表的原字节副本。`metadata.json` 的 `input_sources` 保存实际选用的来源路径、副本路径和 SHA-256。外部实验的来源路径按声明文件所在目录解析。副本同时列入 `output_sha256`，审计读取结果目录核对，源表之后可以修改或移走。有效模拟参数仍保存在 `metadata.json` 的 `config` 中。

### 长程批次记录

批次运行使用 `generation_stream_v1`：每次步进成功后将观察、出生（包括死亡幼虫）、
亲代贡献、遗传传递与快照写入独立暂存块，写完标记提交，再清除内存中的已保存记录。
终止后逐块合并为原有 CSV、逐代快照和兼容 NPZ，计算文件哈希后发布完整重复目录。
异常中止可保留 `.pending` 中的已提交块，目前不支持自动续跑。
`stored_genotype_values` 仍记录累计落盘值；4000000 上限改为单次转换的缓冲预算，
包含当前快照、全部出生与下一代快照。等位基因目录、突变历史和 SLiM 调用摘要仍保留于内存，
受原有等位基因预算约束；独立审计仍会读取整个重复的数据，超长运行的审计内存优化另行处理。
直接调用 `simulate` 的默认内存接口不变，历史文件无需迁移。

## 新生态记录

| 文件与字段 | v0.1.13意义 |
| --- | --- |
| snapshots.plant_chemical_traits | 五列PSM1、PSM2、Z、VOC1、VOC2 |
| snapshots.insect_module_traits | 十列，末两列是[0,1]接触坐标；签名权重2*raw-1 |
| oviposition.contact_plant_ids | 每卵实际接触植物的有序JSON列表，最多候选数次 |
| contact_probabilities / contact_accepted | 对应接触接受概率及Bernoulli结果，拒绝后继续剩余候选 |
| larvae/events.d、x、g | 实际食物需求dmax、分配量、x/dmax；I不参与需求计算 |
| dose_1/2 | x*PSM*dose_scale，抽象负荷 |
| processing_capacity_1/2 | I*processing_scale，摄入后处理能力 |
| processed_1/2、residual_1/2 | min(dose,capacity)、dose-processed |
| antinutrient_1/2 | 本版等于全部摄入剂量，独立于处理能力 |
| nutrition_survival / toxicity_survival / antinutrition_survival | 三项无量纲存活分量 |
| W_insect | 三项存活分量的乘积，不再等于g |
| q / reference_q / q_unlimited | 足量食物、无竞争时的化学存活测定，不再是min(I/D)或需求乘子 |
| plants.R、X、resource_after_feeding | 取食前资源、实际消费、取食后资源 |
| defoliation | X/R，R=0时0；不再是1-post/K |
| tolerance_Z、recovery_rate | 遗传耐受坐标及基础恢复率+Z系数*Z*(X/资源容量K) |
| resource_after_recovery | 存活到当代繁殖的植株恢复后资源，未存活为NA |
| resource_next / microsite | 兼容列，恒NA；没有亲本资源跨代保留或空位上限 |
| W_plant、parents.F_i、parents.phi_i | W=S*F*phi；F基于恢复后资源与成本；phi为局部密度因子 |
| populations.N_retained / N_next | 植物N_retained恒0，N_next=N_offspring；昆虫仍为存活幼虫招募数 |
| plant_proposals.established | 所有密度调节后子代均为true，不再执行空位抽签 |

outside嗅觉外部选项可在接触前终止搜索；forced仍执行接触接受。
contact_plant_ids与候选列表不同，不把未接触植物写成接触拒绝。
拒绝卵无出生子代ID，不计算其虚构幼虫表现。

阶段键维持：亲本/幼虫资源轮t，出生遗传记录generation=t+1，
reproduction_round=t、adult_cohort=t+1。连接事件需case/replicate及个体类群/ID，
两类群ID可能相同。植物offspring是下一代全部植物，两类群相邻世代ID均不相交。
原plant_microsite快照数组不再输出；父代resource_next保留为空以避免跨代资源含义。

参考p为等机会固定面板中第一次嗅觉接近概率乘接触接受概率，
不是完整重试后的最终产卵分布；不强制母虫偏好与后代表现匹配。
谱系、亲本贡献、预设兼容池与生殖隔离分析规则不变，标签不等于新物种。

## 诊断输出与解释

`sensitivity_runs/trajectories/diagnostics/survival.csv`保留已有结果分类。
幼虫预期招募为sum(W_insect)，实际为存活计数。无幼虫时比例为NA。
植物 `plant_survived_to_reproduce` / `plant_survival_fraction` 是繁殖前存活计数及比例；
`plant_losses` 为繁殖前死亡，`plant_cycle_losses` 为世代退出总数，当前等于轮初植物数。
`plant_cycle_replacement_fraction` 为新子代数/世代退出数，`plant_retention_fraction` 恒0；
`plant_resource_next_retained` 为老株保留资源合计，恒0，不是下一代植物资源总量。
植物阶段图展示繁殖前存活比例，避免将完整世代退出画成繁殖前全灭。
资源耗尽率仅在R>0植物中计算，受攻击耗尽率再限制herbivore_load>0；分母单列，
耗尽容差1e-12*R。未启动、审计失败和计算停止保持区别。
plant_start_deficit_mean加plant_consumption_capacity_fraction_mean等于
plant_post_resource_deficit_mean；它不再等于实际defoliation。

`trait_variance_partition.csv`以各类型个体数加权，将原发坐标及已记录D/I的总体方差
拆成类型内和类型间方差，ddof=0、单位为相应性状单位平方。
不把这些描述性方差当作加性遗传方差、遗传力或跨物种进化速度。
输入哈希和解释写入summarize_qtl_run_metadata.json。

A–E绘图入口仍针对P1/P2及mutation_off/qtl_mutating对照；B图改用独立PSM/VOC轴、
加入接触坐标，不能把第三植物轴Z画成VOC。F–H谱系分析与--sensitivity入口保留。
新protocol不支持直接读取0.1.11/0.1.12历史输出。

## 竞争、种群阶段和遗传反馈

`metadata.json` 同时记录输入竞争矩阵、实际矩阵、同质系数来源及创始暴露计算。
昆虫阶段分解由 `evo_sim.models.plant_insect.analysis.experiments.demographic_decomposition`
读取已提交账本，报告雌虫比例、交配、潜在卵、接受卵及幼虫招募。分母为零时输出缺失值和原因。

冻结创始库处理的 `founder_genotype_panel.csv` 和 `genetic_feedback_ledger.csv` 记录库及替换。
替换前的 SLiM 传递记录保留用于审计。遗传贡献字段以缺失值和原因标识无实际遗传传递的情形，
并保留生态亲缘角色及招募计数。字段含义见[冻结创始库协议](model.md#founder-genetic-feedback)。

## 非重叠世代实现验证（2026-12-04）

本次是用户授权的生活史与密度制约修改，机制边界见[设计](model.md#nonoverlapping-generations)。
修改前 `74ef150` 原版143组测试通过；完整源码、输入及SHA256在
`codex/history/before_nonoverlap_74ef150/`，未改写历史结果或共享标签。

[小规模对照](../codex/validation/v0.1.13/run1/development_batch/validation_endpoints.csv)
包含两个种子、有虫突变关/开及无虫对照，共6次三代运行，全部完成。
[独立审计](../codex/validation/v0.1.13/run1/development_batch/audits/integrity_audit.json)
通过18次转移、859条子代记录和70个突变事件，资源超用及相对收支误差均为0。
三代终点植物36–75株；有虫重复昆虫仅0或1只，不能作为长期共存的证据。

[固定相遇条件比较](../codex/validation/v0.1.13/run1/insect_preservation.json)
在两个种子下逐项确认首代昆虫事件、选择、取食、存活、子代、传递、突变和快照
与修改前完全一致；这不要求后续世代或默认空间初始化下的新旧轨迹相同。
[机制核对](../codex/validation/v0.1.13/run1/preserved_mechanisms.json)确认保留的遗传、
化学、防御、识别、取食和恢复计算主体不变。
[独立安装包检查](../codex/validation/v0.1.13/run1/installed_package_check.json)
完成安装目录导入、真实SLiM调用及单代审计，wheel含全部14个CSV及原SLiM脚本。
上述检查属于软件实现与数学一致性验证，不是经验标定或生物学有效性的证明。

## 容量尺度补偿诱导项修正（2026-11-13）

用户授权在 `934eb07` 基础上将恢复率改为 `r=r0+rZ*Z*(X/K)`。
死亡风险仍使用 `H=X/R`（R=0时H=0），恢复后资源仍为
`K-(K-post)*exp(-r)`；恢复后的资源继续支持植物繁殖。
不增加科学参数、不改变任何参数原值，不更改其他生态方程或SLiM。
推导及预期后果见[设计说明](model.md#capacity-scaled-tolerance)。

固定K时，Z额外恢复量满足 `0<=ΔZ<=exp(-r0)*rZ*Z*X`，小消费极限趋近0。
死亡率依旧能对“库存很低、相对损伤很高”的情况作出响应。
不额外添加“不得超过无食害对照”之类的恢复量截断；大损伤按原指数恢复式计算。

元数据 `plant_recovery_rule=capacity_scaled_damage_v1` 标记本次规则。
新审计器要求该标记，避免把相同软件版本下的旧方程记录按新方程重新解释。
这只是记录协议标识，不是新参数。修正前完整源码、输入及校验位于
`codex/history/before_capacity_scaled_tolerance_934eb07/`。

定点测试覆盖无食害、同X/K但不同X/R、同损伤不同Z、小消费极限和大损伤的指数响应。
在K=1、R=X且Z=0.5时，Z相对Z=0（相同post）的额外恢复实测为：

| X/K | 额外恢复ΔZ | 死亡所用X/R |
| --- | --- | --- |
| 1e-3 | 1.7325677e-4 | 1 |
| 1e-6 | 1.7328677e-7 | 1 |
| 1e-9 | 1.7328672e-10 | 1 |

额外恢复收敛至0，但上述各点仍承受相同的相对食害死亡危险率。
R=0.8、X=0.6、K=1时，Z=0与Z=1分别恢复至0.6和0.7360984，死亡概率均为
0.892238；这验证补偿与损伤死亡分开计算。当前系数下这个例子没有超补偿，
代码也没有加上相对无食害对照的硬上限来排除其他条件下的超补偿。

[短程实现核验](../codex/validation/v0.1.12/capacity_scaled_tolerance_934eb07/verification.json)
以原有基线、关闭突变、无虫、全接触拒绝四情景各2重复、3轮运行，8次均完成，
独立审计24次转移通过。486条植物事件中44条发生取食，逐条重建恢复率X/K及
死亡率X/R，资源超用与相对收支误差均为0。原样重复的第二批8次运行也通过审计，
全部原始输出哈希相同。[边界结果](../codex/validation/v0.1.12/capacity_scaled_tolerance_934eb07/boundary_results.json)
保留原始数值；没有以种群存续或特定方向为验收标准。

完整 `python -m tests` 已执行，[142组通过](../codex/validation/v0.1.12/capacity_scaled_tolerance_934eb07/tests_complete.log)。
Ruff检查及119个Python文件的格式检查通过；[验收断言与源码定位](../codex/validation/v0.1.12/capacity_scaled_tolerance_934eb07/acceptance_checks.json)
覆盖各项数学边界。全部数值参数核对与修正前一致，下方历史核验数值未改写。

## 历史a89dcb8双向自然选择机制核验（2026-11-13）

本节保留 `934eb07` 时恢复诱导量X/R下的实际结果；当前X/K规则须使用上节说明，
不能将本节的超补偿数值视为新规则运行结果。旧审计使用上述冻结源码。

科学基线为 `a89dcb87f8670df249725848f3c7fde047eedb03`。后续提交 `6936ec5`
已修正卵量元数据，`c7569a0` 已增加遗传变化分解；本次复用并核验它们。
核心生态方程、SLiM、QTL架构、输入表及参数配置与基线相同。
这是机制测试与分析验收，不是正式长期实验，也不以共存或专化作为通过条件。

### 对照方法与断言

[基线反事实测试](../tests/scientific/test_baseline_counterfactuals.py)使用输入CSV中已有的
等位基因；每次只替换一位母本的一个QTL的两个同源拷贝，其余亲本、非目标坐标与环境
固定。默认突变开关、突变率、等位基因效应、成本、恢复率和基础繁殖系数λ均未调整。
具体配置为已有的 `config.yaml` 的 `current_base`（λP=2、λegg=4、突变启用），
不是默认十类植物实验；本次只在该配置下构造最小个体对照。
同大小的遗传见证配对使用相同双亲角色、SLiM种子和子代数，验证目标坐标差异传递，
同时验证非目标子代坐标相同。母本目标差异为0.05，对共同低值父本的子代差异为0.025。
突变保持启用，突变前与突变后的频率分开记录。

种群规模缩至3个亲本，固定一个共同父本与一个背景母本。
植物提案在相邻空斑块建立，使用原有有限微位点，不关闭建立约束。
受控Poisson抽样使用解析逆CDF，均值仍为配置中的λ乘以实际繁殖乘子。
为检查路径可达性，共同事件阈值取在两个预测概率之间；这种分离阈值会突出条件效应，
不是随机重复样本，不能据此估计典型效应大小或自然选择强度。
寄主选择和幼虫存活分别用共同的事件阈值，避免搜索长度改变造成随机流错位。
嗅觉子检查固定接触成功，G子检查以已经接触为条件；第一步嗅觉接近概率
不能当作包含拒绝和重试的最终产卵概率。
表中的实际贡献均指目标母本的二倍体个体当量：母源子代数/2；共同父本另行计数。

以下数值来自[逐项预测、实际结果与断言JSON](../codex/validation/v0.1.12/bidirectional_selection_a89dcb8/counterfactuals.json)。
状态“通过”表示预测、边界、贡献与遗传传递断言通过，不表示生物学经验验证。

| 反事实 | 理论预测 | 实际结果（低→高目标坐标） | 核心断言与状态 | 实现证据 |
| --- | --- | --- | --- | --- |
| PSM1：0.30→0.35 | 固定损伤时成本增加；负G使接受率降低；剂量增加可提高残余毒性 | 接受率0.480011→0.478763；幼虫存活0.921801→0.879369；植物W 0.622651→0.618113；建立贡献0.5→0 | 仅PSM1改变；剂量与残余负荷增大；母源贡献减少。通过 | [成本](../evo_sim/models/plant_insect/biology/plants/defense.py)、[接触](../evo_sim/models/plant_insect/biology/insects/host_selection.py)、[摄入后处理](../evo_sim/models/plant_insect/biology/insects/feeding.py) |
| VOC1：0.45→0.50 | 当前感觉背景下接近概率提高；取食重分配与VOC成本共同改变植物贡献 | 接近目标概率0.425305→0.429348；同一阈值将卵从其他植株转到目标；植物W 0.848925→0.467165；建立贡献0.5→0 | PSM、Z固定；同一随机事件改变寄主和损伤；实际贡献改变。通过 | [气味得分](../evo_sim/models/plant_insect/biology/traits.py)、[选择](../evo_sim/models/plant_insect/biology/insects/sensory.py)、[植物繁殖](../evo_sim/models/plant_insect/simulation/stages/plant_dynamics.py) |
| Z：0.45→0.50 | 无损伤不增加恢复；相同正损伤提高恢复但不改变死亡率 | 无损伤、R=0.25时均恢复至0.625；R=1、X=0.5时恢复0.786101→0.789776；植物W 0.622651→0.625562；建立贡献0→0.5 | 无损伤响应为0；恢复符合解析方程；相同损伤的死亡概率相等。通过 | [损伤与恢复](../evo_sim/models/plant_insect/biology/plants/demography.py)、[恢复后繁殖](../evo_sim/models/plant_insect/simulation/stages/plant_dynamics.py) |
| I，经met_E1：0.337483→0.387483 | 子代I提高，固定摄入下残余毒性降低；母虫另有表达成本 | 子代I第一轴0.316390→0.339060；存活0.250316→0.256060；出生贡献均0.5，招募贡献0→0.5；母虫F 0.812833→0.806583 | 需求、剂量和本轮损伤不变；零PSM时两者存活均1；出生与招募分开。通过 | [I映射](../evo_sim/models/plant_insect/biology/traits.py)、[化学存活](../evo_sim/models/plant_insect/biology/insects/feeding.py)、[招募](../evo_sim/models/plant_insect/simulation/stages/recruitment.py) |
| 嗅觉：表达0.75→0.80；调谐0.05→0.10 | 两者均可改变寄主分配，但仅表达改变繁殖成本；方向取决于环境 | 表达使目标接近率0.668166→0.677285，招募贡献0→0.5；调谐使该概率0.668166→0.666337，招募贡献0.5→0；调谐的F不变 | PSM、G、I固定；共同选择/存活阈值；VOC=0时嗅觉行为差异消失。通过 | [感觉映射与成本](../evo_sim/models/plant_insect/biology/traits.py)、[嗅觉概率](../evo_sim/models/plant_insect/biology/insects/sensory.py) |
| G1_raw：0.45→0.50 | 对当前正PSM1，接触接受率增加；不改变表达成本或幼虫取食 | 接受率0.480011→0.487503；固定接触阈值使成功产卵0→1，出生贡献0→0.5；PSM1=0时接受率相同 | 嗅觉、I和成本固定；只在雌虫接触阶段产生直接行为作用。通过 | [接触接受](../evo_sim/models/plant_insect/biology/insects/host_selection.py)、[雌虫逐卵选择](../evo_sim/models/plant_insect/simulation/stages/oviposition.py) |

上述已建立的后代均实际调用SLiM生成；逐项JSON保留目标等位基因ID、母本与子代坐标、
突变前配子频率、出生/招募贡献以及留存旧株加入后的下一轮频率。
反事实本身改变了起始目标基因型，因此不能把两分支的终点频率差直接当作选择响应；
选择归因必须使用各自起点和下述分解。

### 双向梯度与跨轮反馈

额外的最小2×2检查区分“影响对方平均存活”与“改变对方相对适合度”。
PSM1由0.30升至0.35时，高I/低I的幼虫相对存活从1.000034变为1.043059。
反向检查中，G1_raw由0.45升至0.50，使高PSM植物/低PSM植物的期望阶段W比值
从0.993182变为0.992711；它移除了高PSM带来的部分接触回避收益。
相对优势可改变而不反转方向，不能要求所有条件产生相反的选择。
两项断言通过；它们支持双向、依赖环境的阶段选择梯度，尚不是长期共同适应证据。

I的当轮取食需求与植物损伤不受I改变。受控的下一轮检查固定潜在性别
（目标子代为雌虫、背景子代为雄虫）与产卵分位数，并以相同寄主接受条件隔离数量通道：
招募差异使下一轮潜在卵0→3、消费0→1，植物存活概率0.99→0.861845。
这是延迟数量反馈的可达性检查，不是新的多代正式模拟，也不是种群平均效应估计。

### Z在低初始资源下的超补偿

设K=1、R=X=ε，则H=1、取食后资源为0。
受害株恢复为 `1-exp(-r0-rZ*Z)`，无食害对照恢复为 `1-(1-ε)*exp(-r0)`。
两者之差为：

`exp(-r0)*(1-exp(-rZ*Z)) - ε*exp(-r0)`。

ε趋近0时，该差趋于正的常数，而非0。原因有两个：相对损伤X/R保持1；
提高的恢复率作用于整个容量缺口K-post，而非仅作用于本轮绝对损失X。

使用现有Z等位基因的高值0.50、ε=1e-6，实际受害恢复0.6464466094，
无食害恢复0.5000005，超额恢复0.1464461094，约为取食量的146446倍。
阶段W也由无食害0.4244629245变为受害0.4777448192，尽管食害死亡风险更高。
ε=1e-3、1e-6、1e-9及Z=0.45、0.50六个边界检查全部通过，恢复量均未超过K。
这里的W仍是阶段代理，不能代替包含配偶、父本贡献和建立竞争的完整适合度。

这属于现有方程允许的显著条件性超补偿，不是浮点算错。
其合理性需要理论或文献支持；本阶段保留方程与数值，不通过调参消除。

### 遗传变化归因与元数据

现有QTL汇总命令增加的 `allele_change_decomposition.csv` 从实际记录计算：

`p_parent → p_parent_weighted → p_gamete → p_birth → p_recruit`。

其中，`p_gamete`使用突变前继承ID；`p_birth`使用实际出生基因型；
`p_recruit`只包括存活子代。植物Birth已是成功建立新株，未建立提案不计入遗传贡献。
来源标签内的分析另外分开父本来源混合与来源内亲代重加权；总体分析不把内部混合
当作全类群频率变化。植物全体下一轮频率同时包括旧株留存：

`p_next=(N_retained*p_retained+N_recruit*p_recruit)/N_next`。

前五个变化分量按 `N_recruit/N_next` 加权，留存分量按 `N_retained/N_next` 加权；
六个分量相加严格对应 `p_next-p_parent`。灭绝后的变化为NA，不补成0。
实际亲代重加权仍包含Poisson波动、配偶与建立抽签，不能直接称为自然选择。

[a89dcb8既有记录的只读重建结果](../codex/validation/v0.1.12/bidirectional_selection_a89dcb8/attribution_verification.json)
通过8次独立审计、24次历史转移，生成2970条分解记录，最大闭合误差
1.01e-16。原始记录和元数据哈希不变，没有重跑正式生态实验。
[分量实例](../codex/validation/v0.1.12/bidirectional_selection_a89dcb8/attribution_examples.json)
包含来源混合、亲代重加权、突变前抽样、突变、存活和旧株留存的非零实例。

旧元数据 `λegg*F_m(I_m)` 已由 `6936ec5` 修正；本次新建零轮初始化结果再次核对，
繁殖乘子明确为 `max(0,1-insect_cost*sum(met_E)-sensory_cost*sum(sense_E))`。
原有生态计算本就使用此式，错误在旧说明文字，不是重复扣除解毒成本的实现错误。

本轮确认的代码说明错误已修复；Z超补偿属于待论证的机制边界；高斯功能映射、
线性成本、logistic接触、完全中和处理部分、独立抗营养危害、性别限制的繁殖成本
仍为未经校准的理论假设。不能用这些断言通过替代经验验证。

本次实际执行的完整 `python -m tests` 为
[139组通过](../codex/validation/v0.1.12/bidirectional_selection_a89dcb8/tests_complete.log)，
包含新增六类检查、Z边界与双向梯度共8组。
Ruff检查及119个Python文件的格式检查通过。完整测试中的短程运行属于既有实现验收，
本阶段未开展正式长期实验。

## 本版验证

2026-11-09 已执行：

- `python -m ruff check evo_sim tests example.py`：通过。
- `python -m ruff format --check evo_sim tests example.py`：114个文件通过。
- `python -m tests`：[完整日志](../codex/validation/v0.1.12/tests_complete.log)116组通过。
  新增的 `tests/scientific/test_ecology_v012.py` 覆盖八项科学验收、接触重试边界、
  固定种子重复和重新散列后的记录篡改拒绝；实际调用SLiM验证新增坐标遗传、重组与突变。
- [最终小规模核验](../codex/validation/v0.1.12/run2/verification.json)：
  基线、关闭突变、无虫和全接触拒绝四情景，各2重复、3轮，共8次运行全部完成。
  [独立审计](../codex/validation/v0.1.12/run2/audits/integrity_audit.json)
  通过24次转移、32个状态、104条幼虫事件、490条植物事件和690条新生记录，
  核对118次突变；资源超用及相对收支误差均为0，`source_matches_current=true`。
  重复运行的基因型与快照一致，接触次数有界、处理能力不改变食物需求，
  分析前后原始记录哈希不变。
- [隔离安装包核对](../codex/validation/v0.1.12/package_final/verification.json)：
  wheel中的99项Python、YAML、CSV与SLiM资源逐项匹配最终源码；
  隔离安装后版本及5/10维配置校验通过。SLiM后端与核心脚本的SHA256与基线相同。

以上均为开发实现核验，未执行本版200/300轮实验、完整参数不确定性分析或经验校准。
新增系数仍是理论假设；抗营养负荷本版等于摄入剂量，不假定处理模块消除该效应。
不根据短程存续声称长期共存、共同适应或物种形成。

<a id="current-validation"></a>

## 历史0.1.11 实施验收

[最终测试日志](../codex/validation/v0.1.11/tests_release_final.log)109组assert测试通过，包含全局跨初始标签双亲遗传、重组与突变、资源耦合繁殖、留存基因型不变及篡改拒绝；Ruff检查和格式检查覆盖74个Python文件。植物的`W_plant`诊断与亲本`W_i`均为`S×max(0,1−C)×B_post/K`，不把恢复后的资源用于本轮母源产出。

[最终默认批次](../codex/validation/v0.1.11/run3/data/run_status.csv)为有虫/无虫各4重复、每次5轮；[严格独立审计](../codex/validation/v0.1.11/run3/audits/integrity_audit.json)通过8次运行、40次转移、7744条幼虫记录和11081条植物记录，资源超用及相对收支误差均为0，`source_matches_current=true`。[机制核对](../codex/validation/v0.1.11/run3/validation_mechanisms.json)确认留存植株基因型逐轮不变、繁殖乘子与食后资源一致，并观察到1094个跨初始来源标签的已建立植物后代。[终点表](../codex/validation/v0.1.11/run3/validation_endpoints.csv)保留全部重复；这些短程结果不验证长期共存或互相适应，也未运行200轮正式实验。

[植物资源图](../codex/validation/v0.1.11/run3/figures/sensitivity/sensitivity_resource_plants.png)及其他敏感性诊断已生成PNG/PDF/SVG并检查显示。每坐标的[性状均值逐轮变化](../codex/validation/v0.1.11/run3/data/summary/trait_change_per_round.csv)按同类群相邻快照均值之差计算，单位为归一化性状/轮；[定义和输入指纹](../codex/validation/v0.1.11/run3/data/summary/trait_change_metadata.json)随表保存。变化含选择、传递、漂变和留存组成变化，不当作相互适应证明；不把3维植物和8维昆虫合成一个未经标准化的速度排名。默认该对照关闭新突变，突变启用机制由独立遗传测试检查。

[安装包核对](../codex/validation/v0.1.11/package_release/verification.json)检查了全部21项YAML、CSV和SLiM资源，并在隔离安装目录用默认配置完成零轮初始化。简化前104项源码、配置、输入及测试已冻结并核对SHA256，历史结果与元数据未改写。所有本次产物均位于`codex/validation/`，属于开发验证。

<a id="ten-plant-types-results"></a>

## 历史0.1.10十类植物—昆虫互作

以下均为历史0.1.10，与现行全局植物异交和每轮繁殖规则不同。十类历史情景的原配置和运行入口保存在冻结包中，须用冻结源码读取，不能以当前同名配置重跑并视为原协议。

正式科研实验须用户明确安排并显式使用`--out results/...`。计算保护停止或未完成的后续状态为未知，不填为灭绝。已有A–E图针对P1/P2，不可视为十类完整互作结果。

互作按重复和轮次读取`networks.csv`的`plant_species`、`birth_count`、`Q_actual`、`successful_recruits`，分别表示各类植物上的出生幼虫、实际消费量和招募成虫数；用`populations.csv`及终点快照检查各植物池数量，保持全部零、缺失和停止状态。卵选择与拒绝读取`oviposition.csv`；拒绝卵没有被选中的植物类型，不能强行归类。候选出现次数可由该文件的`candidate_plant_ids`与同轮`plants.csv`中的ID/类型匹配，分母为0时为NA。出生或消费占比受丰度、空间相遇、拒绝与竞争共同影响，不能单称为遗传偏好；招募/出生是幼虫条件存活，不是完整成虫适合度。

**本次开发验证。** [30代批次](../codex/validation/v0.1.10/run4/data/run_status.csv)的有虫与无虫各4重复均完成30代；[独立审计](../codex/validation/v0.1.10/run4/audits/integrity_audit.json)覆盖8次运行、240次转移和122560条幼虫事件，资源超用及相对守恒误差均为0。108组测试通过，新配置和四份CSV已检查进入安装包。没有运行正式科研实验。

有虫4重复在第30代的植物总数依次为268、255、265、261株，昆虫为844、825、751、796只；无虫对照4次植物总数均达300株的位点上限。有虫重复1的P10在第27代归零：第24轮繁殖脉冲时只剩1株且没有同池配偶。这个例子不证明所有类型或更长时间都能存续。

[互作概览图](../codex/validation/v0.1.10/ten_types_overview_20261105/interaction_overview.png)和[有虫／无虫种群轨迹](../codex/validation/v0.1.10/ten_types_final_30gen_20261105/population_timeseries.png)保留各重复；[逐类型、轮次和重复的互作表](../codex/validation/v0.1.10/ten_types_final_30gen_20261105/interactions.csv)及[输入指纹](../codex/validation/v0.1.10/ten_types_final_30gen_20261105/metadata.json)随图保存。图中P2和P6的名义初始坐标分别为(.2,.3,.2)和(.6,.3,.2)，只有第一防御轴中心不同；P2上的幼虫补充/出生为74.8%–83.1%，P6为53.7%–59.0%（各4重复的范围）。这只是探索性观测，植物丰度、空间相遇和同株竞争仍可能不同，不是独立控制的因果效应或实测物种结论。

本次只读绘图脚本位于本地验证目录，可对已完成且已审计的同合同批次使用；输出目录须不存在：

```powershell
python codex/validation/ten_plants_visualization_20261105/plot_interactions.py --input codex/validation/v0.1.10/run4 --out codex/validation/v0.1.10/ten_types_new_plots
python codex/validation/ten_plants_visualization_20261105/overview.py --input codex/validation/v0.1.10/ten_types_new_plots
```

<a id="feedback-validation"></a>

## 历史0.1.10 同龄参照验证记录

[完整测试日志](../codex/validation/feedback_implementation_0.1.10/full_tests_after_guards.log)107组通过；Ruff检查与格式检查覆盖72个Python文件。最终wheel已核对包含当前YAML、CSV及SLiM脚本，并在隔离安装目录以默认配置完成零代创始快照检查。所有输出属于开发验证，不是正式科研实验。

[20代实施验收](../codex/validation/v0.1.10/run1/audits/integrity_audit.json)覆盖10个预设情景、每情景2个配对种子，共20次运行和400次转移，全部完成并通过严格审计；无虫对照损伤为0。[敏感性汇总](../codex/validation/v0.1.10/run1/data/summary/sensitivity_runs.csv)仅用于检查20代的阶段与分类，不能当作200代敏感性结果。

[K10基线200代审计](../codex/validation/v0.1.10/run2/audits/integrity_audit.json)显示4次均完成、800次转移通过、最大资源超用和相对守恒误差为0。各运行在200代的植物/昆虫数分别为20/67、28/121、10/36、26/54；[固定期限汇总](../codex/validation/v0.1.10/run2/data/summary/sensitivity_runs.csv)4次均为`coexistence_at_horizon`。这是有限期限人口学结果，不保证长期稳定，也不证明适应或共同演化。预设10情景×4重复×200代完整敏感性设计尚未执行。

为避免重复进行昂贵的逐条遗传重放，上述200代汇总复用已经完成的独立批次审计，并在汇总前重新核验每个运行的全部已记录输出SHA256；具体审计来源和哈希记录在[汇总元数据](../codex/validation/v0.1.10/run2/data/summary/sensitivity_audit.json)。两批模拟结束后修复了当前审计器和敏感性读取器对旧协议失败/空批次的拒绝边界，[源码身份核对](../codex/validation/feedback_implementation_0.1.10/execution_identity_check.json)证实仅这两个读取文件与运行时指纹不同；当时原文及SHA256保存在[读取器副本](../codex/validation/reader_guard_before_fix/SHA256SUMS.txt)。执行生态、遗传和生命周期文件均匹配原指纹。200代批次审计报告的`source_matches_current=false`据实保留；短程批次审计时该字段为true，随后同样发生了上述两个读取器变化。原始metadata均未回写。

<a id="perennial-validation"></a>

## 历史0.1.9多年生协议验证记录

以下是历史0.1.9开发验收，均位于`codex/validation/`，不是正式科研实验；须用[冻结读取包](../codex/history/before_feedback_0.1.10_20261105T095448Z/READ_FROZEN_SOURCE.txt)读取，不能用当前协议重解释旧defoliation。[最终测试记录](../codex/validation/perennial_design/full_tests_final.log)101组通过，71个Python文件的Ruff检查及[最终安装包隔离校验](../codex/validation/perennial_design/package_verification_final.json)通过；包包含60项文件、43个模块和6个配置，wheel SHA256为`f25a9a6ccec8bde9feed45ce5ca0f6748ead66a96c30bc7cdcdadb792918127b`。[短程对照](../codex/validation/v0.1.9/population_checks/validation_endpoints.csv)共6次10代、严格审计60次转移，资源超用和相对守恒误差均为0。[无虫植物对照](../codex/validation/v0.1.9/plants_only_200/data/run_status.csv)两次均完成200代、期末96/97株，严格审计共400次转移通过；这不是昆虫与植物共同存续的证据。

[主200代请求的终点表](../codex/validation/v0.1.9/run1/validation_endpoints.csv)包含全部12个重复：K=10四次昆虫在64/96/166/87代灭绝，前三次植物继续到200代（期末1/96/1株），第四次87代双方全灭；K=30四次在112/119/157/83代全灭；K=100在37/14/13/71代计算截断，37/71为累计基因型保存量限制、14/13为潜在卵数限制。后四次200代结局未知，不并入已知灭绝；不存在已验证的双方200代共同存续重复。

[主批次完整审计](../codex/validation/v0.1.9/run1/audits/integrity_audit.json)已核对全部12次运行、1293次转移、394312条幼虫事件和396590条新生记录，`integrity_status=passed`，资源超用及相对守恒误差均为0。但4次计算截断使`execution_success=false`；另有5次全灭终止，全部运行至少200次转移的要求未满足，故`acceptance_passed=false`。审计中的8次成功终止包含全灭，不表示8次完成200代，更不表示共同存续。

审计读者补上了生产分配器原已存在的舍入预算纠偏重放，未放宽整体容差或改变生态计算。`source_matches_current=false`只来自`audit_lifecycle.py`读取器修复；[执行身份核对](../codex/validation/perennial_design/execution_identity_check.json)确认20次运行的执行源码等于[冻结执行包](../codex/history/perennial_run_0.1.9_20261105/READ_FROZEN_SOURCE.txt)，生态、遗传和空间核未改变。原运行metadata、输出及源码哈希未回写，冻结执行包和最终读取器包的身份分别保留；不得通过改哈希掩盖差异。

只读生成的[200代人口轨迹](../codex/validation/v0.1.9/run1/population_200gen.png)与[短程/无虫对照图](../codex/validation/v0.1.9/population_checks/population_checks.png)保留实际停止代；计算截断后的曲线不补零、不外推。当时的结论是0.1.9实现验收通过、长期共存人口学基线未合格，不能将这些轨迹当成成种实验支持；后续设计见[当前计划](../README.md#current-work)。
