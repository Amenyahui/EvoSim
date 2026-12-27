"""Render the frozen analysis summaries as a Chinese report and trajectory figure."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from analyze import CASES

COLORS = ("#006D77", "#458339", "#8657A0", "#D06222", "#4467AC", "#8C636C")


def num(value, digits=3):
    return f"{value:.{digits}f}" if pd.notna(value) else "NA"


def table(headers, rows):
    return "\n".join(
        "| " + " | ".join(map(str, row)) + " |" for row in [headers, ["---"] * len(headers), *rows]
    )


def plot(path, trajectory):
    fig, axes = plt.subplots(2, 3, figsize=(13, 6.4), sharex=True, layout="constrained")
    panels = (
        ("plant", "N_start", "Plants at cohort start"),
        ("plant", "labels_present", "Plant maternal labels present"),
        (
            "plant",
            "birth_vs_founder_allele_tv_founder_weighted",
            "Plant birth vs founder · allele TV",
        ),
        ("insect", "N_start", "Recruited adults"),
        ("insect", "N_birth", "Newborn larvae"),
        (
            "insect",
            "birth_vs_founder_allele_tv_founder_weighted",
            "Insect birth vs founder · allele TV",
        ),
    )
    handles = []
    for ax, (kind, field, name) in zip(axes.flat, panels, strict=True):
        for case, color in zip(CASES, COLORS, strict=True):
            if field not in trajectory or (kind == "insect" and case in {"E5", "E6"}):
                continue
            data = trajectory.loc[trajectory.case.eq(case) & trajectory.kind.eq(kind)]
            for _, run in data.groupby("seed"):
                ax.plot(run.generation, run[field], color=color, alpha=0.16, linewidth=0.75)
            med = data.groupby("generation")[field].median()
            (line,) = ax.plot(med.index, med, label=case, color=color, linewidth=1.7)
            if ax is axes[0, 0]:
                handles.append(line)
        ax.set_title(name, fontsize=11, loc="left")
        ax.grid(axis="y", alpha=0.24)
        ax.spines[["top", "right"]].set_visible(False)
    for ax in axes[-1]:
        ax.set_xlabel("Generation")
    fig.legend(handles=handles, loc="outside upper center", ncol=6, frameon=False)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def report(output, title):
    design = pd.read_csv(output / "design.csv")
    horizon, n = int(design.horizon.iloc[0]), int(design.planned_seeds.iloc[0])
    runs = pd.read_csv(output / "run_status.csv")
    values = pd.read_csv(output / "replicate_endpoints.csv")
    summary = pd.read_csv(output / "treatment_summary.csv").set_index(
        ["case", "kind", "window", "metric"],
    )
    labels = pd.read_csv(output / "slot_diagnostics.csv.gz")
    plant_labels = labels.loc[labels.kind.eq("plant") & labels.comparison.eq("start_abundance")]
    label_rows = []
    for slot in sorted(set(plant_labels.scope), key=lambda code: int(code[1:])):
        counts = plant_labels.loc[plant_labels.generation.eq(horizon) & plant_labels.scope.eq(slot)]
        counts = counts.groupby("case").N_start.agg(
            present=lambda v: int(v.gt(0).sum()),
            assessed="count",
            median="median",
        )
        label_rows.append(
            [
                slot,
                *[
                    f"{counts.loc[case, 'present']}/{counts.loc[case, 'assessed']}，{num(counts.loc[case, 'median'], 1)}"
                    if case in counts.index
                    else "NA"
                    for case in CASES
                ],
            ]
        )
    plot(output / "cohorts.png", pd.read_csv(output / "trajectories.csv.gz"))

    def cell(case, kind, window, metric, digits, spread):
        if kind == "insect" and case in {"E5", "E6"}:
            return "无虫"
        key = case, kind, window, metric
        if key not in summary.index or not summary.loc[key].n:
            return "NA"
        row = summary.loc[key]
        interval = f"{num(row['min'], digits)}–{num(row['max'], digits)}，" if spread else ""
        return f"{num(row['median'], digits)}（{interval}n={int(row.n)}）"

    def treatment_table(fields, window="last20", digits=4, spread=False):
        return table(
            ["处理", *[entry[2] for entry in fields]],
            [
                [case, *[cell(case, k, window, metric, digits, spread) for k, metric, _ in fields]]
                for case in CASES
            ],
        )

    def survival(case, kind):
        if kind in {"insect", "both"} and case in {"E5", "E6"}:
            return "无虫"
        select = values.loc[values.case.eq(case) & values.kind.eq(kind)]
        end = select.loc[select.metric.eq("extant"), "value"].dropna()
        first = select.loc[select.metric.eq("first_extinction"), "value"].dropna()
        losses = f"，首次观测灭绝 g{int(first.min())}–g{int(first.max())}" if len(first) else ""
        return f"{int(end.sum())}/{len(end)}，未知 {n - len(end)}{losses}"

    statuses = []
    for case in CASES:
        group = runs.loc[runs.case.eq(case)]
        passed = group.audit_pass.eq(True)
        reached = passed & group.last_reported_generation.eq(horizon)
        biological_end = passed & group.status.eq("all_species_extinct") & ~reached
        technical = group.status.isin(["backend_error", "arithmetic_error", "computational_limit"])
        interrupted = (
            group.execution_state.eq("interrupted")
            if "execution_state" in group
            else pd.Series(False, index=group.index)
        )
        statuses.append(
            [
                case,
                int(passed.sum()),
                int(reached.sum()),
                int(biological_end.sum()),
                int(technical.sum()),
                int(interrupted.sum()),
                int((~passed).sum()),
                *[survival(case, kind) for kind in ("plant", "insect", "both")],
            ],
        )
    endpoint = (
        values.loc[values.window.eq("horizon")]
        .set_index(
            ["case", "seed", "kind", "metric"],
        )
        .value
    )
    joint = []
    for run in runs.loc[runs.case.isin(CASES[:4])].sort_values(["case", "seed"]).itertuples():
        prefix = run.case, run.seed
        plant_end = endpoint.get((*prefix, "plant", "extant"))
        insect_end = endpoint.get((*prefix, "insect", "extant"))
        plant_loss = endpoint.get((*prefix, "plant", "first_extinction"))
        insect_loss = endpoint.get((*prefix, "insect", "first_extinction"))
        outcomes = {
            (1, 1): "双方存续",
            (0, 1): "仅植物灭绝",
            (1, 0): "仅昆虫灭绝",
            (0, 0): "双方灭绝",
        }
        outcome = outcomes.get((plant_end, insect_end), "结局未知")
        order = "—"
        if pd.notna(plant_loss) and pd.notna(insect_loss):
            order = (
                "植物先灭绝"
                if plant_loss < insect_loss
                else ("昆虫先灭绝" if insect_loss < plant_loss else "同代灭绝")
            )
        joint.append(
            dict(
                case=run.case,
                seed=run.seed,
                transitions=run.last_reported_generation,
                outcome=outcome,
                plant_loss=plant_loss,
                insect_loss=insect_loss,
                order=order,
            )
        )
    joint = pd.DataFrame(joint)
    joint.to_csv(output / "joint_outcomes.csv", index=False)
    outcome_names = ["双方存续", "仅植物灭绝", "仅昆虫灭绝", "双方灭绝", "结局未知"]
    joint_totals = []
    for case in CASES[:4]:
        counts = joint.loc[joint.case.eq(case), "outcome"].value_counts()
        joint_totals.append([case, *[int(counts.get(name, 0)) for name in outcome_names]])
    out = [
        f"# {title}",
        f"计划每处理 {n} 个独立种子，运行 {horizon} 代。E1 双方反馈开启，E2 仅植物开启，"
        "E3 仅昆虫开启，E4 双方关闭。E5 与 E6 均无昆虫，植物反馈分别开与关。植物竞争使用 C1，"
        "双方突变关闭。种子在处理间共用，比较单位是独立运行。",
        "## 执行、存续及丰度",
        table(
            [
                "处理",
                "审计通过",
                f"到 g{horizon}",
                "提早全灭绝",
                "模型技术截断",
                "任务执行中止",
                "审计未确认",
                "植物期末存续",
                "昆虫期末存续",
                "双方期末存续",
            ],
            statuses,
        ),
        "存续显示已知结局的存续数和分母。首次灭绝代取真实快照，技术终止后无法确定的状态"
        "另列。双方期末存续只表示在本次模拟时域内未灭绝。",
        table(["有虫处理", *outcome_names], joint_totals),
        table(
            [
                "处理",
                "种子",
                "已提交转移",
                "观察期结局",
                "植物首灭绝代",
                "昆虫首灭绝代",
                "先后顺序",
            ],
            [
                [
                    row.case,
                    row.seed,
                    num(row.transitions, 0),
                    row.outcome,
                    f"g{int(row.plant_loss)}" if pd.notna(row.plant_loss) else "—",
                    f"g{int(row.insect_loss)}" if pd.notna(row.insect_loss) else "—",
                    row.order,
                ]
                for row in joint.itertuples(index=False)
            ],
        ),
        "达到运行时限的重复可能已损失一个类群。表中的灭绝代是首次观测到类群数量为零的快照代。"
        "符号“—”表示该运行未观测到相应灭绝或无法给出顺序。",
        treatment_table(
            [
                ("plant", "N_start", "末代成株"),
                ("plant", "N_birth", "末代新生植物"),
                ("insect", "N_start", "末代招募成虫"),
                ("insect", "N_birth", "末代新生幼虫"),
            ],
            "terminal",
            1,
            True,
        ),
        "表格为重复中位数、范围和有效运行数。图中透明细线是单个运行，实线是逐代可观测运行的"
        "中位数。经审计确认双方灭绝后，系统不会重新补入个体。灭绝后的末窗丰度和出生数按吸收态"
        "零计入，因此丰度对比仍有四个共同种子。没有个体的遗传组成和分母为零的比例保留 NA。"
        "等位频率距离按槽计算，然后使用创始槽权重汇总。",
        "![丰度、新生群与创始库遗传距离](cohorts.png)",
        "## 跨代遗传响应与同期选择",
        treatment_table(
            [
                ("plant", "birth_vs_founder_allele_tv_founder_weighted", "植物新生与创始 TV"),
                ("plant", "birth_vs_parent_allele_tv_founder_weighted", "植物新生与亲代 TV"),
                ("plant", "survivor_vs_start_allele_tv_founder_weighted", "成株至存活者 TV"),
                ("insect", "birth_vs_founder_allele_tv_founder_weighted", "幼虫新生与创始 TV"),
                ("insect", "birth_vs_parent_allele_tv_founder_weighted", "幼虫新生与亲代 TV"),
                ("insect", "recruit_vs_birth_allele_tv_founder_weighted", "幼虫至招募 TV"),
            ],
        ),
        "先在各重复的末 20% 预定轮次内平均，再跨重复取中位数。固定权重的全变差距离（TV）"
        "要求所有初始非空槽均可观测。窗口内无出生或无招募的轮次不计入条件均值。各指标的"
        "有效轮次见[逐重复表](replicate_endpoints.csv)。同期组成变化含随机存活，跨代变化"
        "含亲代重加权、遗传传递或面板抽样。",
        treatment_table(
            [
                ("plant", "birth_vs_founder_allele_tv", "植物全群新生与创始 TV"),
                ("plant", "birth_vs_parent_allele_tv", "植物全群新生与亲代 TV"),
                ("plant", "survivor_vs_start_allele_tv", "植物全群成株至存活 TV"),
                ("insect", "birth_vs_founder_allele_tv", "昆虫全群新生与创始 TV"),
                ("insect", "recruit_vs_birth_allele_tv", "昆虫全群幼虫至招募 TV"),
            ],
        ),
        "全群距离使用实际群体份额。植物某槽丢失后，仍可计算其余植株的全群距离，其中包含"
        "母源标签比例变化。各槽的原始距离与丰度见[各槽诊断](slot_diagnostics.csv.gz)。",
        treatment_table(
            [
                ("plant", "birth_vs_founder_PSM1_founder_weighted", "新生植物 PSM1 − 创始"),
                ("plant", "birth_vs_founder_VOC2_founder_weighted", "新生植物 VOC2 − 创始"),
                ("plant", "survivor_vs_start_Z_founder_weighted", "存活植物 Z − 起始"),
                ("insect", "birth_vs_founder_I1_founder_weighted", "新生幼虫 I1 − 创始"),
                ("insect", "recruit_vs_birth_I1_founder_weighted", "招募成虫 I1 − 新生"),
            ],
        ),
        "表型为有符号均值差，全部轴见[表型账本](cohort_trait_means.csv.gz)。实际幼虫处理容量"
        "与成虫有效处理能力可直接比较，因为两轴容量参数均为 1。",
        treatment_table(
            [
                ("plant", "N_distinct_birth", "新生植物不同基因型数"),
                ("plant", "birth_duplicate_share", "植物重复基因型比例"),
                ("insect", "N_distinct_birth", "新生幼虫不同基因型数"),
                ("insect", "birth_duplicate_share", "昆虫重复基因型比例"),
            ],
        ),
        "重复基因型比例为 1 减不同完整基因型数除以新生个体数。群体规模与抽样对该量均有影响。",
        "## 标签组成、跨标签授粉与互作",
        table(["末代植物标签", *CASES], label_rows),
        "各单元列出末代该标签的存续重复数／已知结局重复数，以及末代株数中位数。已知灭绝"
        "计零，未知结局排除出分母。",
        treatment_table(
            [
                ("plant", "labels_present", "现存标签数"),
                ("plant", "effective_labels", "有效标签数"),
                ("plant", "label_tv", "标签比例相对创始 TV"),
                ("plant", "cross_label_father_share", "跨标签父本比例"),
                ("plant", "source_mix_vs_parent_allele_tv_founder_weighted", "父本来源混合 TV"),
                ("plant", "birth_vs_source_mix_allele_tv_founder_weighted", "新生相对来源期望 TV"),
            ],
        ),
        "按实际父本标签份额计算父本来源混合期望。新生相对混合期望的距离还含父母本个体重加权"
        "及有限传递抽样。两项 TV 不直接相加。汇总账中的全群距离还受母源标签份额变化影响。"
        "反馈关闭时跨标签父本比例仍是生态指标，遗传混合不适用。",
        treatment_table(
            [
                ("plant", "intake_per_plant", "株均摄食"),
                ("plant", "defoliation", "平均取食损失"),
                ("insect", "acceptance_rate", "卵接受率"),
                ("insect", "recruit_rate", "幼虫招募率"),
                ("insect", "resource_limited_share", "资源受限幼虫比例"),
                ("insect", "host_use_tv", "寄主利用相对可用标签 TV"),
            ],
        ),
        "寄主利用使用各植物标签的接受卵份额。空间暴露和成虫选择均可影响此数，各标签摄食量和"
        "成功招募见[互作表](host_label_network.csv.gz)。",
    ]
    contrasts = pd.read_csv(output / "contrasts.csv").set_index(
        ["kind", "window", "metric", "contrast"]
    )
    effects = []
    for kind, metric, label in (
        ("plant", "N_start", "成株数"),
        ("insect", "N_start", "成虫数"),
        ("plant", "birth_vs_founder_allele_tv_founder_weighted", "植物跨代组成 TV"),
        ("plant", "birth_vs_founder_allele_tv", "植物全群跨代组成 TV"),
        ("insect", "birth_vs_founder_allele_tv_founder_weighted", "昆虫跨代组成 TV"),
        ("plant", "defoliation", "植物相对取食损失"),
        ("insect", "recruit_rate", "昆虫招募率"),
    ):
        key = kind, "last20", metric, "feedback_interaction"
        if key in contrasts.index:
            entry = contrasts.loc[key]
            effects.append(
                [
                    label,
                    num(entry.effect),
                    num(entry.ci95_low),
                    num(entry.ci95_high),
                    int(entry.n_common_seed),
                ]
            )
    out.extend(
        [
            "## 双方反馈的交互",
            table(["末 20% 指标", "E1−E2−E3+E4", "95% 下界", "95% 上界", "共同种子数"], effects),
            "按共同种子计算差异中的差异，再跨种子平均。区间以 10,000 次运行级自举估计。"
            "每处理只有四个重复，条件指标可用的共同种子更少。自举区间描述本批运行的不确定度，"
            "也没有校正多重比较，不能据此判定统计显著。八项预登记效应见[对比表](contrasts.csv)。"
            "E5−E6 是无虫植物反馈，E1−E5 和 E3−E6 是昆虫反馈开启时有虫与无虫的植物端对照。",
            "## 解释边界",
            "冻结库抽样使用完整二倍体。有限抽样会产生相对创始库的频率差，重抽也会改变家系结构"
            "与空间遗传关联。标签份额变化可改变合并均值，即使槽内条件均值固定。处理效应适用于本次"
            "C1、无突变等配置。双向共同演化及相互适应需要共同环境或时间移位等证据，有限期存续也不能"
            "判定稳定共存。",
            "## 复核文件",
            "- [运行状态](run_status.csv) · [逐轮轨迹](trajectories.csv.gz) · [各槽诊断](slot_diagnostics.csv.gz)",
            "- [各处理摘要](treatment_summary.csv) · [运行级终点](replicate_endpoints.csv) · [预登记](../analysis_plan.md)",
            "- [分析环境与输入哈希](analysis_provenance.json)",
            "- [有虫组逐重复生物结局](joint_outcomes.csv)",
            "- [等位频率](cohort_allele_frequencies.csv.gz) · [分析代码](../analyze.py) · [报告代码](../report.py)",
        ]
    )
    (output / "report.md").write_text("\n\n".join(out) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--title", default="P0-3 阶段 2 长期遗传反馈实验")
    args = parser.parse_args()
    report(args.output, args.title)
