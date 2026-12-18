"""Draw the bilingual introduction schematic from validated single-group results."""

from __future__ import annotations

import argparse
from pathlib import Path

from analysis_pipeline.scripts.plot_single_group_withdrawal_example import FIGURES_ROOT, PROJECT_ROOT, RESULT_ROOT, _load_example

import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, PathPatch, Rectangle
from matplotlib.path import Path as DrawingPath
import numpy as np


INK = "#23384A"
MUTED = "#617585"
LINE = "#DCE4E9"
BLUE = "#207FAD"
ORANGE = "#D77942"
GREEN = "#278572"
PURPLE = "#7963A5"
GRAY = "#87949D"
WIDTH, HEIGHT = 17.0, 9.6

COPY = {
    "en": {
        "title": "Temporary control. What happens after withdrawal?",
        "subtitle": "Preserving first-wave protection requires a plan for what comes next.",
        "mechanism": "THE MECHANISM",
        "stages": ("Suppress transmission", "Lift the intervention", "Rebound can follow"),
        "stage_notes": ("Temporary NPI lowers transmission", "Susceptible people remain", "Residual infection can grow again"),
        "during": "NPI in place",
        "after": "NPI withdrawn",
        "series_title": "One population, two successive waves",
        "no_control": "No control",
        "early": "At withdrawal",
        "final": "Cumulative second final",
        "gain": "Additional infections",
        "time": "Time / mean infectious period",
        "cumulative": "Cumulative infections (%)",
        "release": "Withdraw at t = {time:g}",
        "risk_note": "Low infection prevalence does not guarantee a low rebound risk.",
        "decision": "THE DECISION",
        "question": "How should temporary\ncontrol end?",
        "wait": "WAIT FOR VACCINATION · FIRST-OPT",
        "vaccine_tag": "VACCINE AVAILABLE AT EXIT",
        "vaccine_title": "Vaccination bridge",
        "vaccine_body": "Find the least coverage and age allocation\nthat make full withdrawal subcritical.",
        "vaccine_metric": "Minimum coverage  |  Reopened $R_t < 1$",
        "buffer_tag": "VACCINE STILL UNAVAILABLE AT EXIT",
        "buffer_title": "Temporary buffer",
        "buffer_body": "Add an intermediate control stage;\nevaluate burden after its full withdrawal.",
        "buffer_metric": "Minimize cumulative third final",
        "independent": "PLAN WITHOUT RELYING ON A VACCINE",
        "second_tag": "DESIGN FROM THE INITIAL STATE",
        "second_title": "Direct second-opt",
        "second_body": "Choose the first-stage allocation for\nthe outcome after complete withdrawal.",
        "second_metric": "Minimize cumulative second final",
        "source": "Curve: saved single-group SIR simulation; t = {time:g} is a finite-time phase endpoint. Right: conditional study pathways; vaccine arrival time is not modeled.",
    },
    "zh": {
        "title": "防控可以撤销，风险未必消失",
        "subtitle": "如何保住第一阶段的保护收益，并降低撤控后的累计负担？",
        "mechanism": "反弹如何发生",
        "stages": ("降低传播强度", "撤销临时防控", "感染可能再次增长"),
        "stage_notes": ("防控使第一阶段疫情得到缓解", "人群中仍有大量易感者", "微小的残余感染可引发第二波"),
        "during": "防控实施期间",
        "after": "防控完全撤销后",
        "series_title": "同一人群中的两次感染增长",
        "no_control": "全程无防控",
        "early": "撤控时累计感染",
        "final": "第二阶段最终累计感染",
        "gain": "撤控后新增感染",
        "time": "时间 / 平均感染期",
        "cumulative": "累计感染比例（%）",
        "release": "t = {time:g} 撤控",
        "risk_note": "当前感染者很少，并不意味着撤控后没有反弹风险。",
        "decision": "如何选择退出路径",
        "question": "临时防控，\n应该如何结束？",
        "wait": "计划等待疫苗：first-opt 优先保护第一阶段",
        "vaccine_tag": "准备退出时，疫苗可用",
        "vaccine_title": "接种衔接",
        "vaccine_body": "根据剩余易感人群，确定最低接种量\n与年龄分配，使完全撤控后低于传播阈值。",
        "vaccine_metric": "最低接种覆盖当量  |  撤控后 $R_t < 1$",
        "buffer_tag": "准备退出时，疫苗仍不可用",
        "buffer_title": "缓冲过渡",
        "buffer_body": "增加一个临时防控阶段，\n评价其最终完全撤销后的累计负担。",
        "buffer_metric": "优化 buffer 撤销后的 third-final",
        "independent": "从一开始就不依赖疫苗",
        "second_tag": "在第一阶段决策时考虑完整结局",
        "second_title": "直接采用 second-opt",
        "second_body": "制定第一阶段方案时，\n就优化完全撤控后的累计负担。",
        "second_metric": "优化完全撤控后的 second-final",
        "source": "左侧曲线来自已有单组 SIR 模拟；右侧为条件决策情景，未模拟疫苗到达时刻。t = {time:g} 为第一阶段终点，非严格渐近终态。",
    },
}


def _text(axis, x: float, y: float, content: str, size: float = 11, color: str = INK, weight: str = "normal", **kwargs):
    return axis.text(x, y, content, fontsize=size, color=color, fontweight=weight, va="center", **kwargs)


def _box(axis, x: float, y: float, width: float, height: float, face: str = "white", edge: str = LINE, radius: float = 0.16):
    patch = FancyBboxPatch((x, y), width, height, boxstyle=f"round,pad=0,rounding_size={radius}", linewidth=0.85, facecolor=face, edgecolor=edge)
    axis.add_patch(patch)
    return patch


def _arrow(axis, start, end, color: str = MUTED, width: float = 1.4, **kwargs):
    patch = FancyArrowPatch(start, end, arrowstyle="-|>", mutation_scale=11, color=color, linewidth=width, **kwargs)
    axis.add_patch(patch)
    return patch


def _shield(axis, x: float, y: float):
    vertices = [(x, y + 0.38), (x + 0.30, y + 0.26), (x + 0.26, y - 0.08), (x, y - 0.36), (x - 0.26, y - 0.08), (x - 0.30, y + 0.26), (x, y + 0.38)]
    path = DrawingPath(vertices, [DrawingPath.MOVETO] + [DrawingPath.LINETO] * 5 + [DrawingPath.CLOSEPOLY])
    axis.add_patch(PathPatch(path, facecolor="#E1F0F7", edgecolor=BLUE, linewidth=1.9, joinstyle="round"))
    axis.plot([x - 0.14, x - 0.025, x + 0.16], [y, y - 0.10, y + 0.13], color=BLUE, linewidth=2.0, solid_capstyle="round")


def _contacts(axis, x: float, y: float):
    points = np.array([[-0.32, 0.22], [0, 0.32], [0.34, 0.15], [0.27, -0.24], [-0.11, -0.29], [-0.34, -0.05]]) + [x, y]
    for left, right in ((0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0), (0, 3), (1, 4), (2, 5)):
        axis.plot(points[[left, right], 0], points[[left, right], 1], color="#B8C9D2", linewidth=1.2, zorder=2)
    for px, py in points:
        axis.add_patch(Circle((px, py), 0.073, facecolor="white", edgecolor=INK, linewidth=1.5, zorder=3))


def _growth(axis, x: float, y: float):
    axis.plot([x - 0.35, x - 0.35, x + 0.37], [y + 0.33, y - 0.29, y - 0.29], color="#D9B79F", linewidth=1.0)
    _arrow(axis, (x - 0.29, y - 0.22), (x + 0.31, y + 0.27), ORANGE, 2.0, connectionstyle="arc3,rad=0.2")


def _vaccine_icon(axis, x: float, y: float, color: str):
    axis.add_patch(Rectangle((x - 0.12, y - 0.16), 0.24, 0.39, facecolor="none", edgecolor=color, linewidth=1.6))
    axis.plot([x, x], [y + 0.23, y + 0.36], color=color, linewidth=1.6)
    axis.plot([x - 0.15, x + 0.15], [y + 0.36, y + 0.36], color=color, linewidth=1.6)
    axis.plot([x, x], [y - 0.16, y - 0.37], color=color, linewidth=1.6)
    for offset in (0.0, 0.1):
        axis.plot([x - 0.12, x - 0.02], [y + offset, y + offset], color=color, linewidth=1.3)


def _buffer_icon(axis, x: float, y: float, color: str):
    axis.plot([x - 0.31, x - 0.31, x, x, x + 0.30], [y + 0.27, y + 0.05, y + 0.05, y - 0.20, y - 0.20], color=color, linewidth=2.0, solid_capstyle="round")
    _arrow(axis, (x + 0.30, y - 0.20), (x + 0.34, y - 0.20), color, 1.7)


def _target_icon(axis, x: float, y: float, color: str):
    for radius in (0.28, 0.16):
        axis.add_patch(Circle((x, y), radius, facecolor="none", edgecolor=color, linewidth=1.4))
    _arrow(axis, (x - 0.39, y - 0.31), (x + 0.03, y + 0.025), color, 1.8)


def _policy_card(axis, y: float, color: str, face: str, tag: str, title: str, body: str, metric: str):
    _box(axis, 12.17, y, 4.22, 1.52, face, edge=face)
    axis.plot([12.17, 12.17], [y + 0.22, y + 1.30], color=color, linewidth=2.7, solid_capstyle="round")
    _text(axis, 12.39, y + 1.27, tag, 8.0, color, "bold")
    _text(axis, 13.01, y + 0.92, title, 14.0, INK, "bold")
    _text(axis, 13.01, y + 0.49, body, 9.0, MUTED, linespacing=1.55)
    _text(axis, 12.39, y + 0.13, metric, 8.3, color)


def _draw_mechanism(axis, copy: dict, metadata: dict):
    _text(axis, 0.65, 8.07, "a", 14, INK, "bold")
    _text(axis, 0.98, 8.07, copy["mechanism"], 9.1, MUTED, "bold")
    colors = (BLUE, INK, ORANGE)
    faces = ("#F0F7FA", "#F5F7F8", "#FCF3ED")
    x_positions = (0.65, 4.18, 7.71)
    for index, (x, color, face) in enumerate(zip(x_positions, colors, faces)):
        _box(axis, x, 5.81, 3.13, 1.96, face, face)
        _text(axis, x + 0.20, 7.52, f"0{index + 1}", 9, color, "bold")
        _text(axis, x + 0.91, 7.10, copy["stages"][index], 11.6, INK, "bold")
        _text(axis, x + 0.21, 6.59, copy["stage_notes"][index], 9.2, MUTED)
    _shield(axis, 1.11, 7.08)
    _contacts(axis, 4.64, 7.08)
    _growth(axis, 8.17, 7.08)
    for x in (3.78, 7.31):
        _arrow(axis, (x + 0.035, 6.88), (x + 0.36, 6.88), GRAY)
    _text(axis, 0.86, 6.10, rf"$R_0={metadata['base_r0']:g}\;\longrightarrow\;R_c={metadata['controlled_r0']:g}$", 15, BLUE)
    _text(axis, 4.39, 6.10, rf"$R_{{t,\mathrm{{open}}}}={metadata['reopened_rt_at_withdrawal']:.2f}>1$", 15, INK)
    _text(axis, 7.92, 6.10, f"{100 * metadata['cumulative_at_withdrawal_fraction']:.1f}%  →  {100 * metadata['second_final_fraction']:.1f}%", 19, ORANGE, "bold")


def _draw_decisions(axis, copy: dict):
    axis.plot([11.35, 11.35], [1.0, 8.13], color=LINE, linewidth=1.0)
    _text(axis, 11.87, 8.07, "c", 14, INK, "bold")
    _text(axis, 12.20, 8.07, copy["decision"], 9.1, MUTED, "bold")
    _text(axis, 11.88, 7.42, copy["question"], 21, INK, "bold", linespacing=1.25)
    _text(axis, 12.18, 6.57, copy["wait"], 8.2, MUTED, "bold")
    axis.plot([11.95, 11.95], [3.34, 6.24], color="#C6D7D6", linewidth=1.2)
    for y in (5.47, 3.78):
        _arrow(axis, (11.95, y), (12.14, y), GREEN, 1.0)
    _policy_card(axis, 4.70, GREEN, "#EFF7F3", copy["vaccine_tag"], copy["vaccine_title"], copy["vaccine_body"], copy["vaccine_metric"])
    _vaccine_icon(axis, 12.65, 5.47, GREEN)
    _policy_card(axis, 3.01, ORANGE, "#FCF4EB", copy["buffer_tag"], copy["buffer_title"], copy["buffer_body"], copy["buffer_metric"])
    _buffer_icon(axis, 12.65, 3.78, ORANGE)
    axis.plot([11.90, 16.38], [2.75, 2.75], color=LINE, linewidth=0.8)
    _text(axis, 12.18, 2.50, copy["independent"], 8.2, MUTED, "bold")
    _policy_card(axis, 0.76, PURPLE, "#F3F0F8", copy["second_tag"], copy["second_title"], copy["second_body"], copy["second_metric"])
    _target_icon(axis, 12.65, 1.53, PURPLE)


def _draw_trajectory(fig, canvas, data, metadata: dict, copy: dict):
    _text(canvas, 0.65, 5.39, "b", 14, INK, "bold")
    _text(canvas, 0.98, 5.39, copy["series_title"], 12.0, INK, "bold")
    _text(canvas, 10.85, 5.39, rf"$R_0={metadata['base_r0']:g}\quad\mu={metadata['control_strength']:g}$", 11.0, MUTED, ha="right")
    axis = fig.add_axes([1.13 / WIDTH, 1.59 / HEIGHT, 9.42 / WIDTH, 3.25 / HEIGHT])
    controlled = data.loc[data["scenario"] == "controlled_then_reopened"]
    baseline = data.loc[data["scenario"] == "no_control"]
    mean_infectious_period_days = metadata["mean_infectious_period_days"]
    time = controlled["time_days"].to_numpy() / mean_infectious_period_days
    baseline_time = baseline["time_days"].to_numpy() / mean_infectious_period_days
    cumulative = 100.0 * controlled["cumulative_infection_fraction"].to_numpy()
    first = controlled["phase"].eq("controlled").to_numpy()
    second = controlled["phase"].eq("reopened").to_numpy()
    release = metadata["withdrawal_time_days"] / mean_infectious_period_days
    first_final = 100 * metadata["cumulative_at_withdrawal_fraction"]
    second_final = 100 * metadata["second_final_fraction"]
    baseline_final = 100 * metadata["no_control_final_fraction"]
    xmax = float(time[-1])
    axis.axvspan(0, release, color="#F0F7FA", zorder=0)
    axis.axvspan(release, xmax + 3, color="#FCF5F0", zorder=0)
    axis.plot(baseline_time, 100 * baseline["cumulative_infection_fraction"], color=GRAY, linewidth=1.8, linestyle=(0, (4, 3)))
    axis.plot([baseline_time[-1], xmax], [baseline_final, baseline_final], color=GRAY, linewidth=1.0, linestyle=(0, (2, 3)), alpha=0.7)
    axis.plot(time[first], cumulative[first], color=BLUE, linewidth=3.0, solid_capstyle="round")
    axis.plot(time[second], cumulative[second], color=ORANGE, linewidth=3.0, solid_capstyle="round")
    axis.axvline(release, color=INK, linewidth=1.15, linestyle=(0, (3, 3)))
    axis.plot([release, 141], [first_final, first_final], color=BLUE, linewidth=0.9, linestyle=(0, (2, 3)), alpha=0.5)
    axis.scatter([release, xmax], [first_final, second_final], color=[BLUE, ORANGE], s=38, zorder=6, edgecolor="white", linewidth=1.3)
    axis.text(30, 86.4, copy["during"], color=BLUE, ha="center", fontsize=9.1, fontweight="bold")
    axis.text(108, 86.4, copy["after"], color=ORANGE, ha="center", fontsize=9.1, fontweight="bold")
    axis.text(25, baseline_final - 5.4, f"{copy['no_control']}  {baseline_final:.1f}%", color=MUTED, fontsize=8.8)
    axis.annotate(f"{copy['early']}\n{first_final:.1f}%", xy=(release, first_final), xytext=(44, 15.5), ha="center", color=BLUE, fontsize=10.0, linespacing=1.6, arrowprops={"arrowstyle": "-", "color": BLUE, "linewidth": 0.9})
    axis.text(94, second_final + 5.1, f"{copy['final']}  {second_final:.1f}%", color=ORANGE, fontsize=10.0, fontweight="bold")
    axis.annotate("", xy=(137, second_final - 0.6), xytext=(137, first_final + 0.6), arrowprops={"arrowstyle": "<->", "color": ORANGE, "linewidth": 1.0})
    axis.text(134, 0.5 * (first_final + second_final), f"{copy['gain']}\n+{second_final - first_final:.1f} pp", ha="right", va="center", fontsize=9, color=ORANGE, linespacing=1.5)
    axis.text(release + 2.0, 4.0, copy["release"].format(time=release), fontsize=8.0, color=MUTED)
    axis.set(xlim=(0, xmax + 3.0), ylim=(0, 91), xticks=[0, 30, 60, 90, 120, 150], yticks=[0, 20, 40, 60, 80])
    axis.set_xlabel(copy["time"], fontsize=10.0, labelpad=7, color=MUTED)
    axis.set_ylabel(copy["cumulative"], fontsize=10.0, labelpad=8, color=MUTED)
    axis.tick_params(axis="both", labelsize=9, color="#AAB8C1", labelcolor=MUTED, length=3)
    axis.spines[["top", "right"]].set_visible(False)
    for spine in ("left", "bottom"):
        axis.spines[spine].set_color("#AAB8C1")
        axis.spines[spine].set_linewidth(0.8)
    axis.set_axisbelow(True)
    axis.grid(axis="y", color="white", linewidth=1.2)
    _box(canvas, 1.13, 0.76, 9.42, 0.40, "#F3F6F8", "#F3F6F8", radius=0.08)
    _text(canvas, 5.84, 0.965, copy["risk_note"], 10.3, INK, ha="center")


def render(language: str = "en", dpi: int = 240) -> list[Path]:
    data, metadata = _load_example(RESULT_ROOT.resolve())
    copy = COPY[language]
    font = "DejaVu Sans"
    if language == "zh":
        for candidate in ("Microsoft YaHei", "Noto Sans CJK SC", "SimHei"):
            if any(item.name == candidate for item in font_manager.fontManager.ttflist):
                font = candidate
                break
        if font == "DejaVu Sans":
            raise RuntimeError("A Chinese font is required for the Chinese schematic")
    plt.rcParams.update({"font.family": font, "mathtext.fontset": "dejavusans", "axes.unicode_minus": False, "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 11})
    fig = plt.figure(figsize=(WIDTH, HEIGHT), facecolor="white")
    canvas = fig.add_axes([0, 0, 1, 1])
    canvas.set(xlim=(0, WIDTH), ylim=(0, HEIGHT), aspect="equal")
    canvas.axis("off")
    canvas.plot([0.65, 1.28], [9.16, 9.16], color=BLUE, linewidth=3.6, solid_capstyle="round")
    _text(canvas, 0.65, 8.76, copy["title"], 25, INK, "bold")
    _text(canvas, 0.67, 8.35, copy["subtitle"], 12.0, MUTED)
    _draw_mechanism(canvas, copy, metadata)
    _draw_trajectory(fig, canvas, data, metadata, copy)
    _draw_decisions(canvas, copy)
    _text(canvas, 0.67, 0.34, copy["source"].format(time=metadata["withdrawal_time_days"] / metadata["mean_infectious_period_days"]), 7.5, MUTED)
    stem = "control_withdrawal_schematic" + ("_zh" if language == "zh" else "")
    outputs = []
    for extension in ("png", "svg", "pdf"):
        output = (FIGURES_ROOT / f"{stem}.{extension}").resolve()
        output.relative_to(PROJECT_ROOT.resolve())
        output.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(output, dpi=dpi, facecolor="white")
        outputs.append(output)
    plt.close(fig)
    return outputs


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--language", choices=("en", "zh", "both"), default="both")
    parser.add_argument("--dpi", type=int, default=240)
    args = parser.parse_args(argv)
    if args.dpi < 72:
        parser.error("dpi must be at least 72")
    languages = ("en", "zh") if args.language == "both" else (args.language,)
    for language in languages:
        for output in render(language, args.dpi):
            print(output.relative_to(PROJECT_ROOT).as_posix())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
