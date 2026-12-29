#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ADMIXTURE 可视化：CV 折线 + 多 K 纵向结构图 + 最佳 K 单图 + 各亚群祖先占比表
依赖: numpy pandas matplotlib

路径全部显式传参，不在目录里向上自动翻找：
  -d/--admix-dir  Q 文件 / fam / CV 日志所在目录（默认当前目录）
  --fam           .fam 路径；不传则在 admix-dir 下找第一个 *.fam
  --q-prefix      Q 文件前缀（<前缀>.<K>.Q）；不传则取 fam 文件名去掉 .fam
  -g/--group-file 分组表（两列：样本ID、亚群，带表头）
  -o/--outdir     输出目录；默认 = admix-dir
  --prefix        输出文件名前缀

示例（在 04.ADMIXTURE 目录下）:
  python3 plot_admixture.py -g ../../00.data/sample1490_group.tsv --prefix maf005_
或显式指定:
  python3 plot_admixture.py -d ./ -g /path/group.tsv \\
      --fam maf005_admix.fam --q-prefix maf005_admix --prefix maf005_
"""
import argparse
import glob
import os
import re
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Patch

PASTEL = ['#AEC7E8', '#FFBB78', '#98DF8A', '#FF9896', '#C5B0D5', '#C49C94',
          '#F7B6D2', '#C7C7C7', '#DBDB8D', '#9EDAE5', '#E7CB94', '#DE9ED6']
UNKNOWN_COLOR = "#BEBEBE"
# 组标签配色：9 色且刻意不含灰色，避免与 Unknown 的灰撞车
GROUP_PALETTE = ['#4C72B0', '#DD8452', '#55A868', '#C44E52', '#8172B3',
                 '#937860', '#DA8BC3', '#CCB974', '#64B5CD']


# ---------------------------------------------------------------- 参数
def parse_args():
    p = argparse.ArgumentParser(
        description="ADMIXTURE 结构图（路径显式传参，不自动向上查找）",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("-d", "--admix-dir", default=".",
                   help="Q 文件 / fam / CV 日志所在目录")
    p.add_argument("--fam", default=None, help="plink .fam 文件；不传则在 admix-dir 找第一个 *.fam")
    p.add_argument("--q-prefix", default=None,
                   help="Q 文件名前缀，匹配 <前缀>.<K>.Q；不传则取 fam 去掉 .fam")
    p.add_argument("-g", "--group-file", default=None, help="分组表（两列：样本ID、亚群）")
    p.add_argument("--group-col", default=None, help="指定用作分组的列名，默认取第 2 列")
    p.add_argument("-k", "--ks", default=None, help="只画这些 K，逗号分隔，如 2,3,4；默认扫描全部")
    p.add_argument("-b", "--best-k", default=None,
                   help="最佳 K；默认取 CV error 最小，没有 CV 时取最大 K")
    p.add_argument("-o", "--outdir", default=None, help="输出目录，默认 = admix-dir")
    p.add_argument("--prefix", default="", help="输出文件名前缀，如 run1_")
    p.add_argument("--dpi", type=int, default=300)
    p.add_argument("--fig-width", type=float, default=16.0, help="图宽（英寸）")
    p.add_argument("--row-height", type=float, default=1.6, help="多 K 图每个 K 的行高（英寸）")
    p.add_argument("--gap", type=float, default=0.6, help="组间空隙（以样本条宽为单位）")
    p.add_argument("--unknown-label", default="Unknown", help="分组表里没有的样本标签")
    p.add_argument("--formats", default="png,pdf", help="输出格式，逗号分隔")
    p.add_argument("--font", default=None, help="字体族（组名含中文时用，如 Noto Sans CJK SC）")
    p.add_argument("--group-colors", default="",
                   help="分组颜色：逗号分隔 #hex（按组出现顺序）或 Group=#hex,...；"
                        "不给则用默认调色板 (9 色)")
    p.add_argument("--admix-colors", default="",
                   help="ADMIXTURE 组分配色：逗号分隔 #hex，按 K 成分循环使用；"
                        "不给则用默认 PASTEL (%d 色)" % len(PASTEL))
    p.add_argument("--skip-cv", action="store_true", help="不画 CV 折线")
    p.add_argument("--no-legend", action="store_true", help="单 K 图不画祖先成分图例")
    return p.parse_args()


def resolve_paths(a):
    ad = os.path.abspath(a.admix_dir)

    if a.fam:
        fam = os.path.abspath(a.fam)
    else:
        cands = sorted(glob.glob(os.path.join(ad, "*.fam")))
        fam = cands[0] if cands else os.path.join(ad, "admix.fam")

    if a.q_prefix:
        qprefix = a.q_prefix
    else:
        qprefix = os.path.splitext(os.path.basename(fam))[0]

    gf = os.path.abspath(a.group_file) if a.group_file else None
    out = os.path.abspath(a.outdir) if a.outdir else ad
    return ad, fam, qprefix, gf, out


# ---------------------------------------------------------------- 读数据
def read_fam(path):
    fam = pd.read_csv(path, sep=r"\s+", header=None, dtype=str)
    if fam.shape[1] < 2:
        sys.exit(f"[错误] {path} 少于 2 列，不像 plink .fam")
    fam.columns = ["FID", "IID"] + [f"V{i}" for i in range(3, fam.shape[1] + 1)]
    return fam["IID"].astype(str).tolist()


def read_groups(path, group_col, ids, unknown="Unknown"):
    raw = pd.read_csv(path, sep="\t", header=0, dtype=str)
    if raw.shape[1] < 2:                              # 只有一列时回退空白分隔
        raw = pd.read_csv(path, sep=r"\s+", header=0, dtype=str)
    if raw.shape[1] < 2:
        sys.exit(f"[错误] {path} 只有 {raw.shape[1]} 列，需要「样本ID + 亚群」两列")
    id_col = raw.columns[0]
    g_col = group_col if (group_col and group_col in raw.columns) else raw.columns[1]
    if group_col and group_col not in raw.columns:
        print(f"[提示] 分组表没有列 '{group_col}'，改用 '{g_col}'；可选列：{list(raw.columns)}")
    gmap = dict(zip(raw[id_col].astype(str).str.strip(), raw[g_col].astype(str).str.strip()))
    groups = []
    for s in ids:
        g = gmap.get(s.strip())
        groups.append(unknown if (g is None or g == "" or g.lower() == "nan") else g)
    return groups


def scan_q(admix_dir, prefix):
    qs = {}
    for f in glob.glob(os.path.join(admix_dir, f"{prefix}.*.Q")):
        m = re.search(rf"{re.escape(prefix)}\.(\d+)\.Q$", os.path.basename(f))
        if m:
            qs[int(m.group(1))] = f
    return qs


def scan_cv(admix_dir):
    cv = {}
    for f in glob.glob(os.path.join(admix_dir, "*logK*.out")) + glob.glob(os.path.join(admix_dir, "*.out")):
        try:
            txt = open(f, errors="ignore").read()
        except OSError:
            continue
        m = re.search(r"CV error \(K=(\d+)\):\s*([0-9.]+)", txt)
        if m:
            cv[int(m.group(1))] = float(m.group(2))
    return cv


# ---------------------------------------------------------------- 主流程
def main():
    a = parse_args()
    ad, fam_path, qprefix, gf_path, outdir = resolve_paths(a)
    os.makedirs(outdir, exist_ok=True)

    print(f"[路径] admix_dir  = {ad}")
    print(f"[路径] fam        = {fam_path}")
    print(f"[路径] q_prefix   = {qprefix}")
    print(f"[路径] group_file = {gf_path}")
    print(f"[路径] outdir     = {outdir}")

    if not os.path.exists(fam_path):
        sys.exit(f"[错误] fam 不存在：{fam_path}\n"
                 f"       用 -d 指定结果目录，或 --fam 直接给出 .fam 路径")
    if not gf_path or not os.path.exists(gf_path):
        sys.exit(f"[错误] 分组表不存在：{gf_path}\n       用 -g 直接给出分组表路径")

    ids = read_fam(fam_path)
    print(f"[数据] fam 样本数 = {len(ids)}")

    group = read_groups(gf_path, a.group_col, ids, a.unknown_label)
    groups_order = list(dict.fromkeys(group))
    n_unknown = sum(g == a.unknown_label for g in group)
    print(f"[数据] 分组顺序   = {groups_order}")
    if n_unknown:
        print(f"[提示] {n_unknown} 个样本分组表里没有，标为 {a.unknown_label}")

    q_files = scan_q(ad, qprefix)
    if not q_files:
        sys.exit(f"[错误] {ad} 下没有找到 {qprefix}.<K>.Q\n"
                 f"       用 --q-prefix 指定 Q 前缀，或核对 -d 目录")
    if a.ks:
        want = [int(x) for x in a.ks.replace(" ", "").split(",") if x]
        miss = [k for k in want if k not in q_files]
        if miss:
            sys.exit(f"[错误] 缺少 Q 文件：K={miss}")
        k_list = want
    else:
        k_list = sorted(q_files)
    print(f"[数据] K = {k_list}")

    cv = {} if a.skip_cv else scan_cv(ad)
    if cv:
        print("[数据] CV error: " + ", ".join(f"K={k}:{v:.4f}" for k, v in sorted(cv.items())))

    best_k = int(a.best_k) if a.best_k else (min(cv, key=cv.get) if cv else k_list[-1])
    if best_k not in q_files:
        sys.exit(f"[错误] best-k={best_k} 没有对应的 Q 文件")
    print(f"[数据] 最佳 K = {best_k}")

    Q = {}
    for k in k_list:
        q = np.loadtxt(q_files[k])
        if q.ndim == 1:
            q = q.reshape(1, -1)
        if q.shape[0] != len(ids):
            sys.exit(f"[错误] {os.path.basename(q_files[k])} 有 {q.shape[0]} 行，"
                     f"fam 有 {len(ids)} 个样本，两者不一致")
        if q.shape[1] != k:
            q = q[:, :k]
        Q[k] = q

    # ---- 样本排序：先按组，组内按最佳 K 的最大成分 ----
    ref = Q[best_k]
    maxc = np.argmax(ref, axis=1)
    grp_idx = {g: i for i, g in enumerate(groups_order)}
    order_df = pd.DataFrame({"i": range(len(ids)), "id": ids, "g": group, "maxc": maxc})
    order_df["gi"] = order_df["g"].map(grp_idx)
    order_df = order_df.sort_values(["gi", "maxc", "id"], kind="mergesort")
    order_idx = order_df["i"].tolist()
    order_group = [group[i] for i in order_idx]

    # ---- x 坐标：组间留空隙 ----
    bounds = [i for i in range(1, len(order_group)) if order_group[i] != order_group[i - 1]]
    x, gap = [], 0.0
    for i in range(len(order_group)):
        if i in bounds:
            gap += a.gap
        x.append(i + gap)
    x = np.array(x, dtype=float)

    group_centers, start = {}, 0
    for i in range(1, len(order_group) + 1):
        if i == len(order_group) or order_group[i] != order_group[start]:
            group_centers[order_group[start]] = (x[start] + x[i - 1]) / 2
            start = i

    # ---- 组配色：Unknown 固定灰；可用 --group-colors 指定 ----
    real_groups = [g for g in groups_order if g != a.unknown_label]
    parsed = {}
    if a.group_colors.strip():
        for p in a.group_colors.split(","):
            p = p.strip()
            if "=" in p:
                k_, v_ = p.split("=", 1)
                parsed[k_.strip()] = v_.strip()
    if parsed:
        grp_colors = {g: parsed.get(g, "#4C72B0") for g in groups_order}
    else:
        base = GROUP_PALETTE[:max(len(real_groups), 1)] if len(real_groups) <= len(GROUP_PALETTE) \
            else [plt.cm.hsv(i / len(real_groups)) for i in range(len(real_groups))]
        grp_colors = {g: base[i] for i, g in enumerate(real_groups)}
    if a.unknown_label in groups_order:
        grp_colors[a.unknown_label] = UNKNOWN_COLOR

    admix_base = [c.strip() for c in a.admix_colors.split(",") if c.strip()] or PASTEL

    def admix_colors(k):
        return admix_base[:k] if k <= len(admix_base) else [plt.cm.hsv(i / k) for i in range(k)]

    def draw_admix(ax, k):
        q = Q[k][order_idx]
        bottom = np.zeros(len(order_idx))
        for c in range(min(k, q.shape[1])):
            ax.bar(x, q[:, c], bottom=bottom, width=1.0,
                   color=admix_colors(k)[c], edgecolor="none", linewidth=0)
            bottom += q[:, c]
        ax.set_xlim(-0.5, x[-1] + 0.5)
        ax.set_ylim(0, 1)
        ax.set_yticks([]); ax.set_xticks([])
        ax.set_ylabel(f"K={k}", rotation=0, labelpad=22, va="center", fontsize=12)
        for sp in ("top", "right", "bottom"):
            ax.spines[sp].set_visible(False)
        ax.spines["left"].set_visible(False)

    def draw_group_bar(ax, rot=30):
        for xi, g in zip(x, order_group):
            ax.bar(xi, 1, width=1.0, color=grp_colors[g], edgecolor="none", linewidth=0)
        ax.set_xlim(-0.5, x[-1] + 0.5)
        ax.set_ylim(-1.2, 1)
        ax.set_yticks([]); ax.set_xticks([])
        for sp in ("top", "right", "left", "bottom"):
            ax.spines[sp].set_visible(False)
        ng = len(groups_order)
        fs = 9 if ng <= 6 else (8 if ng <= 10 else 7)
        for g, cx in group_centers.items():
            lab, r = g, rot
            if len(g) > 12 and " " in g:      # 长组名换行，避免横跨到邻组
                lab, r = g.replace(" ", "\n"), 0
            ax.text(cx, -0.10, lab, ha="center", va="top",
                    fontsize=fs, rotation=r, linespacing=0.95)

    fmts = [s.strip().lower() for s in a.formats.split(",") if s.strip()]

    def save(fig, stem):
        for f in fmts:
            fig.savefig(os.path.join(outdir, f"{a.prefix}{stem}.{f}"),
                        dpi=a.dpi, bbox_inches="tight")
            print(f"[输出] {os.path.join(outdir, a.prefix + stem + '.' + f)}")

    if a.font:
        plt.rcParams["font.family"] = a.font

    # ---- CV 折线 ----
    if cv:
        fig, ax = plt.subplots(figsize=(7, 5))
        ks = sorted(cv)
        vs = [cv[k] for k in ks]
        ax.plot(ks, vs, "-o", color="#4472C4", lw=1.5, ms=5)
        for k, v in zip(ks, vs):
            ax.annotate(f"{v:.4f}", (k, v), textcoords="offset points",
                        xytext=(0, 8), ha="center", fontsize=8)
        ax.axvline(best_k, color="#C44E52", ls="--", lw=1, label=f"K={best_k}")
        ax.set_xlabel("K"); ax.set_ylabel("Cross-validation error")
        ax.set_xticks(ks); ax.legend(frameon=False)
        ax.spines[["top", "right"]].set_visible(False)
        fig.tight_layout()
        save(fig, "cv_error")
        plt.close(fig)

    # ---- 多 K 结构图 ----
    n = len(k_list)
    fig = plt.figure(figsize=(a.fig_width, a.row_height * n + 1.6))
    gs = GridSpec(n + 1, 1, figure=fig, height_ratios=[1.0] * n + [0.42], hspace=0.10)
    for j, k in enumerate(k_list):
        draw_admix(fig.add_subplot(gs[j]), k)
    draw_group_bar(fig.add_subplot(gs[n]))
    save(fig, "admix_multiK")
    plt.close(fig)

    # ---- 最佳 K 单图 ----
    anc = [Patch(facecolor=admix_colors(best_k)[c], label=f"Ancestry {c + 1}")
           for c in range(best_k)]
    fig = plt.figure(figsize=(a.fig_width, a.row_height * 2.2 + 2.0))
    gs = GridSpec(3, 1, figure=fig, height_ratios=[1.0, 0.42, 0.20], hspace=0.16)
    draw_admix(fig.add_subplot(gs[0]), best_k)
    draw_group_bar(fig.add_subplot(gs[1]))
    if not a.no_legend:
        lax = fig.add_subplot(gs[2]); lax.axis("off")
        lax.legend(handles=anc, loc="upper center", ncol=min(best_k, 8),
                   frameon=False, fontsize=10, borderaxespad=0.0)
    save(fig, f"admix_K{best_k}")
    plt.close(fig)

    # ---- 各亚群平均祖先成分 ----
    rows = []
    for g in groups_order:
        idx = [i for i, gg in enumerate(group) if gg == g]
        if idx:
            rows.append([g, len(idx)] + [round(float(v), 3) for v in Q[best_k][idx].mean(axis=0)])
    cols = ["Group", "N"] + [f"A{c + 1}" for c in range(best_k)]
    tab = pd.DataFrame(rows, columns=cols)
    tpath = os.path.join(outdir, f"{a.prefix}admix_K{best_k}_group_ancestry.txt")
    tab.to_csv(tpath, sep="\t", index=False)
    print(f"[输出] {tpath}")
    print(tab.to_string(index=False))


if __name__ == "__main__":
    main()

