#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
gs_select.py — 葛颂 2023 (Jing et al., Nature Plants, doi:10.1038/s41477-023-01476-z) 受选择扫描

两级分析，统一使用 Hudson FST（与原文 ref 65 一致，避免区间/基因口径不一）:
  region (PSR): 100 kb 窗口 / 10 kb 步长滑窗; Z>2 双高窗口合并为候选区间
  gene   (PSG): 基因体 ± flank 窗口; Z>2 双高 并上 pi_ratio 右侧尾部 top 2.5% (q97.5) 强信号基因

统计量（每个窗口，对窗口内位点求和后取比值，单态位点贡献 0、对比值无影响）:
  单位点:  pi_pop = n/(n-1) * 2*p*(1-p)   (p=AC/AN, n=AN)
           dxy    = p1*(1-p2) + p2*(1-p1)
  窗口:    pi_ratio (ROD_W/C) = sum_pi_wild / sum_pi_cultivated
           fst_hudson         = 1 - (sum_pi_c + sum_pi_w)/2 / sum_dxy

四步阈值（两级共用）:
  1) 剔除 SNP 数不达标的窗口（gene: n_snp>=min; region: n_snp>min，原文 "more than ten"）
  2) 按 pi_ratio 双向 mean±trim_sd*SD 剔一轮（仅用于估计阈值）
  3) 剔后重算 pi_ratio 与 FST 的 mean/SD，阈值 = mean + z*SD
  4) 两指标同时 > 阈值 = 候选；gene 级再并上 pi_ratio 右侧尾部阈值（默认 q97.5=top 2.5%，
     原文 ROD_W/C>9 即该数据集 q97.5 对应值；可用 --pi-ratio-abs 手动指定数值）

输入: 已过滤 VCF（与 run_sop.sh 受选择段同一过滤链产物，bgzip+tabix 或 plain）、
      两群体样本名单、FAI、GFF3。位点频率由 bcftools +fill-tags 逐群体流式计算。

输出（--out-dir，前缀 --prefix P）:
  P.<level>_windows.tsv      全部通过过滤的窗口统计 + Z + 判定
  P.psr_regions.tsv / .bed   区间级合并后候选区间
  P.psr_genes.tsv            候选区间覆盖的基因
  P.psg_genes.tsv            基因级候选基因
  P.gs_summary.txt           参数与各级计数
  P.gs_diagnostic.pdf        pi_ratio / FST 直方图与阈值线

用法:
  python3 gs_select.py --level both \
      --vcf 01.qc/1039.qc.vcf.gz \
      --pop-a Cultivated --pop-a-list Cultivated_popid.txt \
      --pop-b Wild       --pop-b-list Wild_popid.txt \
      --fai ref.fai --gff ref.gff3 \
      --out-dir gs_out --prefix Cultivated_vs_Wild
"""

import argparse
import bisect
import os
import subprocess
import sys
from statistics import mean, stdev


def to_float(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def finite(x):
    return x == x and x not in (float("inf"), float("-inf"))


def chr_key(c):
    n = "".join(ch for ch in c if ch.isdigit())
    return (0, int(n)) if n else (1, c)


# ---------------------------------------------------------------- 位点统计
def site_stream(vcf, sample_list, threads):
    """bcftools 子集 + fill-tags -> 逐行 (chrom, pos, ac, an)"""
    cmd = ("bcftools view -S %s --threads %d -Ou %s | "
           "bcftools +fill-tags -Ou -- -t AC,AN | "
           "bcftools query -f '%%CHROM\\t%%POS\\t%%AC\\t%%AN\\n'"
           % (sample_list, threads, vcf))
    p = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE,
                         stderr=subprocess.DEVNULL, text=True)
    return p


def build_prefix_sums(vcf, list_a, list_b, threads):
    """两群体位点流按 (chrom,pos) 对齐 -> {chrom: (pos[], cum_pi_a[], cum_pi_b[], cum_dxy[], cum_n[])}"""
    pa, pb = site_stream(vcf, list_a, threads), site_stream(vcf, list_b, threads)
    acc = {}
    n_sites = n_skip = 0
    for la, lb in zip(pa.stdout, pb.stdout):
        ca = la.rstrip("\n").split("\t")
        cb = lb.rstrip("\n").split("\t")
        if len(ca) < 4 or len(cb) < 4 or ca[0] != cb[0] or ca[1] != cb[1]:
            n_skip += 1
            continue
        ac1, an1 = to_float(ca[2]), to_float(ca[3])
        ac2, an2 = to_float(cb[2]), to_float(cb[3])
        if not (an1 >= 2 and an2 >= 2 and finite(ac1) and finite(ac2)):
            n_skip += 1
            continue
        p1, p2 = ac1 / an1, ac2 / an2
        pi_a = an1 / (an1 - 1) * 2 * p1 * (1 - p1)
        pi_b = an2 / (an2 - 1) * 2 * p2 * (1 - p2)
        dxy = p1 * (1 - p2) + p2 * (1 - p1)
        chrom, pos = ca[0], int(ca[1])
        a = acc.setdefault(chrom, [[], [0.0], [0.0], [0.0], [0]])
        a[0].append(pos)
        a[1].append(a[1][-1] + pi_a)
        a[2].append(a[2][-1] + pi_b)
        a[3].append(a[3][-1] + dxy)
        a[4].append(a[4][-1] + 1)
        n_sites += 1
    pa.stdout.close()
    pb.stdout.close()
    pa.wait()
    pb.wait()
    if pa.returncode != 0 or pb.returncode != 0:
        sys.exit("bcftools 位点统计失败 (rc=%s/%s)" % (pa.returncode, pb.returncode))
    print("[sites] 有效位点 %d | 跳过 %d" % (n_sites, n_skip))
    return acc


def window_stats(acc, chrom, start, end):
    """前缀和差分 -> (n_snp, sum_pi_a, sum_pi_b, sum_dxy)"""
    a = acc.get(chrom)
    if a is None:
        return 0, 0.0, 0.0, 0.0
    i = bisect.bisect_left(a[0], start)
    j = bisect.bisect_right(a[0], end)
    if j <= i:
        return 0, 0.0, 0.0, 0.0
    return (j - i, a[1][j] - a[1][i], a[2][j] - a[2][i], a[3][j] - a[3][i])


# ---------------------------------------------------------------- 窗口构建
def read_fai(path):
    out = {}
    with open(path) as fh:
        for ln in fh:
            p = ln.split("\t")
            if len(p) >= 2:
                out[p[0]] = int(p[1])
    return out


def gene_windows(gff, flank, chrom_len, gene_list):
    """GFF3 gene 记录 ± flank -> [(chrom, start1, end1, gene_id, gene_name, strand)]"""
    keep = None
    if gene_list:
        keep = set()
        with open(gene_list) as fh:
            for ln in fh:
                s = ln.strip()
                if s:
                    keep.add(s)
    wins = []
    with open(gff) as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            p = ln.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "gene":
                continue
            gid = name = ""
            for kv in p[8].split(";"):
                if kv.startswith("ID="):
                    gid = kv[3:]
                elif kv.startswith("Name="):
                    name = kv[5:]
            gid = gid[5:] if gid.startswith("gene:") else gid
            if keep is not None and gid not in keep and name not in keep:
                continue
            clen = chrom_len.get(p[0])
            if clen is None:
                continue
            s = max(1, int(p[3]) - flank)
            e = min(clen, int(p[4]) + flank)
            if e < s:
                continue
            wins.append((p[0], s, e, gid or "%s:%s-%s" % (p[0], p[3], p[4]),
                         name or gid, p[6]))
    return wins


def region_windows(chrom_len, win, step):
    out = []
    for chrom in sorted(chrom_len, key=chr_key):
        clen = chrom_len[chrom]
        if clen < win:
            continue
        for s in range(1, clen - win + 2, step):
            out.append((chrom, s, s + win - 1))
    return out


# ---------------------------------------------------------------- 阈值判定
def r_quantile(vals, q):
    """同 R quantile(type=7) 的线性插值分位数"""
    v = sorted(vals)
    n = len(v)
    if n == 0:
        return float("nan")
    if n == 1:
        return v[0]
    h = (n - 1) * q
    lo = int(h)
    hi = min(lo + 1, n - 1)
    return v[lo] + (h - lo) * (v[hi] - v[lo])


def threshold(rows, z, trim_sd, tail_cut=None, tail_q=None):
    """tail_cut: 手动 pi_ratio 绝对阈值(None=用分位数 tail_q)"""
    rods = [r["pi_ratio"] for r in rows]
    mu0, sd0 = mean(rods), stdev(rods)
    kept = [r for r in rows if mu0 - trim_sd * sd0 <= r["pi_ratio"] <= mu0 + trim_sd * sd0]
    n_trim = len(rows) - len(kept)
    mu_r, sd_r = mean([r["pi_ratio"] for r in kept]), stdev([r["pi_ratio"] for r in kept])
    mu_f, sd_f = mean([r["fst"] for r in kept]), stdev([r["fst"] for r in kept])
    if sd_r <= 0 or sd_f <= 0:
        sys.exit("SD 为 0，样本量不足")
    cut_r, cut_f = mu_r + z * sd_r, mu_f + z * sd_f
    # 右侧尾部阈值：默认用 pi_ratio 的 q97.5（原文 ROD_W/C>9 只是其数据集 q97.5 的取值）
    if tail_cut is None and tail_q is not None and tail_q > 0:
        tail_cut = r_quantile(rods, tail_q)
    n_top2 = n_tail = n_pass = 0
    for r in rows:
        r["z_pi_ratio"] = (r["pi_ratio"] - mu_r) / sd_r
        r["z_fst"] = (r["fst"] - mu_f) / sd_f
        r["pass_top2"] = int(r["pi_ratio"] > cut_r and r["fst"] > cut_f)
        r["pass_tail"] = int(tail_cut is not None and r["pi_ratio"] >= tail_cut)
        r["pass"] = int(r["pass_top2"] or r["pass_tail"])
        n_top2 += r["pass_top2"]
        n_tail += r["pass_tail"]
        n_pass += r["pass"]
    cuts = dict(n_trim=n_trim, cut_r=cut_r, cut_f=cut_f, tail_cut=tail_cut, tail_q=tail_q)
    return rows, cuts, dict(top2=n_top2, tail=n_tail, passed=n_pass)


# ---------------------------------------------------------------- 区间合并 / 基因注释
def merge_regions(rows, merge_gap):
    regs = []
    by_chr = {}
    for r in rows:
        if r["pass"]:
            by_chr.setdefault(r["chrom"], []).append(r)
    for chrom in sorted(by_chr, key=chr_key):
        d = sorted(by_chr[chrom], key=lambda r: r["start"])
        cur = None
        for r in d:
            if cur is not None and r["start"] - cur["end"] - 1 <= merge_gap:
                cur["end"] = max(cur["end"], r["end"])
                cur["n_win"] += 1
                cur["max_z_pi_ratio"] = max(cur["max_z_pi_ratio"], r["z_pi_ratio"])
                cur["max_z_fst"] = max(cur["max_z_fst"], r["z_fst"])
            else:
                if cur is not None:
                    regs.append(cur)
                cur = dict(chrom=chrom, start=r["start"], end=r["end"], n_win=1,
                           max_z_pi_ratio=r["z_pi_ratio"], max_z_fst=r["z_fst"])
        if cur is not None:
            regs.append(cur)
    for i, g in enumerate(regs, 1):
        g["region_id"] = "region%04d" % i
        g["len_mb"] = (g["end"] - g["start"] + 1) / 1e6
    return regs


def annotate_genes(regs, genes):
    by_chr = {}
    for g in genes:
        by_chr.setdefault(g[0], []).append(g)
    for v in by_chr.values():
        v.sort(key=lambda g: g[1])
    out = []
    for r in regs:
        for g in by_chr.get(r["chrom"], ()):
            if g[1] > r["end"]:
                break
            if g[2] >= r["start"]:
                out.append((r, g))
    return out


# ---------------------------------------------------------------- 写表
NUM = ["pi_a", "pi_b", "dxy", "pi_ratio", "fst", "z_pi_ratio", "z_fst"]
FLAGS = ["pass_top2", "pass_tail", "pass"]


def write_rows(path, rows, head_cols):
    cols = head_cols + NUM + FLAGS
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join([str(r[c]) for c in head_cols] +
                               ["%.6g" % r[c] for c in NUM] +
                               [str(r[c]) for c in FLAGS]) + "\n")


# ---------------------------------------------------------------- 主流程
def main():
    ap = argparse.ArgumentParser(
        description="Ge et al. 2023 PSR/PSG 受选择扫描（Hudson FST 统一口径）",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--level", choices=["gene", "region", "both"], default="both")
    ap.add_argument("--vcf", required=True, help="已过滤 VCF（与 run_sop.sh 受选择段同链）")
    ap.add_argument("--pop-a", required=True, help="栽培/驯化群体名")
    ap.add_argument("--pop-a-list", required=True, help="栽培群体样本名单")
    ap.add_argument("--pop-b", required=True, help="野生群体名")
    ap.add_argument("--pop-b-list", required=True, help="野生群体样本名单")
    ap.add_argument("--fai", required=True, help="参考基因组 FAI")
    ap.add_argument("--gff", required=True, help="参考 GFF3")
    ap.add_argument("--gene-list", default="", help="可选基因 ID 白名单（如 nonTE）")
    ap.add_argument("--flank", type=int, default=1000, help="基因窗口两侧扩展 bp")
    ap.add_argument("--window", type=int, default=100000, help="区间窗口大小 bp")
    ap.add_argument("--step", type=int, default=10000, help="区间滑窗步长 bp")
    ap.add_argument("--min-snp", type=int, default=10, help="SNP 数下限")
    ap.add_argument("--z", type=float, default=2.0, help="Z 阈值")
    ap.add_argument("--trim-sd", type=float, default=2.0, help="预剔除 SD 倍数")
    ap.add_argument("--pi-ratio-abs", "--rod-abs", dest="pi_ratio_abs", type=float, default=-1.0,
                    help="gene 级 pi_ratio 绝对阈值并集（手动指定）；<=0 时由 --pi-ratio-tail-q 计算")
    ap.add_argument("--pi-ratio-tail-q", type=float, default=0.975,
                    help="gene 级 pi_ratio 右侧尾部分位阈值，0.975=top 2.5%%（原文 ROD>9 即 q97.5）")
    ap.add_argument("--merge-gap", type=int, default=0,
                    help="区间合并允许间隔 bp（0=仅重叠/相接）")
    ap.add_argument("--threads", type=int, default=4, help="bcftools 解压线程")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--prefix", required=True, help="输出文件名前缀")
    a = ap.parse_args()

    os.makedirs(a.out_dir, exist_ok=True)
    chrom_len = read_fai(a.fai)
    summary = ["# gs_select summary (Ge et al. 2023, Hudson FST)",
               "level\t%s" % a.level,
               "vcf\t%s" % a.vcf,
               "pop_a(cultivated)\t%s" % a.pop_a,
               "pop_b(wild)\t%s" % a.pop_b,
               "window\t%d\tstep\t%d\tflank\t%d" % (a.window, a.step, a.flank),
               "min_snp\t%d\tz\t%g\ttrim_sd\t%g\tpi_ratio_abs\t%g\tpi_ratio_tail_q\t%g\tmerge_gap\t%d"
               % (a.min_snp, a.z, a.trim_sd, a.pi_ratio_abs, a.pi_ratio_tail_q, a.merge_gap)]

    genes = gene_windows(a.gff, a.flank, chrom_len, a.gene_list or None)
    print("[genes] GFF gene 窗口数: %d" % len(genes))
    acc = build_prefix_sums(a.vcf, a.pop_a_list, a.pop_b_list, a.threads)

    results = {}
    for level in (["gene", "region"] if a.level == "both" else [a.level]):
        print("========== level = %s ==========" % level)
        if level == "gene":
            wins, snp_rule_ge = genes, True
            tail_cut = a.pi_ratio_abs if a.pi_ratio_abs > 0 else None
            tail_q = a.pi_ratio_tail_q
        else:
            wins = region_windows(chrom_len, a.window, a.step)
            snp_rule_ge = False
            tail_cut, tail_q = None, None
        tag = a.prefix + "." + level
        print("[%s] 窗口数: %d" % (level, len(wins)))

        rows, n_low, n_bad = [], 0, 0
        for w in wins:
            n, s_a, s_b, s_d = window_stats(acc, w[0], w[1], w[2])
            drop = (n < a.min_snp) if snp_rule_ge else (n <= a.min_snp)
            if drop:
                n_low += 1
                continue
            if s_a <= 0 or s_d <= 0:
                n_bad += 1
                continue
            fst = 1.0 - (s_a + s_b) / 2.0 / s_d
            if not finite(fst):
                n_bad += 1
                continue
            rec = dict(chrom=w[0], start=w[1], end=w[2], n_snp=n,
                       pi_a=s_a, pi_b=s_b, dxy=s_d, pi_ratio=s_b / s_a, fst=fst)
            if level == "gene":
                rec["gene"], rec["gene_name"], rec["strand"] = w[3], w[4], w[5]
            rows.append(rec)
        print("[%s] 进入计算 %d | SNP 剔除 %d | pi/dxy 无效 %d"
              % (level, len(rows), n_low, n_bad))
        if len(rows) < 3:
            sys.exit("[%s] 有效窗口过少(%d)" % (level, len(rows)))

        rows, cuts, counts = threshold(rows, a.z, a.trim_sd, tail_cut, tail_q)
        print("[%s] ±%gSD 剔除 %d | pi_ratio_cut=%.4f fst_cut=%.4f | Z>%g 双高 %d | tail_cut=%s 候选 %d | 合计 %d"
              % (level, a.trim_sd, cuts["n_trim"], cuts["cut_r"], cuts["cut_f"],
                 a.z, counts["top2"],
                 ("NA" if cuts["tail_cut"] is None else "%.4f" % cuts["tail_cut"]),
                 counts["tail"], counts["passed"]))

        rows.sort(key=lambda r: (chr_key(r["chrom"]), r["start"]))
        head = (["gene", "gene_name", "strand"] if level == "gene"
                else []) + ["chrom", "start", "end", "n_snp"]
        write_rows(os.path.join(a.out_dir, tag + "_windows.tsv"), rows, head)

        if level == "region":
            regs = merge_regions(rows, a.merge_gap)
            with open(os.path.join(a.out_dir, a.prefix + ".psr_regions.tsv"), "w") as fh:
                fh.write("region_id\tchrom\tstart\tend\tn_win\tlen_mb\tmax_z_pi_ratio\tmax_z_fst\n")
                for g in regs:
                    fh.write("%s\t%s\t%d\t%d\t%d\t%.3f\t%.3f\t%.3f\n"
                             % (g["region_id"], g["chrom"], g["start"], g["end"],
                                g["n_win"], g["len_mb"], g["max_z_pi_ratio"], g["max_z_fst"]))
            with open(os.path.join(a.out_dir, a.prefix + ".psr_regions.bed"), "w") as fh:
                for g in regs:
                    fh.write("%s\t%d\t%d\t%s\t%.3f\n"
                             % (g["chrom"], g["start"] - 1, g["end"], g["region_id"],
                                g["max_z_pi_ratio"]))
            hits = annotate_genes(regs, genes)
            with open(os.path.join(a.out_dir, a.prefix + ".psr_genes.tsv"), "w") as fh:
                fh.write("region_id\tchrom\tstart\tend\tgene\tgene_name\tstrand\n")
                for g, gn in hits:
                    fh.write("%s\t%s\t%d\t%d\t%s\t%s\t%s\n"
                             % (g["region_id"], g["chrom"], g["start"], g["end"],
                                gn[3], gn[4], gn[5]))
            print("[region] 合并区间 %d | 覆盖基因行 %d" % (len(regs), len(hits)))
            summary += ["region_windows_used\t%d" % len(rows),
                        "region_pi_ratio_cut\t%.6f" % cuts["cut_r"],
                        "region_fst_cut\t%.6f" % cuts["cut_f"],
                        "region_passed_windows\t%d" % counts["passed"],
                        "region_merged\t%d" % len(regs)]
        else:
            write_rows(os.path.join(a.out_dir, a.prefix + ".psg_genes.tsv"),
                       [r for r in rows if r["pass"]], head)
            print("[gene] PSG 候选 %d / %d" % (counts["passed"], len(rows)))
            summary += ["gene_windows_used\t%d" % len(rows),
                        "gene_pi_ratio_cut\t%.6f" % cuts["cut_r"],
                        "gene_fst_cut\t%.6f" % cuts["cut_f"],
                        "gene_pi_ratio_tail_cut\t%.6f" % (cuts["tail_cut"] or float("nan")),
                        "gene_passed_top2\t%d" % counts["top2"],
                        "gene_passed_tail\t%d" % counts["tail"],
                        "gene_passed\t%d" % counts["passed"]]
        results[level] = (rows, cuts)

    # 诊断图（失败不影响主结果）
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, axes = plt.subplots(len(results), 2, figsize=(10, 3.4 * len(results)),
                                 squeeze=False)
        for i, (lv, (rows, cuts)) in enumerate(results.items()):
            for j, key in enumerate(("pi_ratio", "fst")):
                ax = axes[i][j]
                ax.hist([r[key] for r in rows], bins=80, color="grey")
                ax.axvline(cuts["cut_r"] if j == 0 else cuts["cut_f"], color="red", lw=1.5)
                ax.set_title("%s %s cut=%.3f"
                             % (lv, "pi_ratio(W/C)" if j == 0 else "Hudson FST",
                                cuts["cut_r"] if j == 0 else cuts["cut_f"]))
        fig.tight_layout()
        pdf = os.path.join(a.out_dir, a.prefix + ".gs_diagnostic.pdf")
        fig.savefig(pdf)
        print("[plot]", pdf)
    except Exception as e:
        print("WARN: 诊断图跳过:", e)

    with open(os.path.join(a.out_dir, a.prefix + ".gs_summary.txt"), "w") as fh:
        fh.write("\n".join(summary) + "\n")
    print("Done:", a.out_dir)


if __name__ == "__main__":
    main()
