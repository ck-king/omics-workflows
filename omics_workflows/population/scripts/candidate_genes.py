"""
candidate_genes.py — 三指标(Fst / XP-CLR / Pi-ratio)对齐 → Top5% → ≥2 项 → merge → 基因注释

输入:
  --fst        vcftools weir-fst 输出 (*.windowed.weir.fst, 列 CHROM/BIN_START/BIN_END/N_VARIANTS/WEIGHTED_FST/MEAN_FST)
  --pi-table   calc_rod.r 输出 (*.txt, 列 CHROM/BIN_START/BIN_END/PIA/PIB/ROD/Pi_ratio_inv/Pi_ratio)
  --xpclr      xpclr 合并结果 (*_all.chr.xpclr)
  --gff        参考 GFF3（可选；提供则输出基因注释表）
输出（--outdir 下，前缀 {P} = --prefix）:
  {P}.windows_all.tsv              三表对齐并集，不过滤，原始列保留，末列 reason 标注剔除原因
  {P}.windows_valid.tsv            有效窗口（Fst N_VARIANTS>=10、XP-CLR nSNPs>=10 非 NaN、Pi 指标非 NaN）
  {P}.top5_fst.bed                 单指标 Top5%（95% 分位阈值法）
  {P}.top5_pi_ratio.bed            Pi-ratio Top5%（Pi_ratio = PiB/PiA = pi_wild/pi_cultivated）
  {P}.top5_xpclr.bed               XP-CLR Top5%
  {P}.top5_{fst|pi_ratio|xpclr}_genes.tsv  三个 Top5% bed 各自的基因表（需 --gff）
  {P}.top2of3_windows.bed          任意 ≥2 项 Top5% 的窗口（3 方法取 2）
  {P}.candidate_regions_merge{d}.bed   按 --dist(默认 20000) 合并后的候选区间
  {P}.candidate_regions_merge{d}_genes.tsv  合并区间对应的基因表（需 --gff）

Top5% 口径: 95% 分位数阈值法，保留所有 >= 阈值的窗口（条数不一定严格 5%）。
表头约定: tsv 用普通表头行；bed 用 '#' 注释行，喂 bedtools 前先 grep -v '^#'。

用法:
  python3 candidate_genes.py --fst apt/Fst.A.B.windowed.weir.fst \
      --pi-table rod/ROD.A.B.txt --xpclr xp/A_B_all.chr.xpclr \
      --prefix A_vs_B --outdir candidate --dist 20000 --gff ref.gff3
"""

import argparse
import csv
import os

NV_MIN = 10          # 窗口内最少变异位点数
NSNP_MIN = 10        # XP-CLR 窗口内最少 SNP 数
FRAC = 0.95          # 95% 分位数阈值

# 三张表各自搬进对齐总表的列（主键另算）
FST_COLS = ["N_VARIANTS", "WEIGHTED_FST", "MEAN_FST"]
PI_COLS = ["PIA", "PIB", "ROD", "Pi_ratio_inv", "Pi_ratio"]
XPC_COLS = ["id", "pos_start", "pos_stop", "modelL", "nullL",
            "sel_coef", "nSNPs", "nSNPs_avail", "xpclr", "xpclr_norm"]

# Pi-ratio 指标：列名 → 对外标签
PI_METRIC_LABEL = {
    "Pi_ratio": "Pi-ratio",    # PiB/PiA = pi_wild/pi_cultivated（默认且唯一选项）
}


# ---------------- 数值解析 ----------------

def num(s):
    """字符串转 float；空 / NA / NaN / Inf 返回 None"""
    if s is None:
        return None
    s = s.strip()
    if s == "" or s.lower() in ("na", "nan", ".", "-"):
        return None
    try:
        v = float(s)
    except ValueError:
        return None
    if v != v or v in (float("inf"), float("-inf")):
        return None
    return v


def load_table(path, keycols, keepcols):
    """读整张表，返回 {key: {列名: 原字符串}}，所有列原样保留"""
    d = {}
    with open(path, newline="") as f:
        rd = csv.DictReader(f, delimiter="\t")
        for row in rd:
            k = tuple(row.get(c, "") for c in keycols)
            if len(k) < len(keycols) or any(x == "" for x in k):
                continue
            d[k] = {c: row.get(c, "") for c in keepcols}
    return d


# ---------------- 工具 ----------------

def chr_key(c):
    n = "".join(ch for ch in c if ch.isdigit())
    return (0, int(n)) if n else (1, c)


def chr_num(c):
    """Chr1 / chr01 / 1 → 1"""
    n = "".join(x for x in c if x.isdigit())
    return int(n) if n else None


def read_gff_genes(path):
    """
    从 GFF3 取基因区间，返回 {染色体号: [(染色体号, start, end, gene_id, gene_name), ...]}
    坐标保持 GFF 的 1-based；优先 feature=gene，没有则退回 mRNA。
    """
    genes, mrna = [], []
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] not in ("gene", "mRNA"):
                continue
            n = chr_num(p[0])
            if n is None:
                continue
            gid, name = "", ""
            for kv in p[8].split(";"):
                if kv.startswith("ID="):
                    gid = kv[3:]
                elif kv.startswith("Name="):
                    name = kv[5:]
            if not gid:
                gid = "%s:%s-%s" % (p[0], p[3], p[4])
            rec = (n, int(p[3]), int(p[4]), gid, name or gid)
            (genes if p[2] == "gene" else mrna).append(rec)

    src = genes if genes else mrna
    d = {}
    for rec in src:
        d.setdefault(rec[0], []).append(rec)
    for n in d:
        d[n].sort(key=lambda r: r[1])
    return d


def sort_keys(keys):
    """按染色体号 + 起点数值排序"""
    def sk(k):
        c, s = k[0], k[1]
        try:
            sv = float(s)
        except (TypeError, ValueError):
            sv = 0.0
        return (chr_key(c), sv)
    return sorted(keys, key=sk)


def q95(values):
    """95% 分位数（取上界，避免索引越界）"""
    v = sorted(values)
    if not v:
        return 0.0
    i = int(len(v) * FRAC)
    return v[min(i, len(v) - 1)]


def merge_windows(rows, dist):
    out, cur = [], None
    for c, s, e, m in rows:
        if cur and cur[0] == c and s - cur[2] <= dist:
            cur[2] = max(cur[2], e)
            cur[3] |= m
        else:
            if cur:
                out.append(cur)
            cur = [c, s, e, set(m)]
    if cur:
        out.append(cur)
    return out


def annotate(genes_by_chr, regions):
    """
    区间 × 基因 求交。
    regions: [(chrom_str, start_int, end_int, signal_str), ...]
    返回 [(chr_num, gene_rec, r_start, r_end, signal)]，每对 (区间, 基因) 一条
    """
    recs = []
    for c, s, e, sig in regions:
        cn = chr_num(c)
        if cn is None:
            continue
        for g in genes_by_chr.get(cn, ()):
            if g[1] > e:          # 染色体内基因按起点排序，越界即停
                break
            if g[2] >= s:         # 基因终点不早于区间起点
                recs.append((cn, g, s, e, sig))
    return recs


def by_gene(recs, order):
    """
    同一基因被多个区间命中时合并为一行（滑动窗口必然重叠，Top5% 表必须聚合）。
    返回 [(chr_num, gene_start, gene_id, gene_name, gene_end, win_start, win_end, n_windows, signals)]
    """
    d = {}
    for cn, g, s, e, sig in recs:
        k = (cn, g[3])
        r = d.get(k)
        if r is None:
            d[k] = [g, s, e, 1, {sig}]
        else:
            r[1] = min(r[1], s)
            r[2] = max(r[2], e)
            r[3] += 1
            r[4].add(sig)
    out = []
    for (cn, gid), v in d.items():
        g = v[0]
        labels = [x for x in order if x in v[4]]
        out.append((cn, g[1], g[3], g[4], g[2], v[1], v[2], v[3], "+".join(labels)))
    out.sort(key=lambda x: (x[0], x[1]))
    return out


# ---------------- 主流程 ----------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fst", default="fst/Fst.Cultivated.Wild.windowed.weir.fst")
    ap.add_argument("--pi-table", dest="pi_table", default="rod/ROD.Cultivated.Wild.txt",
                    help="Pi/ROD 表（calc_rod.r 输出，含 PIA/PIB/ROD/Pi_ratio* 列）")
    ap.add_argument("--xpclr", default="xpclr/Cultivated_Wild_all.chr.xpclr")
    ap.add_argument("--outdir", default="out")
    ap.add_argument("--prefix", default="Cultivated_vs_Wild")
    ap.add_argument("--dist", default="20000",
                    help="merge 允许的间距(bp)，默认 20000；可给多档逗号分隔，如 0,10000,20000")
    ap.add_argument("--gff", default="",
                    help="Msu7.0 GFF3 路径；给了才输出基因注释表")
    ap.add_argument("--pi-metric", default="Pi_ratio", choices=["Pi_ratio"],
                    help="Pi-ratio 度量列（Pi_ratio = PiB/PiA）")
    args = ap.parse_args()

    P = args.prefix
    PM = args.pi_metric              # 取值的列名
    PLAB = PI_METRIC_LABEL[PM]       # 对外标签 / 文件名用
    os.makedirs(args.outdir, exist_ok=True)

    print("[1/9] 读入三个文件（全部列原样保留）...")
    fst = load_table(args.fst, ("CHROM", "BIN_START", "BIN_END"), FST_COLS)
    xp = load_table(args.xpclr, ("chrom", "start", "stop"), XPC_COLS)
    pi = load_table(args.pi_table, ("CHROM", "BIN_START", "BIN_END"), PI_COLS)
    print("      Fst 表 %d 行 | XP-CLR 表 %d 行 | Pi 表 %d 行"
          % (len(fst), len(xp), len(pi)))
    print("      Pi-ratio 指标 = %s（标签 %s）" % (PM, PLAB))

    # ---- 文件 1：对齐全部（并集，不丢失任何列） ----
    all_keys = set(fst) | set(xp) | set(pi)
    path1 = os.path.join(args.outdir, "%s.windows_all.tsv" % P)
    stat = {}
    keep_keys = []
    cols = ["CHROM", "START", "END"] + FST_COLS + PI_COLS + XPC_COLS + ["reason"]
    with open(path1, "w", newline="") as w:
        w.write("\t".join(cols) + "\n")
        for k in sort_keys(all_keys):
            why = []
            # Fst 判据
            fr = fst.get(k)
            if fr is None:
                why.append("no_Fst_window")
            else:
                nv = num(fr.get("N_VARIANTS"))
                if nv is None or nv < NV_MIN:
                    why.append("Fst_NVAR<%d" % NV_MIN)
                if num(fr.get("WEIGHTED_FST")) is None:
                    why.append("Fst_NaN")
            # XP-CLR 判据
            xr = xp.get(k)
            if xr is None:
                why.append("no_XPCLR_window")
            else:
                ns = num(xr.get("nSNPs"))
                if ns is None or ns < NSNP_MIN:
                    why.append("XPCLR_nSNP<%d" % NSNP_MIN)
                if num(xr.get("xpclr")) is None:
                    why.append("XPCLR_NaN")
            # Pi 判据：值本身不参与过滤（按 SOP，PIA 即便 SNP<10 也保留原值）
            # 缺失判定跟随 --pi-metric 选定的列
            pr = pi.get(k)
            if pr is None or num(pr.get(PM)) is None:
                why.append("no_Pi")

            if not why:
                keep_keys.append(k)
                tag = "keep"
            else:
                tag = ";".join(why)
            stat[tag] = stat.get(tag, 0) + 1

            row = [k[0], k[1], k[2]]
            for c in FST_COLS:
                row.append(fr.get(c, "NA") if fr else "NA")
            for c in PI_COLS:
                row.append(pr.get(c, "NA") if pr else "NA")
            for c in XPC_COLS:
                row.append(xr.get(c, "NA") if xr else "NA")
            row.append(tag)
            w.write("\t".join(row) + "\n")

    print("[2/9] %s.windows_all.tsv      全部 %d 个窗口（%d 列）"
          % (P, len(all_keys), len(cols)))
    for k in sorted(stat, key=lambda x: -stat[x]):
        print("        %-46s %6d" % (k, stat[k]))

    # ---- 文件 2：对齐且过滤（只留判定所需字段，供下游用） ----
    path2 = os.path.join(args.outdir, "%s.windows_valid.tsv" % P)
    with open(path2, "w") as w:
        w.write("CHROM\tSTART\tEND\tN_VARIANTS\tFst\tnSNPs\t%s\tXPCLR\n" % PLAB)
        for k in keep_keys:
            nv = num(fst[k]["N_VARIANTS"])
            fv = max(num(fst[k]["WEIGHTED_FST"]), 0.0)
            ns = num(xp[k]["nSNPs"])
            xv = num(xp[k]["xpclr"])
            pv = num(pi[k][PM])
            w.write("%s\t%s\t%s\t%d\t%s\t%d\t%s\t%s\n"
                    % (k[0], k[1], k[2], nv, repr(fv), ns, repr(pv), repr(xv)))
    print("[3/9] %s.windows_valid.tsv    有效窗口 %d" % (P, len(keep_keys)))

    # ---- 阈值（三项都在过滤后的同一批窗口上算） ----
    tf = q95([max(num(fst[k]["WEIGHTED_FST"]), 0.0) for k in keep_keys])
    tp = q95([num(pi[k][PM]) for k in keep_keys])
    tx = q95([num(xp[k]["xpclr"]) for k in keep_keys])
    print("[4/9] 95%% 分位阈值：Fst=%.6f  %s=%.6f  XP-CLR=%.6f" % (tf, PLAB, tp, tx))

    # ---- 文件 3/4/5：三个单指标 Top5% bed（阈值法），同时记下命中窗口供注释用 ----
    order = ["Fst", "XP-CLR", PLAB]
    top5_hits = {}
    pm_tag = "pi_ratio"
    trips = [("%s.top5_fst.bed" % P, "Fst", tf),
             ("%s.top5_%s.bed" % (P, pm_tag), PLAB, tp),
             ("%s.top5_xpclr.bed" % P, "XP-CLR", tx)]
    for fname, label, th in trips:
        path = os.path.join(args.outdir, fname)
        hits = []
        with open(path, "w") as w:
            w.write("#chr\tstart\tend\tvalue\ttype\n")
            for k in keep_keys:
                v = (max(num(fst[k]["WEIGHTED_FST"]), 0.0) if label == "Fst"
                     else num(pi[k][PM]) if label == PLAB
                     else num(xp[k]["xpclr"]))
                if v >= th:
                    w.write("%s\t%s\t%s\t%s\t%s\n"
                            % (k[0], k[1], k[2], repr(v), label))
                    hits.append((k[0], int(k[1]), int(k[2]), label))
        # 基因表名跟 bed 文件名保持一致（XP-CLR 标签带连字符，bed 是 XPCLR）
        bbase = fname[:-4] if fname.endswith(".bed") else fname
        top5_hits[label] = (hits, bbase)
        print("[5/9] %-38s Top5%% 窗口 %d" % (fname, len(hits)))

    # ---- 文件 6：三个 Top5% bed 各自的基因表 ----
    if not (args.gff and os.path.exists(args.gff)):
        print("[6/9] 未提供 --gff，跳过 top5 基因表")
        genes_by_chr = None
    else:
        genes_by_chr = read_gff_genes(args.gff)
        ngene = sum(len(v) for v in genes_by_chr.values())
        print("[6/9] GFF 基因 %d 个，开始为三个 Top5%% bed 提取基因" % ngene)
        for label, (hits, bbase) in top5_hits.items():
            recs = annotate(genes_by_chr, hits)
            rows = by_gene(recs, [label])
            gname = bbase + "_genes.tsv"
            gout = os.path.join(args.outdir, gname)
            with open(gout, "w") as w:
                w.write("gene_id\tgene_name\tgene_chr\tgene_start\tgene_end\tgene_length_bp"
                        "\tn_windows\twin_start\twin_end\twin_span_bp\tsignals\n")
                for cn, gs, gid, gn, ge, ws, we, nw, sig in rows:
                    w.write("%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%s\n"
                            % (gid, gn, cn, gs, ge, ge - gs + 1,
                               nw, ws, we, we - ws + 1, sig))
            print("      %-40s 基因 %d 个（覆盖窗口 %d 个）"
                  % (gname, len(rows), len(hits)))

    # ---- 文件 7：>=2 项 ----
    path7 = os.path.join(args.outdir, "%s.top2of3_windows.bed" % P)
    hit = 0
    with open(path7, "w") as w:
        w.write("#chr\tstart\tend\tname\tlength\t.\tn_methods\tmethods\n")
        for k in keep_keys:
            ms = []
            if max(num(fst[k]["WEIGHTED_FST"]), 0.0) >= tf:
                ms.append("Fst")
            if num(xp[k]["xpclr"]) >= tx:
                ms.append("XP-CLR")
            if num(pi[k][PM]) >= tp:
                ms.append(PLAB)
            if len(ms) >= 2:
                hit += 1
                length = int(k[2]) - int(k[1]) + 1
                w.write("%s\t%s\t%s\t%s\t%d\t.\t%d\t%s\n"
                        % (k[0], k[1], k[2], P, length, len(ms), "+".join(ms)))
    print("[7/9] %s.top2of3_windows.bed  >=2 项窗口 %d" % (P, hit))

    # ---- 文件 8：合并 ----
    rows = []
    with open(path7) as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            meth = set(p[7].split("+"))
            rows.append((p[0], int(p[1]), int(p[2]), meth))
    rows.sort(key=lambda r: (chr_key(r[0]), r[1]))

    dists = [int(x) for x in str(args.dist).split(",") if x.strip()]
    merged_list = []
    for d in dists:
        outs = "%s.candidate_regions_merge%d.bed" % (P, d)
        path8 = os.path.join(args.outdir, outs)
        merged = merge_windows(rows, d)
        tot = 0
        with open(path8, "w") as w:
            w.write("#chr\tstart\tend\tlength\tmethods\n")
            for c, s, e, m in merged:
                length = e - s + 1
                tot += length
                w.write("%s\t%d\t%d\t%d\t%s\n"
                        % (c, s, e, length, "+".join([x for x in order if x in m])))
        merged_list.append((d, outs, merged))
        print("[8/9] %-34s -d %-6d 区间 %d  覆盖 %.2f Mb"
              % (outs, d, len(merged), tot / 1e6))

    # ---- 文件 9：合并区间对应的基因集 ----
    if genes_by_chr is None:
        print("[9/9] 未提供 --gff，跳过合并区间基因表")
        return
    for d, outs, merged in merged_list:
        gout = os.path.join(args.outdir, "%s.candidate_regions_merge%d_genes.tsv" % (P, d))
        regions = [(r[0], r[1], r[2], "+".join([x for x in order if x in r[3]]))
                   for r in merged]
        recs = annotate(genes_by_chr, regions)
        recs.sort(key=lambda x: (x[0], x[1]))
        nrow = 0
        nuniq = set()
        with open(gout, "w") as w:
            w.write("gene_id\tgene_name\tgene_chr\tgene_start\tgene_end\tgene_length_bp"
                    "\tregion_start\tregion_end\tregion_span_bp\tn_signals\tsignals\n")
            for cn, g, s, e, sig in recs:
                nrow += 1
                nuniq.add((cn, g[3]))
                w.write("%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%s\n"
                        % (g[3], g[4], cn, g[1], g[2], g[2] - g[1] + 1,
                           s, e, e - s + 1, len(sig.split("+")), sig))
        print("      %-40s 行 %d  唯一基因 %d"
              % (os.path.basename(gout), nrow, len(nuniq)))


if __name__ == "__main__":
    main()

