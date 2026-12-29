#!/usr/bin/env Rscript
############################################################################
# pca_plink_plot_pretty.r
#   在 pca_plink_plot_fixed.r（原 pca_plink_plot.r + 分组列改名）基础上做的美化版：
#   - 画布默认 13 x 8 英寸 → PNG 300dpi 正好 3900 x 2400，与参考图同比例
#   - 轴标签自动带解释比例：PC1 (15.96%) / PC2 (13.64%)
#   - 置信椭圆默认打开，统一灰色虚线（不抢组的颜色）
#   - 大字加粗标题 / 刻度 / 图例，白底、无网格、黑框，点小且半透明
#
# 参数与原脚本完全兼容，新增的可选参数：
#   -v/--eigenval   plink 的 .eigenval，不给就自动从 eigenvec 同名推导
#   -c/--colors     自定义颜色，逗号分隔，如 "#9EC5E8,#F9B36C,#8ED08E,#F89B9B"
#   --pc            画哪两个 PC，如 1,2（默认 1,2）
#   --ellipse-level 椭圆置信水平，默认 0.68
#   --no-ellipse    不画椭圆
#   -F/--font       指定字体族（分组名含中文时用，如 "Noto Sans CJK SC"）
#
############################################################################

suppressPackageStartupMessages({
  library("argparse"); library(ggplot2); library(RColorBrewer)
})

parser <- ArgumentParser(description = 'pretty PCA scatter from plink')

parser$add_argument("-i", "--input", type = "character", required = T,
                    help = "plink eigenvec [required]", metavar = "filepath")
parser$add_argument("-f", "--groupfile", type = "character", required = T,
                    help = "group table [required]", metavar = "filepath")
parser$add_argument("-g", "--group", type = "character", required = T,
                    help = "group column name in groupfile [required]", metavar = "group")
parser$add_argument("-v", "--eigenval", type = "character", default = NULL,
                    help = "plink eigenval for variance %% [optional, auto-guess]")
parser$add_argument("-s", "--size", type = "double", default = 2,
                    help = "point size [default: %(default)s]")
parser$add_argument("-a", "--alpha", type = "double", default = 0.68,
                    help = "point alpha [default: %(default)s]")
parser$add_argument("-e", "--ellipse", action = "store_true",
                    help = "draw ellipse (on by default, kept for compatibility)")
parser$add_argument("--no-ellipse", dest = "no_ellipse", action = "store_true",
                    help = "turn ellipse off")
parser$add_argument("--ellipse-level", dest = "ell_level", type = "double", default = 0.95,
                    help = "ellipse confidence level [default: %(default)s]")
parser$add_argument("--pc", type = "character", default = "1,2",
                    help = "which two PCs, e.g. 1,2 or 1,3 [default: %(default)s]")
parser$add_argument("-c", "--colors", type = "character", default = NULL,
                    help = "custom colors, comma separated hex [optional]")
parser$add_argument("--keep-unmatched", dest = "keep_unmatched", action = "store_true",
                    help = "keep eigenvec samples absent from groupfile, colour them grey [default: drop]")
parser$add_argument("--unmatched-label", dest = "unmatched_label", type = "character",
                    default = "Unknown", help = "label for unmatched samples [default: %(default)s]")
parser$add_argument("-F", "--font", type = "character", default = NULL,
                    help = "font family [optional, e.g. 'Noto Sans CJK SC']")
parser$add_argument("-L", "--label", action = "store_true",
                    help = "label sample names (needs ggrepel)")
parser$add_argument("-X", "--x.lab", type = "character", default = "PCA1",
                    help = "x axis label [default: %(default)s]")
parser$add_argument("-Y", "--y.lab", type = "character", default = "PCA2",
                    help = "y axis label [default: %(default)s]")
parser$add_argument("-T", "--title", type = "character", default = "PCA",
                    help = "main title [default: %(default)s]")
parser$add_argument("-o", "--outdir", type = "character", default = getwd(),
                    help = "output directory [default: %(default)s]")
parser$add_argument("-n", "--name", type = "character", default = "demo",
                    help = "output prefix [default: %(default)s]")
parser$add_argument("-H", "--height", type = "double", default = 8,
                    help = "pic height in inches (8 -> 2400 px @300dpi) [default: %(default)s]")
parser$add_argument("-W", "--width", type = "double", default = 13,
                    help = "pic width in inches (13 -> 3900 px @300dpi) [default: %(default)s]")

opt <- parser$parse_args()

if (!file.exists(opt$outdir)) {
  if (!dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)) {
    stop("dir.create failed: outdir = ", opt$outdir)
  }
}
ellipse_on <- !isTRUE(opt$no_ellipse)
fam <- if (is.null(opt$font)) "" else opt$font

# ---- ggplot2 3.4 起 size 改成 linewidth，这里做一次兼容 -------------------
.GG_LW <- function(x) {
  if (utils::packageVersion("ggplot2") >= "3.4.0") list(linewidth = x) else list(size = x)
}

# ---- 读分组表：列名兜底 + 统一改名成 Group（同 fixed 版） ------------------
groupfile <- read.table(opt$groupfile, header = T, check.names = F,
                        stringsAsFactors = F, sep = "\t", comment.char = "", quote = "")
gcol <- if (opt$group %in% names(groupfile)) opt$group else names(groupfile)[2]
names(groupfile)[names(groupfile) == gcol] <- "Group"
grp_label <- gcol                     # 图例标题沿用你表里的真名，如"最终分群"
rownames(groupfile) <- groupfile[, 1]

# ---- 读 eigenvec：兼容 plink1.9（无表头）/ plink2（#FID IID PC1..） --------
first_line <- readLines(opt$input, n = 1, warn = FALSE)
if (grepl("FID|IID|PC1", first_line)) {
  tab <- read.table(opt$input, header = T, check.names = F,
                    stringsAsFactors = F, comment.char = "")
  names(tab)[1] <- sub("^#", "", names(tab)[1])
  id  <- as.character(tab[["IID"]])
  mat <- tab[, grep("^PC[0-9]+$", names(tab)), drop = FALSE]
  mat[] <- lapply(mat, as.numeric)
  pca_table <- cbind(data.frame(V2 = id, stringsAsFactors = F), mat)
  names(pca_table) <- c("V2", paste0("V", seq_len(ncol(mat)) + 2))
  rownames(pca_table) <- id
} else {
  pca_table <- read.table(opt$input, header = F, check.names = F,
                          stringsAsFactors = F, fill = T, row.names = 1)
}

# ---- 合并：分组表里没有的样本，默认丢弃，加 --keep-unmatched 则画成灰色 -------
inter <- intersect(rownames(pca_table), rownames(groupfile))
if (length(inter) == 0) {
  stop("eigenvec 与分组表没有共同样本：检查两边样本名是否同一套（有无 .bam/.vcf 后缀之类）")
}
miss <- setdiff(rownames(pca_table), rownames(groupfile))
un_lab <- opt$unmatched_label

if (length(miss) > 0) {
  if (isTRUE(opt$keep_unmatched)) {
    message(sprintf("[提示] eigenvec 有 %d 个样本不在分组表里，已保留并标为 '%s'（灰色）",
                    length(miss), un_lab))
  } else {
    message(sprintf("[提示] eigenvec 有 %d 个样本不在分组表里，已剔除（要保留请加 --keep-unmatched）",
                    length(miss)))
  }
}
message(sprintf("[提示] eigenvec %d 个样本，分组表匹配上 %d 个", nrow(pca_table), length(inter)))

if (isTRUE(opt$keep_unmatched)) {
  rows <- rownames(pca_table)
  mdf  <- pca_table
  gv   <- rep(un_lab, length(rows))
  hit  <- rows %in% rownames(groupfile)
  if (any(hit)) gv[hit] <- as.character(groupfile[rows[hit], "Group"])
  mdf$Group <- gv
} else {
  mdf <- cbind(pca_table[inter, ], groupfile[inter, ])
  mdf$Group <- as.character(groupfile[inter, "Group"])
}

# 组顺序：真实分组按样本数降序，"未分组"固定排最后
lv <- names(sort(table(mdf$Group), decreasing = TRUE))
if (un_lab %in% lv) lv <- c(setdiff(lv, un_lab), un_lab)
mdf$Group <- factor(mdf$Group, levels = lv)

# ---- 选 PC + 解释比例 ------------------------------------------------------
pc <- suppressWarnings(as.integer(strsplit(gsub(" ", "", opt$pc), ",")[[1]]))
if (length(pc) != 2 || any(is.na(pc))) {
  pc <- c(1L, 2L)
  message("[提示] --pc 解析失败，回退 1,2")
}
pcx <- paste0("V", pc[1] + 2)          # V3 = PC1, V4 = PC2 ...
pcy <- paste0("V", pc[2] + 2)
if (!all(c(pcx, pcy) %in% names(mdf))) {
  stop("eigenvec 里没有 ", pcx, "/", pcy, "，最多只有 ",
       ncol(pca_table) - 1, " 个 PC")
}

ev_file <- opt$eigenval
if (is.null(ev_file)) {
  guess <- sub("eigenvec$", "eigenval", opt$input)
  if (file.exists(guess)) ev_file <- guess
}
pct <- NULL
if (!is.null(ev_file) && file.exists(ev_file)) {
  eig <- scan(ev_file, quiet = TRUE)
  pct <- eig / sum(eig) * 100
} else {
  message("[提示] 没找到 .eigenval，轴标签不带百分比（可用 -v 指定）")
}

lab_x <- opt$x.lab
lab_y <- opt$y.lab
if (!is.null(pct)) {
  if (identical(lab_x, "PCA1")) lab_x <- sprintf("PC%d (%.2f%%)", pc[1], pct[pc[1]])
  if (identical(lab_y, "PCA2")) lab_y <- sprintf("PC%d (%.2f%%)", pc[2], pct[pc[2]])
}

# ---- 配色：20 色板（前 10 色低饱和柔和，11-20 中饱和补位），类别再多自动插值 ----
pal_default <- c(
  "#8FB7DD", "#F0A868", "#8CC98C", "#EF9A9A",   # 蓝 橙 绿 粉红（贴参考图）
  "#AA67C1", "#D1C09E", "#6776C1", "#CCA4CC",   # 紫 米 蓝紫 淡紫
  "#67C1B9", "#C16794", "#C2CE3B", "#B42D2D",   # 青 玫红 黄绿 深红
  "#3BCE3B", "#3B3BCE", "#CE3BCE", "#A2603F",   # 绿 深蓝 洋红 棕
  "#A2993F", "#70AB36", "#CE3B6C", "#3BCE78"    # 橄榄 草绿 桃红 翠绿
)
lv_lab  <- levels(mdf$Group)
has_un  <- un_lab %in% lv_lab
n_real  <- length(lv_lab) - as.integer(has_un)
n_grp   <- length(lv_lab)

if (!is.null(opt$colors)) {
  raw <- trimws(strsplit(opt$colors, ",")[[1]])
  if (length(raw) < n_real) {
    message(sprintf("[提示] 只给了 %d 个颜色，补足到 %d 个（未分组固定灰色）", length(raw), n_real))
    raw <- grDevices::colorRampPalette(raw)(n_real)
  }
  pal_real <- raw[seq_len(n_real)]
} else if (n_real <= length(pal_default)) {
  pal_real <- pal_default[seq_len(n_real)]
} else {
  pal_real <- grDevices::colorRampPalette(pal_default)(n_real)
  message(sprintf("[提示] %d 类超过 20 色板，自动插值到 %d 个颜色；建议用 -c 手工指定，或按亚群分面画",
                  n_real, n_real))
}
pal <- pal_real
if (has_un) pal <- c(pal_real, stats::setNames("#BEBEBE", un_lab))
names(pal) <- lv_lab
if (has_un) {
  message(sprintf("[提示] %d 个真实分组 + '%s'（灰色），共 %d 个图例项", n_real, un_lab, length(pal)))
} else {
  message(sprintf("[提示] %d 个分组，使用 %d 个颜色", n_real, length(pal)))
}

# ---- 主题：白底 / 无网格 / 黑框 / 大字加粗 --------------------------------
th <- theme_bw(base_size = 18, base_family = fam) +
  theme(
    panel.grid       = element_blank(),
    panel.border     = do.call(element_rect, c(list(colour = "black", fill = NA), .GG_LW(0.9))),
    axis.text        = element_text(colour = "black", size = 15, face = "bold"),
    axis.ticks       = do.call(element_line, c(list(colour = "black"), .GG_LW(0.6))),
    axis.ticks.length = unit(0.18, "cm"),
    axis.title       = element_text(size = 20, face = "bold"),
    plot.title       = element_text(size = 26, face = "bold", hjust = 0.5,
                                    margin = margin(b = 6)),
    legend.title     = element_text(size = if (n_grp > 10) 14 else 17, face = "bold"),
    legend.text      = element_text(size = if (n_grp > 10) 13 else 16, face = "bold"),
    legend.key       = element_rect(fill = "grey95", colour = NA),
    legend.key.size  = unit(0.62, "cm"),
    legend.background = element_blank(),
    legend.position  = "right",
    plot.margin      = margin(14, 16, 10, 12)
  )

# 固定成 PCx / PCy 两列，避免依赖 .data[[]] 的 ggplot2 版本
mdf$PCx <- mdf[[pcx]]
mdf$PCy <- mdf[[pcy]]

p <- ggplot(mdf, aes(x = PCx, y = PCy, group = Group)) +
  geom_point(aes(colour = Group), shape = 16, size = opt$size,
             alpha = opt$alpha, show.legend = TRUE) +
  scale_colour_manual(name = grp_label, values = pal,
                      guide = guide_legend(ncol = if (n_grp > 8) 2 else 1,
                                           override.aes = list(size = 2.6, alpha = 1))) +
  labs(x = lab_x, y = lab_y, title = opt$title) +
  th

# ---- 置信椭圆：统一灰色虚线，不跟组色混 --------------------------------
if (ellipse_on) {
  ok_grp <- setdiff(names(which(table(mdf$Group) >= 3)), un_lab)
  skip_grp <- setdiff(as.character(levels(mdf$Group)), ok_grp)
  if (length(skip_grp) > 0) {
    message(sprintf("[提示] 以下组不画椭圆（样本 <3 或为未分组）：%s",
                    paste(skip_grp, collapse = ", ")))
  }
  p <- p + do.call(stat_ellipse,
                   c(list(data = subset(mdf, Group %in% ok_grp),
                          geom = "path", level = opt$ell_level,
                          colour = "grey45", linetype = "dashed",
                          show.legend = FALSE), .GG_LW(0.45)))
}

# ---- 可选：样本名标签 ----------------------------------------------------
if (opt$label) {
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    p <- p + ggrepel::geom_text_repel(aes(label = V2), size = 2.4, colour = "black",
                                      max.overlaps = 60, show.legend = FALSE)
  } else {
    message("[提示] 没装 ggrepel，退回 geom_text")
    p <- p + geom_text(aes(label = V2), size = 2.4, colour = "black",
                       vjust = -0.7, show.legend = FALSE)
  }
}

# ---- 输出：直接开设备，不走 ggsave（避开不同 ggplot2 版本对 device 的传参差异） ----
W <- suppressWarnings(as.numeric(opt$width))
H <- suppressWarnings(as.numeric(opt$height))
if (length(W) != 1 || is.na(W) || W <= 0) { W <- 13; message("[提示] -W 无效，用 13") }
if (length(H) != 1 || is.na(H) || H <= 0) { H <- 8;  message("[提示] -H 无效，用 8") }
out_pdf <- file.path(opt$outdir, paste0(opt$name, ".pdf"))
out_png <- file.path(opt$outdir, paste0(opt$name, ".png"))

if (isTRUE(capabilities("cairo"))) {
  ok <- tryCatch({ grDevices::cairo_pdf(filename = out_pdf, width = W, height = H); TRUE },
                 error = function(e) FALSE)
  if (!ok) grDevices::pdf(file = out_pdf, width = W, height = H)
} else {
  grDevices::pdf(file = out_pdf, width = W, height = H)
}
print(p); invisible(dev.off())

if (isTRUE(capabilities("cairo"))) {
  grDevices::png(filename = out_png, width = W, height = H, units = "in", res = 300,
                 type = "cairo")
} else {
  grDevices::png(filename = out_png, width = W, height = H, units = "in", res = 300)
}
print(p); invisible(dev.off())

cat(sprintf("完成：样本 %d，分组 %d 类，画布 %.0f x %.0f 英寸 (%d x %d px @300dpi)\n",
            nrow(mdf), n_grp, W, H, round(W * 300), round(H * 300)))
cat(sprintf("输出：%s\n      %s\n", out_pdf, out_png))
