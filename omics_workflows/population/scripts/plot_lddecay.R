#!/usr/bin/env Rscript
# plot_lddecay.R — 多群体 LD 衰减曲线（PopLDdecay *.stat.gz）
#
# 说明:
#   PopLDdecay 的 .stat.gz 是"每个精确距离(bp)"一行，近距离处每行常只有 1-2 对位点，
#   直接连线呈噪声状。本脚本按距离分箱、以位点对数加权求平均 R²（0~2% 距离 50 箱，
#   2%~20% 40 箱，20%~100% 40 箱），x 轴以 kb 显示。
#
# 输入: -l 两列列表(群体名<TAB>xxx.stat.gz)
# 输出: <outdir>/<name>.pdf|.png（曲线图）、<outdir>/<name>.<群体>.lddecay.tsv（分箱数据）
#
# 用法:
#   Rscript plot_lddecay.R -l ld_decay.list -n 1039.lddecay -o 06.LDdecay \
#       [--maxdist 500000] [--min-pairs 0] [--colors "#E59695,#7883B0"]
#
# 颜色: --colors 按群体顺序给逗号分隔 #hex；需要 >= 群体数个颜色（不足自动循环）
# 依赖: 仅基础 R (graphics)

suppressPackageStartupMessages(library(argparse))

parser <- ArgumentParser(description = 'LD decay multi-population curve')
parser$add_argument("-l", "--list", type = "character", required = TRUE,
                    help = "两列列表: 群体名<TAB>stat.gz")
parser$add_argument("-n", "--name", type = "character", default = "lddecay",
                    help = "输出文件名前缀 [default %(default)s]")
parser$add_argument("-o", "--outdir", type = "character", default = getwd(),
                    help = "输出目录 [default getwd()]")
parser$add_argument("--maxdist", type = "integer", default = 0,
                    help = "x 轴最大距离(bp)，0=用数据最大值 [default %(default)s]")
parser$add_argument("--min-pairs", dest = "min_pairs", type = "integer", default = 0,
                    help = "丢弃位点对数少于该值的分箱（稀疏数据去近端噪声可设 1000） [default %(default)s]")
parser$add_argument("--colors", type = "character",
                    default = "#E59695,#7883B0,#4B4889,#C92632",
                    help = "群体曲线颜色（逗号分隔 #hex，按 --list 顺序，不足循环） [default %(default)s]")
parser$add_argument("--cex-lab", dest = "cex_lab", type = "double", default = 1.35,
                    help = "坐标轴标题字号 [default %(default)s]")
parser$add_argument("--cex-axis", dest = "cex_axis", type = "double", default = 1.15,
                    help = "坐标刻度字号 [default %(default)s]")
parser$add_argument("--cex-main", dest = "cex_main", type = "double", default = 1.45,
                    help = "主标题字号 [default %(default)s]")
opt <- parser$parse_args()

# ---- 分箱：三段递进（近端细、远端粗） ----
make_breaks <- function(maxd, n1 = 50, n2 = 40, n3 = 40) {
  b1 <- seq(0, 0.02 * maxd, length.out = n1 + 1)
  b2 <- seq(0.02 * maxd, 0.2 * maxd, length.out = n2 + 1)[-1]
  b3 <- seq(0.2 * maxd, maxd, length.out = n3 + 1)[-1]
  unique(round(c(b1, b2, b3)))
}

# ---- 读入 ----
lst <- read.table(opt$list, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
labels <- lst[, 1]
files  <- lst[, 2]

read_stat <- function(f) {
  con <- gzfile(f, open = "rt")
  on.exit(close(con))
  d <- read.table(con, header = FALSE, comment.char = "#", fill = TRUE)
  if (ncol(d) >= 6) {
    colnames(d) <- c("Dist", "Mean_r2", "Mean_D", "Sum_r2", "Sum_D", "NumberPairs")[seq_len(ncol(d))]
  } else {
    d <- d[, 1:2]
    colnames(d) <- c("Dist", "Mean_r2")
    d$NumberPairs <- 1
  }
  d
}

data <- list()
for (i in seq_along(files)) {
  if (!file.exists(files[i])) { cat("WARN: missing", files[i], "\n"); next }
  d <- read_stat(files[i])
  d <- d[is.finite(d$Dist) & is.finite(d$Mean_r2) & d$Dist > 0, ]
  data[[labels[i]]] <- d
}
stopifnot(length(data) > 0)

maxd <- if (opt$maxdist > 0) opt$maxdist else max(sapply(data, function(d) max(d$Dist)))
maxd <- min(maxd, max(sapply(data, function(d) max(d$Dist))))
breaks <- make_breaks(maxd)

# ---- 分箱加权平均 ----
binned <- list()
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
for (lab in names(data)) {
  d <- data[[lab]]
  d <- d[d$Dist <= maxd, ]
  bi <- findInterval(d$Dist, breaks, rightmost.closed = TRUE)
  keep <- bi >= 1 & bi < length(breaks)
  out <- do.call(rbind, lapply(unique(bi[keep]), function(k) {
    sel <- keep & bi == k
    w <- d$NumberPairs[sel]
    w[!is.finite(w) | w <= 0] <- 1
    data.frame(bin_start = breaks[k], bin_end = breaks[k + 1],
               dist_mid = (breaks[k] + breaks[k + 1]) / 2,
               n_pairs = sum(d$NumberPairs[sel], na.rm = TRUE),
               mean_r2 = sum(d$Mean_r2[sel] * w, na.rm = TRUE) / sum(w, na.rm = TRUE))
  }))
  out <- out[order(out$dist_mid), ]
  if (opt$min_pairs > 0) out <- out[out$n_pairs >= opt$min_pairs, ]
  binned[[lab]] <- out
  write.table(out, file.path(opt$outdir, paste0(opt$name, ".", lab, ".lddecay.tsv")),
              quote = FALSE, sep = "\t", row.names = FALSE)
}

# ---- 画图 ----
pal <- trimws(strsplit(opt$colors, ",")[[1]])
if (length(pal) < length(binned))
  cat("[提示] --colors 给了", length(pal), "个颜色，少于群体数", length(binned),
      "，将循环使用\n")

draw <- function() {
  options(scipen = 999)
  ymax <- max(sapply(binned, function(b) max(b$mean_r2, na.rm = TRUE)))
  # x 轴用 kb，避免 0e+00 这类科学计数刻度
  plot(NA, xlim = c(0, maxd / 1000), ylim = c(0, ymax * 1.05),
       xlab = "Distance (kb)", ylab = expression(Mean ~ italic(r)^2),
       main = "LD decay", xaxt = "n",
       cex.lab = opt$cex_lab, cex.axis = opt$cex_axis, cex.main = opt$cex_main)
  at <- axTicks(1)
  axis(1, at = at, labels = format(at, trim = TRUE, scientific = FALSE),
       cex.axis = opt$cex_axis)
  grid(col = "grey90", lty = 1)
  for (i in seq_along(binned)) {
    b <- binned[[i]]
    col <- pal[(i - 1) %% length(pal) + 1]
    lines(b$dist_mid / 1000, b$mean_r2, lwd = 2.4, col = col)
    points(b$dist_mid / 1000, b$mean_r2, pch = 16, cex = 0.6, col = col)
  }
  legend("topright", legend = names(binned), col = pal[seq_along(binned)],
         lwd = 2.4, pch = 16, cex = 1.05, bty = "n")
}

pdf(file.path(opt$outdir, paste0(opt$name, ".pdf")), width = 8, height = 6)
draw(); dev.off()
png(file.path(opt$outdir, paste0(opt$name, ".png")), width = 8, height = 6,
    units = "in", res = 200)
draw(); dev.off()
cat("Outputs:", file.path(opt$outdir, paste0(opt$name, ".pdf|.png")), "\n")
