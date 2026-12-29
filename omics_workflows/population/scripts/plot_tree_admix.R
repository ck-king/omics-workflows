#!/usr/bin/env Rscript
# plot_tree_admix.R — NJ 树 + 分组色条 + ADMIXTURE K2-4 拼合图（严格按树拓扑顺序对齐）
# 用法:
#   Rscript plot_tree_admix.R \
#     -t 04.tree/p_dis_all.nwk -e 03.pca/1039.pca.eigenvec \
#     -f 00.data/1039_group_id.txt -g Group \
#     -d 05.admixture --admix-prefix 1039.admix -k 2,3,4 \
#     -n 1039.tree_admix -o 05.admixture

suppressPackageStartupMessages({
  library(ape)
  library(argparse)
})

parser <- ArgumentParser(description = 'NJ tree + group bar + ADMIXTURE barplot')
parser$add_argument("-t", "--tree", type = "character", required = TRUE, help = "Newick 树文件")
parser$add_argument("-e", "--eigenvec", type = "character", required = TRUE, help = "plink .eigenvec (取第2列样本顺序)")
parser$add_argument("-f", "--groupfile", type = "character", required = TRUE, help = "分组表 (Sample/Group)")
parser$add_argument("-g", "--group", type = "character", default = "Group", help = "分组列名 [default %(default)s]")
parser$add_argument("-d", "--admix-dir", type = "character", required = TRUE, help = "ADMIXTURE .Q 文件所在目录")
parser$add_argument("--admix-prefix", type = "character", required = TRUE, help = ".Q 文件前缀, 如 1039.admix")
parser$add_argument("-k", "--ks", type = "character", default = "2,3,4", help = "画哪些 K, 逗号分隔 [default %(default)s]")
parser$add_argument("-n", "--name", type = "character", default = "tree_admix", help = "输出文件名前缀 [default %(default)s]")
parser$add_argument("-o", "--outdir", type = "character", default = getwd(), help = "输出目录 [default getwd()]")
parser$add_argument("--group-colors", type = "character", default = "",
                    help = "分组色条颜色: 逗号分隔 #hex（按组顺序）或 Group=#hex,...；默认内置 4 色")
parser$add_argument("--admix-colors", type = "character",
                    default = "#E59695,#7883B0,#4B4889,#C92632",
                    help = "ADMIXTURE 组分配色(逗号分隔 #hex，按 K 循环) [default %(default)s]")
parser$add_argument("--legend-cex", type = "double", default = 0.85, help = "图例字号 [default %(default)s]")
parser$add_argument("--title-cex", type = "double", default = 1.2, help = "面板标题字号 [default %(default)s]")
parser$add_argument("--tip-cex", type = "double", default = 0.5, help = "树端样本点大小 [default %(default)s]")
opt <- parser$parse_args()

ks <- as.integer(strsplit(opt$ks, ",")[[1]])

# ---------- 读入数据 ----------
tree <- ladderize(read.tree(opt$tree))
n_tips <- Ntip(tree)
cat(sprintf("Tree: %d tips\n", n_tips))

eigenvec <- read.table(opt$eigenvec, header = FALSE, stringsAsFactors = FALSE)
q_order <- eigenvec[, 2]

pop <- read.table(opt$groupfile, header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                  check.names = FALSE)
samp_col <- colnames(pop)[1]
grp_col  <- opt$group
if (!grp_col %in% colnames(pop)) grp_col <- colnames(pop)[2]
pop <- data.frame(sample = pop[[samp_col]], group = pop[[grp_col]],
                  stringsAsFactors = FALSE)

# 分组配色（按已知标签映射；未知标签按默认色板循环）
col_map <- c(Indica = "#E59695", Japonica = "#7883B0",
             Wild_Japonica = "#4B4889", Wild_Indica = "#C92632",
             G1 = "#E59695", G2 = "#7883B0", G3 = "#4B4889", G4 = "#C92632")
default_cols <- c("#E59695", "#7883B0", "#4B4889", "#C92632", "#8ED08E", "#F9B36C")
pref_order <- c("Indica", "Japonica", "Wild_Japonica", "Wild_Indica", "G1", "G2", "G3", "G4")
groups <- unique(pop$group)
groups <- c(intersect(pref_order, groups), setdiff(groups, pref_order))
pop_col <- setNames(rep(default_cols, length.out = length(groups)), groups)
known <- intersect(groups, names(col_map))
pop_col[known] <- col_map[known]
if (nzchar(opt$group_colors)) {
  parts <- strsplit(opt$group_colors, ",")[[1]]
  if (any(grepl("=", parts))) {
    for (p in parts) {
      kv <- strsplit(p, "=", fixed = TRUE)[[1]]
      if (length(kv) == 2) pop_col[trimws(kv[1])] <- trimws(kv[2])
    }
  } else {
    for (i in seq_len(min(length(groups), length(parts))))
      pop_col[groups[i]] <- trimws(parts[i])
  }
}

# ---------- 树的真实叶子顺序 (bottom -> top) ----------
pdf(file = NULL)
plot(tree, direction = "rightwards", show.tip.label = FALSE,
     edge.width = 0.1, no.margin = TRUE)
lp <- get("last_plot.phylo", envir = .PlotPhyloEnv)
yy <- lp$yy[1:n_tips]
plot_order <- tree$tip.label[order(yy)]
dev.off()
cat(sprintf("Plot order captured: %d tips\n", n_tips))

tip_group <- pop$group[match(plot_order, pop$sample)]
tip_group[is.na(tip_group)] <- "NA"
tip_color <- pop_col[tip_group]
tip_color[is.na(tip_color)] <- "#CCCCCC"
cat("Groups (in tree order): ",
    paste(sprintf("%s=%d", groups, sapply(groups, function(g) sum(tip_group == g))),
          collapse = " "),
    sprintf(" NA=%d\n", sum(tip_group == "NA")), sep = "")

# ---------- 读 Q 文件并按树顺序重排 ----------
q_list <- list()
for (k in ks) {
  fname <- sprintf("%s/%s.%d.Q", opt$admix_dir, opt$admix_prefix, k)
  q <- as.matrix(read.table(fname, header = FALSE))
  colnames(q) <- paste0("K", seq_len(k))
  q <- q[match(plot_order, q_order), , drop = FALSE]
  q[is.na(q)] <- 0
  q_list[[as.character(k)]] <- q
  cat(sprintf("K=%d: %d x %d\n", k, nrow(q), ncol(q)))
}

# ADMIXTURE 组分配色（可用 --admix-colors 指定）
admix_pal <- trimws(strsplit(opt$admix_colors, ",")[[1]])
ac <- list()
for (k in ks) {
  cols <- if (k == 2) admix_pal[1:2] else if (k == 3) admix_pal[c(1, 2, 4)] else admix_pal[seq_len(min(k, length(admix_pal)))]
  ac[[as.character(k)]] <- setNames(cols, paste0("K", seq_len(k)))
}

# ---------- 画图 ----------
bot_mar <- 0.3
top_mar <- 1.8
n_panels <- 2 + length(ks)

make_figure <- function() {
  layout(matrix(seq_len(n_panels), 1, n_panels),
         widths = c(0.40, 0.02, rep(0.19, length(ks))))
  par(bg = "white")

  par(mar = c(bot_mar, 0, top_mar, 0), xpd = NA)
  plot(tree, direction = "rightwards", show.tip.label = FALSE,
       edge.width = 0.3, edge.color = "#666666")
  tiplabels(pch = 21, bg = tip_color, col = "gray40", cex = opt$tip_cex)
  title("NJ tree", line = 0.2, cex.main = opt$title_cex)

  tip_color_bar <- rev(tip_color)
  par(mar = c(bot_mar, 0, top_mar, 0), xpd = NA)
  plot(0, 0, type = "n", xlim = c(0, 1), ylim = c(0, n_tips),
       axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
  for (i in seq_len(n_tips)) {
    rect(0, n_tips - i, 1, n_tips - i + 1,
         col = tip_color_bar[i], border = NA)
  }
  legend(x = 0.5, y = n_tips + 8, legend = groups, fill = pop_col[groups],
         border = NA, bty = "n", cex = opt$legend_cex, horiz = TRUE,
         x.intersp = 0.2, xjust = 0.5)

  for (k in ks) {
    par(mar = c(bot_mar, 0.1, top_mar, 0.3), xpd = NA)
    mat <- t(q_list[[as.character(k)]])
    barplot(mat, col = ac[[as.character(k)]], border = NA,
            horiz = TRUE, axes = FALSE, axisnames = FALSE,
            space = 0, xaxs = "i", yaxs = "i",
            main = paste0("K = ", k), cex.main = opt$title_cex)
  }
}

# ---------- 输出 ----------
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
pdf_out <- file.path(opt$outdir, paste0(opt$name, ".pdf"))
png_out <- file.path(opt$outdir, paste0(opt$name, ".png"))
pdf(pdf_out, width = 12, height = 10); make_figure(); dev.off()
png(png_out, width = 12, height = 10, units = "in", res = 200); make_figure(); dev.off()
cat("Output:", pdf_out, png_out, "\n")
