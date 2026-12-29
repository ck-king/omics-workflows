#!/usr/bin/env Rscript
# ROD 计算 (PIA=栽培, PIB=野生): 输出 ROD.txt 及 PIAkept/PIAremoved 子集
# 用法: Rscript calc_rod.r -a pi.AA.windowed.pi -b pi.BB.windowed.pi -p 前缀 -o outdir

library("argparse")

parser <- ArgumentParser(description='The reduction of diversity (ROD), defined as: ROD = 1 - pi(domesticated)/pi(wild)')

parser$add_argument("-a", "--domesticated", type="character", required=T,
        help="input popA pi result file for domesticated pop [required]",
        metavar="domesticated")

parser$add_argument("-b", "--wild", type="character", required=T,
        help="input popB pi result file for wild pop [required]",
        metavar="wild")

parser$add_argument("-o", "--outdir", type="character", default=getwd(),
        help="output file directory [default %(default)s]",
        metavar="path")

parser$add_argument("-p", "--prefix", type="character", default="ROD",
        help="out file name prefix [default %(default)s]",
        metavar="prefix")

opt <- parser$parse_args()

if( !file.exists(opt$outdir) ){
  if( !dir.create(opt$outdir, showWarnings=FALSE, recursive=TRUE) ){
    stop(paste("dir.create failed: outdir=", opt$outdir, sep=""))
  }
}

# vcftools --window-pi 对无位点的窗口会写 -nan，read.table 会把整列读成 character，
# 后面 min()/quantile() 直接报错。这里强制转 numeric，非数字变 NA（不影响正常数据）
pop1 <- read.table(opt$domesticated, sep="\t", header=T, comment.char="")
pop1$PI <- suppressWarnings(as.numeric(pop1$PI))
n_pia_nonnum <- sum(is.na(pop1$PI))
if( n_pia_nonnum > 0 ){
  cat(paste0("WARNING: PIA 有 ", n_pia_nonnum, " 行不是数字(如 -nan)，已按缺失处理\n"))
}
pop1 <- data.frame(CHROM=pop1$CHROM, BIN_START=pop1$BIN_START,
                   BIN_END=pop1$BIN_END, PIA=pop1$PI)

pop2 <- read.table(opt$wild, sep="\t", header=T, comment.char="")
pop2$PI <- suppressWarnings(as.numeric(pop2$PI))
n_pib_nonnum <- sum(is.na(pop2$PI))
if( n_pib_nonnum > 0 ){
  cat(paste0("WARNING: PIB 有 ", n_pib_nonnum, " 行不是数字(如 -nan)，已按缺失处理\n"))
}
pop2 <- data.frame(CHROM=pop2$CHROM, BIN_START=pop2$BIN_START,
                   BIN_END=pop2$BIN_END, PIB=pop2$PI)

# 补值：栽培组全基因组"非零最小 Pi"的一半（同原版）
pia_pos <- pop1$PIA[!is.na(pop1$PIA) & pop1$PIA > 0]
if( length(pia_pos) > 0 ){
  epsA <- min(pia_pos)/2
  if( !is.finite(epsA) || epsA<=0 ){ epsA<-1e-5 }
  cat( paste0("PIA fill value ( = min(nonzero PI_domesticated)/2 ): ", epsA, "\n") )
  cat( paste0("  reference | min: ", min(pia_pos),
              " | 1% quantile: ", as.numeric(quantile(pia_pos, 0.01)),
              " | nonzero windows: ", length(pia_pos), "\n") )
}else{
  epsA <- 1e-5
  cat("WARNING: PIA 全为零或全缺失，补值回落到 1e-5\n")
}

# all.y=TRUE：以野生(pop2)窗口为基准做左连接
data <- merge(pop1, pop2, by=c("CHROM","BIN_START","BIN_END"), all.y=TRUE)

# 补值前的原始 PIA 必须留下：补完后 PIA 等于 epsA，数值上分不出"补的"和"真的"
pia_raw <- data$PIA

n_pia_fill <- sum( is.na(data$PIA) | data$PIA<=0 )
n_pib_fill <- sum( is.na(data$PIB) )
data$PIA[is.na(data$PIA) | data$PIA<=0]<-epsA
data$PIB[is.na(data$PIB)]<-0
cat( paste0("filled windows: PIA(domesticated)=", n_pia_fill,
            ", PIB(wild)=", n_pib_fill, "\n") )

data$ROD<-1-(data$PIA/data$PIB)
data$Pi_ratio_inv<-data$PIA/data$PIB   # 栽培/野生 (与 ROD 互补: ROD = 1 - Pi_ratio_inv)
data$Pi_ratio<-data$PIB/data$PIA       # 野生/栽培 (pi_ratio 约定; 原 Pi_ratio2)

data$ROD[!is.finite(data$ROD)]<-NA
data$Pi_ratio_inv[!is.finite(data$Pi_ratio_inv)]<-NA
data$Pi_ratio[!is.finite(data$Pi_ratio)]<-NA

colnames(data)<-c( "CHROM" ,"BIN_START",  "BIN_END","PIA","PIB","ROD","Pi_ratio_inv","Pi_ratio")
head(data)
write.table(data,
        file=paste0(opt$outdir,"/",opt$prefix,".txt"),
        sep = "\t",row.names = F,quote =F)
cat( paste0("windows written (all): ", nrow(data), "\n") )

# ============================================================
# 保留 / 剔除名单：判据只看原始 PIA，补值后的数值不参与判断
keep <- !is.na(pia_raw) & pia_raw > 0

filt <- data[ keep, ]
drop <- data[!keep, ]

if( nrow(drop) > 0 ){
  drop$PIA_raw     <- pia_raw[!keep]
  drop$drop_reason <- ifelse( is.na(pia_raw[!keep]), "PIA_missing", "PIA_zero" )
  colnames(drop) <- c("CHROM","BIN_START","BIN_END","PIA","PIB",
                      "ROD","Pi_ratio_inv","Pi_ratio","PIA_raw","drop_reason")
}

write.table(filt, file=paste0(opt$outdir,"/",opt$prefix,"_PIAkept.txt"),
            sep="\t", row.names=F, quote=F)
write.table(drop, file=paste0(opt$outdir,"/",opt$prefix,"_PIAremoved.txt"),
            sep="\t", row.names=F, quote=F)

cat( paste0("windows kept    (raw PIA > 0) : ", nrow(filt), "\n") )
cat( paste0("windows removed              : ", nrow(drop),
            "  (missing ", sum(is.na(pia_raw)), " + zero ", sum(!is.na(pia_raw) & pia_raw<=0), ")\n") )
cat( paste0("  -> ", opt$prefix, "_PIAkept.txt\n") )
cat( paste0("  -> ", opt$prefix, "_PIAremoved.txt\n") )

# 全表口径 vs 保留口径的 95% 分位；注意 07 是在三方交集上重算，三者不同
q_all   <- if( any(is.finite(data$Pi_ratio)) ) as.numeric(quantile(data$Pi_ratio, 0.95, na.rm=TRUE)) else NA
q_clean <- if( any(is.finite(filt$Pi_ratio)) ) as.numeric(quantile(filt$Pi_ratio, 0.95, na.rm=TRUE)) else NA
cat( paste0("Pi_ratio 95% quantile | all: ", q_all, " | kept only: ", q_clean, "\n") )
cat( paste0("  注意：kept only 的阈值是在'剔除后重新算'的，若要跟 07/其他组比，必须统一用 all 的口径\n") )

cat("done.\n")
