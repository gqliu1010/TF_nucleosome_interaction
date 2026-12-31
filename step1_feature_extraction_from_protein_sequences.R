#==========================================================
# step1_feature_extraction_from_protein_sequences.R
#
# 从蛋白质全序列中提取 41 个特征集，输出到 featureInput/
# 供下游 step2_two_stage_feature_selection_and_merging_model.R 使用
#
# 特征集清单（41 个）：
#   A. ProtFP 主成分自相关                (1)  extractProtFP
#   B. DescScales 描述符数据库            (23) AATopo, AAMolProp, ..., AATopoChg
#   C. 序列组成 / 自相关特征              (14) AAC, DC, TC, MoreauBroto, Moran,
#                                              Geary, CTDC, CTDT, CTDD, CTriad,
#                                              SOCN, QSO, PAAC, APAAC
#   D. PSSM 相关特征                      (3)  extractPSSMAcclag10,
#                                              extractPSSMmean,
#                                              extractPSSMsd
#==========================================================

library(protr)

#----------------------------------------------------------
# 参数配置
#----------------------------------------------------------
fasta_file   <- "output_sequences_DBD.fasta"   # 输入序列（FASTA）
out_dir      <- "featureInput"                  # 特征输出目录
ref_dir      <- "reference"                     # 参考表输出目录
pssm_db_path <- "swissprot/swissprot"           # PSI-BLAST 数据库路径（见 README）
pssm_lag     <- 10                              # PSSM ACC 的 lag（默认 10）

#----------------------------------------------------------
# 0. 目录与参考表
#----------------------------------------------------------
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(ref_dir, showWarnings = FALSE, recursive = TRUE)

data(AAindex)
data(AATopo)
# AAindex 参考表放在 reference/，避免被 step2 误当作特征集读入
write.table(AAindex,
            file.path(ref_dir, "AAindex2025.txt"),
            quote = FALSE, sep = "\t", row.names = FALSE, col.names = TRUE)
write.table(AAindex[, -(2:6)],
            file.path(ref_dir, "AAindex2025_data.txt"),
            quote = FALSE, sep = "\t", row.names = FALSE, col.names = TRUE)

# 读取序列 + 通过 protcheck（剔除含非标准氨基酸的序列）
proSeq <- readFASTA(fasta_file)
n_input <- length(proSeq)
proSeq <- proSeq[sapply(proSeq, protcheck)]
cat("输入序列:", n_input, "  通过 protcheck:", length(proSeq), "\n")
if(length(proSeq) == 0) stop("没有通过 protcheck 的序列")

# 特征写出辅助函数
write_feat <- function(mat, name){
  f <- file.path(out_dir, paste0(name, "_TF.txt"))
  write.table(mat, f, quote = FALSE, sep = "\t",
              row.names = TRUE, col.names = TRUE)
  cat(sprintf("  %-42s  %5d x %5d\n", basename(f), nrow(mat), ncol(mat)))
}

#----------------------------------------------------------
# A. ProtFP 主成分 + 自相关  (1)
#----------------------------------------------------------
cat("\n[A] ProtFP\n")
res_protfp <- t(sapply(proSeq, extractProtFP,
                       index = 1:531, pc = 10, lag = 5, silent = TRUE))
write_feat(res_protfp, "extractProtFP")

#----------------------------------------------------------
# B. extractDescScales：23 个氨基酸描述符数据库 (23)
#----------------------------------------------------------
cat("\n[B] extractDescScales (23 descriptor sets)\n")
desc_props <- c(
  "AATopo",    "AAMolProp",  "AAGeom",     "AAConn",
  "AAEdgeAdj", "AAInfo",     "AAMOE2D",    "AAMOE3D",
  "AAWalk",    "AAWHIM",     "AAACF",      "AABurden",
  "AACPSA",    "AADescAll",  "AA2DACOR",   "AA3DMoRSE",
  "AAConst",   "AAEigIdx",   "AAFGC",      "AAGETAWAY",
  "AARandic",  "AARDF",      "AATopoChg"
)
for(pp in desc_props){
  res <- t(sapply(proSeq, extractDescScales,
                  propmat = pp, index = NULL,
                  pc = 10, lag = 5, silent = TRUE))
  write_feat(res, paste0("extractDescScales_", pp))
}

#----------------------------------------------------------
# C. 序列组成与自相关特征  (14)
#----------------------------------------------------------
cat("\n[C] Sequence composition / autocorrelation (14)\n")
compose_funcs <- list(
  AAC         = extractAAC,
  DC          = extractDC,
  TC          = extractTC,
  MoreauBroto = extractMoreauBroto,
  Moran       = extractMoran,
  Geary       = extractGeary,
  CTDC        = extractCTDC,
  CTDT        = extractCTDT,
  CTDD        = extractCTDD,
  CTriad      = extractCTriad,
  SOCN        = extractSOCN,
  QSO         = extractQSO,
  PAAC        = extractPAAC,
  APAAC       = extractAPAAC
)
for(nm in names(compose_funcs)){
  fn  <- compose_funcs[[nm]]
  mat <- t(sapply(proSeq, fn))
  write_feat(mat, paste0("extract", nm))
}

#----------------------------------------------------------
# D. PSSM 相关特征  (3)
#    - PSI-BLAST 生成每个序列的 PSSM 矩阵
#    - 仅派生 3 类特征：
#        * extractPSSMAcc(lag = 10)  -- 自协方差
#        * rowMeans                  -- 每位置均值
#        * apply(x, 1, sd)           -- 每位置标准差
#    需要预先安装 BLAST+ 并配置数据库（见 README）
#----------------------------------------------------------
cat("\n[D] PSSM-based features (3)\n")
cat("  运行 PSI-BLAST（可能需要若干分钟）...\n")
pssm_list <- sapply(proSeq, extractPSSM,
                    database.path = pssm_db_path)

cat("  提取 PSSM 派生特征...\n")

# D1. lag=10 的 PSSM-ACC
pssm_acc <- t(sapply(pssm_list, extractPSSMAcc, lag = pssm_lag))
write_feat(pssm_acc, paste0("extractPSSMAcclag", pssm_lag))

# D2. 每位置均值
pssm_mean <- t(sapply(pssm_list, function(x) rowMeans(x)))
write_feat(pssm_mean, "extractPSSMmean")

# D3. 每位置标准差
pssm_sd <- t(sapply(pssm_list, function(x) apply(x, 1, sd)))
write_feat(pssm_sd, "extractPSSMsd")

#----------------------------------------------------------
# 完成
#----------------------------------------------------------
cat("\n===========================================\n")
n_out <- length(list.files(out_dir, pattern = "_TF\\.txt$"))
cat("完成。共输出特征文件:", n_out, "\n")
cat("输出目录:", out_dir, "\n")
cat("参考目录:", ref_dir, "\n")
cat("===========================================\n")