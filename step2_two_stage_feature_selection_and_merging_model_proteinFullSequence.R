  #==========================================================
  # 标准化方式：在下面这一行修改
  #   "zscore" -- 推荐，多源特征合并更公平
  #   "minmax" -- [0,1] 范围更直观
  #==========================================================
  scale_method <- "zscore"
  
  #==========================================================
  # 改进 1：折内重要性预筛选（默认开启）
  #   - 仅用当前外层训练集，单变量 t 检验 p 值排序
  #   - 只保留 top pre_filter_topK 的特征
  #   - 只在特征集特征数 > pre_filter_topK 时生效
  #   - 全程不接触外层测试集，不构成泄露
  # 关闭方式：use_pre_filter <- FALSE
  #==========================================================
  use_pre_filter   <- TRUE
  pre_filter_topK  <- 100
  
  #==========================================================
  # 改进 2：折内 LASSO 后按 |coef| 保留 top-N（默认开启）
  #   - 每特征集最多贡献 N 个特征到 S_f
  #   - 排序依据是当前折训练集 LASSO 拟合出的 |coef|
  #   - 只用于筛选 S_f，不涉及外层测试集
  # 关闭方式：use_lasso_topN <- FALSE
  #==========================================================

  use_lasso_topN <- TRUE
  lasso_topN     <- 20
  
  ###########################################################
  ## 依赖包
  ###########################################################
  library(caret)
  library(pROC)
  library(glmnet)
  library(PRROC)
  
  penalty_alpha <- 1
  msg <- function(...) message(paste0(...))
  
  if(!scale_method %in% c("zscore", "minmax")){
    stop("scale_method must be 'zscore' or 'minmax'")
  }
  msg("标准化方式: ", scale_method)
  msg("改进1 折内重要性预筛选: ", use_pre_filter,
      " (topK=", ifelse(use_pre_filter, pre_filter_topK, "NA"), ")")
  msg("改进2 折内 LASSO topN: ", use_lasso_topN,
      " (N=", ifelse(use_lasso_topN, lasso_topN, "NA"), ")")
  
  ###########################################################
  ## 1. 读取特征集
  ###########################################################
  folder_path <- "featureInput"
  filePath <- list.files(folder_path, pattern = "\\.txt$", full.names = TRUE)
  msg("找到特征文件数: ", length(filePath))
  if(length(filePath) == 0) stop("[ERROR] 没有找到特征文件")
  
  fnames <- gsub("\\.txt$", "", basename(filePath))
  msg("特征集: ", paste(fnames, collapse = ", "))
  
  featureList <- list()
  featureMap  <- list()
  
  for(fset in fnames){
    raw <- read.table(
      file.path(folder_path, paste0(fset, ".txt")),
      header = TRUE, sep = "\t", row.names = 1,
      stringsAsFactors = FALSE, comment.char = "!"
    )
    if("nucleosome_binding_status" %in% colnames(raw)){
      raw$nucleosome_binding_status <- NULL
    }
    cols_with_na <- colSums(is.na(raw)) > 0
    raw <- raw[, !cols_with_na, drop = FALSE]
    
    original_names <- colnames(raw)
    unified_names  <- paste0(fset, "___", original_names)
    colnames(raw)  <- unified_names
    
    featureList[[fset]] <- raw
    featureMap[[fset]]  <- data.frame(
      UnifiedName = unified_names,
      OriginalName = original_names,
      stringsAsFactors = FALSE
    )
    msg("  [读取] ", fset, " 样本=", nrow(raw), " 特征=", ncol(raw))
  }
  
  feature_map_df <- do.call(rbind, lapply(names(featureMap), function(fs){
    data.frame(FeatureSet = fs, featureMap[[fs]], stringsAsFactors = FALSE)
  }))
  write.table(
    feature_map_df, "feature_name_mapping.txt",
    quote = FALSE, sep = "\t", row.names = FALSE, col.names = TRUE
  )
  msg("已保存: feature_name_mapping.txt")
  
  ###########################################################
  ## 2. 标签对齐
  ###########################################################
  group_file <- read.table(
    "multi.label.txt",
    header = TRUE, sep = "\t", row.names = 1,
    stringsAsFactors = FALSE, comment.char = "!"
  )
  
  common_samples <- Reduce(
    intersect,
    c(list(rownames(group_file)), lapply(featureList, rownames))
  )
  msg("共同样本数: ", length(common_samples))
  if(length(common_samples) < 30) stop("[ERROR] 共同样本太少")
  
  featureList <- lapply(featureList, function(x) x[common_samples, , drop = FALSE])
  group_file  <- group_file[common_samples, , drop = FALSE]
  
  group_file$Groove.preference[group_file$Groove.preference == "Major"] <- "Yes"
  group_file$Groove.preference[group_file$Groove.preference == "Minor"] <- "No"
  group_file$Nucleosome.stability[group_file$Nucleosome.stability == "Stabilizer"] <- "Yes"
  group_file$Nucleosome.stability[group_file$Nucleosome.stability == "Destabilizer"] <- "No"
  
  bindMode <- c(
    "End.preference","Periodic.preference","Groove.preference",
    "Dyad.preference","Gyre.spanning","Orientational.preference",
    "Nucleosome.stability"
  )
  
  bindMode <- intersect(bindMode, colnames(group_file))
  
  files_written <- character(0)
  skipped_k <- character(0)
  
  ###########################################################
  ## 3. 按 bindMode 外层循环
  ###########################################################
  for(k in bindMode){
    
    msg("\n########## bindMode: ", k, " ##########")
    yk <- group_file[, k]
    print(table(yk, useNA = "ifany"))
    
    group_inf <- group_file[which(yk == "Yes" | yk == "No"), , drop = FALSE]
    samples_k <- rownames(group_inf)
    n_pos_all <- sum(group_inf[, k] == "Yes")
    n_neg_all <- sum(group_inf[, k] == "No")
    msg("  Yes=", n_pos_all, "  No=", n_neg_all)
    
    if(n_pos_all < 20 || n_neg_all < 20){
      msg("  [SKIP] ", k, "：正或负样本 < 20")
      skipped_k <- c(skipped_k, k); next
    }
    
    dataList_k <- lapply(featureList, function(x) x[samples_k, , drop = FALSE])
    tag <- ifelse(group_inf[, k] == "Yes", 1, 0)
    
    ## 外层10折
    set.seed(2); M <- 10
    posIND <- which(tag == 1); negIND <- which(tag == 0)
    posfolds <- createFolds(posIND, k = M, list = TRUE)
    negfolds <- createFolds(negIND, k = M, list = TRUE)
    posfold_values <- lapply(posfolds, function(i) posIND[i])
    negfold_values <- lapply(negfolds, function(i) negIND[i])
    
    pos_counts_te <- sapply(posfold_values, length)
    neg_counts_te <- sapply(negfold_values, length)
    pos_counts_tr <- length(posIND) - pos_counts_te
    neg_counts_tr <- length(negIND) - neg_counts_te
    
    if(any(pos_counts_te < 2) || any(neg_counts_te < 2) ||
       any(pos_counts_tr < 10) || any(neg_counts_tr < 10)){
      msg("  [SKIP] ", k, "：外层折样本数不达标")
      skipped_k <- c(skipped_k, k); next
    }
    
    my_list <- c(posfold_values, negfold_values)
    u_names <- unique(names(my_list))
    folds <- lapply(u_names, function(nm){
      unname(unlist(my_list[names(my_list) == nm]))
    })
    names(folds) <- u_names
    
    ALLsam <- NULL; ALLprob_values <- NULL; ALLtag <- NULL
    ALLpred_class <- NULL; ALLthreshold <- NULL
    foldResultList <- vector("list", M)
    S_all_list <- vector("list", M)
    lambda_opt_all_list <- vector("list", M)
    
    #########################################################
    ## 3.2 外层折循环
    #########################################################
    for(i in 1:M){
      
      msg("\n  ----- Outer fold ", i, "/", M, " -----")
      
      testIndex  <- folds[[i]]
      trainIndex <- setdiff(seq_along(samples_k), testIndex)
      y_train <- as.numeric(tag[trainIndex])
      y_test  <- as.numeric(tag[testIndex])
      n_train <- length(trainIndex)
      
      msg("  训练集 n=", n_train, " (pos=", sum(y_train), ", neg=", sum(y_train == 0), ")",
          "  测试集 n=", length(y_test), " (pos=", sum(y_test), ", neg=", sum(y_test == 0), ")")
      
      ## 内层10折
      set.seed(1000 + i)
      pos_tr <- which(y_train == 1); neg_tr <- which(y_train == 0)
      if(length(pos_tr) < 10 || length(neg_tr) < 10){
        msg("    [SKIP outer fold] 内层训练集正或负 < 10"); next
      }
      
      posfolds_inner <- createFolds(pos_tr, k = 10, list = TRUE)
      negfolds_inner <- createFolds(neg_tr, k = 10, list = TRUE)
      pv_i <- lapply(posfolds_inner, function(i) pos_tr[i])
      nv_i <- lapply(negfolds_inner, function(i) neg_tr[i])
      ml_i <- c(pv_i, nv_i)
      un_i <- unique(names(ml_i))
      inner_folds <- lapply(un_i, function(nm){
        unname(unlist(ml_i[names(ml_i) == nm]))
      })
      names(inner_folds) <- un_i
      inner_foldid <- integer(n_train)
      for(j in 1:10) inner_foldid[inner_folds[[j]]] <- j
      
      #######################################################
      ## 3.2.2 每个特征集内部：
      ##   标准化 -> 重要性预筛选(改进1) -> 内层CV选lambda
      ##   -> 重训LASSO -> 取非零 -> topN(改进2) -> S_f
      #######################################################
      S_list <- list()
      scaled_train_list <- list()
      scaled_test_list  <- list()
      
      for(fset in fnames){
        
        X_full  <- dataList_k[[fset]]
        X_train <- X_full[trainIndex, , drop = FALSE]
        X_test  <- X_full[testIndex,  , drop = FALSE]
        
        feature_names <- colnames(X_train)
        n_feat_orig <- length(feature_names)
        
        #####################################################
        ## 标准化（用 Outer_train 的 mean/sd 或 min/max）
        #####################################################
        if(scale_method == "zscore"){
          train.mean <- apply(X_train, 2, mean, na.rm = TRUE)
          train.sd   <- apply(X_train, 2, sd,   na.rm = TRUE)
          train.sd[!is.finite(train.sd) | train.sd == 0] <- 1
          X_train_scaled <- scale(X_train, center = train.mean, scale = train.sd)
          X_test_scaled  <- scale(X_test,  center = train.mean, scale = train.sd)
        } else {
          train.min <- apply(X_train, 2, min, na.rm = TRUE)
          train.max <- apply(X_train, 2, max, na.rm = TRUE)
          denom <- train.max - train.min
          denom[denom == 0] <- 1
          X_train_scaled <- scale(X_train, center = train.min, scale = denom)
          X_test_scaled  <- scale(X_test,  center = train.min, scale = denom)
        }
        colnames(X_train_scaled) <- feature_names
        colnames(X_test_scaled)  <- feature_names
        
        cols_na <- colSums(is.na(X_train_scaled)) > 0 |
          colSums(is.na(X_test_scaled)) > 0
        X_train_scaled[, cols_na] <- 0
        X_test_scaled[, cols_na]  <- 0
        
        #####################################################
        ## ===== 改进 1：折内重要性预筛选 =====
        ## 严格只用当前折训练集：
        ## - 对每个特征，比较 y=1 组和 y=0 组的均值差异（Welch t 检验）
        ## - 按 p 值从小到大排序，保留 top pre_filter_topK
        ## - 只在特征集原始特征数 > pre_filter_topK 时触发
        ## - 全程不接触 X_test_scaled，无信息泄露
        #####################################################
        if(use_pre_filter && n_feat_orig > pre_filter_topK){
          
          pvals <- vapply(seq_len(n_feat_orig), function(j){
            xj <- X_train_scaled[, j]
            ## 恒定特征直接给最差 p 值
            if(length(unique(xj[!is.na(xj)])) < 2) return(1)
            tryCatch({
              t.test(xj[y_train == 1], xj[y_train == 0])$p.value
            }, error = function(e) 1)
          }, numeric(1))
          
          pvals[is.na(pvals)] <- 1
          keep_pre <- order(pvals)[seq_len(pre_filter_topK)]
          
          X_train_scaled <- X_train_scaled[, keep_pre, drop = FALSE]
          X_test_scaled  <- X_test_scaled[,  keep_pre, drop = FALSE]
          feature_names  <- feature_names[keep_pre]
          
          msg("    [", fset, "] 预筛选 ", n_feat_orig, " -> ",
              length(feature_names))
        }
        
        x_mat <- as.matrix(X_train_scaled)
        x_test_mat <- as.matrix(X_test_scaled)
        colnames(x_mat) <- feature_names
        colnames(x_test_mat) <- feature_names
        
        scaled_train_list[[fset]] <- x_mat
        scaled_test_list[[fset]]  <- x_test_mat
        
        #####################################################
        ## 内层CV选lambda（原逻辑）
        #####################################################
        cvfit <- tryCatch(
          cv.glmnet(
            x = x_mat, y = y_train, family = "binomial", alpha = 1,
            foldid = inner_foldid, type.measure = "auc", keep = TRUE,
            standardize = FALSE
          ),
          error = function(e){
            msg("    [WARN] cv.glmnet 失败[", fset, "]: ", conditionMessage(e)); NULL
          }
        )
        
        if(is.null(cvfit)){
          lambda_opt <- 0.01
        } else {
          lam <- cvfit$lambda
          meanAUC <- rep(NA_real_, length(lam))
          for(l in seq_along(lam)){
            aucs <- rep(NA_real_, 10)
            for(j in 1:10){
              vidx <- which(inner_foldid == j)
              pv <- cvfit$fit.preval[vidx, l]
              yv <- y_train[vidx]
              ok <- !is.na(pv)
              if(sum(ok) >= 2 && length(unique(yv[ok])) >= 2 &&
                 length(unique(pv[ok])) >= 2){
                aucs[j] <- as.numeric(
                  pROC::auc(pROC::roc(yv[ok], pv[ok], direction = "<", quiet = TRUE))
                )
              }
            }
            meanAUC[l] <- mean(aucs, na.rm = TRUE)
          }
          if(all(is.na(meanAUC))){
            lambda_opt <- cvfit$lambda.min
          } else {
            mx <- max(meanAUC, na.rm = TRUE)
            cand <- which(!is.na(meanAUC) & abs(meanAUC - mx) < 1e-8)
            lambda_opt <- max(lam[cand])
          }
        }
        
        #####################################################
        ## 用 lambda_opt 在完整 Outer_train 重训 LASSO
        #####################################################
        fit_lasso <- glmnet(
          x = x_mat, y = y_train, family = "binomial",
          alpha = 1, lambda = lambda_opt,
          standardize = FALSE
        )
        
        coef.best <- t(as.matrix(coef(fit_lasso)))
        coef_vals <- as.numeric(coef.best[1, ])
        
        if(length(coef_vals) == length(feature_names) + 1){
          nz_idx <- which(coef_vals[-1] != 0)
          coef_nz <- coef_vals[-1][nz_idx]
        } else if(length(coef_vals) == length(feature_names)){
          nz_idx <- which(coef_vals != 0)
          coef_nz <- coef_vals[nz_idx]
        } else {
          cn <- setdiff(colnames(coef.best), "(Intercept)")
          coef_vec <- as.numeric(coef.best[1, cn])
          nz_idx <- which(coef_vec != 0)
          coef_nz <- coef_vec[nz_idx]
        }
        
        n_nz_before <- length(nz_idx)
        
        #####################################################
        ## ===== 改进 2：按 |coef| 保留 top-N =====
        ## - 只用当前折训练集拟合的系数，无信息泄露
        ## - |coef| 排序，保留前 lasso_topN
        #####################################################
        if(use_lasso_topN && n_nz_before > lasso_topN){
          ord <- order(abs(coef_nz), decreasing = TRUE)
          keep_n_idx <- nz_idx[ord[seq_len(lasso_topN)]]
        } else {
          keep_n_idx <- nz_idx
        }
        
        nz <- feature_names[keep_n_idx]
        
        S_list[[fset]] <- nz
        msg("    [", fset, "] lambda=", signif(lambda_opt, 3),
            "  非零=", n_nz_before,
            "  topN后=", length(nz))
      }
      
      #######################################################
      ## 3.2.3 合并 S_all
      #######################################################
      S_all <- unique(unlist(S_list, use.names = FALSE))
      all_train_mat <- do.call(cbind, scaled_train_list)
      all_test_mat  <- do.call(cbind, scaled_test_list)
      
      S_all <- intersect(S_all, colnames(all_train_mat))
      msg("    S_all 交集后特征数 = ", length(S_all))
      
      if(length(S_all) == 0){
        msg("    [SKIP outer fold] S_all 为空"); next
      }
      
      X_train_S_all <- all_train_mat[, S_all, drop = FALSE]
      X_test_S_all  <- all_test_mat[,  S_all, drop = FALSE]
      
      #######################################################
      ## 3.2.4 S_all 上复用 inner_foldid 选 lambda_opt_all
      #######################################################
      x_mat_all <- as.matrix(X_train_S_all)
      cvfit_all <- tryCatch(
        cv.glmnet(
          x = x_mat_all, y = y_train, family = "binomial",
          alpha = penalty_alpha, foldid = inner_foldid,
          type.measure = "auc", keep = TRUE,
          standardize = FALSE
        ),
        error = function(e){
          msg("    [WARN] cv.glmnet(S_all) 失败: ", conditionMessage(e)); NULL
        }
      )
      if(is.null(cvfit_all)){
        msg("    [SKIP outer fold] S_all 上 cv.glmnet 失败"); next
      }
      
      lam_all <- cvfit_all$lambda
      meanAUC_all <- rep(NA_real_, length(lam_all))
      for(l in seq_along(lam_all)){
        aucs <- rep(NA_real_, 10)
        for(j in 1:10){
          vidx <- which(inner_foldid == j)
          pv <- cvfit_all$fit.preval[vidx, l]
          yv <- y_train[vidx]
          ok <- !is.na(pv)
          if(sum(ok) >= 2 && length(unique(yv[ok])) >= 2 &&
             length(unique(pv[ok])) >= 2){
            aucs[j] <- as.numeric(
              pROC::auc(pROC::roc(yv[ok], pv[ok], direction = "<", quiet = TRUE))
            )
          }
        }
        meanAUC_all[l] <- mean(aucs, na.rm = TRUE)
      }
      
      if(all(is.na(meanAUC_all))){
        lambda_opt_all <- cvfit_all$lambda.min
      } else {
        mx <- max(meanAUC_all, na.rm = TRUE)
        cand <- which(!is.na(meanAUC_all) & abs(meanAUC_all - mx) < 1e-8)
        lambda_opt_all <- max(lam_all[cand])
      }
      lambda_idx <- which.min(abs(lam_all - lambda_opt_all))
      msg("    S_all 惩罚模型 alpha=", penalty_alpha,
          " lambda_opt_all=", signif(lambda_opt_all, 3))
      
      #######################################################
      ## 3.2.5 中位数 Youden 阈值（fit.preval 转概率）
      #######################################################
      ths <- rep(NA_real_, 10)
      for(j in 1:10){
        vidx <- which(inner_foldid == j)
        yv <- y_train[vidx]
        pv_raw <- cvfit_all$fit.preval[vidx, lambda_idx]
        pv <- plogis(pv_raw)
        ok <- !is.na(pv)
        if(sum(ok) >= 2 && length(unique(yv[ok])) >= 2 &&
           length(unique(pv[ok])) >= 2){
          ro <- pROC::roc(yv[ok], pv[ok], direction = "<", quiet = TRUE)
          best_th <- pROC::coords(
            ro, x = "best", best.method = "youden",
            ret = "threshold", transpose = FALSE
          )
          ths[j] <- as.numeric(best_th$threshold[1])
        }
      }
      t_all <- if(all(is.na(ths))) 0.5 else median(ths, na.rm = TRUE)
      msg("    t_all(median Youden) = ", signif(t_all, 3))
      
      #######################################################
      ## 3.2.6 最终模型 + 预测
      #######################################################
      fit_final_penalty <- glmnet(
        x = x_mat_all, y = y_train, family = "binomial",
        alpha = penalty_alpha, lambda = lambda_opt_all,
        standardize = FALSE
      )
      pred_prob <- as.numeric(
        predict(fit_final_penalty,
                newx = as.matrix(X_test_S_all),
                type = "response")
      )
      pred_class <- ifelse(pred_prob > t_all, 1, 0)
      
      TP <- sum(pred_class == 1 & y_test == 1)
      FP <- sum(pred_class == 1 & y_test == 0)
      TN <- sum(pred_class == 0 & y_test == 0)
      FN <- sum(pred_class == 0 & y_test == 1)
      SE  <- TP / max(TP + FN, 1)
      SP  <- TN / max(TN + FP, 1)
      ACC <- (TP + TN) / max(TP + TN + FP + FN, 1)
      PPV <- TP / max(TP + FP, 1)
      Fmeasure <- 2 * PPV * SE / max(PPV + SE, 1e-9)
      MCC <- ((TP * TN) - (FP * FN)) /
        sqrt(max((TP + FP) * (TN + FN) * (TP + FN) * (TN + FP), 1))
      
      roc_obj <- pROC::roc(y_test, pred_prob, direction = "<", quiet = TRUE)
      AUC <- as.numeric(pROC::auc(roc_obj))
      pr_obj <- PRROC::pr.curve(
        scores.class0 = pred_prob[y_test == 1],
        scores.class1 = pred_prob[y_test == 0],
        curve = FALSE
      )
      AUPRC <- pr_obj$auc.integral
      
      msg("    指标 SE=", round(SE, 3), " SP=", round(SP, 3),
          " AUC=", round(AUC, 3), " AUPRC=", round(AUPRC, 3))
      
      foldResultList[[i]] <- data.frame(
        SE = SE, SP = SP, ACC = ACC, Fmeasure = Fmeasure,
        MCC = MCC, AUC = AUC, AUPRC = AUPRC
      )
      S_all_list[[i]] <- S_all
      lambda_opt_all_list[[i]] <- lambda_opt_all
      
      ALLsam <- c(ALLsam, samples_k[testIndex])
      ALLprob_values <- c(ALLprob_values, pred_prob)
      ALLtag <- c(ALLtag, y_test)
      ALLpred_class <- c(ALLpred_class, pred_class)
      ALLthreshold <- c(ALLthreshold, rep(t_all, length(y_test)))
    }
    
    #########################################################
    ## 3.3 汇总
    #########################################################
    foldResultList <- foldResultList[!sapply(foldResultList, is.null)]
    if(length(foldResultList) == 0){
      msg("  [SKIP] ", k, "：所有外层折均无效")
      skipped_k <- c(skipped_k, k); next
    }
    
    foldResult <- do.call(rbind, foldResultList)
    averResult <- data.frame(
      SE = mean(foldResult$SE), SP = mean(foldResult$SP),
      ACC = mean(foldResult$ACC), Fmeasure = mean(foldResult$Fmeasure),
      MCC = mean(foldResult$MCC), AUC = mean(foldResult$AUC),
      AUPRC = mean(foldResult$AUPRC)
    )
    
    #########################################################
    ## 输出文件名标识启用的改进，避免覆盖
    #########################################################
    tag_parts <- c()
    if(use_pre_filter)  tag_parts <- c(tag_parts, paste0("pf", pre_filter_topK))
    if(use_lasso_topN)  tag_parts <- c(tag_parts, paste0("ln", lasso_topN))
    if(length(tag_parts) > 0){
      file_suffix <- paste0("_", scale_method, "_", paste(tag_parts, collapse = "_"))
    } else {
      file_suffix <- paste0("_", scale_method)
    }
    
    ## 与第二个代码保持一致：逐折结果（10 行）+ 末尾一行平均值，统一写入同一文件
    result_all <- rbind(foldResult, averResult)
    f1 <- paste0("selectedFeatureSets_LASSO_finalResult_averagePrediction_",
                 k, file_suffix, ".txt")
    write.table(result_all, f1, quote = FALSE, col.names = TRUE,
                row.names = FALSE, sep = "\t")
    files_written <- c(files_written, f1)
    
    f2 <- paste0("selectedFeatureSets_LASSO_finalResult_samplePrediction_",
                 k, file_suffix, ".txt")
    preRes <- data.frame(
      TFid = ALLsam, Pred = ALLprob_values, Tag = ALLtag,
      PredClass = ALLpred_class, Threshold = ALLthreshold
    )
    write.table(preRes, f2, quote = FALSE, col.names = TRUE,
                row.names = FALSE, sep = "\t")
    files_written <- c(files_written, f2)
    
    model_roc <- pROC::roc(ALLtag, ALLprob_values, direction = "<", quiet = TRUE)
    f3 <- paste0("selectedFeatureSets_LASSO_ROC_integratedPrediction_",
                 k, file_suffix, ".pdf")
    pdf(f3, width = 6, height = 5); par(cex = 1.3)
    plot(model_roc, legacy.axes = TRUE, print.auc = TRUE,
         auc.polygon = TRUE, max.auc.polygon = TRUE,
         auc.polygon.col = "orange", print.thres = FALSE)
    dev.off()
    files_written <- c(files_written, f3)
    
    scores <- data.frame(predictions = as.numeric(ALLprob_values),
                         labels = as.numeric(ALLtag))
    pr <- PRROC::pr.curve(
      scores.class0 = scores[scores$labels == 1, "predictions"],
      scores.class1 = scores[scores$labels == 0, "predictions"],
      curve = TRUE, max.compute = TRUE, min.compute = TRUE, rand.compute = TRUE
    )
    f4 <- paste0("selectedFeatureSets_LASSO_PRC_integratedPrediction_",
                 k, file_suffix, ".pdf")
    pdf(f4, width = 5, height = 5); par(cex = 1.3)
    plot(pr, color = "orange", auc.main = 1, min.plot = FALSE, max.plot = FALSE,
         rand.plot = TRUE, fill.area = FALSE, maxminrand.col = "blue",
         legend = FALSE, main = "PR curve of merged feature sets + penalty LR")
    dev.off()
    files_written <- c(files_written, f4)
    
    TP <- sum(ALLpred_class == 1 & ALLtag == 1)
    FP <- sum(ALLpred_class == 1 & ALLtag == 0)
    TN <- sum(ALLpred_class == 0 & ALLtag == 0)
    FN <- sum(ALLpred_class == 0 & ALLtag == 1)
    SE  <- TP / max(TP + FN, 1)
    SP  <- TN / max(TN + FP, 1)
    ACC <- (TP + TN) / max(TP + TN + FP + FN, 1)
    PPV <- TP / max(TP + FP, 1)
    Fmeasure <- 2 * PPV * SE / max(PPV + SE, 1e-9)
    MCC <- ((TP * TN) - (FP * FN)) /
      sqrt(max((TP + FP) * (TN + FN) * (TP + FN) * (TN + FP), 1))
    
    ResultIntegrated <- data.frame(
      SE = SE, SP = SP, ACC = ACC, Fmeasure = Fmeasure, MCC = MCC,
      AUC = as.numeric(pROC::auc(model_roc)), AUPRC = pr$auc.integral
    )
    f5 <- paste0("selectedFeatureSets_LASSO_finalResult_integratedPrediction_",
                 k, file_suffix, ".txt")
    write.table(ResultIntegrated, f5, quote = FALSE, col.names = TRUE,
                row.names = FALSE, sep = "\t")
    files_written <- c(files_written, f5)
    
    S_all_list <- S_all_list[!sapply(S_all_list, is.null)]
    if(length(S_all_list) > 0){
      S_all_long <- do.call(rbind, lapply(seq_along(S_all_list), function(idx){
        data.frame(OuterFold = idx, Feature = S_all_list[[idx]],
                   stringsAsFactors = FALSE)
      }))
      S_all_long$OriginalName <- feature_map_df$OriginalName[
        match(S_all_long$Feature, feature_map_df$UnifiedName)
      ]
      f6 <- paste0("selectedFeatureSets_LASSO_S_all_",
                   k, file_suffix, ".txt")
      write.table(S_all_long, f6, quote = FALSE, col.names = TRUE,
                  row.names = FALSE, sep = "\t")
      files_written <- c(files_written, f6)
    }
    
    lambda_opt_all_list <- lambda_opt_all_list[!sapply(lambda_opt_all_list, is.null)]
    if(length(lambda_opt_all_list) > 0){
      f7 <- paste0("selectedFeatureSets_LASSO_lambda_",
                   k, file_suffix, ".txt")
      write.table(
        data.frame(OuterFold = seq_along(lambda_opt_all_list),
                   lambda_opt_all = unlist(lambda_opt_all_list)),
        f7, quote = FALSE, col.names = TRUE, row.names = FALSE, sep = "\t"
      )
      files_written <- c(files_written, f7)
    }
  }
  
  ###########################################################
  ## 4. 结束总结
  ###########################################################
  msg("\n==========================================")
  msg("标准化方式: ", scale_method)
  msg("改进1 预筛选: ", use_pre_filter,
      " (topK=", ifelse(use_pre_filter, pre_filter_topK, "NA"), ")")
  msg("改进2 LASSO topN: ", use_lasso_topN,
      " (N=", ifelse(use_lasso_topN, lasso_topN, "NA"), ")")
  msg("跳过的 bindMode: ",
      ifelse(length(skipped_k) == 0, "无", paste(skipped_k, collapse = ", ")))
  msg("写出的文件数: ", length(files_written))
  if(length(files_written) > 0) for(f in files_written) msg("  - ", f)
  msg("==========================================")
