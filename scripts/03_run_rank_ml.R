#!/usr/bin/env Rscript
# =============================================================================
# ImmPrint | Step 3: train/evaluate one model on one dataset (CLI)
# Models: glmnet, svmRadial, rf, bart (caret). 80/20 stratified split,
# repeated k-fold CV, held-out ROC/PR, permutation feature importance.
# Run once per dataset listed by 03_make_vaccine_tsv.sh. See scripts/README.md.
# Author: Stephanie P Hao (sphao@bu.edu)
# =============================================================================


suppressPackageStartupMessages({
  library(optparse)
  library(readr)
  library(dplyr)
  library(stringr)
  library(tibble)
  library(ggplot2)
  library(pROC)
  library(PRROC)
  library(kernlab)
  
  # caret stack
  library(caret)
  library(glmnet)
  library(e1071)
  library(randomForest)
  
  # BART
  library(dbarts)
})

# ----------------------------
# Helpers
# ----------------------------

logloss <- function(y01, p, eps = 1e-15) {
  p <- pmin(pmax(p, eps), 1 - eps)
  -mean(y01 * log(p) + (1 - y01) * log(1 - p))
}

brier <- function(y01, p) mean((p - y01)^2)

make_outdir <- function(base_outdir, infile, model) {
  b <- basename(infile)
  stem <- sub("\\.csv$", "", b, ignore.case = TRUE)
  outdir <- file.path(base_outdir, model, stem)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  outdir
}


get_features_and_response <- function(df, response, n_meta_cols, feature_prefix) {
  if (!response %in% names(df)) {
    stop("Response column not found: ", response)
  }
  if (ncol(df) < n_meta_cols) {
    stop("n_meta_cols=", n_meta_cols, " but ncol(df)=", ncol(df))
  }
  
  # Meta columns are first n_meta_cols
  meta_cols <- names(df)[seq_len(n_meta_cols)]
  
  # All candidate feature columns = non-meta, non-response
  all_nonmeta <- setdiff(names(df), meta_cols)
  all_nonmeta <- setdiff(all_nonmeta, response)
  
  # Features: prefer prefix if it matches anything; otherwise fall back to all non-meta, non-response
  if (!is.null(feature_prefix)) {
    pref <- all_nonmeta[startsWith(all_nonmeta, feature_prefix)]
    feat_cols <- if (length(pref) > 0) pref else all_nonmeta
  } else {
    feat_cols <- all_nonmeta
  }
  
  if (length(feat_cols) == 0) {
    stop("No feature columns found (after meta/response exclusion and prefix logic).")
  }
  
  
  # Build X matrix
  X <- df %>%
    dplyr::select(dplyr::all_of(feat_cols)) %>%
    dplyr::mutate(dplyr::across(
      dplyr::everything(),
      ~ suppressWarnings(as.numeric(trimws(as.character(.))))
    ))
  
  # Drop all-NA / zero-variance cols
  keep <- which(colSums(!is.na(X)) > 0)
  if (length(keep) == 0) stop("All features are NA after numeric coercion.")
  X <- X[, keep, drop = FALSE]
  
  nzv <- caret::nearZeroVar(X, saveMetrics = TRUE)
  if (any(nzv$nzv)) X <- X[, !nzv$nzv, drop = FALSE]
  
  # Response as 0/1 numeric + factor neg/pos
  y_raw <- df[[response]]
  y_chr <- tolower(trimws(as.character(y_raw)))
  
  y01 <- dplyr::case_when(
    y_chr == "highresponder" ~ 1,
    y_chr == "lowresponder"  ~ 0,
    TRUE ~ NA_real_
  )
  
  if (any(is.na(y01))) {
    stop(
      "Response column contains values other than highResponder / lowResponder.\n",
      "Found: ", paste(unique(y_chr), collapse = ", ")
    )
  }
  
  y_fac <- factor(
    ifelse(y01 == 1, "pos", "neg"),
    levels = c("neg", "pos")
  )
  
  if (any(is.na(y01))) {
    bad_vals <- unique(y_chr[is.na(y01)])
    stop(
      "Invalid response labels found in column '", response, "'.\n",
      "Expected: highResponder / lowResponder\n",
      "Found: ", paste(bad_vals, collapse = ", ")
    )
  }
  
  y_fac <- factor(ifelse(y01 == 1, "pos", "neg"), levels = c("neg", "pos"))
  
  list(X = X, y01 = y01, y_fac = y_fac, feat_cols = colnames(X))
}

compute_rank_metrics <- function(y01, y_fac, p_pos, boot_n = 0) {
  stopifnot(length(y01) == length(p_pos), length(y_fac) == length(p_pos))
  if (length(unique(y01)) < 2) stop("Need both classes to compute ROC/AUC.")
  
  # pROC ROC/AUC. Fixed direction: controls = neg (low), cases = pos (high);
  # p_pos = P(high responder), so higher scores should indicate cases.
  roc_obj <- pROC::roc(response = y_fac, predictor = p_pos,
                       levels = c("neg", "pos"), direction = "<", quiet = TRUE)
  auc_roc <- as.numeric(pROC::auc(roc_obj))

  # AUC < 0.5 = worse-than-chance ranking on this split (not a label error)
  if (is.finite(auc_roc) && auc_roc < 0.5) {
    warning("AUC < 0.5: model ranks below chance on this split.")
  }
  
  pr <- PRROC::pr.curve(
    scores.class0 = p_pos[y01 == 1],
    scores.class1 = p_pos[y01 == 0],
    curve = TRUE
  )
  auc_pr <- as.numeric(pr$auc.integral)
  
  auc_ci <- c(NA_real_, NA_real_, NA_real_)
  if (boot_n > 0) {
    auc_ci <- tryCatch(
      as.numeric(pROC::ci.auc(roc_obj, method = "bootstrap", boot.n = boot_n)),
      error = function(e) {
        warning("Bootstrap CI failed: ", conditionMessage(e))
        c(NA_real_, NA_real_, NA_real_)
      }
    )
  }
  
  list(
    roc_obj = roc_obj,
    auc_roc = auc_roc,
    auc_ci  = auc_ci,
    pr_curve = pr,
    auc_pr = auc_pr,
    ll = logloss(y01, p_pos),
    brier = brier(y01, p_pos)
  )
}


write_roc_pr_outputs <- function(outdir, metrics, tag = "") {
  # ROC curve df
  roc_df <- tibble(
    fpr = 1 - metrics$roc_obj$specificities,
    tpr = metrics$roc_obj$sensitivities,
    threshold = metrics$roc_obj$thresholds
  )
  readr::write_csv(roc_df, file.path(outdir, paste0("roc_curve", tag, ".csv")))
  
  # PR curve df (PRROC uses recall/precision)
  pr_df <- tibble(
    recall = metrics$pr_curve$curve[, 1],
    precision = metrics$pr_curve$curve[, 2],
    threshold = metrics$pr_curve$curve[, 3]
  )
  readr::write_csv(pr_df, file.path(outdir, paste0("pr_curve", tag, ".csv")))
  
  auc_value <- as.numeric(metrics$auc_roc)
  
  # ROC plot
  p <- ggplot(roc_df, aes(x = fpr, y = tpr)) +
    geom_line(color = "#05998c", linewidth = 1) +
    geom_abline(linetype = 2, color = "grey60") +
    coord_equal() +
    labs(
      title = "ROC curve",
      subtitle = sprintf("AUC = %.3f", auc_value),
      x = "False positive rate (1 - specificity)",
      y = "True positive rate (sensitivity)"
    )+
    theme_classic()
  
  ggsave(file.path(outdir, paste0("roc_plot", tag, ".pdf")), p, width = 6, height = 6)
}

# ---- safe AUC helper (expects y_fac levels c("neg","pos")) ----
auc_from_probs <- function(y_fac, p_pos) {
  roc_obj <- pROC::roc(y_fac, p_pos, levels = c("neg","pos"), direction = "<", quiet = TRUE)
  as.numeric(pROC::auc(roc_obj))
}

# ---- permutation importance based on AUC drop (threshold-free) ----
perm_importance_auc <- function(predict_prob_fun, X, y_fac,
                                baseline_auc = NULL,
                                max_features = 300,
                                n_permute = 1,
                                seed = 42) {
  set.seed(seed)
  
  # Optionally cap features for speed
  feats <- colnames(X)
  if (length(feats) > max_features) feats <- feats[seq_len(max_features)]
  
  # baseline
  if (is.null(baseline_auc)) {
    p0 <- predict_prob_fun(X)
    baseline_auc <- auc_from_probs(y_fac, p0)
  }
  
  out <- vector("list", length(feats))
  
  for (i in seq_along(feats)) {
    f <- feats[i]
    drops <- numeric(n_permute)
    
    for (b in seq_len(n_permute)) {
      Xp <- X
      Xp[[f]] <- sample(Xp[[f]], replace = FALSE)
      
      pb <- predict_prob_fun(Xp)
      auc_b <- auc_from_probs(y_fac, pb)
      
      drops[b] <- baseline_auc - auc_b
    }
    
    out[[i]] <- tibble::tibble(
      feature = f,
      baseline_auc = baseline_auc,
      mean_auc_drop = mean(drops),
      sd_auc_drop = ifelse(n_permute > 1, stats::sd(drops), NA_real_)
    )
  }
  
  dplyr::bind_rows(out) %>%
    dplyr::arrange(dplyr::desc(mean_auc_drop))
}

# ---- model-native importance for caret models (if available) ----
native_varimp_caret <- function(model) {
  vi <- tryCatch(caret::varImp(model, scale = FALSE), error = function(e) NULL)
  if (is.null(vi)) return(NULL)
  
  df <- vi$importance
  df$feature <- rownames(df)
  rownames(df) <- NULL
  
  # caret sometimes returns columns like "Overall" or per-class
  # Convert to a single score column if needed
  if ("Overall" %in% names(df)) {
    df <- dplyr::select(df, feature, Overall) %>%
      dplyr::rename(score = Overall)
  } else {
    # If per-class exists, take mean across numeric columns
    num_cols <- names(df)[sapply(df, is.numeric)]
    df$score <- rowMeans(df[, num_cols, drop = FALSE], na.rm = TRUE)
    df <- dplyr::select(df, feature, score)
  }
  
  df %>% dplyr::arrange(dplyr::desc(score))
}

# ---- model-native importance for dbarts (if available) ----
native_varimp_dbarts <- function(fit, feat_names) {
  # Some dbarts fits carry varcount; shape varies by version
  if (!("varcount" %in% names(fit))) return(NULL)
  
  vc <- fit$varcount
  # try to coerce to numeric vector per feature
  # possibilities: matrix [iter x p], array, or list by chain
  v <- NULL
  if (is.matrix(vc) && ncol(vc) == length(feat_names)) {
    v <- colMeans(vc)
  } else if (is.array(vc) && length(dim(vc)) >= 2 && dim(vc)[2] == length(feat_names)) {
    # average over all dims except feature dim
    v <- apply(vc, 2, mean)
  }
  
  if (is.null(v)) return(NULL)
  
  tibble::tibble(
    feature = feat_names,
    score = as.numeric(v),
    score_norm = as.numeric(v) / sum(as.numeric(v))
  ) %>% dplyr::arrange(dplyr::desc(score))
}


# ----------------------------
# Model runners
# ----------------------------

run_caret_model <- function(model_name, X, y_fac, folds, repeats, seed) {
  set.seed(seed)
  
  ctrl <- trainControl(
    method = ifelse(repeats > 1, "repeatedcv", "cv"),
    number = folds,
    repeats = repeats,
    classProbs = TRUE,
    summaryFunction = twoClassSummary,
    savePredictions = "final",
    allowParallel = TRUE
  )
  
  # modest defaults; you can expand grids later
  tuneLength <- 10
  
  m <- caret::train(
    x = X,
    y = y_fac,
    method = model_name,
    metric = "ROC",
    trControl = ctrl,
    tuneLength = tuneLength,
    preProcess = c("center", "scale")
  )
  
  # caret stores CV preds in m$pred; ensure we use the bestTune subset
  preds <- m$pred
  if (!is.null(m$bestTune) && nrow(m$bestTune) > 0) {
    for (nm in names(m$bestTune)) {
      preds <- preds[preds[[nm]] == m$bestTune[[nm]], , drop = FALSE]
    }
  }
  
  list(model = m, preds = preds)
}

run_bart_dbarts_cv <- function(X, y01, folds, repeats, seed,
                               n.samples = 1000, n.burn = 500, n.thin = 1,
                               n.trees = 75L, n.chains = 4L, n.threads = 1L) {
  
  set.seed(seed)
  
  # Build a data.frame for formula interface
  dat <- as.data.frame(X, check.names = FALSE)
  dat$.y <- y01
  
  idx <- seq_len(nrow(dat))
  all_preds <- list()
  
  for (r in seq_len(repeats)) {
    fold_list <- caret::createFolds(factor(y01), k = folds, returnTrain = FALSE)
    
    for (k in seq_along(fold_list)) {
      test_idx  <- fold_list[[k]]
      train_idx <- setdiff(idx, test_idx)
      
      train_dat <- dat[train_idx, , drop = FALSE]
      test_dat  <- dat[test_idx,  setdiff(names(dat), ".y"), drop = FALSE]
      
      # --- Fit BART using dbarts API you have ---
      fit <- dbarts::bart2(
        .y ~ .,
        data = train_dat,
        test = test_dat,
        n.samples = n.samples,
        n.burn = n.burn,
        n.thin = n.thin,
        n.trees = n.trees,
        n.chains = n.chains,
        n.threads = n.threads,
        combineChains = TRUE,
        keepTrees = TRUE,
        verbose = FALSE
      )
      
      # --- Extract posterior draws for test predictions ---
      # In dbarts, this is typically fit$yhat.test : [n.samples x n_test] per chain
      # If combineChains=FALSE, it's often an array; we’ll coerce robustly.
      
      yhat_test <- fit$yhat.test
      n_test <- length(test_idx)
      
      # Coerce yhat_test into a 2D matrix called `draws`
      # representing either [n_draws x n_test] OR one of the chain-stacked variants.
      if (is.array(yhat_test) && length(dim(yhat_test)) == 3) {
        # Could be [iter x test x chain] OR [test x iter x chain], etc.
        # We'll stack chains along the first dimension, then fix orientation below.
        draws <- do.call(rbind, lapply(seq_len(dim(yhat_test)[3]), function(ch) yhat_test[, , ch]))
      } else {
        draws <- as.matrix(yhat_test)
      }
      
      # Now handle the possible orientations:
      # 1) [n_draws x n_test]
      # 2) [n_test x n_draws]
      # 3) [n_test*n_chains x n_draws]
      # 4) [n_draws x n_test*n_chains] (rare)
      if (ncol(draws) == n_test) {
        # Case 1 OK: [n_draws x n_test]
        draws_ok <- draws
        p_mean <- colMeans(draws_ok)
        p_sd   <- apply(draws_ok, 2, sd)
        
      } else if (nrow(draws) == n_test) {
        # Case 2: [n_test x n_draws]
        draws_ok <- t(draws)
        p_mean <- colMeans(draws_ok)
        p_sd   <- apply(draws_ok, 2, sd)
        
      } else if (nrow(draws) == n_test * n.chains) {
        # Case 3: [n_test*n_chains x n_draws]  (your observed 660 x 200)
        n_draws <- ncol(draws)
        arr <- array(NA_real_, dim = c(n_test, n_draws, n.chains))
        for (ch in seq_len(n.chains)) {
          rows <- ((ch - 1) * n_test + 1):(ch * n_test)
          arr[, , ch] <- draws[rows, , drop = FALSE]
        }
        # Combine chains: flatten draws across chains
        p_mean <- apply(arr, 1, function(m) mean(as.vector(m)))
        p_sd   <- apply(arr, 1, function(m) sd(as.vector(m)))
        
      } else if (ncol(draws) == n_test * n.chains) {
        # Case 4: [n_draws x (n_test*n_chains)]
        draws_t <- t(draws)  # [n_test*n_chains x n_draws]
        n_draws <- ncol(draws_t)
        arr <- array(NA_real_, dim = c(n_test, n_draws, n.chains))
        for (ch in seq_len(n.chains)) {
          rows <- ((ch - 1) * n_test + 1):(ch * n_test)
          arr[, , ch] <- draws_t[rows, , drop = FALSE]
        }
        p_mean <- apply(arr, 1, function(m) mean(as.vector(m)))
        p_sd   <- apply(arr, 1, function(m) sd(as.vector(m)))
        
      } else {
        stop(
          "Cannot align BART yhat.test with test fold.\n",
          "dim(yhat.test) = ", paste(dim(yhat_test), collapse = " x "), "\n",
          "dim(draws)     = ", paste(dim(draws), collapse = " x "), "\n",
          "n_test = ", n_test, ", n.chains = ", n.chains
        )
      }
      
      # At this point, p_mean and p_sd must be length n_test
      stopifnot(length(p_mean) == n_test, length(p_sd) == n_test)
      
      all_preds[[length(all_preds) + 1]] <- tibble::tibble(
        rowIndex = test_idx,
        Repeat = r,
        Fold = k,
        pos = as.numeric(p_mean),
        pos_sd = as.numeric(p_sd),
        neg = 1 - as.numeric(p_mean)
      )
      
    }
  }
  
  preds <- dplyr::bind_rows(all_preds) %>%
    dplyr::arrange(Repeat, Fold, rowIndex) %>%
    dplyr::mutate(
      y01 = y01[rowIndex],
      obs = ifelse(y01 == 1, "pos", "neg")
    )
  
  # Final fit on full data (for downstream)
  final_fit <- dbarts::bart2(
    .y ~ .,
    data = dat,
    n.samples = n.samples,
    n.burn = n.burn,
    n.thin = n.thin,
    n.trees = n.trees,
    n.chains = n.chains,
    n.threads = n.threads,
    combineChains = TRUE,
    keepTrees = TRUE,
    verbose = FALSE
  )
  
  list(model = final_fit, preds = preds)
}


# ----------------------------
# CLI
# ----------------------------

option_list <- list(
  make_option(c("-f", "--file"), type = "character", help = "Input CSV file"),
  make_option(c("-m", "--model"), type = "character", default = "glmnet",
              help = "Model: glmnet | svmRadial | rf | bart"),
  make_option(c("-o", "--outdir"), type = "character", default = "ml_outputs",
              help = "Base output directory"),
  make_option(c("-r", "--response"), type = "character", help = "Binary response column (0/1 or coercible)"),
  make_option(c("--n_meta_cols"), type = "integer", default = 35, help = "Number of metadata columns at start"),
  make_option(c("--feature_prefix"), type = "character",
              help = "Prefix for feature columns (default BTMgsva__). Use empty string to disable."),
  make_option(c("--folds"), type = "integer", default = 10, help = "CV folds"),
  make_option(c("--repeats"), type = "integer", default = 10, help = "CV repeats"),
  make_option(c("--seed"), type = "integer", default = 42, help = "Random seed"),
  make_option(c("--id_col"), type = "character", default = "", help = "Optional sample ID column to carry into predictions"),
  make_option(c("--test_frac"), type = "double", default = 0.2,
              help = "Holdout test fraction (default 0.2)"),
  make_option(c("--split_seed"), type = "integer", default = 123,
              help = "Seed for train/test split"),
  make_option(c("--bart_n_samples"), type="integer", default=1000),
  make_option(c("--bart_n_burn"),    type="integer", default=500),
  make_option(c("--bart_n_thin"),    type="integer", default=1),
  make_option(c("--bart_n_chains"),  type="integer", default=4),
  make_option(c("--bart_n_threads"), type="integer", default=1),
  make_option(c("--bootstrap_ci"), type = "integer", default = 0,
              help = "Number of bootstrap replicates for ROC AUC CI (0 = off)"),
  make_option(c("--fi_method"), type="character", default="permute",
              help="Feature importance: permute | native | both"),
  make_option(c("--fi_max_features"), type="integer", default=300,
              help="Max features to compute permutation importance for"),
  make_option(c("--fi_n_permute"), type="integer", default=1,
              help="Permutations per feature (1 is fast; 5-10 is stabler)")
  
)

opt <- parse_args(OptionParser(option_list = option_list))

if (is.null(opt$file) || is.null(opt$response)) {
  stop("You must provide --file and --response")
}

model <- tolower(opt$model)
if (!model %in% c("glmnet", "svmradial", "rf", "bart")) {
  stop("Unknown --model. Use: glmnet | svmRadial | rf | bart")
}

feature_prefix <- opt$feature_prefix
if (!is.null(feature_prefix) && feature_prefix == "") feature_prefix <- NULL

outdir <- make_outdir(opt$outdir, opt$file, model)

# ----------------------------
# Load + prepare data
# ----------------------------
df <- readr::read_csv(opt$file, show_col_types = FALSE)

prep <- get_features_and_response(
  df = df,
  response = opt$response,
  n_meta_cols = opt$n_meta_cols,
  feature_prefix = feature_prefix
)

X <- prep$X
y01 <- prep$y01
y_fac <- prep$y_fac

# ---- outer train/test split (experiment design) ----
set.seed(opt$split_seed)

train_idx <- caret::createDataPartition(
  y_fac,
  p = 1 - opt$test_frac,
  list = FALSE
)

test_idx <- setdiff(seq_len(nrow(X)), train_idx)

X_train  <- X[train_idx, , drop = FALSE]
y_train  <- y_fac[train_idx]
y01_train <- y01[train_idx]

X_test   <- X[test_idx, , drop = FALSE]
y_test   <- y_fac[test_idx]
y01_test <- y01[test_idx]

saveRDS(
  list(train_idx = train_idx, test_idx = test_idx),
  file.path(outdir, "split_indices.rds")
)


# Optional ID
id_vals <- NULL
if (nzchar(opt$id_col) && opt$id_col %in% names(df)) {
  id_vals <- df[[opt$id_col]]
}

# ----------------------------
# Fit + CV predictions
# ----------------------------
if (model %in% c("glmnet", "svmradial", "rf")) {
  caret_name <- switch(model,
                       glmnet = "glmnet",
                       svmradial = "svmRadial",
                       rf = "rf")
  
  res <- run_caret_model(
    model_name = caret_name,
    X = X_train,
    y_fac = y_train,
    folds = opt$folds,
    repeats = opt$repeats,
    seed = opt$seed
  )
  
  
  # caret predictions: one row per holdout prediction
  preds <- res$preds %>%
    mutate(
      y01 = ifelse(obs == "pos", 1, 0),
      file = opt$file
    )
  
  # For consistency across models: keep rowIndex + prob(pos)
  pred_out <- preds %>%
    transmute(
      file,
      rowIndex,
      Repeat = ifelse("Rep" %in% names(preds), Rep, NA),
      Fold = ifelse("Fold" %in% names(preds), Fold, NA),
      obs = as.character(obs),
      y01,
      pos = as.numeric(pos),
      neg = as.numeric(neg)
    )
  
  # rowIndex is relative to X_train; map back to full-dataset row index
  pred_out <- pred_out %>%
    mutate(rowIndex = train_idx[rowIndex])
  
  if (!is.null(id_vals) && "rowIndex" %in% names(pred_out)) {
    pred_out <- pred_out %>% mutate(id = id_vals[rowIndex])
  }
  
  # Ranking metrics
  met <- compute_rank_metrics(
    y01 = pred_out$y01,
    y_fac = factor(pred_out$obs, levels = c("neg","pos")),
    p_pos = pred_out$pos,
    boot_n = opt$bootstrap_ci
  )
  
  # Save model + preds
  saveRDS(res$model, file.path(outdir, "model.rds"))
  write_csv(pred_out, file.path(outdir, "predictions.csv"))
  
  # ---- Holdout test evaluation (80/20) ----
  test_prob <- as.numeric(predict(res$model, newdata = X_test, type = "prob")[, "pos"])
  
  met_test <- compute_rank_metrics(
    y01  = y01_test,
    y_fac = y_test,
    p_pos = test_prob,
    boot_n = opt$bootstrap_ci
  )
  
  test_pred_out <- tibble::tibble(
    file = opt$file,
    rowIndex = test_idx,
    obs = as.character(y_test),
    y01 = y01_test,
    pos = test_prob,
    neg = 1 - test_prob
  )
  
  if (!is.null(id_vals)) {
    test_pred_out <- test_pred_out %>% mutate(id = id_vals[rowIndex])
  }
  
  dir.create(file.path(outdir, "test_holdout"), showWarnings = FALSE)
  readr::write_csv(test_pred_out, file.path(outdir, "test_holdout", "predictions.csv"))
  readr::write_csv(
    tibble::tibble(
      file = opt$file, model = model,
      n_test = length(test_idx),
      auc_roc = met_test$auc_roc,
      auc_roc_ci_low  = met_test$auc_ci[1],
      auc_roc_ci_mid  = met_test$auc_ci[2],
      auc_roc_ci_high = met_test$auc_ci[3],
      auc_pr  = met_test$auc_pr,
      logloss = met_test$ll,
      brier   = met_test$brier,
      bootstrap_ci = opt$bootstrap_ci
    ),
    file.path(outdir, "test_holdout", "metrics.csv")
  )
  write_roc_pr_outputs(file.path(outdir, "test_holdout"), met_test)
  
  
  # ---- Feature importance ----
  fi_method <- tolower(opt$fi_method)
  
  # predictor for permutation importance (returns prob(pos))
  predict_prob_fun <- function(Xnew) {
    as.numeric(predict(res$model, newdata = Xnew, type = "prob")[, "pos"])
  }
  
  fi_list <- list()
  
  if (fi_method %in% c("native", "both")) {
    vi_native <- native_varimp_caret(res$model)
    if (!is.null(vi_native)) {
      readr::write_csv(vi_native, file.path(outdir, "feature_importance_native.csv"))
    }
  }
  
  if (fi_method %in% c("permute", "both")) {
    # IMPORTANT: compute permutation FI on the holdout test set
    vi_perm <- perm_importance_auc(
      predict_prob_fun = predict_prob_fun,
      X = X_test,
      y_fac = y_test,
      baseline_auc = met_test$auc_roc,
      max_features = opt$fi_max_features,
      n_permute = opt$fi_n_permute,
      seed = opt$seed
    )
    readr::write_csv(vi_perm, file.path(outdir, "test_holdout", "feature_importance_permute_auc.csv"))
  }
  
} else {
  # ---- BART ONLY: sanitize feature names so dbarts formula works ----
  safe_names <- make.names(colnames(X_train), unique = TRUE)
  
  name_map <- tibble::tibble(
    feature_orig = colnames(X_train),
    feature_safe = safe_names
  )
  
  colnames(X_train) <- safe_names
  colnames(X_test)  <- safe_names
  
  readr::write_csv(name_map, file.path(outdir, "bart_feature_name_map.csv"))
  
  # BART (dbarts) repeated CV
  res <- run_bart_dbarts_cv(
    X = X_train, y01 = y01_train,
    folds = opt$folds, repeats = opt$repeats, seed = opt$seed,
    n.samples = opt$bart_n_samples,
    n.burn    = opt$bart_n_burn,
    n.thin    = opt$bart_n_thin,
    n.chains  = opt$bart_n_chains,
    n.threads = opt$bart_n_threads
  )
  
  preds <- res$preds %>%
    mutate(
      y01 = y01_train[rowIndex],
      obs = ifelse(y01 == 1, "pos", "neg"),
      file = opt$file
    )
  
  preds <- preds %>% mutate(rowIndex = train_idx[rowIndex])
  
  if (!is.null(id_vals)) {
    preds <- preds %>% mutate(id = id_vals[rowIndex])
  }
  
  # Ranking metrics
  met <- compute_rank_metrics(
    y01 = preds$y01,
    y_fac = factor(preds$obs, levels = c("neg","pos")),
    p_pos = preds$pos,
    boot_n = opt$bootstrap_ci
  )
  
  # Save model + preds
  saveRDS(res$model, file.path(outdir, "model.rds"))
  write_csv(preds, file.path(outdir, "predictions.csv"))
  
  # ---- Holdout test evaluation (BART): posterior draws + uncertainty ----
  dir.create(file.path(outdir, "test_holdout"), showWarnings = FALSE)
  
  newdat <- as.data.frame(X_test, check.names = FALSE)
  draws <- predict(res$model, newdata = newdat)
  draws <- as.matrix(draws)
  
  # Ensure orientation is [n_draws x n_test]
  if (nrow(draws) == nrow(newdat) && ncol(draws) > 1) draws <- t(draws)
  
  # Posterior summaries per sample
  test_prob <- as.numeric(colMeans(draws))                 # posterior mean P(pos)
  pos_sd    <- apply(draws, 2, sd)
  pos_q025  <- apply(draws, 2, quantile, probs = 0.025)
  pos_q50   <- apply(draws, 2, quantile, probs = 0.50)
  pos_q975  <- apply(draws, 2, quantile, probs = 0.975)
  ci_width  <- pos_q975 - pos_q025
  
  # Metrics computed on posterior mean (ranking AUC etc.)
  met_test <- compute_rank_metrics(
    y01 = y01_test,
    y_fac = y_test,
    p_pos = test_prob,
    boot_n = opt$bootstrap_ci
  )
  
  # Save posterior table for downstream
  post_tbl <- tibble::tibble(
    file = opt$file,
    rowIndex = test_idx,
    obs = as.character(y_test),
    y01 = y01_test,
    pos_mean = test_prob,
    pos_sd   = pos_sd,
    pos_q025 = pos_q025,
    pos_q50  = pos_q50,
    pos_q975 = pos_q975,
    ci_width = ci_width,
    neg_mean = 1 - test_prob
  )
  
  if (!is.null(id_vals)) post_tbl <- post_tbl %>% mutate(id = id_vals[rowIndex])
  
  readr::write_csv(post_tbl, file.path(outdir, "test_holdout", "posterior_predictions.csv"))
  
  # Save the usual "predictions.csv" too (mean only, for consistency)
  test_pred_out <- post_tbl %>%
    transmute(
      file, rowIndex, obs, y01,
      pos = pos_mean,
      neg = 1 - pos_mean,
      pos_sd, pos_q025, pos_q50, pos_q975, ci_width,
      id = if ("id" %in% names(post_tbl)) id else NA_character_
    )
  readr::write_csv(test_pred_out, file.path(outdir, "test_holdout", "predictions.csv"))
  
  # Write metrics + curves/plots as before
  readr::write_csv(
    tibble::tibble(
      file = opt$file, model = model,
      n_test = length(test_idx),
      auc_roc = met_test$auc_roc,
      auc_roc_ci_low  = met_test$auc_ci[1],
      auc_roc_ci_mid  = met_test$auc_ci[2],
      auc_roc_ci_high = met_test$auc_ci[3],
      auc_pr  = met_test$auc_pr,
      logloss = met_test$ll,
      brier   = met_test$brier,
      bootstrap_ci = opt$bootstrap_ci
    ),
    file.path(outdir, "test_holdout", "metrics.csv")
  )
  write_roc_pr_outputs(file.path(outdir, "test_holdout"), met_test)
  
  # ---- Visualizations of posterior uncertainty ----
  p1 <- ggplot(post_tbl, aes(x = ci_width)) +
    geom_histogram(bins = 30) +
    theme_classic() +
    labs(
      title = "BART uncertainty on holdout set",
      subtitle = "Distribution of 95% credible interval width (pos_q975 - pos_q025)",
      x = "CI width",
      y = "Count"
    )
  ggsave(file.path(outdir, "test_holdout", "bart_uncertainty_ciwidth_hist.pdf"), p1, width = 7, height = 5)
  
  p2 <- ggplot(post_tbl, aes(x = pos_mean, y = ci_width)) +
    geom_point(alpha = 0.6) +
    theme_classic() +
    labs(
      title = "Uncertainty vs predicted probability (holdout)",
      x = "Posterior mean P(pos)",
      y = "95% CI width"
    )
  ggsave(file.path(outdir, "test_holdout", "bart_uncertainty_scatter.pdf"), p2, width = 7, height = 5)
  
  p3 <- ggplot(post_tbl, aes(x = obs, y = ci_width)) +
    geom_boxplot(outlier.alpha = 0.3) +
    theme_classic() +
    labs(
      title = "Uncertainty by true class (holdout)",
      x = "True class",
      y = "95% CI width"
    )
  ggsave(file.path(outdir, "test_holdout", "bart_uncertainty_by_class.pdf"), p3, width = 6, height = 5)
  
  readr::write_csv(
    post_tbl %>% arrange(desc(ci_width)) %>% slice(1:50),
    file.path(outdir, "test_holdout", "bart_most_uncertain_top50.csv")
  )
  
  
  
  fi_method <- tolower(opt$fi_method)
  
  # Native dbarts importance if available
  if (fi_method %in% c("native", "both")) {
    vi_native <- native_varimp_dbarts(res$model, colnames(X))
    if (!is.null(vi_native)) {
      readr::write_csv(vi_native, file.path(outdir, "feature_importance_native.csv"))
    }
  }
  
  # Permutation importance for BART (uses posterior mean predictions from final fit)
  if (fi_method %in% c("permute", "both")) {
    
    predict_prob_fun <- function(Xnew) {
      newdat <- as.data.frame(Xnew, check.names = FALSE)
      pr <- predict(res$model, newdata = newdat)
      pr <- as.matrix(pr)
      if (nrow(pr) >= 2 && ncol(pr) == nrow(newdat)) return(as.numeric(colMeans(pr)))
      if (ncol(pr) >= 2 && nrow(pr) == nrow(newdat)) return(as.numeric(rowMeans(pr)))
      as.numeric(pr[, 1])
    }
    
    vi_perm <- perm_importance_auc(
      predict_prob_fun = predict_prob_fun,
      X = X_test,
      y_fac = y_test,
      baseline_auc = met_test$auc_roc,
      max_features = opt$fi_max_features,
      n_permute = opt$fi_n_permute,
      seed = opt$seed
    )
    
    readr::write_csv(vi_perm, file.path(outdir, "test_holdout", "feature_importance_permute_auc.csv"))
  }
  
}

# ----------------------------
# Save metrics + curves + plots
# ----------------------------
metrics_tbl <- tibble(
  file = opt$file,
  model = model,
  folds = opt$folds,
  repeats = opt$repeats,
  n = nrow(X),
  p = ncol(X),
  auc_roc = met$auc_roc,
  auc_roc_ci_low  = met$auc_ci[1],
  auc_roc_ci_mid  = met$auc_ci[2],
  auc_roc_ci_high = met$auc_ci[3],
  auc_pr  = met$auc_pr,
  logloss = met$ll,
  brier   = met$brier,
  bootstrap_ci = opt$bootstrap_ci
)

write_csv(metrics_tbl, file.path(outdir, "metrics.csv"))

write_roc_pr_outputs(outdir, met)

# Write a small run manifest
manifest <- tibble(
  key = c("file","model","response","n_meta_cols","feature_prefix","seed","folds","repeats"),
  value = c(opt$file, model, opt$response, opt$n_meta_cols, ifelse(is.null(feature_prefix),"",feature_prefix),
            opt$seed, opt$folds, opt$repeats)
)
write_csv(manifest, file.path(outdir, "run_manifest.csv"))

cat("Done. Outputs in: ", outdir, "\n", sep = "")

writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))

