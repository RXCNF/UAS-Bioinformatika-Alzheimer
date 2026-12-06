# 04_M07_RF.R
# M07 — Random Forest dan validasi tanpa kebocoran (protokol v1.1 §7)
# UAS Bioinformatika K02 Alzheimer (GSE125583) | PIC: Muhammad Raihan Fasya
#
# Jalankan dari folder Rifat:
#   Rscript 07_ANALYSIS/scripts/04_M07_RF.R
# Input : 08_RESULTS/M02/r02_R_QC/counts.rds (integer counts, 30.727 gen x 289 donor)
#         08_RESULTS/M02/r01/split_manifest.csv (seed 2026, beku), nested_training_folds.csv,
#         train_labels.csv, metadata_clean.csv (hanya age/sex untuk baseline),
#         RESTRICTED_EVALUATION/test_labels.csv (dibuka SEKALI di langkah 6)
# Output: 08_RESULTS/M07/<REV> (default r01; tidak menimpa)
#
# Anti-kebocoran:
# - logCPM per sampel (tidak butuh label/statistik kohort); denominator = total count 30.727 gen
# - filter gen, ranking fitur (SMD), tuning: hanya dari donor training di tiap fold
# - tidak memakai hasil DESeq2/VST kohort penuh, PPI, atau label test untuk seleksi/tuning
# - konfigurasi dipilih dari CV training (mean balanced accuracy, threshold 0,5), lalu test dinilai sekali
# - permutation importance dihitung di outer validation nested CV di dalam training saja

suppressPackageStartupMessages({ library(ranger); library(pROC) })
set.seed(2026)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

root <- Sys.getenv("BIOINF_PROJECT", unset = ".")
REV  <- Sys.getenv("M07_REV", unset = "r01")
P    <- function(...) file.path(root, ...)
m02  <- P("08_RESULTS", "M02", "r01")
out  <- P("08_RESULTS", "M07", REV)
if (dir.exists(out) && length(list.files(out))) stop("Folder ", out, " sudah berisi berkas; pakai revisi baru (M07_REV).")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
O <- function(f) file.path(out, f)
tulis <- function(x, f) write.csv(x, O(f), row.names = FALSE)
t0 <- Sys.time()

GRID_K <- c(25, 50, 100, 200); TREES_TUNE <- 500; TREES_FINAL <- 1000
N_PERM <- 10; N_BOOT <- 2000

# ---- 1. Data dan split beku ---------------------------------------------------
counts <- readRDS(P("08_RESULTS", "M02", "r02_R_QC", "counts.rds"))
split  <- read.csv(file.path(m02, "split_manifest.csv"), stringsAsFactors = FALSE)
nest   <- read.csv(file.path(m02, "nested_training_folds.csv"), stringsAsFactors = FALSE)
lab_tr <- read.csv(file.path(m02, "train_labels.csv"), stringsAsFactors = FALSE)
meta   <- read.csv(file.path(m02, "metadata_clean.csv"), stringsAsFactors = FALSE)
meta   <- meta[, c("sample_id", "age", "sex")]            # label tidak dibaca dari metadata

stopifnot(is.matrix(counts), all(counts >= 0), all(counts == round(counts)),
          !anyDuplicated(rownames(counts)), !anyDuplicated(colnames(counts)),
          setequal(colnames(counts), split$sample_id), !anyDuplicated(split$donor_id),
          all(split$seed == 2026), all(table(split$partition) == c(test = 58, train = 231)))
tr <- split$sample_id[split$partition == "train"]
te <- split$sample_id[split$partition == "test"]
stopifnot(!length(intersect(tr, te)), setequal(lab_tr$sample_id, tr),
          !length(intersect(te, lab_tr$sample_id)))
y_tr <- factor(lab_tr$diagnosis[match(tr, lab_tr$sample_id)], levels = c("CON", "AD"))
names(y_tr) <- tr
fold_tr <- setNames(split$training_cv_fold[match(tr, split$sample_id)], tr)
stopifnot(!anyNA(y_tr), !anyNA(fold_tr), all(table(y_tr) >= 10))

# logCPM per sampel: denominator total count seluruh gen teknis (sebelum filter)
lib <- colSums(counts); stopifnot(all(lib > 0))
logcpm <- t(log2(1e6 * t(counts) / lib + 1))
storage.mode(logcpm) <- "double"

# ---- 2. Fungsi pipeline per fold ---------------------------------------------
ba <- function(y, p, thr = 0.5) {
  pred <- ifelse(p >= thr, "AD", "CON")
  se <- mean(pred[y == "AD"] == "AD"); sp <- mean(pred[y == "CON"] == "CON"); (se + sp) / 2
}
# Ranking fitur training-only: |SMD| logCPM, tie Entrez naik
rank_fitur <- function(ids, y) {
  ct <- counts[, ids, drop = FALSE]
  keep <- rowSums(ct >= 10) >= max(3, ceiling(0.10 * length(ids)))
  x <- logcpm[keep, ids, drop = FALSE]
  a <- x[, y == "AD", drop = FALSE]; c0 <- x[, y == "CON", drop = FALSE]
  va <- apply(a, 1, var); vc <- apply(c0, 1, var)
  sp <- sqrt(((ncol(a) - 1) * va + (ncol(c0) - 1) * vc) / (ncol(a) + ncol(c0) - 2))
  ok <- apply(x, 1, var) > 0 & sp > 0
  smd <- (rowMeans(a) - rowMeans(c0))[ok] / sp[ok]
  g <- names(smd)
  data.frame(entrez_id = g, smd = smd)[order(-abs(smd), as.numeric(g)), ]
}
grid_for <- function(k) {
  m <- unique(pmax(1, c(floor(sqrt(k)), floor(k / 3))))
  expand.grid(k = k, mtry = m, min_node = c(1, 5), weight = c("none", "inverse"),
              stringsAsFactors = FALSE)
}
fit_rf <- function(ids, y, genes, cfg, trees, seed) {
  df <- data.frame(t(logcpm[genes, ids, drop = FALSE]), check.names = FALSE)
  colnames(df) <- paste0("g", genes)
  w <- if (cfg$weight == "inverse") as.numeric(length(y) / (2 * table(y))) else NULL
  ranger(x = df, y = y, num.trees = trees, mtry = min(cfg$mtry, length(genes)),
         min.node.size = cfg$min_node, probability = TRUE, class.weights = w,
         seed = seed, num.threads = max(1, parallel::detectCores() - 1))
}
pred_ad <- function(fit, ids, genes) {
  df <- data.frame(t(logcpm[genes, ids, drop = FALSE]), check.names = FALSE)
  colnames(df) <- paste0("g", genes)
  predict(fit, df)$predictions[, "AD"]
}
# CV grid search pada sekumpulan donor dengan fold yang diberikan
cv_grid <- function(ids, y, folds, seed0) {
  res <- list()
  for (f in sort(unique(folds))) {
    trn <- ids[folds != f]; val <- ids[folds == f]
    stopifnot(length(unique(y[trn])) == 2, length(unique(y[val])) == 2)
    rk <- rank_fitur(trn, y[trn])
    for (k in GRID_K) {
      genes <- head(rk$entrez_id, min(k, nrow(rk)))
      G <- grid_for(length(genes))
      for (i in seq_len(nrow(G))) {
        fit <- fit_rf(trn, y[trn], genes, G[i, ], TREES_TUNE, seed0 + f)
        res[[length(res) + 1]] <- cbind(G[i, ], fold = f,
                                        BA = ba(y[val], pred_ad(fit, val, genes)))
      }
    }
  }
  r <- do.call(rbind, res)
  s <- aggregate(BA ~ k + mtry + min_node + weight, r, function(v) c(mean = mean(v), sd = sd(v)))
  s <- data.frame(s[, 1:4], BA_mean = s$BA[, "mean"], BA_sd = s$BA[, "sd"])
  # tie: p kecil, mtry kecil, min.node.size besar, tanpa weighting
  s <- s[order(-round(s$BA_mean, 10), s$k, s$mtry, -s$min_node, s$weight != "none"), ]
  list(per_fold = r, summary = s, best = s[1, ])
}

# ---- 3. Tuning: 5-fold CV training (fold beku split_manifest) ---------------
message("Tuning CV training...")
cv <- cv_grid(tr, y_tr, fold_tr, 2026 * 10)
best <- cv$best
tulis(cv$per_fold, "CV_GRID_PER_FOLD.csv"); tulis(cv$summary, "CV_GRID_SUMMARY.csv")
message("Konfigurasi terpilih: k=", best$k, " mtry=", best$mtry, " min_node=", best$min_node,
        " weight=", best$weight, " BA_CV=", round(best$BA_mean, 3))

# ---- 4. Nested CV di training: estimasi CV + permutation importance ----------
message("Nested CV + permutation importance...")
imp_raw <- list(); oof <- list(); fsel <- list(); nsel <- list()
for (k in sort(unique(nest$outer_fold))) {
  nk <- nest[nest$outer_fold == k, ]
  ids <- nk$sample_id; val <- setdiff(tr, ids)
  stopifnot(setequal(val, tr[fold_tr == k]), !length(intersect(ids, te)))   # outer = fold training beku
  inner <- cv_grid(ids, y_tr[ids], setNames(nk$inner_validation_fold, ids), 2027 * 10 + k * 100)
  b <- inner$best
  rk <- rank_fitur(ids, y_tr[ids]); genes <- head(rk$entrez_id, min(b$k, nrow(rk)))
  fit <- fit_rf(ids, y_tr[ids], genes, b, TREES_FINAL, 2026 + k)
  p0 <- pred_ad(fit, val, genes); ba0 <- ba(y_tr[val], p0)
  oof[[k]] <- data.frame(outer_fold = k, sample_id = val, diagnosis = y_tr[val], prob_AD = p0)
  nsel[[k]] <- cbind(outer_fold = k, b)
  fsel[[k]] <- data.frame(outer_fold = k, entrez_id = genes, rank = seq_along(genes),
                          smd = rk$smd[seq_along(genes)])
  X <- data.frame(t(logcpm[genes, val, drop = FALSE]), check.names = FALSE)
  colnames(X) <- paste0("g", genes)
  for (j in seq_along(genes)) {
    s <- 2026 * 1000 + k * 1000 + j; set.seed(s)
    bp <- replicate(N_PERM, { Xp <- X; Xp[, j] <- sample(Xp[, j])
                              ba(y_tr[val], predict(fit, Xp)$predictions[, "AD"]) })
    imp_raw[[length(imp_raw) + 1]] <- data.frame(outer_fold = k, entrez_id = genes[j],
      BA_original = ba0, BA_perm_mean = mean(bp), importance = ba0 - mean(bp), perm_seed = s)
  }
  message("  outer fold ", k, ": k=", b$k, " BA_val=", round(ba0, 3))
}
imp_raw <- do.call(rbind, imp_raw); oof <- do.call(rbind, oof)
tulis(imp_raw, "FEATURE_IMPORTANCE_RAW.csv"); tulis(do.call(rbind, fsel), "FOLD_FEATURES.csv")
tulis(do.call(rbind, nsel), "NESTED_SELECTED_CONFIG.csv"); tulis(oof, "NESTED_OOF_PREDICTIONS.csv")

K <- length(unique(nest$outer_fold))
agg <- do.call(rbind, lapply(split(imp_raw, imp_raw$entrez_id), function(d)
  data.frame(gene = d$entrez_id[1], importance = mean(d$importance),
             importance_median = median(d$importance),
             importance_sd = if (nrow(d) > 1) sd(d$importance) else NA,
             n_folds_selected = nrow(d), selection_frequency = nrow(d) / K)))
agg$eligible_M08 <- agg$n_folds_selected >= ceiling(0.5 * K) & agg$importance > 0
agg <- agg[order(-agg$importance, as.numeric(agg$gene)), ]
tulis(agg, "RF_IMPORTANCE.csv")          # kontrak Shiny: gene, importance (+ kolom audit)
tulis(agg, "FEATURE_IMPORTANCE.csv")     # nama keluaran playbook

# ---- 5. Model final: refit seluruh training (fitur & tuning terkunci) --------
rk_all <- rank_fitur(tr, y_tr)
genes_final <- head(rk_all$entrez_id, min(best$k, nrow(rk_all)))
fit_final <- fit_rf(tr, y_tr, genes_final, best, TREES_FINAL, 2026)
p_test <- pred_ad(fit_final, te, genes_final)
saveRDS(list(model = fit_final, features = genes_final, config = best,
             logcpm_rule = "log2(1e6*count/colSums(semua 30727 gen)+1) per sampel",
             seed = 2026), O("model.rds"))
tulis(data.frame(entrez_id = genes_final, rank = seq_along(genes_final),
                 smd_train = rk_all$smd[seq_along(genes_final)]), "FINAL_FEATURES.csv")

# Baseline age/sex: fit training-only, imputasi median/modus training + flag missing
bl <- meta[match(c(tr, te), meta$sample_id), ]; rownames(bl) <- bl$sample_id
bl$age_miss <- as.integer(is.na(bl$age)); bl$sex_miss <- as.integer(is.na(bl$sex) | bl$sex == "")
med_age <- median(bl[tr, "age"], na.rm = TRUE)
mode_sex <- names(which.max(table(bl[tr, "sex"][bl[tr, "sex_miss"] == 0])))
bl$age[is.na(bl$age)] <- med_age; bl$sex[bl$sex_miss == 1] <- mode_sex
bl$sex <- factor(bl$sex, levels = c("F", "M"))
fml <- "y ~ age + sex"
for (v in c("age_miss", "sex_miss")) if (length(unique(bl[tr, v])) > 1) fml <- paste(fml, "+", v)
fit_bl <- glm(as.formula(fml), binomial, data = cbind(bl[tr, ], y = as.integer(y_tr == "AD")))
p_bl <- predict(fit_bl, bl[te, ], type = "response")
prev_tr <- mean(y_tr == "AD")

# ---- 6. Buka label test SEKALI ---------------------------------------------
lab_te <- read.csv(file.path(m02, "RESTRICTED_EVALUATION", "test_labels.csv"), stringsAsFactors = FALSE)
stopifnot(setequal(lab_te$sample_id, te))
y_te <- factor(lab_te$diagnosis[match(te, lab_te$sample_id)], levels = c("CON", "AD"))
stopifnot(!anyNA(y_te), all(table(y_te) >= 10))

ap <- function(y, p, pos = "AD") {            # average precision (step-wise), kelas positif = pos
  s <- if (pos == "AD") p else 1 - p
  o <- order(-s); t <- y[o] == pos
  sum((cumsum(t) / seq_along(t))[t]) / sum(t)
}
auc <- function(y, p) as.numeric(pROC::auc(pROC::roc(y, p, levels = c("CON", "AD"), direction = "<", quiet = TRUE)))
metrik <- function(y, p, thr = 0.5) {
  pred <- ifelse(p >= thr, "AD", "CON")
  TP <- sum(pred == "AD" & y == "AD"); FN <- sum(pred == "CON" & y == "AD")
  TN <- sum(pred == "CON" & y == "CON"); FP <- sum(pred == "AD" & y == "CON")
  se <- TP / (TP + FN); sp <- TN / (TN + FP)
  pr <- if (TP + FP > 0) TP / (TP + FP) else NA
  c(ROC_AUC = if (length(unique(p)) > 1) auc(y, p) else 0.5,
    PR_AUC_AD = ap(y, p, "AD"), PR_AUC_CON = ap(y, p, "CON"),
    balanced_accuracy = (se + sp) / 2, sensitivity = se, specificity = sp, precision = pr,
    F1 = if (!is.na(pr) && pr + se > 0) 2 * pr * se / (pr + se) else NA,
    TP = TP, FN = FN, TN = TN, FP = FP)
}
boot_ci <- function(y, p) {
  set.seed(2026)
  iA <- which(y == "AD"); iC <- which(y == "CON")
  B <- t(replicate(N_BOOT, { i <- c(sample(iA, replace = TRUE), sample(iC, replace = TRUE))
                             metrik(y[i], p[i])[c("ROC_AUC", "PR_AUC_AD", "balanced_accuracy")] }))
  apply(B, 2, quantile, c(0.025, 0.975), na.rm = TRUE)
}
m_rf <- metrik(y_te, p_test); ci <- boot_ci(y_te, p_test)
m_bl <- metrik(y_te, p_bl);   ci_bl <- boot_ci(y_te, p_bl)
m_maj <- metrik(y_te, rep(prev_tr, length(te)))
m_oof <- metrik(oof$diagnosis, oof$prob_AD)

tbl <- function(set, m, ci = NULL) {
  d <- data.frame(set = set, metric = names(m), value = round(as.numeric(m), 4), ci_low = NA, ci_high = NA)
  if (!is.null(ci)) { i <- match(colnames(ci), d$metric); d$ci_low[i] <- round(ci[1, ], 4); d$ci_high[i] <- round(ci[2, ], 4) }
  d
}
met <- rbind(
  data.frame(set = "info", metric = c("n_train", "n_train_AD", "n_train_CON", "n_test", "n_test_AD", "n_test_CON",
                                      "threshold", "n_features_final", "mtry", "min_node_size", "class_weight_inverse", "num_trees"),
             value = c(length(tr), sum(y_tr == "AD"), sum(y_tr == "CON"), length(te), sum(y_te == "AD"), sum(y_te == "CON"),
                       0.5, length(genes_final), best$mtry, best$min_node, as.integer(best$weight == "inverse"), TREES_FINAL),
             ci_low = NA, ci_high = NA),
  data.frame(set = "CV_training_tuning", metric = c("CV_balanced_accuracy_mean", "CV_balanced_accuracy_sd"),
             value = round(c(best$BA_mean, best$BA_sd), 4), ci_low = NA, ci_high = NA),
  tbl("CV_nested_OOF_training", m_oof),
  tbl("test_RF", m_rf, ci),
  tbl("test_baseline_age_sex_logistic", m_bl, ci_bl),
  tbl("test_baseline_majority", m_maj))
met <- rbind(data.frame(set = "test_RF", metric = "AUC_test", value = round(m_rf[["ROC_AUC"]], 4),
                        ci_low = round(ci[1, "ROC_AUC"], 4), ci_high = round(ci[2, "ROC_AUC"], 4)), met)
tulis(met, "RF_METRICS.csv")              # kontrak Shiny: metric, value (+ set, CI)

r <- pROC::roc(y_te, p_test, levels = c("CON", "AD"), direction = "<", quiet = TRUE)
roc_df <- data.frame(fpr = 1 - r$specificities, tpr = r$sensitivities, threshold = r$thresholds)
tulis(roc_df[order(roc_df$fpr, roc_df$tpr), ], "RF_ROC.csv")
tulis(data.frame(sample_id = te, diagnosis = y_te, prob_AD_RF = round(p_test, 4),
                 pred_RF = ifelse(p_test >= 0.5, "AD", "CON"), prob_AD_baseline_age_sex = round(p_bl, 4)),
      "PREDICTIONS.csv")

# Cek shortcut: performa per jenis kelamin (deskriptif)
sx <- bl[te, "sex"]
per_sex <- do.call(rbind, lapply(levels(sx), function(s) { i <- sx == s
  data.frame(sex = s, n = sum(i), n_AD = sum(y_te[i] == "AD"), n_CON = sum(y_te[i] == "CON"),
             ROC_AUC = if (length(unique(y_te[i])) == 2) round(auc(y_te[i], p_test[i]), 4) else NA,
             balanced_accuracy = round(ba(y_te[i], p_test[i]), 4)) }))
tulis(per_sex, "TEST_BY_SEX.csv")

# ---- 7. Ringkasan dan versi ------------------------------------------------
writeLines(capture.output(sessionInfo()), O("R_SESSION_INFO.txt"))
v <- function(s, m) met$value[met$set == s & met$metric == m]
vc <- function(s, m) { i <- met$set == s & met$metric == m; sprintf("%.3f (95%% CI %.3f–%.3f)", met$value[i], met$ci_low[i], met$ci_high[i]) }
el <- agg[agg$eligible_M08, ]
md <- c("# M07 / r01 — Ringkasan Random Forest", "",
  sprintf("Dibuat %s oleh `07_ANALYSIS/scripts/04_M07_RF.R` (seed 2026, ranger %s, durasi %.1f menit). Status: hasil analisis, belum diaudit tim; STATUS.csv tidak diubah.",
          format(Sys.time(), "%Y-%m-%d %H:%M"), packageVersion("ranger"), as.numeric(difftime(Sys.time(), t0, units = "mins"))), "",
  "## Desain (protokol v1.1 §7)",
  sprintf("- Split beku seed 2026: training %d (AD %d / CON %d), test %d (AD %d / CON %d). Holdout feasible, jadi dipakai 5-fold CV training + holdout satu kali.",
          length(tr), sum(y_tr == "AD"), sum(y_tr == "CON"), length(te), sum(y_te == "AD"), sum(y_te == "CON")),
  "- Fitur: log2(CPM+1) per sampel; filter count>=10 pada >=max(3, ceil(0,10 n_train)) donor training; ranking |SMD| training-only; grid top 25/50/100/200.",
  "- Grid: mtry {floor(sqrt p), floor(p/3)}, min.node.size {1,5}, class weight {none, inverse}; 500 pohon tuning, 1000 pohon final; threshold 0,5.",
  sprintf("- Terpilih (mean CV balanced accuracy): p = %d, mtry = %d, min.node.size = %d, weight = %s; CV BA = %.3f ± %.3f.",
          best$k, best$mtry, best$min_node, best$weight, best$BA_mean, best$BA_sd), "",
  "## Hasil test (dinilai sekali)",
  paste("- RF ROC-AUC:", vc("test_RF", "ROC_AUC")),
  paste("- RF balanced accuracy:", vc("test_RF", "balanced_accuracy")),
  paste("- RF PR-AUC (AD positif):", vc("test_RF", "PR_AUC_AD"), sprintf("; baseline prevalensi AD test = %.3f", mean(y_te == "AD"))),
  sprintf("- Sensitivitas %.3f, spesifisitas %.3f; confusion TP=%d FN=%d TN=%d FP=%d.",
          v("test_RF", "sensitivity"), v("test_RF", "specificity"), v("test_RF", "TP"), v("test_RF", "FN"), v("test_RF", "TN"), v("test_RF", "FP")),
  paste("- Baseline age+sex logistik ROC-AUC:", vc("test_baseline_age_sex_logistic", "ROC_AUC"),
        sprintf("; BA %.3f.", v("test_baseline_age_sex_logistic", "balanced_accuracy"))),
  sprintf("- Baseline mayoritas: ROC-AUC 0,5; BA %.3f.", v("test_baseline_majority", "balanced_accuracy")), "",
  "## CV di training",
  sprintf("- Nested CV OOF (5 outer fold, tuning di inner): ROC-AUC %.3f, BA %.3f, PR-AUC AD %.3f.",
          v("CV_nested_OOF_training", "ROC_AUC"), v("CV_nested_OOF_training", "balanced_accuracy"), v("CV_nested_OOF_training", "PR_AUC_AD")), "",
  "## Permutation importance (outer validation nested CV, 10 permutasi/gen/fold)",
  sprintf("- Gen pernah terpilih: %d; eligible M08 (terpilih >= %d/%d fold dan importance > 0): %d.",
          nrow(agg), ceiling(0.5 * K), K, nrow(el)),
  "- Importance bergantung model/data; fitur berkorelasi berbagi kontribusi; bukan bukti kausal.", "",
  "## Keterbatasan dan deviasi",
  "- Validasi internal (holdout satu kohort), bukan validasi eksternal atau klinis. Bukan alat diagnosis.",
  "- PR-AUC = average precision (step-wise). CI = bootstrap stratified 2000 kali pada prediksi test dengan model tetap.",
  "- Analisis per batch tidak mungkin (batch tidak tersedia); per jenis kelamin di TEST_BY_SEX.csv (deskriptif).",
  "- Sensitivitas seleksi top-variance tidak dijalankan (opsional di protokol).",
  "- Tidak ada deviasi parameter lain dari protokol.")
writeLines(md, O("SUMMARY.md"))
f <- setdiff(list.files(out), "SHA256SUMS.txt")
writeLines(paste(vapply(file.path(out, f), function(x) digest::digest(x, "sha256", file = TRUE), ""), f, sep = "  "),
           O("SHA256SUMS.txt"))
message("Selesai M07: ", out)
