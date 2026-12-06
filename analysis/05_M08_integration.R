# 05_M08_integration.R
# M08 — Integrasi prioritas kandidat (protokol v1.1 §8)
# UAS Bioinformatika K02 Alzheimer (GSE125583) | PIC: Muhammad Raihan Fasya
#
# Jalankan dari folder Rifat (setelah M06 dan M07):
#   Rscript 07_ANALYSIS/scripts/05_M08_integration.R
# Input : M03/r01 DESEQ2_RESULTS.csv, M06/r01 PPI_NODES.csv + MAPPING_AUDIT.csv + STRING_RAW_EDGES_ge400.csv,
#         M07/r01 RF_IMPORTANCE.csv
# Output: 08_RESULTS/M08/<REV> (default r01; tidak menimpa)
#
# Aturan:
# - U = DEG prioritas yang terpetakan unik, berada di LCC (STRING 700 berbobot), terpilih RF
#   >= ceil(0,5 K) fold dan mean permutation importance > 0
# - Rank percentile P = (rank_asc - 1)/(n - 1), ties average; S = 0,5 P_eigen + 0,5 P_importance
# - Tie S: |LFC| turun, lalu Entrez naik. DEG = syarat eligibility, bukan modalitas ketiga.
# - Gen di luar U tetap ditampilkan dengan NA dan alasan (bukan nol buatan)
# - Sensitivitas bobot 25:75 / 75:25 dan STRING 400/900/unweighted pada irisan yang feasible

suppressPackageStartupMessages({ library(igraph); library(org.Hs.eg.db) })
set.seed(2026)

root <- Sys.getenv("BIOINF_PROJECT", unset = ".")
REV  <- Sys.getenv("M08_REV", unset = "r01")
P    <- function(...) file.path(root, "08_RESULTS", ...)
m06  <- P("M06", Sys.getenv("M06_REV", unset = "r01"))
m07  <- P("M07", Sys.getenv("M07_REV", unset = "r01"))
out  <- P("M08", REV)
f_in <- c(de = P("M03", "r01", "DESEQ2_RESULTS.csv"), nodes = file.path(m06, "PPI_NODES.csv"),
          map = file.path(m06, "MAPPING_AUDIT.csv"), raw = file.path(m06, "STRING_RAW_EDGES_ge400.csv"),
          imp = file.path(m07, "RF_IMPORTANCE.csv"))
stopifnot(all(file.exists(f_in)))
if (dir.exists(out) && length(list.files(out))) stop("Folder ", out, " sudah berisi berkas; pakai revisi baru (M08_REV).")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
O <- function(f) file.path(out, f)
tulis <- function(x, f) write.csv(x, O(f), row.names = FALSE)
baca <- function(f) read.csv(f, stringsAsFactors = FALSE, colClasses = c(entrez_id = "character"))

de    <- baca(f_in["de"])
nodes <- baca(f_in["nodes"])
map   <- baca(f_in["map"])
raw   <- read.csv(f_in["raw"], stringsAsFactors = FALSE)
imp   <- read.csv(f_in["imp"], stringsAsFactors = FALSE, colClasses = c(gene = "character"))
K     <- 5

deg <- de[de$priority_DEG %in% c(TRUE, "TRUE"), c("entrez_id", "log2FoldChange", "padj")]
stopifnot(nrow(deg) == nrow(map), setequal(deg$entrez_id, map$entrez_id))

# ---- 1. Tabel semua DEG dengan komponen dan alasan ----------------------------
tb <- merge(deg, map[, c("entrez_id", "symbol", "STRING_id", "status")], by = "entrez_id")
tb <- merge(tb, nodes[, c("entrez_id", "in_LCC", "component_id", "degree", "eigenvector_LCC")],
            by = "entrez_id", all.x = TRUE)
tb <- merge(tb, setNames(imp[, c("gene", "importance", "selection_frequency", "n_folds_selected", "eligible_M08")],
                         c("entrez_id", "rf_importance", "rf_selection_frequency", "rf_n_folds", "rf_eligible")),
            by = "entrez_id", all.x = TRUE)
tb$in_LCC[is.na(tb$in_LCC)] <- FALSE
tb$rf_eligible[is.na(tb$rf_eligible)] <- FALSE
tb$reason <- with(tb, ifelse(status != "terpetakan", paste("mapping STRING:", status),
               ifelse(!in_LCC, "bukan LCC STRING 700 (eigenvector NA)",
               ifelse(is.na(rf_importance), "tidak pernah terpilih fitur RF (importance NA)",
               ifelse(rf_n_folds < ceiling(0.5 * K), sprintf("RF terpilih %d/%d fold (< %d)", rf_n_folds, K, ceiling(0.5 * K)),
               ifelse(rf_importance <= 0, "importance RF <= 0", "U (eligible)"))))))
tb$in_U <- tb$reason == "U (eligible)"

# ---- 2. Skor integrasi --------------------------------------------------------
pct <- function(x) if (length(x) >= 2) (rank(x, ties.method = "average") - 1) / (length(x) - 1) else rep(NA_real_, length(x))
skor <- function(d, w_e) w_e * d$P_eigen + (1 - w_e) * d$P_rf
urut <- function(d, s) order(-s, -abs(d$log2FoldChange), as.numeric(d$entrez_id))
U <- tb[tb$in_U, ]
n_U <- nrow(U)
tb$skor_eigen <- NA_real_; tb$skor_rf <- NA_real_; tb$skor_prioritas <- NA_real_; tb$rank_50_50 <- NA_integer_
sens <- NULL
if (n_U >= 2) {
  U$P_eigen <- pct(U$eigenvector_LCC); U$P_rf <- pct(U$rf_importance)
  U$S <- skor(U, 0.5); U <- U[urut(U, U$S), ]; U$rank_50_50 <- seq_len(n_U)
  for (w in c(0.25, 0.75)) U[[sprintf("rank_eigen%02d_rf%02d", 100 * w, 100 - 100 * w)]] <-
    match(U$entrez_id, U$entrez_id[urut(U, skor(U, w))])
  i <- match(U$entrez_id, tb$entrez_id)
  tb$skor_eigen[i] <- U$P_eigen; tb$skor_rf[i] <- U$P_rf; tb$skor_prioritas[i] <- U$S; tb$rank_50_50[i] <- U$rank_50_50
  for (cn in grep("^rank_eigen", names(U), value = TRUE)) { tb[[cn]] <- NA_integer_; tb[[cn]][i] <- U[[cn]] }

  # Sensitivitas: bobot dan versi graf STRING (dibangun ulang dari edge mentah M06, aturan sama)
  top10 <- function(r) U$entrez_id[order(r)][seq_len(min(10, n_U))]
  jac <- function(a, b) length(intersect(a, b)) / length(union(a, b))
  s2e <- setNames(map$entrez_id, map$STRING_id)[map$status == "terpetakan"]
  ev_at <- function(thr, weighted = TRUE) {
    e <- raw[raw$from %in% names(s2e) & raw$to %in% names(s2e) & raw$combined_score >= thr, ]
    e <- data.frame(a = s2e[e$from], b = s2e[e$to], w = e$combined_score / 1000)
    e <- e[e$a != e$b, ]
    g <- simplify(graph_from_data_frame(e, directed = FALSE, vertices = data.frame(name = unname(s2e))),
                  edge.attr.comb = list(w = "max"))
    cm <- components(g)
    inf <- do.call(rbind, lapply(seq_len(cm$no), function(k) { v <- names(cm$membership)[cm$membership == k]
      data.frame(k = k, n = length(v), m = ecount(induced_subgraph(g, v)), minE = min(as.numeric(v))) }))
    best <- inf$k[order(-inf$n, -inf$m, inf$minE)][1]
    h <- induced_subgraph(g, names(cm$membership)[cm$membership == best])
    x <- eigen_centrality(h, weights = if (weighted) E(h)$w else NA)$vector
    x / max(x)
  }
  rows <- list(data.frame(analisis = "bobot 50:50 (primary)", n = n_U, spearman_vs_primary = 1, top10_jaccard = 1))
  for (cn in grep("^rank_eigen", names(U), value = TRUE))
    rows[[length(rows) + 1]] <- data.frame(analisis = cn, n = n_U,
      spearman_vs_primary = round(cor(U$rank_50_50, U[[cn]], method = "spearman"), 4),
      top10_jaccard = round(jac(top10(U$rank_50_50), top10(U[[cn]])), 4))
  for (s in list(list("STRING 400 berbobot", 400, TRUE), list("STRING 900 berbobot", 900, TRUE),
                 list("STRING 700 unweighted", 700, FALSE))) {
    ev <- ev_at(s[[2]], s[[3]]); V2 <- U[U$entrez_id %in% names(ev), ]
    if (nrow(V2) >= 2) {
      V2$P_eigen <- pct(ev[V2$entrez_id]); V2$P_rf <- pct(V2$rf_importance)
      r2 <- match(V2$entrez_id, V2$entrez_id[urut(V2, skor(V2, 0.5))])
      r1 <- rank(V2$rank_50_50)
      rows[[length(rows) + 1]] <- data.frame(analisis = s[[1]], n = nrow(V2),
        spearman_vs_primary = round(cor(r1, r2, method = "spearman"), 4),
        top10_jaccard = round(jac(V2$entrez_id[order(r1)][seq_len(min(10, nrow(V2)))],
                                  V2$entrez_id[order(r2)][seq_len(min(10, nrow(V2)))]), 4))
    } else rows[[length(rows) + 1]] <- data.frame(analisis = s[[1]], n = nrow(V2), spearman_vs_primary = NA, top10_jaccard = NA)
  }
  sens <- do.call(rbind, rows)
  tulis(sens, "SENSITIVITY.csv")
}

# ---- 3. Anotasi GO neuroinflamasi (GOALL = term + turunan) -------------------
go_terms <- c("GO:0150076" = "neuroinflammatory response (langsung)",
              "GO:0006954" = "inflammatory response (umum)",
              "GO:0061900" = "glial cell activation")
go <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, tb$entrez_id, c("GOALL", "EVIDENCEALL"), "ENTREZID"))
go <- go[!is.na(go$GOALL) & go$GOALL %in% names(go_terms), ]
lab <- function(id) { d <- go[go$ENTREZID == id, ]
  if (!nrow(d)) return(c("", ""))
  t <- unique(d$GOALL)
  c(paste(go_terms[t], collapse = "; "),
    paste(sapply(t, function(x) paste0(x, ":", paste(sort(unique(d$EVIDENCEALL[d$GOALL == x])), collapse = "/"))), collapse = "; ")) }
gl <- t(vapply(tb$entrez_id, lab, character(2)))
tb$GO_neuroinflamasi <- gl[, 1]; tb$GO_evidence <- gl[, 2]
tb$annotated_relevant <- tb$GO_neuroinflamasi != ""
tb$arah <- ifelse(tb$log2FoldChange > 0, "naik pada AD", "turun pada AD")

tb <- tb[order(is.na(tb$rank_50_50), tb$rank_50_50, tb$padj), ]
kol <- c("entrez_id", "symbol", "log2FoldChange", "padj", "arah", "STRING_id", "in_LCC", "eigenvector_LCC",
         "rf_importance", "rf_selection_frequency", "rf_n_folds", "skor_eigen", "skor_rf", "skor_prioritas",
         "rank_50_50", grep("^rank_eigen", names(tb), value = TRUE), "in_U", "reason",
         "GO_neuroinflamasi", "GO_evidence", "annotated_relevant")
tulis(tb[, kol], "GENE_PRIORITY.csv")
pr <- tb[, kol]; names(pr)[1] <- "gene"
tulis(pr, "PRIORITY.csv")                       # kontrak Shiny: gene, skor_eigen, skor_rf, skor_prioritas, LFC, padj

# Register bukti literatur: kerangka untuk top 10 (penelusuran manual tim, belum dilakukan)
top <- head(tb[tb$in_U, ], 10)
topA <- head(tb[tb$in_U & tb$annotated_relevant, ], 10)
ev <- unique(rbind(top, topA))
tulis(data.frame(entrez_id = ev$entrez_id, symbol = ev$symbol, rank_50_50 = ev$rank_50_50,
                 annotated_relevant = ev$annotated_relevant, studi_manusia_independen = "", hasil_bertentangan = "",
                 region_sel_model = "", non_independent_same_dataset = "", keterbatasan = "",
                 status = "BELUM_DITELUSURI"), "EVIDENCE_REGISTER.csv")

# ---- 4. Ringkasan ---------------------------------------------------------
writeLines(capture.output(sessionInfo()), O("R_SESSION_INFO.txt"))
cnt <- c(DEG = nrow(tb), terpetakan_unik = sum(tb$status == "terpetakan"), di_LCC = sum(tb$in_LCC),
         RF_pernah_terpilih = sum(!is.na(tb$rf_importance)),
         RF_stabil_positif = sum(tb$rf_eligible), irisan_U = n_U)
md <- c("# M08 / r01 — Ringkasan integrasi prioritas", "",
  sprintf("Dibuat %s oleh `07_ANALYSIS/scripts/05_M08_integration.R`. Status: eksploratif, belum diaudit tim; STATUS.csv tidak diubah.", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "## Coverage (denominator: DEG prioritas M03 D1)",
  paste0("- ", names(cnt), ": ", cnt),
  sprintf("- RF di luar DEG yang eligible: %d gen (tidak masuk integrasi karena bukan DEG).", sum(imp$eligible_M08) - sum(tb$rf_eligible)), "")
if (n_U >= 2) {
  t10 <- head(tb[tb$in_U, ], 10)
  md <- c(md, "## Top 10 (bobot 50:50)", "",
    "| # | Entrez | Simbol | P_eigen | P_RF | S | log2FC | padj | GO neuroinflamasi |", "|---|---|---|---|---|---|---|---|---|",
    sprintf("| %d | %s | %s | %.3f | %.3f | %.3f | %.2f | %.2e | %s |", t10$rank_50_50, t10$entrez_id, t10$symbol,
            t10$skor_eigen, t10$skor_rf, t10$skor_prioritas, t10$log2FoldChange, t10$padj, t10$GO_neuroinflamasi), "",
    "## Sensitivitas", "", "| analisis | n | Spearman vs primary | Jaccard top10 |", "|---|---|---|---|",
    with(sens, sprintf("| %s | %d | %s | %s |", analisis, n, format(spearman_vs_primary), format(top10_jaccard))), "")
} else md <- c(md, sprintf("## Integrasi tidak mencukupi\nIrisan U berisi %d gen; sesuai protokol tidak dibentuk ranking numerik bermakna.", n_U), "")
md <- c(md, "## Keterbatasan dan deviasi",
  sprintf("- GO: org.Hs.eg.db %s (GOALL = term dan turunan; GO:0150076, GO:0006954, GO:0061900). Gen tanpa anotasi tidak otomatis tidak relevan.", packageVersion("org.Hs.eg.db")),
  "- Bobot 50:50 adalah konvensi interpretatif, bukan hasil optimisasi. Prioritas = hipotesis, bukan validasi target kausal atau rekomendasi obat.",
  "- Hasil integrasi tidak dipakai untuk memvalidasi classifier M07.",
  "- DEVIASI: penelusuran literatur top 10 (studi manusia independen, hasil bertentangan) BELUM dilakukan; EVIDENCE_REGISTER.csv baru kerangka.")
writeLines(md, O("SUMMARY.md"))
f <- setdiff(list.files(out), "SHA256SUMS.txt")
writeLines(paste(vapply(file.path(out, f), function(x) digest::digest(x, "sha256", file = TRUE), ""), f, sep = "  "),
           O("SHA256SUMS.txt"))
message("Selesai M08: ", out, " | U = ", n_U)
