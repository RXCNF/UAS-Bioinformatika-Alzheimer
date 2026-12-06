# 02_build_app_bundle.R
# NeuroTranscript Explorer - UAS Bioinformatika Kelompok 2 (Alzheimer, GSE125583)
#
# Mengemas keluaran modul tim (M02, M03, dan M06-M08 bila sudah ada) menjadi SATU
# berkas data/app_bundle.rds yang dibaca app.R. Tidak ada pemodelan ulang di sini:
# skrip ini hanya membaca, memilih kolom, menambah simbol gen, dan menyimpan.
#
# Jalankan dari folder app (berisi app.R):
#   Sys.setenv(BIOINF_PROJECT = "path/ke/UAS_BIOINFORMATIKA_K02_ALZHEIMER")
#   source("02_build_app_bundle.R")
#
# Paket: BiocManager::install("org.Hs.eg.db")

suppressPackageStartupMessages(library(org.Hs.eg.db))

project <- Sys.getenv("BIOINF_PROJECT",
                      unset = if (dir.exists("../08_RESULTS")) ".." else "../Rifat")
R <- function(...) file.path(project, "08_RESULTS", ...)
ada <- function(f) !is.null(f) && file.exists(f)
baca <- function(f) read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)

# Revisi terbaru suatu modul, mis. terbaru("M06") -> 08_RESULTS/M06/r02
terbaru <- function(modul) {
  d <- list.dirs(R(modul), recursive = FALSE)
  d <- d[grepl("/r[0-9]+$", d)]
  if (length(d)) sort(d, decreasing = TRUE)[1] else NULL
}

# ---- Input wajib: M02 (metadata, QC) dan M03 (DESeq2 D1) -------------------
f_meta <- R("M02", "r01", "metadata_clean.csv")
f_qc   <- R("M02", "r02_R_QC", "QC_VST.csv")
f_var  <- R("M02", "r02_R_QC", "QC_VST_VARIANCE.csv")
f_vst  <- R("M02", "r02_R_QC", "VST_QC_MATRIX.rds")
m03    <- Sys.getenv("M03_DIR", unset = R("M03", "r01"))   # ganti jika revisi M03 berubah
f_de   <- file.path(m03, "DESEQ2_RESULTS.csv")
f_sum  <- file.path(m03, "MODEL_SUMMARY.csv")
stopifnot(all(file.exists(c(f_meta, f_qc, f_var, f_vst, f_de, f_sum))))

meta <- baca(f_meta)
coldata <- data.frame(
  sample = meta$sample_id,
  group  = factor(ifelse(meta$diagnosis == "AD", "Alzheimer", "Kontrol"),
                  levels = c("Kontrol", "Alzheimer")),
  sex    = factor(meta$sex, levels = c("F", "M"), labels = c("Perempuan", "Laki-laki")),
  stringsAsFactors = FALSE)

# Simbol gen dari Entrez ID
de <- baca(f_de)
de$entrez_id <- as.character(de$entrez_id)
sym <- mapIds(org.Hs.eg.db, de$entrez_id, "SYMBOL", "ENTREZID", multiVals = "first")
de$gene <- ifelse(is.na(sym), paste0("ENTREZ:", de$entrez_id), sym)
de$gene <- make.unique(de$gene)
res <- de[!is.na(de$padj),
          c("gene", "entrez_id", "baseMean", "log2FoldChange", "lfcSE", "stat",
            "pvalue", "padj", "priority_DEG")]
res <- res[order(res$padj), ]
e2s <- setNames(de$gene, de$entrez_id)

# VST blind (QC M02): simpan hanya 2000 gen teratas (padj) agar ringan di shinyapps.io
vst <- readRDS(f_vst)
pilih <- intersect(head(res$entrez_id, 2000), rownames(vst))
vst <- vst[pilih, coldata$sample]
rownames(vst) <- e2s[rownames(vst)]
storage.mode(vst) <- "double"

# PCA dari QC M02 (blind VST, 500 gen paling bervariasi)
qc <- baca(f_qc)
pca <- merge(qc[, c("sample_id", "PC1", "PC2", "median_VST_Pearson")],
             coldata, by.x = "sample_id", by.y = "sample")
pca_var <- round(100 * baca(f_var)$explained_fraction[1:2], 1)

# ---- Mode agregat (AGREGAT=TRUE): tanpa data per donor di bundle ----------
# Heatmap: rerata VST per kelompok diagnosis x jenis kelamin; PCA: centroid + elips 95%.
# Donor tanpa jenis kelamin (n = 1) tidak dimasukkan agar tidak ada kelompok berisi satu orang.
AGREGAT <- toupper(Sys.getenv("AGREGAT", unset = "FALSE")) %in% c("TRUE", "1", "YA")
vst_groups <- pca_agregat <- NULL
if (AGREGAT) {
  ok <- !is.na(coldata$sex)
  kel <- interaction(coldata$group[ok], coldata$sex[ok], sep = " · ", drop = TRUE)
  stopifnot(all(table(kel) >= 10))
  vst <- sapply(split(coldata$sample[ok], kel), function(s) rowMeans(vst[, s, drop = FALSE]))
  vst_groups <- data.frame(kolom = colnames(vst),
                           group = sub(" · .*", "", colnames(vst)), sex = sub(".* · ", "", colnames(vst)),
                           n = as.integer(table(kel)[colnames(vst)]), stringsAsFactors = FALSE)
  elips <- function(x, y, lv = 0.95, k = 100) {
    S <- cov(cbind(x, y)); m <- c(mean(x), mean(y)); r <- sqrt(qchisq(lv, 2))
    t <- seq(0, 2 * pi, length.out = k); e <- eigen(S)
    p <- t(m + e$vectors %*% diag(sqrt(pmax(e$values, 0))) %*% rbind(cos(t), sin(t)) * r)
    data.frame(PC1 = p[, 1], PC2 = p[, 2])
  }
  pca_agregat <- lapply(c(group = "group", sex = "sex"), function(v) {
    dd <- pca[!is.na(pca[[v]]), ]
    g <- split(dd, droplevels(factor(dd[[v]])))
    list(centroid = do.call(rbind, lapply(names(g), function(k)
           data.frame(level = k, PC1 = mean(g[[k]]$PC1), PC2 = mean(g[[k]]$PC2), n = nrow(g[[k]])))),
         ellipse = do.call(rbind, lapply(names(g), function(k) cbind(level = k, elips(g[[k]]$PC1, g[[k]]$PC2)))))
  })
  pca <- NULL
  n_kelompok <- table(coldata$group)
  coldata <- NULL
  message("Mode AGREGAT: ", ncol(vst), " kolom kelompok, tanpa data per donor")
}

# ---- Input opsional: M06 PPI, M07 RF, M08 prioritas ------------------------
# Kontrak nama berkas (minta tim mengekspor dengan nama ini di folder revisinya):
#   M06: PPI_EDGES.csv  (kolom from, to; simbol gen atau Entrez)
#        CENTRALITY.csv (kolom gene, degree, betweenness, eigenvector)
#   M07: RF_METRICS.csv (kolom metric, value; mis. AUC_test, OOB_error, ...)
#        RF_ROC.csv     (kolom fpr, tpr)
#        RF_IMPORTANCE.csv (kolom gene, importance)
#   M08: PRIORITY.csv   (kolom gene, skor_eigen, skor_rf, skor_prioritas, ...)
ke_simbol <- function(v) ifelse(v %in% names(e2s), e2s[v], v)
opsional <- function(modul, nama) {
  d <- terbaru(modul); f <- if (!is.null(d)) file.path(d, nama)
  if (ada(f)) { message("Memuat ", f); baca(f) } else { message("Belum ada: ", modul, "/", nama); NULL }
}
ppi_edges  <- opsional("M06", "PPI_EDGES.csv")
centrality <- opsional("M06", "CENTRALITY.csv")
rf_metrics <- opsional("M07", "RF_METRICS.csv")
rf_roc     <- opsional("M07", "RF_ROC.csv")
rf_imp     <- opsional("M07", "RF_IMPORTANCE.csv")
prioritas  <- opsional("M08", "PRIORITY.csv")
if (!is.null(ppi_edges))  { ppi_edges$from <- ke_simbol(as.character(ppi_edges$from))
                            ppi_edges$to   <- ke_simbol(as.character(ppi_edges$to)) }
if (!is.null(centrality)) centrality$gene <- ke_simbol(as.character(centrality$gene))
if (!is.null(rf_imp))     rf_imp$gene     <- ke_simbol(as.character(rf_imp$gene))
if (!is.null(prioritas))  prioritas$gene  <- ke_simbol(as.character(prioritas$gene))

# ---- Simpan ----------------------------------------------------------------
dir.create("data", showWarnings = FALSE)
saveRDS(list(
  meta = list(
    gse = "GSE125583",
    url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE125583",
    citation = paste("Srinivasan K, Friedman BA, Etxeberria A, Huntley MA, van der Brug MP,",
                     "Foreman O, Paw JS, Modrusan Z, Beach TG, Serrano GE, Hansen DV (2020).",
                     "Alzheimer's Patient Microglia Exhibit Enhanced Aging and Unique",
                     "Transcriptional Activation. Cell Reports 31(13):107843.",
                     "doi:10.1016/j.celrep.2020.107843"),
    license = paste("Data publik NCBI GEO (lihat GEO disclaimer:",
                    "https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html).",
                    "Aplikasi hanya menampilkan hasil agregat, bukan data mentah per donor."),
    model = "DESeq2 D1: ~ age + sex + diagnosis, Wald, BH-FDR 0,05 (n = 288)",
    n = if (AGREGAT) n_kelompok else table(coldata$group),
    dibuat = format(Sys.time(), "%Y-%m-%d %H:%M")),
  model_summary = baca(f_sum),
  agregat = AGREGAT, vst_groups = vst_groups, pca_agregat = pca_agregat,
  coldata = coldata, res = res, vst = vst, pca = pca, pca_var = pca_var,
  ppi_edges = ppi_edges, centrality = centrality,
  rf = if (!is.null(rf_metrics) || !is.null(rf_roc) || !is.null(rf_imp))
         list(metrics = rf_metrics, roc = rf_roc, importance = rf_imp),
  prioritas = prioritas),
  "data/app_bundle.rds", compress = "xz")
message("Selesai: data/app_bundle.rds (",
        round(file.size("data/app_bundle.rds") / 1e6, 1), " MB)")
