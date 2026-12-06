# 02b_M04_figures.R
# M04 — Gambar laporan beresolusi 300 dpi (protokol v1.1 §5) + gambar ringkas M06–M08 + tangkapan layar app
# UAS Bioinformatika K02 Alzheimer (GSE125583)
#
# Jalankan dari folder Rifat:
#   Rscript 07_ANALYSIS/scripts/02b_M04_figures.R
# Input : M02 (QC_VST.csv, QC_VST_VARIANCE.csv, metadata_clean.csv), M03/r01 (DESEQ2_RESULTS.csv, dds.rds),
#         M06/M07/M08 r01
# Output: 08_RESULTS/M04/<REV> (default r01; tidak menimpa)
#
# Aturan protokol:
# - PCA: VST blind (QC M02), 500 gen paling bervariasi, center=TRUE, scale.=FALSE; varian = eigenvalue/total
# - Volcano: x = LFC, y = -log10(padj); padj NA ditiadakan (jumlah dicatat); padj = 0 diberi floor hanya untuk plot
# - Heatmap utama: top 30 DEG prioritas (padj naik, |LFC| turun, Entrez naik), VST blind=FALSE,
#   z-score baris, Euclidean + complete linkage untuk gen dan donor. Heatmap 151 DEG = tambahan.

suppressPackageStartupMessages({
  library(ggplot2); library(ggrepel); library(patchwork); library(pheatmap)
  library(org.Hs.eg.db); library(igraph); library(ggraph); library(DESeq2)
})
set.seed(2026)
root <- Sys.getenv("BIOINF_PROJECT", unset = ".")
REV  <- Sys.getenv("M04_REV", unset = "r01")
R    <- function(...) file.path(root, "08_RESULTS", ...)
out  <- R("M04", REV)
if (dir.exists(out) && length(list.files(out))) stop("Folder ", out, " sudah berisi berkas; pakai revisi baru (M04_REV).")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
O <- function(f) file.path(out, f)
simpan <- function(p, f, w, h) ggsave(O(f), p, width = w, height = h, dpi = 300, bg = "white")
warna_dx <- c(Kontrol = "#4575b4", Alzheimer = "#d73027")
tema <- theme_bw(base_size = 12) + theme(legend.position = "bottom")

meta <- read.csv(R("M02", "r01", "metadata_clean.csv"), stringsAsFactors = FALSE)
meta$group <- factor(ifelse(meta$diagnosis == "AD", "Alzheimer", "Kontrol"), c("Kontrol", "Alzheimer"))
meta$sex_lab <- factor(meta$sex, c("F", "M"), c("Perempuan", "Laki-laki"))

de <- read.csv(R("M03", "r01", "DESEQ2_RESULTS.csv"), stringsAsFactors = FALSE)
de$entrez_id <- as.character(de$entrez_id)
sym <- suppressMessages(mapIds(org.Hs.eg.db, de$entrez_id, "SYMBOL", "ENTREZID"))
de$symbol <- ifelse(is.na(sym), paste0("ENTREZ:", de$entrez_id), sym)
de$prio <- de$priority_DEG %in% c(TRUE, "TRUE")
stopifnot(sum(de$prio) == 151)

# ---- 1. PCA (VST blind, QC M02) ----------------------------------------------
qc <- read.csv(R("M02", "r02_R_QC", "QC_VST.csv"), stringsAsFactors = FALSE)
pv <- round(100 * read.csv(R("M02", "r02_R_QC", "QC_VST_VARIANCE.csv"))$explained_fraction[1:2], 1)
pca <- merge(qc, meta[, c("sample_id", "group", "sex_lab")], by = "sample_id")
stopifnot(nrow(pca) == 289)
lab_ax <- labs(x = sprintf("PC1 (%.1f%%)", pv[1]), y = sprintf("PC2 (%.1f%%)", pv[2]))
p1 <- ggplot(pca, aes(PC1, PC2, colour = group)) + geom_point(size = 1.8, alpha = 0.75) +
  scale_colour_manual(values = warna_dx, name = "Diagnosis") + lab_ax + tema + ggtitle("A. Diagnosis")
p2 <- ggplot(pca, aes(PC1, PC2, colour = sex_lab)) + geom_point(size = 1.8, alpha = 0.75) +
  scale_colour_manual(values = c(Perempuan = "#7b3294", "Laki-laki" = "#008837"), na.value = "grey60",
                      name = "Jenis kelamin") + lab_ax + tema + ggtitle("B. Jenis kelamin")
simpan(p1 + p2 + plot_annotation(caption = "VST blind (QC M02), 500 gen paling bervariasi; n = 289 donor (219 AD, 70 kontrol)."),
       "FIG1_PCA.png", 11, 5.2)

# ---- 2. Volcano (D1) ----------------------------------------------------------
v <- de[!is.na(de$padj), ]
n_na <- sum(is.na(de$padj))
floor_p <- min(v$padj[v$padj > 0])
v$y <- -log10(pmax(v$padj, floor_p))
v$status <- ifelse(v$prio & v$log2FoldChange > 0, "Naik (prioritas)",
            ifelse(v$prio & v$log2FoldChange < 0, "Turun (prioritas)",
            ifelse(v$padj < 0.05, "padj < 0,05, |LFC| < 1", "Tidak signifikan")))
lab_v <- head(v[v$prio, ][order(v$padj[v$prio]), ], 15)
p <- ggplot(v, aes(log2FoldChange, y, colour = status)) + geom_point(size = 0.8, alpha = 0.6) +
  scale_colour_manual(values = c("Naik (prioritas)" = "#d73027", "Turun (prioritas)" = "#4575b4",
                                 "padj < 0,05, |LFC| < 1" = "grey55", "Tidak signifikan" = "grey85"), name = NULL) +
  geom_vline(xintercept = c(-1, 1), linetype = 2) + geom_hline(yintercept = -log10(0.05), linetype = 2) +
  geom_text_repel(data = lab_v, aes(label = symbol), colour = "black", size = 3, max.overlaps = 30) +
  labs(x = "log2 Fold Change (Alzheimer vs Kontrol)", y = "-log10(padj)",
       caption = sprintf("DESeq2 D1 (~ age + sex + diagnosis), n = 288; %d gen diuji, %d padj NA tidak ditampilkan. Prioritas: padj < 0,05 dan |LFC| >= 1 (69 naik, 82 turun).",
                         nrow(v), n_na)) + tema
simpan(p, "FIG2_VOLCANO.png", 9, 7)

# ---- 3. Heatmap (VST blind = FALSE dari dds M03) --------------------------
dds <- readRDS(R("M03", "r01", "dds.rds"))
vsd <- assay(vst(dds, blind = FALSE))
saveRDS(vsd, O("VST_MATRIX.rds"), compress = "xz")
cd <- as.data.frame(colData(dds))
ann <- data.frame(row.names = colnames(vsd),
                  Diagnosis = meta$group[match(colnames(vsd), meta$sample_id)],
                  "Jenis kelamin" = meta$sex_lab[match(colnames(vsd), meta$sample_id)], check.names = FALSE)
ann_col <- list(Diagnosis = warna_dx, "Jenis kelamin" = c(Perempuan = "#7b3294", "Laki-laki" = "#008837"))
pr <- de[de$prio, ]
pr <- pr[order(pr$padj, -abs(pr$log2FoldChange), as.numeric(pr$entrez_id)), ]
hm <- function(ids, f, h, fs) {
  m <- vsd[ids, ]; rownames(m) <- de$symbol[match(ids, de$entrez_id)]
  png(O(f), width = 10, height = h, units = "in", res = 300)
  pheatmap(m, scale = "row", annotation_col = ann, annotation_colors = ann_col, show_colnames = FALSE,
           clustering_distance_rows = "euclidean", clustering_distance_cols = "euclidean",
           clustering_method = "complete", fontsize_row = fs,
           color = colorRampPalette(c("#4575b4", "white", "#d73027"))(101), breaks = seq(-3, 3, length.out = 102))
  dev.off()
}
stopifnot(all(pr$entrez_id %in% rownames(vsd)))
hm(head(pr$entrez_id, 30), "FIG3_HEATMAP_TOP30.png", 8, 8)
hm(pr$entrez_id, "FIGS1_HEATMAP_151DEG.png", 14, 4.5)

# ---- 4. PPI LCC (M06) ----------------------------------------------------
net <- readRDS(R("M06", "r01", "network.rds"))
h <- net$lcc
nd <- net$nodes[match(V(h)$name, net$nodes$entrez_id), ]
V(h)$label <- nd$symbol; V(h)$ev <- nd$eigenvector_LCC
V(h)$arah <- ifelse(nd$log2FoldChange > 0, "Naik pada AD", "Turun pada AD")
set.seed(2026)
p <- ggraph(h, layout = "fr") +
  geom_edge_link(aes(width = weight), colour = "grey60", alpha = 0.6) + scale_edge_width(range = c(0.3, 1.8), name = "Skor STRING/1000") +
  geom_node_point(aes(size = ev, fill = arah), shape = 21, colour = "black") +
  scale_fill_manual(values = c("Naik pada AD" = "#d73027", "Turun pada AD" = "#4575b4"), name = NULL) +
  scale_size(range = c(3, 11), name = "Eigenvector") + geom_node_text(aes(label = label), repel = TRUE, size = 3.4) +
  labs(caption = sprintf("STRING v12, combined score >= 700, komponen terbesar: %d node, %d edge (dari 109 DEG terpetakan).", vcount(h), ecount(h))) +
  theme_void(base_size = 12) + theme(legend.position = "right")
simpan(p, "FIG4_PPI_LCC.png", 9, 7)

# ---- 5. ROC test (M07) ----------------------------------------------------
roc <- read.csv(R("M07", "r01", "RF_ROC.csv"))
met <- read.csv(R("M07", "r01", "RF_METRICS.csv"))
pred <- read.csv(R("M07", "r01", "PREDICTIONS.csv"))
r_bl <- pROC::roc(pred$diagnosis, pred$prob_AD_baseline_age_sex, levels = c("CON", "AD"), direction = "<", quiet = TRUE)
gm <- function(s, m) met[met$set == s & met$metric == m, ]
a1 <- gm("test_RF", "ROC_AUC"); a2 <- gm("test_baseline_age_sex_logistic", "ROC_AUC")
rr <- rbind(data.frame(fpr = roc$fpr, tpr = roc$tpr, model = sprintf("Random Forest, AUC %.3f (%.3f-%.3f)", a1$value, a1$ci_low, a1$ci_high)),
            data.frame(fpr = 1 - r_bl$specificities, tpr = r_bl$sensitivities,
                       model = sprintf("Baseline usia + jenis kelamin, AUC %.3f", a2$value)))
rr <- rr[order(rr$model, rr$fpr, rr$tpr), ]
p <- ggplot(rr, aes(fpr, tpr, colour = model)) + geom_path(linewidth = 1) + geom_abline(linetype = 2) +
  coord_equal() + scale_colour_manual(values = c("#d73027", "grey40"), name = NULL) +
  labs(x = "1 - Spesifisitas", y = "Sensitivitas",
       caption = "Data uji beku (seed 2026): 58 donor (44 AD, 14 kontrol), dinilai satu kali.") +
  tema + guides(colour = guide_legend(ncol = 1))
simpan(p, "FIG5_RF_ROC.png", 6.5, 7)

# ---- 6. Permutation importance top 20 ---------------------------------
imp <- read.csv(R("M07", "r01", "RF_IMPORTANCE.csv"), colClasses = c(gene = "character"))
imp$symbol <- suppressMessages(mapIds(org.Hs.eg.db, imp$gene, "SYMBOL", "ENTREZID"))
imp$symbol <- ifelse(is.na(imp$symbol), paste0("ENTREZ:", imp$gene), imp$symbol)
t20 <- head(imp[order(-imp$importance), ], 20)
t20$label <- sprintf("%s (%d/5)", t20$symbol, t20$n_folds_selected)
t20$Status <- ifelse(t20$eligible_M08, "stabil (>= 3/5 fold) dan > 0", "terpilih < 3/5 fold")
p <- ggplot(t20, aes(reorder(label, importance), importance, fill = Status)) + geom_col() +
  geom_errorbar(aes(ymin = importance - importance_sd, ymax = importance + importance_sd), width = 0.3, na.rm = TRUE) +
  coord_flip() + scale_fill_manual(values = c("#6a51a3", "#bcbddc"), name = NULL) +
  labs(x = NULL, y = "Penurunan balanced accuracy saat gen dipermutasi (rerata ± SD antar-fold)",
       caption = "Permutation importance pada outer validation nested CV di data training (10 permutasi/gen/fold).\nAngka dalam kurung: jumlah fold yang memilih gen.") + tema
simpan(p, "FIG6_RF_IMPORTANCE_TOP20.png", 8, 7)

# ---- 7. Integrasi M08: 20 gen LCC, eigenvector dan status RF ---------
gp <- read.csv(R("M08", "r01", "GENE_PRIORITY.csv"), colClasses = c(entrez_id = "character"))
lc <- gp[gp$in_LCC %in% c(TRUE, "TRUE"), ]
lc$status_rf <- ifelse(lc$in_U %in% c(TRUE, "TRUE"), "Masuk irisan U (RF stabil, importance > 0)",
                ifelse(is.na(lc$rf_importance), "Tidak pernah terpilih fitur RF", "Terpilih RF tapi tidak stabil/<= 0"))
p <- ggplot(lc, aes(eigenvector_LCC, reorder(symbol, eigenvector_LCC), colour = status_rf)) +
  geom_segment(aes(x = 0, xend = eigenvector_LCC, yend = reorder(symbol, eigenvector_LCC)), colour = "grey75") +
  geom_point(size = 3.5) +
  scale_colour_manual(values = c("Masuk irisan U (RF stabil, importance > 0)" = "#d73027",
                                 "Tidak pernah terpilih fitur RF" = "grey55",
                                 "Terpilih RF tapi tidak stabil/<= 0" = "#fdae61"), name = NULL) +
  labs(x = "Eigenvector centrality (LCC STRING 700, max = 1)", y = NULL,
       caption = "Irisan U hanya 2 gen (GRP, ADCYAP1): tidak informatif untuk pemeringkatan.") +
  tema + guides(colour = guide_legend(ncol = 1))
simpan(p, "FIG7_M08_INTEGRASI.png", 7.5, 7)

# ---- 8. Tangkapan layar app (shinyapps.io) ---------------------------
url <- Sys.getenv("APP_URL", unset = "https://raihanfasya.shinyapps.io/neurotranscript-explorer/")
shot <- function(tab, f) {
  b <- chromote::ChromoteSession$new(width = 1400, height = 900)
  on.exit(b$close())
  b$Page$navigate(url); Sys.sleep(15)
  if (!is.null(tab)) { b$Runtime$evaluate(sprintf("document.querySelector('a[data-value=\"%s\"]').click()", tab)); Sys.sleep(10) }
  b$screenshot(O(f), selector = "body", scale = 1)
}
ok <- tryCatch({ shot(NULL, "APP_BERANDA.png"); shot("Ekspresi Diferensial", "APP_EKSPRESI.png")
                 shot("Jaringan PPI", "APP_PPI.png"); TRUE },
               error = function(e) { message("Screenshot gagal: ", conditionMessage(e)); FALSE })

writeLines(capture.output(sessionInfo()), O("R_SESSION_INFO.txt"))
writeLines(c("# M04 / r01 — Gambar", "",
  sprintf("Dibuat %s oleh `07_ANALYSIS/scripts/02b_M04_figures.R`. Semua PNG 300 dpi. Status: belum diaudit tim.", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "- FIG1_PCA.png: VST blind QC M02 (n = 289), diwarnai diagnosis dan jenis kelamin.",
  sprintf("- FIG2_VOLCANO.png: D1, %d gen dengan padj; %d padj NA tidak ditampilkan; floor padj untuk plot = %.3g.", nrow(v), n_na, floor_p),
  "- FIG3_HEATMAP_TOP30.png: 30 DEG prioritas teratas (padj naik, |LFC| turun, Entrez naik), VST blind=FALSE dari dds M03, z-score baris, Euclidean complete linkage.",
  "- FIGS1_HEATMAP_151DEG.png: seluruh 151 DEG prioritas (tambahan).",
  "- FIG4_PPI_LCC.png, FIG5_RF_ROC.png, FIG6_RF_IMPORTANCE_TOP20.png, FIG7_M08_INTEGRASI.png: ringkasan visual M06–M08.",
  sprintf("- APP_*.png: tangkapan layar %s (%s).", url, if (ok) "berhasil" else "gagal"),
  "- VST_MATRIX.rds: VST blind=FALSE seluruh gen D1 (keluaran playbook M04)."), O("SUMMARY.md"))
f <- setdiff(list.files(out), "SHA256SUMS.txt")
writeLines(paste(vapply(file.path(out, f), function(x) digest::digest(x, "sha256", file = TRUE), ""), f, sep = "  "), O("SHA256SUMS.txt"))
message("Selesai M04: ", out)
