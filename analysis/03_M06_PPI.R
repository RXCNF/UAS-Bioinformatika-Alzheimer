# 03_M06_PPI.R
# M06 — Jaringan PPI STRING dan eigenvector centrality (protokol v1.1 §6)
# UAS Bioinformatika K02 Alzheimer (GSE125583) | PIC: Muhammad Raihan Fasya
#
# Jalankan dari folder Rifat:
#   Rscript 07_ANALYSIS/scripts/03_M06_PPI.R
# Input : 08_RESULTS/M03/r01/DESEQ2_RESULTS.csv (model utama D1)
# Output: 08_RESULTS/M06/<REV> (default r01; tidak pernah menimpa folder yang sudah ada)
#
# Aturan protokol yang diterapkan:
# - U_DE = gen protein-coding terpetakan, padj < 0.05 DAN |LFC| >= 1 (kolom priority_DEG M03)
# - STRING v12.0, Homo sapiens 9606, functional association (network "full"),
#   combined score >= 700, tanpa node tambahan; graf sederhana tak berarah, tanpa self-loop,
#   pasangan duplikat memakai skor maksimum, bobot = combined_score / 1000
# - Primary: largest connected component (LCC); tie: jumlah node, jumlah edge, Entrez minimum
# - Eigenvector berbobot, dinormalisasi max = 1; non-LCC/isolate = NA (bukan nol)
# - Sensitivitas: skor 400, 900, dan unweighted (700)

suppressPackageStartupMessages({
  library(STRINGdb); library(igraph); library(org.Hs.eg.db)
})
set.seed(2026)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

root  <- Sys.getenv("BIOINF_PROJECT", unset = ".")
REV   <- Sys.getenv("M06_REV", unset = "r01")
P     <- function(...) file.path(root, ...)
f_de  <- P("08_RESULTS", "M03", "r01", "DESEQ2_RESULTS.csv")
cache <- P("03_DATASET", "string_cache")
out   <- P("08_RESULTS", "M06", REV)
stopifnot(file.exists(f_de))
if (dir.exists(out) && length(list.files(out))) stop("Folder ", out, " sudah berisi berkas; pakai revisi baru (M06_REV).")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(cache, recursive = TRUE, showWarnings = FALSE)
O <- function(f) file.path(out, f)
tulis <- function(x, f) write.csv(x, O(f), row.names = FALSE)

SKOR_UTAMA <- 700; SKOR_SENS <- c(400, 900)

# ---- 1. Universe DEG -------------------------------------------------------
de <- read.csv(f_de, stringsAsFactors = FALSE)
de$entrez_id <- as.character(de$entrez_id)
stopifnot(!anyDuplicated(de$entrez_id))
# Cek ulang definisi priority_DEG agar sama dengan protokol
cek <- !is.na(de$padj) & de$padj < 0.05 & abs(de$log2FoldChange) >= 1
stopifnot(identical(cek, de$priority_DEG %in% c(TRUE, "TRUE")))
deg <- de[cek, c("entrez_id", "log2FoldChange", "padj")]
message("DEG prioritas (padj<0.05, |LFC|>=1): ", nrow(deg))

# Anotasi Entrez -> simbol dan tipe gen (org.Hs.eg.db)
ann <- AnnotationDbi::select(org.Hs.eg.db, deg$entrez_id, c("SYMBOL", "GENETYPE"), "ENTREZID")
ann <- ann[!duplicated(ann$ENTREZID), ]
deg$symbol   <- ann$SYMBOL[match(deg$entrez_id, ann$ENTREZID)]
deg$genetype <- ann$GENETYPE[match(deg$entrez_id, ann$ENTREZID)]

audit <- deg
audit$status <- ifelse(is.na(audit$symbol), "gagal: Entrez tanpa simbol org.Hs.eg.db",
                ifelse(audit$genetype != "protein-coding", paste0("dikeluarkan: ", audit$genetype), NA))

# ---- 2. STRING v12 (cache lokal) --------------------------------------------
sdb <- STRINGdb$new(version = "12.0", species = 9606, score_threshold = min(SKOR_SENS),
                    network_type = "full", link_data = "combined_only",
                    input_directory = normalizePath(cache))
pc <- audit[is.na(audit$status), ]
mp <- sdb$map(data.frame(gene = pc$symbol, entrez_id = pc$entrez_id), "gene",
              removeUnmappedRows = FALSE)
mp <- mp[!duplicated(mp$entrez_id), ]
audit$STRING_id <- mp$STRING_id[match(audit$entrez_id, mp$entrez_id)]
audit$status[is.na(audit$status) & is.na(audit$STRING_id)] <- "gagal: simbol tidak terpetakan ke STRING"
# Ambigu: beberapa Entrez -> satu protein STRING -> drop semuanya (tidak menduplikasi gen)
dup <- audit$STRING_id[!is.na(audit$STRING_id) & duplicated(audit$STRING_id)]
amb <- !is.na(audit$STRING_id) & audit$STRING_id %in% dup
audit$status[is.na(audit$status) & amb] <- "dikeluarkan: STRING_id dipakai >1 Entrez (ambigu)"
audit$status[is.na(audit$status)] <- "terpetakan"
tulis(audit[, c("entrez_id", "symbol", "genetype", "STRING_id", "log2FoldChange", "padj", "status")],
      "MAPPING_AUDIT.csv")
node <- audit[audit$status == "terpetakan", ]
message("Terpetakan unik ke STRING: ", nrow(node), " / ", nrow(audit))
stopifnot(!anyDuplicated(node$STRING_id), !anyDuplicated(node$entrez_id))

# ---- 3. Edge mentah antar node U_DE saja (tanpa node tambahan) -------------
raw <- sdb$get_interactions(node$STRING_id)
raw <- raw[raw$from %in% node$STRING_id & raw$to %in% node$STRING_id, ]
tulis(raw, "STRING_RAW_EDGES_ge400.csv")
s2e <- setNames(node$entrez_id, node$STRING_id)
e <- data.frame(a = s2e[raw$from], b = s2e[raw$to], score = raw$combined_score)
e <- e[e$a != e$b, ]                                          # tanpa self-loop
key <- ifelse(as.numeric(e$a) < as.numeric(e$b), paste(e$a, e$b), paste(e$b, e$a))
e <- do.call(rbind, lapply(split(e, key), function(x) x[which.max(x$score), ]))  # max score
sw <- as.numeric(e$a) > as.numeric(e$b)
e[sw, c("a", "b")] <- e[sw, c("b", "a")]
rownames(e) <- NULL
stopifnot(all(e$score >= min(SKOR_SENS)), all(e$score <= 1000))

bangun <- function(ambang) {
  ee <- e[e$score >= ambang, ]
  g <- graph_from_data_frame(data.frame(from = ee$a, to = ee$b, weight = ee$score / 1000),
                             directed = FALSE, vertices = data.frame(name = node$entrez_id))
  stopifnot(is_simple(g))
  g
}

# LCC dengan aturan tie eksplisit
lcc <- function(g) {
  cm <- components(g)
  info <- do.call(rbind, lapply(seq_len(cm$no), function(k) {
    v <- names(cm$membership)[cm$membership == k]
    data.frame(id = k, n = length(v), m = ecount(induced_subgraph(g, v)),
               minE = min(as.numeric(v)))
  }))
  info <- info[order(-info$n, -info$m, info$minE), ]
  list(cm = cm, info = info, best = info$id[1])
}

centralitas <- function(g, weighted = TRUE) {
  L <- lcc(g); v <- names(L$cm$membership)[L$cm$membership == L$best]
  h <- induced_subgraph(g, v)
  ev <- rep(NA_real_, vcount(g)); names(ev) <- V(g)$name
  if (vcount(h) >= 2 && ecount(h) > 0) {
    x <- eigen_centrality(h, weights = if (weighted) E(h)$weight else NA, scale = TRUE)
    stopifnot(x$value > 0)
    ev[V(h)$name] <- x$vector / max(x$vector)
  }
  list(g = g, h = h, L = L, ev = ev)
}

# ---- 4. Analisis utama (700, berbobot) --------------------------------------
U <- centralitas(bangun(SKOR_UTAMA))
g <- U$g; h <- U$h
bt <- rep(NA_real_, vcount(g)); names(bt) <- V(g)$name
bt[V(h)$name] <- betweenness(h, weights = NA, normalized = TRUE)   # unweighted, dalam LCC
nodes <- data.frame(
  entrez_id = V(g)$name,
  symbol = node$symbol[match(V(g)$name, node$entrez_id)],
  log2FoldChange = node$log2FoldChange[match(V(g)$name, node$entrez_id)],
  padj = node$padj[match(V(g)$name, node$entrez_id)],
  STRING_id = node$STRING_id[match(V(g)$name, node$entrez_id)],
  component_id = U$L$cm$membership[V(g)$name],
  component_size = U$L$cm$csize[U$L$cm$membership[V(g)$name]],
  in_LCC = V(g)$name %in% V(h)$name,
  degree = degree(g), strength = strength(g, weights = E(g)$weight),
  betweenness_LCC = bt, eigenvector_LCC = U$ev)
nodes$eigen_reason <- ifelse(nodes$in_LCC, "LCC", ifelse(nodes$degree == 0, "isolate: NA", "bukan LCC: NA"))
# Tambahan deskriptif: eigenvector dalam komponen lain (tidak dibandingkan antarkomponen)
nodes$eigenvector_within_component <- NA_real_
for (k in setdiff(unique(U$L$cm$membership), U$L$best)) {
  v <- names(U$L$cm$membership)[U$L$cm$membership == k]
  if (length(v) >= 2) {
    x <- eigen_centrality(induced_subgraph(g, v), weights = E(induced_subgraph(g, v))$weight)$vector
    nodes$eigenvector_within_component[match(v, nodes$entrez_id)] <- x / max(x)
  }
}
nodes <- nodes[order(-nodes$eigenvector_LCC, nodes$entrez_id, na.last = TRUE), ]
tulis(nodes, "PPI_NODES.csv")

ed <- as_data_frame(g, "edges")
ed$combined_score <- round(ed$weight * 1000)
tulis(ed[, c("from", "to", "combined_score", "weight")], "PPI_EDGES.csv")   # kontrak Shiny: from,to
lc <- nodes[nodes$in_LCC, ]
tulis(data.frame(gene = lc$entrez_id, symbol = lc$symbol, degree = lc$degree,
                 betweenness = lc$betweenness_LCC, eigenvector = lc$eigenvector_LCC),
      "CENTRALITY.csv")                                                     # kontrak Shiny
saveRDS(list(graph = g, lcc = h, nodes = nodes, string_version = "12.0",
             score_threshold = SKOR_UTAMA, network_type = "full (functional association)"),
        O("network.rds"))

# ---- 5. Sensitivitas ----------------------------------------------------------
top10 <- function(ev) { ev <- ev[!is.na(ev)]; o <- order(-ev, names(ev)); names(ev)[o][seq_len(min(10, length(ev)))] }
bandingkan <- function(lbl, S) {
  a <- U$ev; b <- S$ev; i <- names(a)[!is.na(a) & !is.na(b[names(a)])]
  t1 <- top10(a); t2 <- top10(b)
  data.frame(analisis = lbl, edges = ecount(S$g), LCC_nodes = vcount(S$h), LCC_edges = ecount(S$h),
             LCC_coverage = round(vcount(S$h) / nrow(node), 4), n_intersection = length(i),
             spearman_vs_primary = if (length(i) >= 3) round(cor(a[i], b[i], method = "spearman"), 4) else NA,
             top10_jaccard_vs_primary = round(length(intersect(t1, t2)) / length(union(t1, t2)), 4))
}
sens <- rbind(
  bandingkan("primary_700_weighted", U),
  bandingkan("score_400_weighted", centralitas(bangun(400))),
  bandingkan("score_900_weighted", centralitas(bangun(900))),
  bandingkan("score_700_unweighted", centralitas(bangun(SKOR_UTAMA), weighted = FALSE)))
tulis(sens, "SENSITIVITY.csv")

# ---- 6. Ringkasan, versi, checksum -------------------------------------------
writeLines(c(sprintf("STRINGdb R package %s; STRING version 12.0; species 9606; network_type full; link_data combined_only",
                     packageVersion("STRINGdb")),
             paste("Cache:", normalizePath(cache)), paste("Dibuat:", format(Sys.time(), "%Y-%m-%d %H:%M %Z"))),
           O("STRING_VERSION.txt"))
writeLines(capture.output(sessionInfo()), O("R_SESSION_INFO.txt"))

n_stat <- table(audit$status)
top <- head(lc[order(-lc$eigenvector_LCC, lc$entrez_id), ], 10)
md <- c("# M06 / r01 — Ringkasan PPI STRING dan eigenvector centrality", "",
  sprintf("Dibuat %s oleh `07_ANALYSIS/scripts/03_M06_PPI.R` (seed 2026). Status: hasil analisis, belum diaudit tim; STATUS.csv tidak diubah.", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "## Parameter (protokol v1.1 §6)",
  "- Input: M03/r01 DESEQ2_RESULTS.csv, model utama D1 (~ age + sex + diagnosis, n = 288).",
  "- U_DE: padj < 0.05 dan |log2FC| >= 1, protein-coding (org.Hs.eg.db GENETYPE).",
  "- STRING v12.0, 9606, functional association (full), combined score >= 700, tanpa node tambahan; bobot = skor/1000.",
  "- Primary LCC; eigenvector berbobot dinormalisasi max = 1; non-LCC dan isolate = NA.",
  "- Betweenness dihitung tanpa bobot di dalam LCC (dinormalisasi), hanya deskriptif.", "",
  "## Atrisi mapping",
  sprintf("- DEG prioritas: %d", nrow(audit)),
  paste0("- ", names(n_stat), ": ", as.integer(n_stat)),
  sprintf("- Node graf (terpetakan unik): %d", nrow(node)), "",
  "## Graf utama (700, berbobot)",
  sprintf("- Edge: %d; komponen: %d; isolate: %d", ecount(g), U$L$cm$no, sum(degree(g) == 0)),
  sprintf("- LCC: %d node, %d edge (coverage %.1f%% dari node terpetakan)", vcount(h), ecount(h), 100 * vcount(h) / nrow(node)), "",
  "## Top 10 eigenvector (LCC)", "",
  "| # | Entrez | Simbol | eigenvector | degree | log2FC |", "|---|---|---|---|---|---|",
  sprintf("| %d | %s | %s | %.3f | %d | %.2f |", seq_len(nrow(top)), top$entrez_id, top$symbol,
          top$eigenvector_LCC, top$degree, top$log2FoldChange), "",
  "## Sensitivitas", "",
  "| analisis | edge | LCC node | LCC edge | coverage | n irisan | Spearman | Jaccard top10 |", "|---|---|---|---|---|---|---|---|",
  with(sens, sprintf("| %s | %d | %d | %d | %.3f | %d | %s | %.2f |", analisis, edges, LCC_nodes, LCC_edges,
                     LCC_coverage, n_intersection, format(spearman_vs_primary), top10_jaccard_vs_primary)), "",
  "## Keterbatasan",
  "- STRING adalah jaringan asosiasi fungsional umum, bukan jaringan khusus otak/AD; tidak membuktikan interaksi fisik, arah aktivasi, atau kausalitas.",
  "- Mapping memakai simbol org.Hs.eg.db ke alias STRING; Entrez ganda pada satu protein dibuang (lihat MAPPING_AUDIT.csv).",
  "- Deviasi: tidak ada deviasi parameter dari protokol.")
writeLines(md, O("SUMMARY.md"))
f <- setdiff(list.files(out), "SHA256SUMS.txt")
h256 <- vapply(file.path(out, f), function(x) digest::digest(x, "sha256", file = TRUE), "")
writeLines(paste(h256, f, sep = "  "), O("SHA256SUMS.txt"))
message("Selesai M06: ", out)
