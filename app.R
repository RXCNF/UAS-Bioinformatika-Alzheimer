# app.R - NeuroTranscript Explorer (versi ramah awam, responsif)
# UAS Bioinformatika Kelompok 2: Pemrofilan Neuroinflamasi pada Penyakit Alzheimer (SDG 3)
# Hanya membaca data/app_bundle.rds (dibuat oleh 02_build_app_bundle.R). Tidak ada pelatihan ulang model.
# Tata letak: bslib (Bootstrap 5) agar nyaman di HP maupun laptop.

library(shiny)
library(bslib)
library(ggplot2)
library(pheatmap)
library(DT)
library(visNetwork)

d <- readRDS("data/app_bundle.rds")

# ---------- Persiapan sekali saat aplikasi dimulai (bukan setiap interaksi) ----------
penanda <- c("TREM2","TYROBP","CD68","AIF1","C1QA","C1QB","C1QC","C3","GFAP","CX3CR1",
             "P2RY12","ITGAM","SPI1","CSF1R","HLA-DRA","IL1B","TNF","APOE","CLU","CD33")
res0 <- d$res
res0$neglogp <- -log10(pmax(res0$padj, min(res0$padj[res0$padj > 0])))
res0$GENE <- toupper(res0$gene)
lfc_map <- setNames(d$res$log2FoldChange, d$res$gene)
warna_status <- c("Naik pada Alzheimer" = "#d7301f", "Turun pada Alzheimer" = "#2b8cbe",
                  "Tidak lolos saringan" = "grey78")
WARNA_UTAMA <- "#1b4f8a"
tema_plot <- theme_bw(base_size = 12) + theme(legend.position = "bottom", legend.box = "vertical")
options(DT.options = list(language = list(search = "Cari:", lengthMenu = "Tampilkan _MENU_ baris",
  info = "_START_–_END_ dari _TOTAL_ baris", infoEmpty = "Tidak ada data", zeroRecords = "Tidak ada yang cocok",
  paginate = list(previous = "Sebelumnya", `next` = "Berikutnya"))))

# ---------- Komponen tampilan ----------
penjelasan <- function(apa, cara = NULL) {
  card(class = "border-0 bg-light mb-3",
    card_body(
      tags$p(tags$b("Apa yang dilihat di sini? "), apa),
      if (!is.null(cara)) tags$p(class = "mb-0", tags$b("Cara membaca grafik: "), cara)))
}
belum <- function(modul) div(class = "alert alert-info",
  sprintf("Hasil %s belum tersedia. Halaman ini akan terisi setelah modul selesai dan bundle dibuat ulang.", modul))
peringatan <- div(class = "alert alert-warning mb-3",
  tags$b("Penting: "), "aplikasi ini adalah media belajar, bukan alat diagnosis. ",
  "Gen kandidat adalah dugaan untuk diteliti lebih lanjut, bukan target obat yang sudah terbukti.")

kamus <- data.frame(
  Istilah = c("Gen", "Ekspresi gen", "DEG (gen terekspresi diferensial)", "log2 Fold Change (log2FC)",
              "padj / FDR", "PCA", "Heatmap", "Jaringan PPI", "Simpul (node) dan hub",
              "Random Forest", "AUC", "Neuroinflamasi"),
  Penjelasan = c(
    "Potongan DNA yang berisi \"resep\" untuk membuat protein tertentu.",
    "Seberapa aktif sebuah gen dipakai sel, diukur dari banyaknya salinan RNA (data RNA-seq).",
    "Gen yang tingkat aktivitasnya berbeda jelas antara otak penderita Alzheimer dan otak kontrol.",
    "Besarnya perubahan. Nilai 1 berarti 2 kali lebih aktif, -1 berarti setengahnya, 0 berarti tidak berubah.",
    "Ukuran keyakinan statistik yang sudah dikoreksi untuk banyaknya gen yang diuji. Makin kecil, makin kecil kemungkinan hasilnya kebetulan.",
    "Cara meringkas ribuan gen menjadi dua sumbu supaya pola antarsampel bisa dilihat di satu gambar.",
    "Tabel warna: merah berarti lebih aktif dari rata-rata gen itu, biru berarti kurang aktif.",
    "Peta hubungan antarprotein (protein-protein interaction) dari basis data STRING; garis = dua protein diketahui saling berkaitan.",
    "Simpul adalah satu gen/protein di jaringan. Hub adalah simpul yang punya banyak hubungan.",
    "Model pembelajaran mesin yang terdiri atas ratusan pohon keputusan; tiap pohon \"memilih\" dan hasilnya digabung.",
    "Ukuran kemampuan model membedakan dua kelompok: 0,5 = setara tebakan acak, 1 = sempurna.",
    "Peradangan di otak yang melibatkan sel imun otak (mikroglia) dan astrosit."))

# ---------- UI ----------
ui <- page_navbar(
  title = "NeuroTranscript Explorer", id = "nav",
  theme = bs_theme(version = 5, primary = WARNA_UTAMA, "navbar-bg" = WARNA_UTAMA,
                   base_font = font_collection("Segoe UI", "Roboto", "Helvetica Neue", "Arial", "sans-serif")),
  navbar_options = navbar_options(collapsible = TRUE, underline = TRUE),
  fillable = FALSE,
  header = tagList(
    useBusyIndicators(spinners = TRUE, pulse = TRUE),
    tags$head(tags$meta(name = "viewport", content = "width=device-width, initial-scale=1"),
      tags$style(HTML("
        .bslib-value-box .value-box-value { font-size: 1.6rem; }
        .dataTables_wrapper { font-size: .9rem; }
        @media (max-width: 576px) { .container-fluid { padding-left: .5rem; padding-right: .5rem; }
                                     h3 { font-size: 1.3rem; } }")),
      # Tutup menu navbar di HP setelah memilih tab
      tags$script(HTML("
        document.addEventListener('click', function(e) {
          var a = e.target.closest('.navbar-collapse .nav-link');
          var m = document.querySelector('.navbar-collapse.show');
          if (a && m && window.bootstrap) bootstrap.Collapse.getOrCreateInstance(m).hide();
        });")))),

  # ----- Beranda -----
  nav_panel("Beranda", icon = icon("house"),
    div(class = "container-lg py-3",
      h3("Apa yang berubah di otak penderita Alzheimer?"),
      p("Aplikasi ini membandingkan aktivitas gen di jaringan otak (bagian ", tags$i("fusiform gyrus"),
        ") dari donor penderita Alzheimer dan donor tanpa Alzheimer. Kamu bisa melihat gen mana yang berubah, ",
        "bagaimana gen-gen itu saling terhubung, dan seberapa baik pola gen bisa membedakan kedua kelompok."),
      peringatan,
      layout_column_wrap(width = "220px", fill = FALSE,
        value_box("Donor Alzheimer", d$meta$n[["Alzheimer"]], showcase = icon("brain"), theme = "danger"),
        value_box("Donor kontrol", d$meta$n[["Kontrol"]], showcase = icon("user"), theme = "primary"),
        value_box("Gen yang berubah jelas", sum(d$res$priority_DEG), showcase = icon("dna"), theme = "secondary",
                  p("perubahan minimal 2 kali dan padj < 0,05"))),
      h4(class = "mt-4", "Cara memakai aplikasi"),
      tags$ol(
        tags$li(tags$b("Sampel & PCA: "), "lihat apakah sampel Alzheimer dan kontrol terpisah."),
        tags$li(tags$b("Gen yang Berubah: "), "atur saringan dengan penggeser, lalu lihat grafik volcano, heatmap, dan tabel gen."),
        tags$li(tags$b("Jaringan Protein: "), "lihat gen yang menjadi pusat hubungan."),
        tags$li(tags$b("Model Prediksi: "), "lihat seberapa baik komputer membedakan Alzheimer dan kontrol dari pola gen."),
        tags$li(tags$b("Kandidat Gen: "), "gabungan hasil jaringan dan model."),
        tags$li(tags$b("Kamus Istilah: "), "buka kapan saja jika ada istilah yang membingungkan.")),
      h4(class = "mt-4", "Sumber data dan etika sains terbuka (SDG 12)"),
      tags$ul(
        tags$li(tags$b("Data: "), tags$a(d$meta$gse, href = d$meta$url, target = "_blank"),
                " (NCBI GEO, data publik)"),
        tags$li(tags$b("Model statistik: "), d$meta$model),
        tags$li(tags$b("Sitasi: "), d$meta$citation),
        tags$li(tags$b("Lisensi dan penggunaan data: "), "Data publik NCBI GEO (lihat ",
                tags$a("GEO disclaimer", href = "https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html", target = "_blank"),
                "). Aplikasi menampilkan hasil olahan, bukan data count mentah; nilai ekspresi ternormalisasi per donor ",
                "ditampilkan atas persetujuan tim (keputusan D038).")),
      p(class = "text-muted small", "Bundle data dibuat: ", d$meta$dibuat))),

  # ----- Sampel & PCA -----
  nav_panel("Sampel & PCA", icon = icon("circle-nodes"),
    layout_sidebar(fillable = FALSE,
      sidebar = sidebar(open = list(desktop = "open", mobile = "closed"), title = "Pengaturan",
        radioButtons("warna_pca", "Warnai titik berdasarkan", c("Diagnosis" = "group", "Jenis kelamin" = "sex"))),
      penjelasan(
        "Setiap titik adalah satu donor. PCA (Principal Component Analysis) meringkas aktivitas 500 gen yang paling bervariasi menjadi dua sumbu, sehingga donor yang profil gennya mirip akan berdekatan.",
        "jika titik merah dan biru bercampur, berarti perbedaan Alzheimer dan kontrol bukan variasi terbesar di data. Coba warnai dengan jenis kelamin: dua pita yang terlihat ternyata sesuai jenis kelamin, karena itu jenis kelamin ikut diperhitungkan dalam model."),
      card(card_header("Peta sampel (PCA)"), plotOutput("pca", height = "460px")),
      card(card_header("Ringkasan model statistik (DESeq2)"),
           p(class = "small text-muted", "Berapa gen yang lolos uji pada tiap versi model. Baris pertama adalah model utama."),
           div(style = "overflow-x:auto", tableOutput("ringkas_model"))))),

  # ----- Gen yang berubah -----
  nav_panel("Gen yang Berubah", icon = icon("chart-column"),
    layout_sidebar(fillable = FALSE,
      sidebar = sidebar(open = list(desktop = "open", mobile = "closed"), title = "Saringan gen", width = 300,
        sliderInput("lfc", "Seberapa besar perubahan minimal (log2FC)", 0, 3, 1, step = 0.1),
        helpText("1 = minimal 2 kali lipat lebih aktif atau 2 kali lebih lemah."),
        selectInput("padj", "Tingkat keyakinan statistik (padj)", c(0.1, 0.05, 0.01, 0.001), selected = 0.05),
        helpText("Makin kecil angkanya, makin ketat (hasil makin kecil kemungkinan kebetulan)."),
        sliderInput("topn", "Jumlah gen di heatmap", 10, 100, 50, step = 5),
        textInput("cari", "Sorot gen (pisahkan dengan koma)", "C3, GFAP, CD68"),
        helpText("Saringan hanya mengubah tampilan; perhitungan statistik tidak diulang.")),
      penjelasan(
        "Gen yang aktivitasnya berbeda antara otak penderita Alzheimer dan kontrol. Atur dua saringan di kiri: besar perubahan dan tingkat keyakinan statistik.",
        "pada grafik volcano, titik kanan atas = gen yang lebih aktif pada otak penderita Alzheimer, titik kiri atas = gen yang lebih lemah. Makin tinggi titiknya, makin yakin hasilnya bukan kebetulan."),
      layout_column_wrap(width = "200px", fill = FALSE,
        value_box("Naik pada Alzheimer", textOutput("n_naik"), showcase = icon("arrow-up"), theme = "danger"),
        value_box("Turun pada Alzheimer", textOutput("n_turun"), showcase = icon("arrow-down"), theme = "primary")),
      navset_card_tab(
        nav_panel("Volcano", plotOutput("volcano", height = "500px")),
        nav_panel("Heatmap",
          p(class = "small text-muted", "Baris = gen, kolom = donor. Merah = lebih aktif dari rata-rata gen itu, biru = kurang aktif. Gen dan donor yang mirip dikelompokkan berdekatan."),
          plotOutput("heatmap", height = "720px")),
        nav_panel("Tabel Gen",
          p(class = "small text-muted", "Arah: naik/turun pada Alzheimer. Kolom 'Penanda peradangan' menandai gen penanda neuroinflamasi yang dikenal."),
          DTOutput("tabel"), downloadButton("unduh", "Unduh CSV", class = "btn-sm mt-2"))))),

  # ----- Jaringan protein -----
  nav_panel("Jaringan Protein", icon = icon("share-nodes"), uiOutput("ui_ppi")),

  # ----- Model prediksi -----
  nav_panel("Model Prediksi", icon = icon("robot"), uiOutput("ui_rf")),

  # ----- Kandidat -----
  nav_panel("Kandidat Gen", icon = icon("star"), uiOutput("ui_prior")),

  nav_menu("Lainnya", icon = icon("book"),
    nav_panel("Kamus Istilah",
      div(class = "container-lg py-3", h3("Kamus Istilah"),
          p("Penjelasan singkat istilah yang dipakai di aplikasi ini."),
          div(style = "overflow-x:auto", tableOutput("kamus")))),
    nav_panel("Keterbatasan & Referensi",
      div(class = "container-lg py-3",
        h4("Keterbatasan"),
        tags$ul(
          tags$li("Data per donor tidak memuat RIN, PMI, batch, atau pusat pengambilan; faktor pengganggu yang tidak terukur mungkin ada."),
          tags$li("Model utama (D1) memakai 288 donor dengan usia dan jenis kelamin lengkap; satu donor AD tanpa data tersebut dikeluarkan dari model ini."),
          tags$li("49 sampel ber-flag QC tetap dipertahankan; analisis sensitivitas tanpa sampel ber-flag disajikan sebagai pembanding."),
          tags$li("Jaringan otak bulk mencampur banyak tipe sel; perubahan ekspresi bisa mencerminkan perubahan komposisi sel."),
          tags$li("Tidak ada klaim kausalitas, diagnosis klinis, atau target obat tervalidasi.")),
        h4("Referensi"),
        tags$ul(
          tags$li(d$meta$citation),
          tags$li("Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biology 15:550."),
          tags$li("Szklarczyk D, et al. (2023). The STRING database in 2023. Nucleic Acids Research 51:D638-D646."),
          tags$li("Breiman L (2001). Random Forests. Machine Learning 45:5-32."))))),
  nav_spacer(),
  nav_item(tags$a(icon("github"), "Kode", href = "https://github.com/RXCNF/UAS-Bioinformatika-Alzheimer", target = "_blank"))
)

# ---------- Server ----------
server <- function(input, output, session) {
  output$kamus <- renderTable(kamus)

  # ---------- Sampel & PCA ----------
  output$pca <- renderPlot(res = 96, {
    lab <- c(group = "Diagnosis", sex = "Jenis kelamin")[input$warna_pca]
    sb <- labs(x = paste0("PC1 (", d$pca_var[1], "% variasi)"),
               y = paste0("PC2 (", d$pca_var[2], "% variasi)"), colour = lab)
    if (isTRUE(d$agregat)) {
      a <- d$pca_agregat[[input$warna_pca]]
      return(ggplot(a$ellipse, aes(PC1, PC2, colour = level)) + geom_path(linewidth = 1) +
        geom_point(data = a$centroid, size = 5, shape = 18) +
        geom_text(data = a$centroid, aes(label = paste0("n = ", n)), vjust = -1.2, show.legend = FALSE) +
        sb + labs(caption = "Mode agregat: centroid kelompok dan elips 95%; titik per donor tidak ditampilkan.") + tema_plot)
    }
    ggplot(d$pca, aes(PC1, PC2, colour = .data[[input$warna_pca]])) +
      geom_point(size = 2.2, alpha = 0.8) + sb + tema_plot + guides(colour = guide_legend(nrow = 1, title.position = "top"))
  }) |> bindCache(input$warna_pca)
  output$ringkas_model <- renderTable({
    m <- d$model_summary[, c("model", "donors", "fdr_significant", "priority", "up", "down")]
    m$model <- c(D1_PRIMARY = "Utama: usia + jenis kelamin + diagnosis", D0_FULL = "Tanpa usia/jenis kelamin (289 donor)",
                 D0_MATCHED = "Tanpa usia/jenis kelamin (288 donor)", SENS_NO_QC_FLAGS = "Tanpa 49 sampel ber-flag QC",
                 SENS_COUNT5 = "Saringan awal lebih longgar")[m$model]
    setNames(m, c("Versi model", "Donor", "padj < 0,05", "Berubah jelas", "Naik", "Turun"))
  })

  # ---------- Gen yang berubah ----------
  lfc_d  <- debounce(reactive(input$lfc), 250)
  topn_d <- debounce(reactive(input$topn), 250)
  cari_d <- debounce(reactive(input$cari), 600)
  hasil <- reactive({
    r <- res0; p <- as.numeric(input$padj); l <- lfc_d()
    r$status <- ifelse(r$padj < p & r$log2FoldChange >  l, "Naik pada Alzheimer",
                ifelse(r$padj < p & r$log2FoldChange < -l, "Turun pada Alzheimer", "Tidak lolos saringan"))
    r
  })
  sig <- reactive(subset(hasil(), status != "Tidak lolos saringan"))
  disorot <- reactive(trimws(toupper(strsplit(cari_d(), ",")[[1]])))
  hitung <- reactive(table(factor(hasil()$status, c("Naik pada Alzheimer", "Turun pada Alzheimer"))))
  output$n_naik  <- renderText(format(hitung()[[1]], big.mark = ".", decimal.mark = ","))
  output$n_turun <- renderText(format(hitung()[[2]], big.mark = ".", decimal.mark = ","))

  output$volcano <- renderPlot(res = 96, {
    r <- hasil(); lab <- r[r$GENE %in% disorot(), ]
    bg <- r[r$status == "Tidak lolos saringan", ]; fg <- r[r$status != "Tidak lolos saringan", ]
    ggplot(mapping = aes(log2FoldChange, neglogp, colour = status)) +
      geom_point(data = bg, alpha = 0.5, size = 0.9, shape = 16) +
      geom_point(data = fg, alpha = 0.8, size = 1.4, shape = 16) +
      scale_colour_manual(values = warna_status, drop = FALSE, breaks = names(warna_status),
                          labels = c("Naik pada Alzheimer" = "Naik pada AD", "Turun pada Alzheimer" = "Turun pada AD",
                                     "Tidak lolos saringan" = "Tidak lolos saringan")) +
      geom_vline(xintercept = c(-lfc_d(), lfc_d()), linetype = 2) +
      geom_hline(yintercept = -log10(as.numeric(input$padj)), linetype = 2) +
      geom_point(data = lab, colour = "black", shape = 21, size = 3) +
      geom_text(data = lab, aes(label = gene), colour = "black", vjust = -1, size = 4) +
      labs(x = "Perubahan (log2FC)\n\u2190 lebih lemah | lebih aktif \u2192",
           y = "Keyakinan statistik: -log10(padj)", colour = NULL) +
      tema_plot + guides(colour = guide_legend(nrow = 2, override.aes = list(size = 3)))
  }) |> bindCache(lfc_d(), input$padj, cari_d())

  output$heatmap <- renderPlot({
    s <- sig()
    validate(need(nrow(s) >= 2, "Terlalu sedikit gen yang lolos saringan. Longgarkan saringan di panel kiri."))
    top <- intersect(head(s$gene, topn_d()), rownames(d$vst))
    validate(need(length(top) >= 2, "Gen yang lolos saringan tidak ada di matriks heatmap."))
    if (isTRUE(d$agregat)) {
      ann <- data.frame(Diagnosis = d$vst_groups$group, "Jenis kelamin" = d$vst_groups$sex,
                        row.names = d$vst_groups$kolom, check.names = FALSE)
      m <- d$vst[top, , drop = FALSE]; colnames(m) <- d$vst_groups$kolom
      return(pheatmap(m, scale = "row", annotation_col = ann, cluster_cols = FALSE,
                      labels_col = paste0(d$vst_groups$group, " ", ifelse(d$vst_groups$sex == "Perempuan", "P", "L"),
                                          " (n=", d$vst_groups$n, ")"), angle_col = 45,
                      clustering_method = "ward.D2", fontsize_row = ifelse(length(top) > 60, 5, 8),
                      main = "Rerata VST per kelompok (mode agregat)"))
    }
    ann <- data.frame(Diagnosis = d$coldata$group, row.names = d$coldata$sample)
    pheatmap(d$vst[top, , drop = FALSE], scale = "row", annotation_col = ann,
             show_colnames = FALSE, clustering_method = "ward.D2",
             fontsize_row = ifelse(length(top) > 60, 5, 8))
  }) |> bindCache(lfc_d(), input$padj, topn_d())

  tabel_data <- reactive({
    s <- sig()[, c("gene", "entrez_id", "baseMean", "log2FoldChange", "padj", "status")]
    s$penanda <- ifelse(s$gene %in% penanda, "Ya", "")
    s$baseMean <- round(s$baseMean, 1); s$log2FoldChange <- round(s$log2FoldChange, 3)
    s
  })
  output$tabel <- renderDT({
    x <- tabel_data()
    names(x) <- c("Gen", "Entrez ID", "Rerata ekspresi", "log2FC", "padj", "Arah", "Penanda peradangan")
    datatable(x, rownames = FALSE, filter = "top",
              options = list(pageLength = 10, scrollX = TRUE, autoWidth = FALSE)) |>
      formatSignif("padj", 3)
  })
  output$unduh <- downloadHandler(
    filename = function() "gen_lolos_saringan_alzheimer.csv",
    content = function(f) write.csv(tabel_data(), f, row.names = FALSE))

  # ---------- Jaringan protein ----------
  output$ui_ppi <- renderUI({
    if (is.null(d$centrality)) return(belum("M06 (PPI dan sentralitas)"))
    layout_sidebar(fillable = FALSE,
      sidebar = sidebar(open = list(desktop = "open", mobile = "closed"), title = "Pengaturan", width = 300,
        selectInput("metrik", "Urutkan gen berdasarkan",
                    c("Eigenvector: terhubung ke gen-gen penting" = "eigenvector",
                      "Degree: jumlah hubungan langsung" = "degree",
                      "Betweenness: sering menjadi jembatan" = "betweenness")),
        sliderInput("tophub", "Tampilkan N gen teratas", 5, 30, 20, step = 5)),
      penjelasan(
        "Peta hubungan antarprotein (jaringan PPI dari basis data STRING) untuk gen-gen yang berubah jelas. Setiap lingkaran adalah satu gen; garis berarti kedua protein diketahui saling berkaitan. Yang ditampilkan adalah kelompok terhubung terbesar.",
        "lingkaran besar = gen yang lebih sentral; merah = lebih aktif pada Alzheimer, biru = lebih lemah. Klik sebuah gen untuk menyorot tetangganya. Pusat jaringan di sini adalah gen penanda sel saraf penghambat (SST, GAD1, PVALB), bukan gen peradangan."),
      card(card_header("Jaringan protein"), visNetworkOutput("jaringan", height = "520px")),
      card(card_header("Peringkat gen"), DTOutput("tabel_hub")))
  })
  metrik_d <- reactive({ m <- input$metrik; if (is.null(m)) "eigenvector" else m })
  hub <- reactive({
    req(d$centrality); ct <- d$centrality; n <- if (is.null(input$tophub)) 20 else input$tophub
    head(ct[order(-ct[[metrik_d()]]), ], n)
  })
  output$jaringan <- renderVisNetwork({
    h <- hub(); req(d$ppi_edges)
    e <- subset(d$ppi_edges, from %in% h$gene & to %in% h$gene)[, c("from", "to")]
    lfc <- lfc_map[h$gene]
    nodes <- data.frame(id = h$gene, label = h$gene, value = h[[metrik_d()]],
                        color = ifelse(!is.na(lfc) & lfc < 0, "#2b8cbe", "#d7301f"),
                        title = sprintf("<b>%s</b><br>%s: %.3g<br>log2FC: %.2f", h$gene, metrik_d(), h[[metrik_d()]], lfc))
    visNetwork(nodes, e) |> visOptions(highlightNearest = TRUE) |>
      visPhysics(stabilization = list(iterations = 150)) |> visInteraction(navigationButtons = FALSE, zoomView = TRUE)
  }) |> bindCache(metrik_d(), input$tophub)
  output$tabel_hub <- renderDT({
    h <- hub()[, c("gene", "degree", "betweenness", "eigenvector")]
    h$betweenness <- round(h$betweenness, 3); h$eigenvector <- round(h$eigenvector, 3)
    datatable(setNames(h, c("Gen", "Degree (hubungan)", "Betweenness (jembatan)", "Eigenvector (pusat)")),
              rownames = FALSE, options = list(pageLength = 10, scrollX = TRUE, dom = "tip"))
  })

  # ---------- Model prediksi ----------
  rf_val <- function(s, m) { x <- d$rf$metrics; x$value[x$set == s & x$metric == m][1] }
  angka <- function(v) formatC(v, format = "f", digits = 2, decimal.mark = ",")
  output$ui_rf <- renderUI({
    if (is.null(d$rf)) return(belum("M07 (Random Forest)"))
    div(class = "container-fluid py-2",
      penjelasan(
        "Random Forest adalah model komputer yang belajar membedakan otak penderita Alzheimer dan kontrol hanya dari pola aktivitas gen. Model dilatih pada 231 donor, lalu diuji sekali pada 58 donor lain yang belum pernah dilihatnya.",
        "AUC menunjukkan kemampuan membedakan: 0,5 = setara tebakan acak, 1 = sempurna. Kurva ROC yang makin menempel ke pojok kiri atas berarti makin baik; garis putus-putus adalah tebakan acak."),
      layout_column_wrap(width = "200px", fill = FALSE,
        value_box("AUC pada data uji", angka(rf_val("test_RF", "ROC_AUC")), showcase = icon("bullseye"), theme = "primary",
                  p("0,5 = acak, 1 = sempurna")),
        value_box("Penderita AD dikenali", paste0(round(100 * rf_val("test_RF", "sensitivity")), "%"), showcase = icon("brain"), theme = "danger",
                  p("sensitivitas")),
        value_box("Kontrol dikenali", paste0(round(100 * rf_val("test_RF", "specificity")), "%"), showcase = icon("user"), theme = "warning",
                  p("spesifisitas"))),
      div(class = "alert alert-secondary mt-3",
        tags$b("Catatan: "), "model sangat baik mengenali penderita Alzheimer, tetapi hanya 6 dari 14 donor kontrol yang dikenali benar. ",
        "Penyebabnya, jumlah donor Alzheimer sekitar 3 kali donor kontrol sehingga model cenderung menebak \"Alzheimer\". ",
        "Ini model untuk belajar, bukan alat diagnosis."),
      layout_columns(col_widths = breakpoints(sm = 12, lg = c(5, 7)),
        card(card_header("Kurva ROC (data uji)"), plotOutput("roc", height = "380px"),
             accordion(open = FALSE, accordion_panel("Tabel metrik lengkap", div(style = "overflow-x:auto", tableOutput("rf_metrik"))))),
        card(card_header("Gen paling berpengaruh bagi model"),
             p(class = "small text-muted", "Diukur dengan permutation importance: seberapa turun ketepatan model jika data gen itu diacak. Makin panjang batang, makin penting gen itu bagi model (bukan berarti gen itu penyebab penyakit)."),
             plotOutput("imp", height = "520px"))))
  })
  output$roc <- renderPlot(res = 96, {
    req(d$rf$roc)
    ggplot(d$rf$roc, aes(fpr, tpr)) + geom_path(linewidth = 1, colour = "#d7301f") +
      geom_abline(linetype = 2) + coord_equal() +
      labs(x = "Kontrol yang salah ditebak (1 - spesifisitas)", y = "Penderita yang dikenali (sensitivitas)") +
      theme_bw(base_size = 13)
  }) |> bindCache("roc")
  output$rf_metrik <- renderTable({
    m <- d$rf$metrics
    nama_set <- c(test_RF = "Model, data uji", info = "Info", CV_training_tuning = "Validasi silang (penyetelan)",
                  CV_nested_OOF_training = "Validasi silang bertingkat (data latih)",
                  test_baseline_age_sex_logistic = "Pembanding usia + jenis kelamin, data uji",
                  test_baseline_majority = "Pembanding tebak mayoritas, data uji")
    m$set <- nama_set[m$set]
    setNames(m, c("Kelompok", "Metrik", "Nilai", "Batas bawah IK 95%", "Batas atas IK 95%"))
  })
  output$imp <- renderPlot(res = 96, {
    req(d$rf$importance)
    im <- head(d$rf$importance[order(-d$rf$importance$importance), ], 20)
    ggplot(im, aes(reorder(gene, importance), importance)) + geom_col(fill = "#6a51a3") +
      coord_flip() + labs(x = NULL, y = "Pengaruh pada ketepatan model") + theme_bw(base_size = 13)
  }) |> bindCache("imp")

  # ---------- Kandidat ----------
  output$ui_prior <- renderUI({
    if (is.null(d$prioritas)) return(belum("M08 (integrasi prioritas)"))
    div(class = "container-fluid py-2",
      penjelasan(
        "Gabungan dua sudut pandang: posisi gen di jaringan protein (eigenvector) dan pengaruhnya bagi model prediksi (permutation importance). Gen yang tinggi pada keduanya menjadi kandidat untuk diteliti lebih lanjut.",
        "hanya 2 gen yang memenuhi semua syarat (GRP dan ADCYAP1), sehingga peringkatnya belum bermakna. Tabel tetap menampilkan semua gen beserta alasan mengapa gen tersebut tidak masuk."),
      peringatan,
      card(card_header("Posisi di jaringan vs pengaruh pada model"), plotOutput("integrasi", height = "420px")),
      card(card_header("Semua gen dan alasannya"), DTOutput("tabel_prior")))
  })
  output$integrasi <- renderPlot(res = 96, {
    p <- d$prioritas; req(all(c("skor_eigen", "skor_rf") %in% names(p)))
    p <- p[!is.na(p$skor_eigen) & !is.na(p$skor_rf), ]
    validate(need(nrow(p) > 0, "Belum ada gen yang memenuhi semua syarat."))
    ggplot(p, aes(skor_eigen, skor_rf)) + geom_point(size = 3.5, colour = "#6a51a3") +
      geom_text(aes(label = gene), vjust = -1, size = 4.5) +
      scale_x_continuous(limits = c(-0.25, 1.25)) + scale_y_continuous(limits = c(-0.1, 1.15)) +
      labs(x = "Peringkat di jaringan protein (0-1)", y = "Peringkat pengaruh pada model (0-1)") +
      theme_bw(base_size = 14)
  }) |> bindCache("integrasi")
  output$tabel_prior <- renderDT({
    p <- d$prioritas
    kol <- intersect(c("gene", "arah", "log2FoldChange", "padj", "eigenvector_LCC", "rf_importance",
                       "skor_prioritas", "rank_50_50", "reason", "GO_neuroinflamasi"), names(p))
    p <- p[, kol]
    nm <- c(gene = "Gen", arah = "Arah", log2FoldChange = "log2FC", padj = "padj", eigenvector_LCC = "Eigenvector",
            rf_importance = "Pengaruh model", skor_prioritas = "Skor gabungan", rank_50_50 = "Peringkat",
            reason = "Alasan / status", GO_neuroinflamasi = "Anotasi peradangan (GO)")
    p$penanda <- ifelse(p$gene %in% penanda, "Ya", "")
    names(p) <- c(nm[kol], "Penanda peradangan")
    datatable(p, rownames = FALSE, options = list(pageLength = 10, scrollX = TRUE)) |>
      formatSignif(intersect(c("padj", "log2FC", "Eigenvector", "Pengaruh model", "Skor gabungan"), names(p)), 3)
  })
}

shinyApp(ui, server)
