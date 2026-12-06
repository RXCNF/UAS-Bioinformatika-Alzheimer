# app.R - NeuroTranscript Explorer
# UAS Bioinformatika Kelompok 2: Pemrofilan Neuroinflamasi pada Penyakit Alzheimer (SDG 3)
# Hanya membaca data/app_bundle.rds (dibuat oleh 02_build_app_bundle.R). Tidak ada refit.

library(shiny)
library(ggplot2)
library(pheatmap)
library(DT)
library(visNetwork)

d <- readRDS("data/app_bundle.rds")

penanda <- c("TREM2","TYROBP","CD68","AIF1","C1QA","C1QB","C1QC","C3","GFAP","CX3CR1",
             "P2RY12","ITGAM","SPI1","CSF1R","HLA-DRA","IL1B","TNF","APOE","CLU","CD33")
belum <- function(modul) div(class = "alert alert-info",
  sprintf("Hasil %s belum tersedia. Halaman ini akan terisi setelah modul selesai dan bundle dibuat ulang.", modul))

ui <- navbarPage(
  title = "NeuroTranscript Explorer", id = "nav",
  tabPanel("Beranda",
    fluidRow(column(8, offset = 2,
      h3("Pemrofilan Neuroinflamasi pada Penyakit Alzheimer"),
      p("Media belajar interaktif untuk menjelajahi perubahan ekspresi gen pada jaringan otak",
        "(fusiform gyrus) donor Alzheimer dibandingkan kontrol, jaringan interaksi protein,",
        "dan pemrioritasan kandidat gen dengan menggabungkan eigenvector centrality",
        "dan feature importance Random Forest."),
      div(class = "alert alert-warning",
          "Bukan alat diagnosis. Kandidat gen adalah hipotesis untuk diteliti lebih lanjut, bukan target obat yang tervalidasi."),
      h4("Sumber data & etika sains terbuka (SDG 12)"),
      tags$ul(
        tags$li(strong("Aksesi: "), tags$a(d$meta$gse, href = d$meta$url, target = "_blank")),
        tags$li(strong("Sampel: "), paste(names(d$meta$n), d$meta$n, sep = " = ", collapse = ", ")),
        tags$li(strong("Model: "), d$meta$model),
        tags$li(strong("Sitasi: "), d$meta$citation),
        tags$li(strong("Lisensi: "), d$meta$license)),
      h4("Cara pakai"),
      tags$ol(
        tags$li("QC & PCA: lihat pengelompokan sampel dan sumber variasi data."),
        tags$li("Ekspresi Diferensial: atur ambang |log2FC| dan padj; Volcano, heatmap, dan tabel ikut berubah."),
        tags$li("Jaringan PPI, Random Forest, Prioritas: hasil modul ekstensi."),
        tags$li("Keterbatasan: baca sebelum menafsirkan hasil.")),
      p(em("Bundle data dibuat: ", d$meta$dibuat))))),

  tabPanel("QC & PCA",
    sidebarLayout(
      sidebarPanel(width = 3,
        radioButtons("warna_pca", "Warnai titik berdasarkan",
                     c("Diagnosis" = "group", "Jenis kelamin" = "sex")),
        helpText("PCA dari VST blind (tanpa informasi diagnosis), 500 gen paling bervariasi.",
                 "Pita pada PC2 hampir sejajar dengan jenis kelamin, sehingga model DESeq2",
                 "utama memasukkan jenis kelamin dan usia sebagai kovariat.")),
      mainPanel(width = 9, plotOutput("pca", height = 520),
                h4("Ringkasan model DESeq2"), tableOutput("ringkas_model")))),

  tabPanel("Ekspresi Diferensial",
    sidebarLayout(
      sidebarPanel(width = 3,
        sliderInput("lfc", "Ambang |log2 Fold Change|", 0, 3, 1, step = 0.1),
        selectInput("padj", "Ambang padj (FDR)", c(0.1, 0.05, 0.01, 0.001), selected = 0.05),
        sliderInput("topn", "Jumlah gen teratas di heatmap", 10, 100, 50, step = 5),
        textInput("cari", "Sorot gen (pisahkan dengan koma)", "C3, GFAP, CD68"),
        helpText("Ambang hanya menyaring tampilan; inferensi DESeq2 tidak dihitung ulang."),
        hr(), textOutput("ringkas")),
      mainPanel(width = 9,
        tabsetPanel(
          tabPanel("Volcano", plotOutput("volcano", height = 560)),
          tabPanel("Heatmap", plotOutput("heatmap", height = 780)),
          tabPanel("Tabel Gen", br(), DTOutput("tabel"),
                   downloadButton("unduh", "Unduh CSV")))))),

  tabPanel("Jaringan PPI", uiOutput("ui_ppi")),
  tabPanel("Random Forest", uiOutput("ui_rf")),
  tabPanel("Prioritas Kandidat", uiOutput("ui_prior")),

  tabPanel("Keterbatasan & Referensi",
    fluidRow(column(8, offset = 2,
      h4("Keterbatasan"),
      tags$ul(
        tags$li("Data per donor tidak memuat RIN, PMI, batch, atau pusat pengambilan; confounding residual mungkin ada."),
        tags$li("Model utama (D1) memakai 288 donor dengan usia dan jenis kelamin lengkap; satu donor AD tanpa data tersebut dikeluarkan dari model ini."),
        tags$li("49 sampel ber-flag QC tetap dipertahankan; analisis sensitivitas tanpa sampel ber-flag disajikan sebagai pembanding."),
        tags$li("Jaringan otak bulk mencampur banyak tipe sel; perubahan ekspresi bisa mencerminkan perubahan komposisi sel."),
        tags$li("Tidak ada klaim kausalitas, diagnosis klinis, atau target obat tervalidasi.")),
      h4("Referensi"),
      tags$ul(
        tags$li(d$meta$citation),
        tags$li("Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biology 15:550."),
        tags$li("Szklarczyk D, et al. (2023). The STRING database in 2023. Nucleic Acids Research 51:D638-D646."),
        tags$li("Breiman L (2001). Random Forests. Machine Learning 45:5-32.")))))
)

server <- function(input, output, session) {
  # ---------- QC & PCA ----------
  output$pca <- renderPlot({
    lab <- c(group = "Diagnosis", sex = "Jenis kelamin")[input$warna_pca]
    if (isTRUE(d$agregat)) {
      a <- d$pca_agregat[[input$warna_pca]]
      return(ggplot(a$ellipse, aes(PC1, PC2, colour = level)) + geom_path(linewidth = 1) +
        geom_point(data = a$centroid, size = 5, shape = 18) +
        geom_text(data = a$centroid, aes(label = paste0("n = ", n)), vjust = -1.2, show.legend = FALSE) +
        labs(x = paste0("PC1 (", d$pca_var[1], "%)"), y = paste0("PC2 (", d$pca_var[2], "%)"), colour = lab,
             caption = "Mode agregat: centroid kelompok dan elips 95%; titik per donor tidak ditampilkan.") +
        theme_bw(base_size = 14))
    }
    ggplot(d$pca, aes(PC1, PC2, colour = .data[[input$warna_pca]])) +
      geom_point(size = 2.3, alpha = 0.8) +
      labs(x = paste0("PC1 (", d$pca_var[1], "%)"), y = paste0("PC2 (", d$pca_var[2], "%)"),
           colour = lab) + theme_bw(base_size = 14)
  })
  output$ringkas_model <- renderTable(d$model_summary[, c("model","donors","fdr_significant",
                                                          "priority","up","down")])

  # ---------- Ekspresi diferensial ----------
  hasil <- reactive({
    r <- d$res; p <- as.numeric(input$padj)
    r$status <- ifelse(r$padj < p & r$log2FoldChange >  input$lfc, "Naik",
                ifelse(r$padj < p & r$log2FoldChange < -input$lfc, "Turun", "Tidak signifikan"))
    r
  })
  sig <- reactive(subset(hasil(), status != "Tidak signifikan"))
  disorot <- reactive(trimws(toupper(strsplit(input$cari, ",")[[1]])))

  output$ringkas <- renderText({
    s <- table(factor(hasil()$status, c("Naik", "Turun")))
    sprintf("Gen lolos ambang: %d naik, %d turun pada Alzheimer", s[["Naik"]], s[["Turun"]])
  })

  output$volcano <- renderPlot({
    r <- hasil(); lab <- subset(r, toupper(gene) %in% disorot())
    ggplot(r, aes(log2FoldChange, -log10(padj), colour = status)) +
      geom_point(alpha = 0.5, size = 1.2) +
      scale_colour_manual(values = c(Naik = "#d7301f", Turun = "#2b8cbe",
                                     "Tidak signifikan" = "grey75")) +
      geom_vline(xintercept = c(-input$lfc, input$lfc), linetype = 2) +
      geom_hline(yintercept = -log10(as.numeric(input$padj)), linetype = 2) +
      geom_point(data = lab, colour = "black", shape = 21, size = 3) +
      geom_text(data = lab, aes(label = gene), colour = "black", vjust = -1, size = 4) +
      labs(x = "log2 Fold Change (Alzheimer vs Kontrol)", y = "-log10(padj)", colour = NULL) +
      theme_bw(base_size = 14)
  })

  output$heatmap <- renderPlot({
    s <- sig()
    validate(need(nrow(s) >= 2, "Terlalu sedikit gen lolos ambang. Longgarkan ambang."))
    top <- intersect(head(s$gene, input$topn), rownames(d$vst))
    validate(need(length(top) >= 2, "Gen yang lolos tidak ada di matriks heatmap."))
    if (isTRUE(d$agregat)) {
      ann <- data.frame(Diagnosis = d$vst_groups$group, "Jenis kelamin" = d$vst_groups$sex,
                        row.names = d$vst_groups$kolom, check.names = FALSE)
      m <- d$vst[top, , drop = FALSE]
      colnames(m) <- d$vst_groups$kolom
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
  })

  tabel_data <- reactive({
    s <- sig()[, c("gene","entrez_id","baseMean","log2FoldChange","padj","status")]
    s$penanda_neuroinflamasi <- ifelse(s$gene %in% penanda, "Ya", "")
    s$baseMean <- round(s$baseMean, 1); s$log2FoldChange <- round(s$log2FoldChange, 3)
    s
  })
  output$tabel <- renderDT(datatable(tabel_data(), rownames = FALSE, filter = "top",
                                     options = list(pageLength = 15)) |> formatSignif("padj", 3))
  output$unduh <- downloadHandler(
    filename = function() "gen_lolos_ambang_alzheimer.csv",
    content = function(f) write.csv(tabel_data(), f, row.names = FALSE))

  # ---------- PPI ----------
  output$ui_ppi <- renderUI({
    if (is.null(d$centrality)) return(belum("M06 (PPI dan sentralitas)"))
    sidebarLayout(
      sidebarPanel(width = 3,
        selectInput("metrik", "Urutkan berdasarkan",
                    intersect(c("eigenvector","degree","betweenness"), names(d$centrality))),
        sliderInput("tophub", "Tampilkan N gen teratas", 10, 100, 30, step = 5),
        helpText("Eigenvector tinggi = terhubung ke gen yang juga sentral; degree tinggi = hub;",
                 "betweenness tinggi = bottleneck. Merah naik, biru turun pada Alzheimer.")),
      mainPanel(width = 9, visNetworkOutput("jaringan", height = 550), DTOutput("tabel_hub")))
  })
  hub <- reactive({
    req(d$centrality, input$metrik)
    ct <- d$centrality; head(ct[order(-ct[[input$metrik]]), ], input$tophub)
  })
  output$jaringan <- renderVisNetwork({
    h <- hub(); req(d$ppi_edges)
    e <- subset(d$ppi_edges, from %in% h$gene & to %in% h$gene)[, c("from", "to")]
    lfc <- setNames(d$res$log2FoldChange, d$res$gene)[h$gene]
    nodes <- data.frame(id = h$gene, label = h$gene, value = h[[input$metrik]],
                        color = ifelse(!is.na(lfc) & lfc < 0, "#2b8cbe", "#d7301f"),
                        title = sprintf("%s<br>%s: %.4g<br>log2FC: %.2f",
                                        h$gene, input$metrik, h[[input$metrik]], lfc))
    visNetwork(nodes, e) |> visOptions(highlightNearest = TRUE) |>
      visPhysics(stabilization = FALSE)
  })
  output$tabel_hub <- renderDT(datatable(hub(), rownames = FALSE))

  # ---------- Random Forest ----------
  output$ui_rf <- renderUI({
    if (is.null(d$rf)) return(belum("M07 (Random Forest)"))
    fluidRow(
      column(5, h4("Kurva ROC (data uji, split beku seed 2026)"),
             plotOutput("roc", height = 380), tableOutput("rf_metrik")),
      column(7, h4("Feature importance teratas"), plotOutput("imp", height = 520)))
  })
  output$roc <- renderPlot({
    req(d$rf$roc)
    ggplot(d$rf$roc, aes(fpr, tpr)) + geom_path(linewidth = 1, colour = "#d7301f") +
      geom_abline(linetype = 2) + coord_equal() +
      labs(x = "1 - Spesifisitas", y = "Sensitivitas") + theme_bw(base_size = 13)
  })
  output$rf_metrik <- renderTable(d$rf$metrics)
  output$imp <- renderPlot({
    req(d$rf$importance)
    im <- head(d$rf$importance[order(-d$rf$importance$importance), ], 25)
    ggplot(im, aes(reorder(gene, importance), importance)) + geom_col(fill = "#6a51a3") +
      coord_flip() + labs(x = NULL, y = "Importance") + theme_bw(base_size = 13)
  })

  # ---------- Prioritas ----------
  output$ui_prior <- renderUI({
    if (is.null(d$prioritas)) return(belum("M08 (integrasi prioritas)"))
    tagList(
      fluidRow(column(10, offset = 1, h4("Eigenvector centrality vs feature importance"),
                      plotOutput("integrasi", height = 450))),
      fluidRow(column(10, offset = 1, h4("Peringkat kandidat"), DTOutput("tabel_prior"))))
  })
  output$integrasi <- renderPlot({
    p <- d$prioritas; req(all(c("skor_eigen", "skor_rf") %in% names(p)))
    top <- head(p[order(-p$skor_prioritas), ], 10)
    ggplot(p, aes(skor_eigen, skor_rf)) + geom_point(size = 2.5, alpha = 0.7, colour = "#6a51a3") +
      geom_text(data = top, aes(label = gene), vjust = -0.8, size = 3.8) +
      labs(x = "Eigenvector centrality (skala 0-1)", y = "Feature importance RF (skala 0-1)") +
      theme_bw(base_size = 14)
  })
  output$tabel_prior <- renderDT({
    p <- d$prioritas
    p$penanda_neuroinflamasi <- ifelse(p$gene %in% penanda, "Ya", "")
    datatable(p, rownames = FALSE, options = list(pageLength = 10))
  })
}

shinyApp(ui, server)
