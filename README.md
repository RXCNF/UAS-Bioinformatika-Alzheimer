# NeuroTranscript Explorer — UAS Bioinformatika Kelompok 2

Pemrofilan Neuroinflamasi pada Penyakit Alzheimer (SDG 3). Ekspresi diferensial DESeq2
jaringan fusiform gyrus donor Alzheimer vs kontrol (GSE125583), visualisasi PCA / Volcano /
Clustered Heatmap, jaringan PPI dengan eigenvector centrality, Random Forest, dan integrasi
keduanya untuk memprioritaskan kandidat gen.

**Aplikasi daring:** https://raihanfasya.shinyapps.io/neurotranscript-explorer/  
**Repositori:** https://github.com/RXCNF/UAS-Bioinformatika-Alzheimer
**Tim:** Muhammad Rif'at Syarief (ketua, bioinformatika), Muhammad Raihan Fasya (ML/graf),
Nuhaa Salsabila Shidqiyyah (Shiny/dokumentasi) — kelas 2023F.

## Dataset
- NCBI GEO **GSE125583**, 289 donor (219 AD, 70 kontrol). Model utama D1: `~ age + sex + diagnosis`, n = 288.
- Srinivasan K, et al. (2020). Cell Reports 31(13):107843. doi:10.1016/j.celrep.2020.107843

## Alur
| Langkah | Berkas | Keluaran |
|---|---|---|
| Akuisisi & QC (M01–M02) | `analysis/01_preprocessing.R` (ekspor dari `analysis/01_Preprocessing_QC.ipynb`) | `08_RESULTS/M02/...` |
| DESeq2 (M03) | `analysis/01_analysis_pipeline.R` (ekspor dari `analysis/02_DESeq2.ipynb`) | `08_RESULTS/M03/rNN/` |
| Gambar laporan (M04) | `analysis/02b_M04_figures.R` (dijalankan dari folder proyek) | `08_RESULTS/M04/r01/` |
| PPI, RF, prioritas (M06–M08) | `analysis/03_M06_PPI.R`, `04_M07_RF.R`, `05_M08_integration.R` (dijalankan dari folder proyek) | `08_RESULTS/M06..M08/rNN/` |
| Bundle app | `02_build_app_bundle.R` | `data/app_bundle.rds` |
| Aplikasi | `app.R` | shinyapps.io |

### Kontrak berkas untuk modul ekstensi (dibaca otomatis oleh `02_build_app_bundle.R`)
| Modul | Berkas | Kolom |
|---|---|---|
| M06 | `PPI_EDGES.csv` | `from`, `to` (simbol gen atau Entrez) |
| M06 | `CENTRALITY.csv` | `gene`, `degree`, `betweenness`, `eigenvector` |
| M07 | `RF_METRICS.csv` | `metric`, `value` |
| M07 | `RF_ROC.csv` | `fpr`, `tpr` (data uji) |
| M07 | `RF_IMPORTANCE.csv` | `gene`, `importance` |
| M08 | `PRIORITY.csv` | `gene`, `skor_eigen`, `skor_rf`, `skor_prioritas`, ... |

## Menjalankan
```r
install.packages(c("shiny","ggplot2","pheatmap","DT","visNetwork","rsconnect","BiocManager"))
BiocManager::install("org.Hs.eg.db")
Sys.setenv(BIOINF_PROJECT = "path/ke/UAS_BIOINFORMATIKA_K02_ALZHEIMER")
source("02_build_app_bundle.R")   # data/app_bundle.rds
shiny::runApp()
```

## Publikasi
```r
rsconnect::setAccountInfo(name = "<akun>", token = "<token>", secret = "<secret>")  # jangan di-commit
rsconnect::deployApp(appFiles = c("app.R", "data/app_bundle.rds"), appName = "neurotranscript-explorer")
```

## Catatan data
`app_bundle.rds` berisi hasil agregat DESeq2 dan matriks VST 2000 gen x 289 donor untuk heatmap.
Tim menyetujui matriks ini dipublikasikan (data publik NCBI GEO, dengan sitasi dan tautan sumber).
