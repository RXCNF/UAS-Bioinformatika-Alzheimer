# 01_analysis_pipeline.R
# Diekspor otomatis dari notebook 02_DESeq2.ipynb (07_ANALYSIS) pada 2026-12-06.
# Isi: M03: DESeq2 D1 (~ age + sex + diagnosis), D0, sensitivitas, ekspor hasil.
# Cell R (%%R) disalin apa adanya; cell Python khusus Colab/Google Drive diganti variabel BIOINF_PROJECT.
# Markdown notebook disalin sebagai komentar. Jangan jalankan ulang untuk menimpa hasil: skrip menulis revisi baru.
#
# Cara pakai (dari mana saja):
#   Sys.setenv(BIOINF_PROJECT = "path/ke/folder/proyek")   # folder yang berisi 08_RESULTS, 12_QA, 03_DATASET
#   source("analysis/01_analysis_pipeline.R")

# # 02 - Praktikum Inferensi Ekspresi Gen Diferensial dengan DESeq2
# **NeuroTranscript Explorer | K02 Alzheimer | M03 | Edisi pembelajaran v2**
#
# ### Pertanyaan biologis dan statistika
# Apakah ekspresi gen pada jaringan fusiform gyrus donor Alzheimer (AD) berbeda dari kontrol neurologis normal (CON), setelah mempertimbangkan usia dan sex yang tersedia? Kita mencari **asosiasi pada tingkat gen** dalam bulk RNA-seq postmortem. Kita tidak menguji efek obat, tidak menentukan sebab penyakit, dan tidak melakukan diagnosis klinis. Sinyal bulk dapat dipengaruhi perubahan keadaan maupun komposisi sel. Kandidat terkait neuroinflamasi baru dinilai melalui anotasi biologis dan bukti lain pada tahap lanjutan.
#
# **Status saat penyusunan:** M00-M02 sudah PASS; notebook M03 belum dijalankan. Angka terkait ukuran matriks dan QC merujuk audit sebelumnya. Seluruh contoh numerik yang diberi label ilustrasi bukan hasil penelitian. Tidak ada hasil DEG aktual yang boleh ditulis sebelum cell model dijalankan dan hasilnya diperiksa.
#
# ### Alur metode
#
# ```text
# counts.rds (integer) + metadata
#   -> validasi ID dan kategori, complete cases D1
#   -> matriks desain + prefilter gen
#   -> DESeq2: size factor -> dispersion -> NB GLM -> Wald
#   -> results: log2FC, SE, p-value, BH adjusted p-value
#   -> diagnostik dan pembanding D0
#   -> sensitivitas terpisah bila feasible
#   -> tabel/rds/plot untuk M04 dan PPI
# ```
#
# DESeq2 menguji banyak gen secara terpisah menggunakan kerangka model yang sama. Mempelajari dispersi antar gen menstabilkan estimasi; inferensi tetap per gen. RF berada pada jalur berbeda dan **tidak menggunakan hasil seleksi DEG dari seluruh kohort**.
#
# ### Target pembelajaran
# Setelah praktikum, Anda dapat menjelaskan Binomial Negatif (NB), generalised linear model (GLM), size factor median-ratio, dispersi, matriks desain, kontras, Wald test, Benjamini-Hochberg FDR, diagnostik, model pembanding, dan batas interpretasi. Anda juga mampu membaca sintaks R langsung dan menjelaskan hasil nyata kepada dosen.
#
# **Cara belajar:** jalankan satu bagian, lihat output dan warning, tulis interpretasi sendiri, lalu lanjut. Notebook tidak membuat status PASS otomatis, tidak melatih Random Forest/PPI, tidak mengubah split, dan menyimpan hasil hanya pada revisi baru. Sumber utama: protokol v1.1 bagian 4-5, [Love, Huber & Anders (2014)](https://doi.org/10.1186/s13059-014-0550-8), [DESeq2 vignette](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html).

# ## 0A. Menyiapkan ruang kerja di Google Colab
#
# Google Colab menyediakan komputer virtual yang menjalankan program kita; tablet hanya menjadi antarmuka. Google Drive adalah penyimpanan persisten, sedangkan memori sesi Colab dapat hilang ketika runtime di-reset. Di sini Python **hanya** membantu menghubungkan Drive dan menyiapkan R, bukan melakukan analisis biologis.
#
# | Sintaks | Fungsi |
# |---|---|
# | `drive.mount()` | Menghubungkan Drive ke `/content/drive` setelah pemberian izin. |
# | `Path(...)` | Membentuk alamat folder tanpa harus menyatukan string secara manual. |
# | `assert PROJECT.is_dir()` | Menghentikan proses jika workspace tidak ditemukan. |
# | `os.environ[...]` | Meneruskan path proyek dari Python ke R melalui environment variable. |
#
# **Sebelum menjalankan:** pilih runtime CPU biasa. Jika muncul `Drive already mounted`, itu bukan galat. Jika folder tidak ditemukan, cek akun Drive dan nama folder; jangan membuat folder kosong sebagai pengganti data asli. Jalankan cell ini sekali per runtime.

# [Cell setup Colab/Drive diganti]
if (!nzchar(Sys.getenv("BIOINF_PROJECT"))) Sys.setenv(BIOINF_PROJECT = ".")
message("Proyek: ", normalizePath(Sys.getenv("BIOINF_PROJECT")))

# ## 0B. Mengaktifkan R di notebook
#
# Notebook ini memakai kernel Python dengan jembatan `rpy2`. Baris `%%R` pada awal code cell memberi tahu IPython bahwa isi cell berikutnya merupakan sintaks R. Objek R seperti `counts` dan `dds_d1` tetap tersedia pada cell `%%R` berikutnya selama runtime yang sama masih hidup. Ini berbeda dari memanggil `Rscript` berulang kali dalam proses terpisah.
#
# `shutil.which()` memeriksa executable R, `R RHOME` menemukan lokasi instalasi R, dan `load_ext` mengaktifkan R magic. Instalasi package hanya diperlukan bila belum tersedia. Tidak perlu GPU untuk notebook ini.
#
# **Output yang diharapkan:** pesan `R magic siap`. Bila instalasi atau import gagal, hentikan dulu dan kirimkan pesan error; jangan menjalankan cell R sebelum setup sukses. Setup teknis bukan hasil analisis ilmiah.
#
# > Tips tablet: jalankan cell dengan tombol play. Jangan menyalin ulang kode yang sudah tersedia. Jika runtime restart, ulangi setup lalu cell yang diperlukan sesuai urutannya. `%%R` harus berada pada baris pertama cell R.

# [Cell setup runtime Python/rpy2 dilewati: tidak diperlukan saat dijalankan langsung di R]

# ## 1. Mengenal DESeq2 dan lingkungan Bioconductor
#
# DESeq2 adalah package Bioconductor untuk inferensi ekspresi diferensial pada data cacah sequencing. Package ini menyediakan struktur data `DESeqDataSet`, estimasi normalisasi, model NB per gen dan prosedur uji. Berbeda dengan script yang hanya memanggil program eksternal, cell berikutnya memuat fungsi R secara langsung agar objek dapat diperiksa selama praktikum.
#
# `requireNamespace()` memeriksa apakah package dapat diakses tanpa memasukkannya ke search path; `BiocManager::install()` memasang paket sesuai lingkungan Bioconductor/R yang tersedia. Operator `::` mengakses fungsi dari namespace tertentu. `library(DESeq2)` memuat package; `packageVersion()` menunjukkan versi yang benar-benar terpasang.
#
# **Cara membaca output:** pastikan instalasi dan `library` berhasil, lalu catat versi yang muncul. Pesan package masking tidak otomatis error; pesan instalasi gagal atau package tidak tersedia harus ditangani sebelum meneruskan. Versi yang pernah digunakan M02 adalah R 4.6.2 dan DESeq2 1.54.0; runtime baru bisa berbeda, sehingga jangan menulis versi itu sebagai versi M03 sebelum memeriksanya.

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}
if (!requireNamespace("DESeq2", quietly = TRUE)) {
  BiocManager::install("DESeq2", ask = FALSE, update = FALSE)
}
library(DESeq2)
print(packageVersion("DESeq2"))

# ## 2. Memastikan data dan metadata cocok
#
# ### 2.1 Data model dan integritas
# Input analitik adalah matriks $K$ berukuran 30.727 gen x 289 donor. Setiap elemen adalah count integer. Metadata harus memiliki identitas pengukuran (GSM) yang cocok dengan kolom dan donor ID unik. Kesalahan urutan dapat membuat model menguji kelompok yang salah tanpa menghasilkan error statistika yang jelas.
#
# SHA-256 merupakan fingerprint konten file, bukan bukti kebenaran biologis. Di sini kita membandingkan 4 hash input yang sudah dibekukan M02 (counts, metadata, split, flag). `system2("sha256sum", ...)` memanggil utilitas Linux, `vapply()` membentuk satu karakter hash per file, dan `identical()` menguji kesamaan. Ini pemeriksaan ringkas, bukan mengulang semua audit.
#
# ### 2.2 Cara membaca kode data
# `readRDS()` mengambil matriks integer. `read.csv()` membaca metadata, `match()` menyelaraskan posisi GSM, dan `rownames(metadata)` ditetapkan sama dengan `colnames(counts)`. `$` mengambil kolom bernama; `factor(..., levels=c("CON","AD"))` menetapkan urutan kategori, sehingga CON adalah referensi dalam treatment contrast biasa R. `stopifnot()` menghentikan notebook bila identitas, dimensi atau tipe nilai tidak sesuai.
#
# **Output yang diharapkan berdasarkan M02:** gate M00/M01/M02 PASS, hash input PASS, dimensi 30727 x 289, CON 70 dan AD 219. Bila berbeda, cek versi file dan path; jangan mematikan validasi atau mengimputasi data. Imbalance kelas tidak membuat inferensi DESeq2 wajib memakai downsampling; dampaknya terhadap ukuran sampel dan ketidakpastian perlu dipahami, terutama untuk RF.

project <- Sys.getenv("BIOINF_PROJECT", unset = ".")
r01 <- file.path(project, "08_RESULTS", "M02", "r01")
qc_dir <- file.path(project, "08_RESULTS", "M02", "r02_R_QC")
closure <- file.path(project, "08_RESULTS", "M02", "r02_CLOSURE")
stopifnot(dir.exists(project), dir.exists(r01), dir.exists(qc_dir))
status <- read.csv(file.path(project, "12_QA", "STATUS.csv"), stringsAsFactors = FALSE)
stopifnot(all(status$status[match(c("M00", "M01", "M02"), status$module)] == "PASS"))
print(status[status$module %in% c("M00", "M01", "M02"), c("module", "status")])

expected <- c("bfacbbe6a0ddc9825d12bb717dc360d74063b911b85e95b6142286910875b45e",
              "1461e708c961cad0fa0889a9675ec9972ea0aeade2f9d291f0e5a9fe1829589a",
              "fc4b572066fe36d35e7249b91f85f75f67e7c7d0d6f2a9d765f9c5184e1941f6",
              "42ce70ae60c4c22e70d87c480eefeaa0888fb23e8d4881069eec822113bcae6a")
files <- c(file.path(qc_dir, "counts.rds"), file.path(r01, "metadata_clean.csv"),
           file.path(r01, "split_manifest.csv"), file.path(closure, "FINAL_QC_FLAG_REVIEW.csv"))
stopifnot(all(file.exists(files)))
actual <- vapply(files, function(f) strsplit(system2("sha256sum", shQuote(f), stdout = TRUE)[1], " ")[[1]][1], character(1))
stopifnot(identical(unname(actual), expected))
cat("Frozen inputs: PASS\n")

counts <- readRDS(file.path(qc_dir, "counts.rds"))
metadata <- read.csv(file.path(r01, "metadata_clean.csv"),
                     colClasses = "character", na.strings = c("NA", ""))
stopifnot(!anyDuplicated(metadata$sample_id), !anyDuplicated(metadata$donor_id))
metadata <- metadata[match(colnames(counts), metadata$sample_id), , drop = FALSE]
rownames(metadata) <- metadata$sample_id
metadata$age <- as.numeric(metadata$age)
metadata$sex <- factor(metadata$sex, levels = c("F", "M"))
metadata$diagnosis <- factor(metadata$diagnosis, levels = c("CON", "AD"))
stopifnot(is.matrix(counts), is.integer(counts), all(is.finite(counts)),
          all(counts >= 0), !anyDuplicated(rownames(counts)),
          identical(colnames(counts), rownames(metadata)),
          identical(dim(counts), c(30727L, 289L)), !anyNA(metadata$diagnosis))
print(dim(counts))
print(table(metadata$diagnosis))

# ## 3. Desain statistik D0 dan D1: apa yang sebenarnya dibandingkan?
#
# ### 3.1 Estimand dan kovariat
# Estimand adalah besaran yang ingin kita estimasi. Untuk gen $i$, model utama mengestimasi log2 rasio ekspresi yang diharapkan antara AD dan CON setelah penyesuaian usia dan sex. Ini asosiasi kondisional dalam kohort, bukan efek kausal.
#
# D0: $\log_2 q_{ij}=\beta_{i0}+\beta_{i,AD}I(AD_j)$.
#
# D1:
#
# $$\log_2 q_{ij}=\beta_{i0}+\beta_{i,age}\,age_j+\beta_{i,sex}\,I(M_j)+\beta_{i,AD}\,I(AD_j).$$
#
# Dengan referensi CON/F, nilai indikator bernilai 1 untuk AD/M dan 0 untuk CON/F. Koefisien usia adalah perubahan log2 ekspresi per satu tahun dengan prediktor lain tetap; asumsi model adalah hubungan linear usia pada skala log dan tidak ada interaksi dalam desain ini. Intercept secara matematis merujuk usia 0 pada kategori referensi, tetapi tidak ditafsirkan sebagai ekspresi bayi karena tidak relevan dengan populasi. Koefisien AD adalah log2 fold change dengan usia dan sex sama menurut model.
#
# **Ilustrasi:** jika $\beta_{AD}=1$ maka rasio ekspektasi ekspresi ternormalisasi adalah $2^1=2$ pada usia dan sex sama. Jika $\beta_{age}=0.02$, kenaikan usia 10 tahun berkaitan dengan faktor $2^{0.2}\approx1.15$, dengan variabel lain tetap. Angka ini hanya contoh hitungan.
#
# ### 3.2 Mengapa tiga fit, bukan memilih hasil paling signifikan?
#
# | Model | Data | Tujuan |
# |---|---|---|
# | D1 primary | 288 complete cases; 218 AD, 70 CON | Asosiasi dengan penyesuaian age/sex. |
# | D0 full | 289; 219 AD, 70 CON | Asosiasi kasar semua donor yang eligible. |
# | D0 matched | 288 yang sama dengan D1 | Memisahkan perubahan karena penyesuaian dari perubahan karena kohort. |
#
# Satu donor AD memiliki usia dan sex hilang; tidak diimputasi. RIN, PMI, batch dan center tidak tersedia per donor; residual confounding masih mungkin. Braak berhubungan dengan patologi, bukan kovariat yang otomatis harus disesuaikan. Pola PCA QC yang terkait sex memberi alasan tambahan untuk D1, tetapi bukan bukti kausal atau alasan mengubah label.
#
# ### 3.3 Kelayakan estimasi
# `complete.cases()` memilih donor yang memiliki variabel D1 lengkap. `counts[, rownames(meta_d1), drop=FALSE]` memilih kolom berdasarkan ID. `model.matrix()` menghasilkan matriks $X$; QR decomposition pada `qr(X)$rank` mengecek ketergantungan linear sempurna. Jika dua indikator selalu identik, koefisien tidak dapat dipisahkan. Full rank adalah syarat identifiability pada desain terukur, bukan jaminan tidak ada confounding.
#
# **Output yang diharapkan:** D1 n=288, rank 4/4; D0 rank 2/2. Protokol juga mengharuskan kehilangan total dan tiap kelas <=20% serta minimal 10 donor tiap kelas untuk D1. Audit sebelumnya telah memeriksa per kelas; cell ini memeriksa kondisi inti ulang.

cc <- complete.cases(metadata[, c("age", "sex", "diagnosis")])
meta_d1 <- droplevels(metadata[cc, , drop = FALSE])
counts_d1 <- counts[, rownames(meta_d1), drop = FALSE]
X1 <- model.matrix(~ age + sex + diagnosis, meta_d1)
X0 <- model.matrix(~ diagnosis, metadata)
stopifnot(nrow(meta_d1) == 288, qr(X1)$rank == ncol(X1), qr(X0)$rank == ncol(X0),
          all(table(meta_d1$diagnosis) >= 10), 1 - nrow(meta_d1) / nrow(metadata) <= .20)
print(table(meta_d1$diagnosis))
print(c(D1_rank = qr(X1)$rank, D1_columns = ncol(X1), D0_rank = qr(X0)$rank))

# ### Checkpoint desain
# Mengapa D0 matched menjadi pembanding yang lebih langsung bagi D1 daripada D0 full? Apa yang terjadi jika diagnosis dan batch sama persis? Apakah full rank berarti semua bias telah dihilangkan?
#
# ## 4. Prefilter: menyaring gen yang minim informasi sebelum fit
#
# Kita tidak harus menguji semua gen yang terdaftar; gen yang hampir selalu nol atau sangat jarang terdeteksi sering membawa informasi terbatas untuk estimasi efek. Aturan prefilter telah ditentukan sebelum hasil diketahui:
#
# $$\mathrm{keep}_i=\mathbf{1}\left(\sum_{j=1}^{n}\mathbf{1}(K_{ij}\ge10)\ge\max(3,\lceil0.10n\rceil)\right).$$
#
# Untuk n=289, 10% adalah 28,9 sehingga minimum 29 donor; untuk n=288 juga minimum 29. Tidak menggunakan label AD/CON untuk memilih gen atau p-value untuk mengubah filter.
#
# **Ilustrasi kecil:** sebuah gen dengan count >=10 pada 30 dari 288 donor lolos; pada 28 donor tidak lolos, walaupun mungkin count pada sebagian donor tinggi. Filter ini adalah keputusan pragmatis untuk inferensi, bukan pernyataan bahwa gen yang terbuang tidak relevan biologis. Filter berbeda dari independent filtering DESeq2 setelah fit, dan berbeda dari seleksi fitur RF per fold.
#
# `counts_d1 >= 10` menghasilkan logical per sel; `rowSums()` menghitung jumlah TRUE per gen. `ceiling()` membulatkan ke atas. `sum(keep_d1)` menghitung jumlah gen dipertahankan. Saat dipakai sebagai indeks, `counts_d1[keep_d1, , drop=FALSE]` mempertahankan baris yang lolos.
#
# **Output audit sebelumnya:** 19.987 gen lolos pada D0 full dan D1. Konfirmasi nilai aktual; angka ini adalah jumlah sebelum fit, bukan jumlah gen signifikan atau kandidat neuroinflamasi.

min_n_d1 <- max(3, ceiling(0.10 * ncol(counts_d1)))
min_n_d0 <- max(3, ceiling(0.10 * ncol(counts)))
keep_d1 <- rowSums(counts_d1 >= 10) >= min_n_d1
keep_d0 <- rowSums(counts >= 10) >= min_n_d0
print(data.frame(cohort = c("D1/matched D0", "D0 full"),
                 n = c(ncol(counts_d1), ncol(counts)),
                 min_donors = c(min_n_d1, min_n_d0),
                 genes_kept = c(sum(keep_d1), sum(keep_d0))))

# ## 5. Model utama D1: dari distribusi cacah ke koefisien gen
#
# ### 5.1 Mengapa Binomial Negatif?
# Counts RNA-seq adalah bilangan diskret nonnegatif. Poisson memiliki mean dan varians sama, tetapi variasi antar donor sering lebih besar dari mean (*overdispersion*). DESeq2 menggunakan NB dengan dispersi per gen $\alpha_i$:
#
# $$K_{ij}\sim\mathrm{NB}(\mu_{ij},\alpha_i),\quad E[K_{ij}]=\mu_{ij},\quad \mathrm{Var}(K_{ij})=\mu_{ij}+\alpha_i\mu_{ij}^2.$$
#
# **Contoh ilustratif:** bila $\mu=100$ dan $\alpha=0.1$, varians NB=100+0,1(10000)=1100, jauh di atas varians Poisson 100. Ini menjelaskan mengapa ketidakpastian tidak bisa dinilai hanya dari rata-rata count. Saat dispersi mendekati nol, NB mendekati Poisson. Uji t langsung pada raw counts bukan model yang dipilih di sini karena karakter distribusi dan kedalaman library memerlukan penanganan.
#
# ### 5.2 Normalisasi median-ratio
# Model memisahkan faktor ukuran sampel dan tingkat ekspresi:
#
# $$\mu_{ij}=s_jq_{ij},\qquad \log_2 q_{ij}=X_j\beta_i.$$
#
# $s_j$ adalah size factor donor. Secara konsep, median-ratio membangun referensi geometrik per gen dan menggunakan median rasio count sampel terhadap referensi pada gen yang memenuhi syarat. Gen dengan geometric mean nol tidak dipakai dalam estimator rasio standar.
#
# $$g_i=\left(\prod_j K_{ij}\right)^{1/n},\qquad s_j=\mathrm{median}_{i:g_i>0}(K_{ij}/g_i).$$
#
# **Contoh ilustratif:** dua gen punya counts (100, 200) pada donor A dan (200, 400) pada B. Referensi geometrik masing-masing sekitar 141,42 dan 282,84; rasio A sekitar 0,707 untuk kedua gen, rasio B 1,414. Setelah membagi dengan size factor, nilai relatif tiap gen sama antardonor. Ini berbeda dari TPM/nRPKM dan tidak berarti kita membagi counts untuk mengganti input model; DESeq2 menggunakan faktor sebagai offset dalam fit. Estimator standar mengandalkan pola perubahan yang tidak terlalu sistematis ke satu arah untuk sebagian besar gen.
#
# ### 5.3 Dispersi, GLM dan Wald
# `DESeq()` menggabungkan estimasi size factor, estimasi dispersi, dan fit NB GLM dengan uji Wald. Dispersi gen diestimasi berdasarkan data dan informasi tren mean-dispersion lintas gen; moderasi mengurangi ketidakstabilan estimasi, sambil mempertahankan penanganan outlier sesuai algoritma. Parameter dispersi berbeda dari alpha=0.05 sebagai ambang FDR.
#
# `DESeqDataSetFromMatrix()` membentuk objek yang berisi counts, `colData` (metadata) dan `design`. `DESeq(..., test="Wald", sfType="ratio", parallel=FALSE)` memilih uji, estimator size factor dan eksekusi serial. `set.seed(2026)` menjaga konsistensi proses stokastik yang memakai RNG, bukan jaminan bit-identical lintas versi library. `sizeFactors()` mengambil normalisasi hasil fit, `resultsNames()` menampilkan nama koefisien model.
#
# **Sebelum menjalankan:** pastikan desain dan filter benar. `DESeq()` dapat memerlukan waktu. Perhatikan pesan fit, perubahan metode tren dispersi atau warning konvergensi. Jika gagal karena banyak nol pada estimator ratio, jangan mengganti diam-diam; catat masalah dan evaluasi alternatif `poscounts` sesuai protokol. Jangan memakai VST atau nRPKM sebagai counts. Rujukan metodologis: [artikel DESeq2](https://doi.org/10.1186/s13059-014-0550-8).

set.seed(2026)
dds_d1 <- DESeqDataSetFromMatrix(countData = counts_d1[keep_d1, , drop = FALSE],
                                 colData = meta_d1,
                                 design = ~ age + sex + diagnosis)
dds_d1 <- DESeq(dds_d1, test = "Wald", sfType = "ratio", parallel = FALSE)
stopifnot(all(is.finite(sizeFactors(dds_d1))), all(sizeFactors(dds_d1) > 0))
print(resultsNames(dds_d1))

# ## 6. Wald test, log2 fold change, p-value, dan FDR
#
# ### 6.1 Dari koefisien ke uji hipotesis
# Untuk setiap gen, hipotesis dua sisi adalah
#
# $$H_0:\beta_{i,AD}=0\quad\text{vs}\quad H_1:\beta_{i,AD}\ne0.$$
#
# Statistik Wald membandingkan estimasi efek dengan ketidakpastiannya:
#
# $$W_i=\frac{\widehat\beta_{i,AD}}{SE(\widehat\beta_{i,AD})},\qquad p_i\approx2\{1-\Phi(|W_i|)\}.$$
#
# **Contoh ilustratif:** estimasi log2FC=1,2, SE=0,4. Wald=3 dan p dua sisi sekitar 0,0027. Rasio ekspresi $2^{1.2}\approx2.30$ pada model. Dengan SE=1,2, statistik turun ke 1 walaupun efek terestimasi sama. P-value mengukur kompatibilitas data dengan H0 menurut model, bukan probabilitas H0 benar.
#
# ### 6.2 Mengapa koreksi multiple testing?
# Jika 20.000 hipotesis null benar diuji pada 0,05 tanpa koreksi, ekspektasi false positive adalah 1.000 (bukan prediksi jumlah DEG aktual). Benjamini-Hochberg (BH) mengendalikan FDR, yaitu ekspektasi proporsi penolakan salah di antara penolakan, dengan asumsi yang sesuai. Jika $R$ penolakan dan $V$ di antaranya salah:
#
# $$\mathrm{FDR}=E\left[\frac{V}{\max(R,1)}\right].$$
#
# Untuk p-value eligible yang diurutkan $p_{(1)}\le\cdots\le p_{(m)}$, adjusted p-value BH pada urutan i dapat ditulis $\min(1,\min_{j\ge i}mp_{(j)}/j)$. Ilustrasi: p terkecil 0,001 dalam keluarga 100 uji tidak otomatis lolos FDR 0,05; hasil BH tergantung keseluruhan urutan p. `padj=0.03` bukan berarti peluang gen tersebut false positive tepat 3%.
#
# ### 6.3 Membaca tabel `results()`
# | Kolom | Interpretasi |
# |---|---|
# | `baseMean` | Rerata normalized counts antar donor dalam fit. |
# | `log2FoldChange` | Estimasi log2 rasio AD/CON, sesuai desain. |
# | `lfcSE` | Standard error estimasi log2FC. |
# | `stat` | Statistik Wald untuk kontras. |
# | `pvalue` | P-value mentah. |
# | `padj` | P-value yang disesuaikan pada keluarga uji eligible. |
#
# Kontras `c("diagnosis","AD","CON")` menentukan numerator AD dan denominator CON. LFC positif berarti ekspresi lebih tinggi pada AD; LFC negatif lebih rendah. `log2FC=1` berarti rasio 2; `-1` berarti 0,5, bukan ekspresi negatif.
#
# Dua label dibedakan: **signifikan FDR** (`padj < 0.05`) dan **prioritas DEG** (signifikan serta `abs(log2FC) >= 1`). Kriteria kedua menyaring besaran efek yang teramati; bukan pengujian formal bahwa efek minimum melampaui 1. Nilai `NA` bukan signifikan. `!is.na()` dan `is.finite()` mencegah nilai hilang/tidak valid masuk hitungan.
#
# **Cara membaca output:** perhatikan denominator `tested_rows`, `p_available`, `padj_available`, `FDR_significant`, `DEG_priority`. Jumlah aktual belum diketahui sampai run. Tidak boleh mengganti ambang jika jumlah prioritas kecil atau nol. Gunakan tabel untuk membuat interpretasi yang sesuai, bukan untuk membuktikan diagnosis/target obat.

res_d1 <- results(dds_d1, contrast = c("diagnosis", "AD", "CON"), alpha = 0.05)
summary(res_d1)
print(head(as.data.frame(res_d1)))
sig_d1 <- !is.na(res_d1$padj) & res_d1$padj < .05
priority_d1 <- sig_d1 & is.finite(res_d1$log2FoldChange) & abs(res_d1$log2FoldChange) >= 1
print(c(tested_rows = nrow(res_d1), p_available = sum(!is.na(res_d1$pvalue)),
        padj_available = sum(!is.na(res_d1$padj)), FDR_significant = sum(sig_d1),
        DEG_priority = sum(priority_d1)))

# ### Checkpoint inferensi
# Jika LFC=-2 dan padj=0,01, berapa rasio AD/CON? Jika LFC=0,4 dan padj=0,001, apakah gen memenuhi prioritas? Jika padj NA, apakah kita bisa menyimpulkan tidak ada efek? Jelaskan perbedaan signifikansi dan relevansi biologis.
#
# ## 7. Diagnostik: memastikan hasil layak ditafsirkan
#
# ### 7.1 Size factor dan dispersi
# Ringkasan `sizeFactors(dds_d1)` harus berisi angka positif dan finite. Faktor yang bervariasi tidak otomatis menandakan kesalahan; kaitkan dengan library size dan kualitas data. `plotDispEsts()` menampilkan estimasi dispersi awal, tren dan estimasi akhir (lihat legenda). Periksa pola umum dan warning; tidak semua gen harus berada tepat di kurva. Nilai dispersion yang besar dapat mencerminkan heterogenitas data atau keterbatasan fit, bukan signifikansi.
#
# ### 7.2 MA plot
# MA plot membandingkan ekspresi rata-rata (sumbu x, biasanya log) dengan log2FC (sumbu y). Gen count rendah sering memiliki LFC lebih tidak pasti. Warna signifikan mengikuti `alpha` pada plot dan bukan otomatis kriteria |LFC|>=1. Pusat sekitar nol dapat memberi gambaran awal, tetapi plot tidak membuktikan asumsi normalisasi terpenuhi. Untuk visualisasi formal M04 kita akan menggunakan volcano dan clustered heatmap selain PCA.
#
# ### 7.3 Prefilter, independent filtering dan Cook's distance
# Prefilter dilakukan sebelum model dan mengurangi jumlah baris. Independent filtering default `results()` menggunakan mean normalized counts untuk memilih bagian pengujian yang informatif dengan ambang sesuai alpha. Gen yang tersaring secara independen dapat tetap memiliki p-value mentah tetapi `padj=NA`. `filterThreshold` dan `filterNumRej` mencatat proses itu; bukan izin untuk mengatur cutoff secara manual demi banyak penolakan.
#
# Cook's distance mengukur pengaruh satu pengamatan terhadap fit koefisien gen; DESeq2 memiliki mekanisme default untuk count outlier (termasuk kemungkinan penggantian/penyaringan sesuai syarat). Ini berbeda dari flag QC donor M02. P-value NA juga dapat muncul untuk gen dengan data yang tidak memberi informasi atau masalah outlier/model. Jangan menganggap setiap NA disebabkan satu hal; periksa diagnosis per gen. `betaConv` mengindikasikan konvergensi koefisien bila field tersedia. Warning yang belum dipahami harus ditinjau sebelum QA.
#
# **Output:** catat ringkasan size factor, dispersi, ambang filtering, tabel konvergensi, dan inspeksi dua plot. Jangan mematikan Cook's distance atau filtering untuk memperbanyak DEG. Lihat [vignette resmi DESeq2](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html).

print(summary(sizeFactors(dds_d1)))
print(summary(dispersions(dds_d1)))
print(S4Vectors::metadata(res_d1)$filterThreshold)
print(S4Vectors::metadata(res_d1)$filterNumRej)
plotDispEsts(dds_d1)
plotMA(res_d1, alpha = .05)
if ("betaConv" %in% names(mcols(dds_d1))) {
  print(table(mcols(dds_d1)$betaConv, useNA = "ifany"))
}

# ## 8. Pembanding D0 full: efek tanpa penyesuaian
#
# Model D0 hanya memakai diagnosis pada 289 donor; count matrix tetap integer dan prefilter mengikuti ukuran kohort D0. `DESeqDataSetFromMatrix(..., design=~diagnosis)` membentuk desain dua kolom. `DESeq()` mengestimasi size factor, dispersi, dan koefisien ulang untuk model ini; `results()` mempertahankan kontras AD/CON dan alpha=0.05.
#
# Secara ilmiah, D0 menjawab asosiasi kasar pada seluruh kohort. Usia/sex yang berbeda antarkelompok atau berkaitan dengan ekspresi dapat memengaruhi estimasi. Perbedaan dengan D1 juga mencakup satu donor tambahan dan kemungkinan perubahan normalisasi/dispersion/independent filtering, sehingga tidak semua perbedaan DEG disebabkan confounding.
#
# **Baca output:** periksa n donor, banyaknya hasil FDR signifikan dan pola LFC. D0 bukan alternatif yang dipilih hanya ketika menghasilkan lebih banyak DEG. Jika berbeda jauh, lanjut matched comparison.

dds_d0_full <- DESeqDataSetFromMatrix(countData = counts[keep_d0, , drop = FALSE],
                                      colData = metadata, design = ~ diagnosis)
dds_d0_full <- DESeq(dds_d0_full, test = "Wald", sfType = "ratio", parallel = FALSE)
res_d0_full <- results(dds_d0_full, contrast = c("diagnosis", "AD", "CON"), alpha = .05)
summary(res_d0_full)

# ## 9. Pembanding D0 matched: isolasi perubahan spesifikasi model
#
# Kita memakai 288 donor dan gen prefilter yang sama dengan D1, tetapi formula hanya `~ diagnosis`. Dengan demikian, perbandingan D1 vs D0 matched lebih langsung menyoroti perubahan model setelah penambahan age/sex. D0 full vs D0 matched menunjukkan pengaruh perubahan kohort (dan estimasi yang diulang). Ini bukan eksperimen kausal dan tidak menjamin semua perbedaan disebabkan kovariat.
#
# **Ilustrasi:** bila suatu gen punya LFC D0 matched 1,4 dan D1 0,3, penyesuaian berkaitan dengan berkurangnya estimasi asosiasi; jangan menyatakan age/sex pasti penyebab tanpa bukti. Bila LFC mirip tetapi padj berubah, ketidakpastian, dispersi, atau keluarga uji eligible bisa berubah. Model D1 tetap utama karena dipilih sebelum hasil.
#
# **Kode:** `counts_d1[keep_d1, , drop=FALSE]` menjaga gen identik dengan D1; `meta_d1` menjaga donor yang sama. Hasil ketiga fit disimpan terpisah sehingga bisa dijelaskan dan diperiksa.

dds_d0_matched <- DESeqDataSetFromMatrix(countData = counts_d1[keep_d1, , drop = FALSE],
                                         colData = meta_d1, design = ~ diagnosis)
dds_d0_matched <- DESeq(dds_d0_matched, test = "Wald", sfType = "ratio", parallel = FALSE)
res_d0_matched <- results(dds_d0_matched, contrast = c("diagnosis", "AD", "CON"), alpha = .05)
summary(res_d0_matched)

# ## 10. Membandingkan model secara transparan
#
# `summarize_result()` hanya helper ringkas untuk menghitung ringkasan dengan aturan sama di setiap model. Fit dan uji telah dilakukan langsung pada cell R sebelumnya. `rbind()` menumpuk baris ringkasan. `intersect(rownames(...))` memilih himpunan gen yang ada di kedua hasil; analisis korelasi hanya memakai pasangan LFC finite.
#
# ### Cara membaca tabel
# - `donors` dan `genes_prefilter`: ukuran data yang masuk setiap model.
# - `p_available` dan `padj_available`: denominator yang betul untuk membahas NA dan hasil uji.
# - `fdr_significant`: jumlah gen padj <0,05, tanpa filter LFC tambahan.
# - `priority`: jumlah gen signifikan dan |LFC|>=1; `up` dan `down` harus berjumlah sama dengan priority.
#
# Spearman menghitung korelasi peringkat LFC, bukan kesamaan angka persis. Nilai mendekati 1 berarti ranking efek cenderung konsisten; nilai rendah atau negatif menunjukkan peringkat berubah. Bahkan korelasi tinggi dapat menyembunyikan perubahan pada gen tertentu atau perbedaan besaran efek. Ini deskriptif, tidak membuktikan desain benar atau adanya efek kausal.
#
# **Interpretasi aktual:** isi jumlah D1, D0 full dan matched setelah fit. Bandingkan arah dan besaran efek, bukan hanya banyaknya signifikan. Bila hasil nol, laporkan dengan jujur. Jangan mengubah model utama karena tabel terlihat kurang menarik.

summarize_result <- function(res, dds, label) {
  sig <- !is.na(res$padj) & res$padj < .05
  prioritized <- sig & is.finite(res$log2FoldChange) & abs(res$log2FoldChange) >= 1
  data.frame(model = label, donors = ncol(dds), genes_prefilter = nrow(res),
             p_available = sum(!is.na(res$pvalue)), padj_available = sum(!is.na(res$padj)),
             p_na = sum(is.na(res$pvalue)), padj_na = sum(is.na(res$padj)),
             fdr_significant = sum(sig), priority = sum(prioritized),
             up = sum(prioritized & res$log2FoldChange > 0, na.rm = TRUE),
             down = sum(prioritized & res$log2FoldChange < 0, na.rm = TRUE))
}
summary_models <- rbind(summarize_result(res_d1, dds_d1, "D1_PRIMARY"),
                        summarize_result(res_d0_full, dds_d0_full, "D0_FULL"),
                        summarize_result(res_d0_matched, dds_d0_matched, "D0_MATCHED"))
print(summary_models)
common <- intersect(rownames(res_d1), rownames(res_d0_matched))
lfc_comparison <- data.frame(entrez_id = common, D1 = res_d1[common, "log2FoldChange"],
                             D0_matched = res_d0_matched[common, "log2FoldChange"])
ok <- is.finite(lfc_comparison$D1) & is.finite(lfc_comparison$D0_matched)
cat("LFC Spearman (deskriptif), common finite genes =", sum(ok), ": ",
    if (sum(ok) > 1) cor(lfc_comparison$D1[ok], lfc_comparison$D0_matched[ok], method = "spearman") else NA, "\n")

# ## 11. Analisis sensitivitas: menguji ketahanan, bukan mencari hasil terbaik
#
# Model utama mempertahankan semua donor yang eligible untuk D1, termasuk donor terflag yang tidak memiliki bukti kerusakan teknis. Sensitivitas menanyakan apakah kesimpulan banyak berubah pada alternatif yang telah direncanakan. Dua alternatif dalam cell:
#
# | Analisis | Perubahan | Pertanyaan |
# |---|---|---|
# | D1 tanpa flag QC | Keluarkan flag gabungan dari complete cases (n=240 menurut audit kelayakan). | Seberapa sensitif estimasi terhadap profil yang perlu ditinjau? |
# | D1 count >=5 | Pertahankan n=288; turunkan ambang count per gen, jumlah donor minimum tetap. | Seberapa sensitif hasil terhadap prefilter gen? |
#
# `RUN_SENSITIVITY <- FALSE` adalah pengaturan eksekusi default, bukan perubahan metode utama. Ubah ke TRUE bila waktu/runtime memungkinkan. Filter dan fit dilakukan ulang pada setiap alternatif; status menyatakan apakah dijalankan. Laporkan alasan jika tertunda. Jangan menggunakan alternatif dengan hasil paling banyak DEG sebagai hasil utama. Flag bukan alasan eksklusi otomatis; menghapus donor bahkan dapat mengubah populasi yang diwakili, sehingga analisis ini hanya sensitivitas.
#
# Kestabilan yang perlu dibandingkan: perubahan n dan jumlah gen, LFC/arah efek pada himpunan gen yang sama, jumlah signifikan, kandidat yang hilang/muncul, dan kemungkinan perubahan ketidakpastian. Korelasi tidak berarti semua kandidat stabil. LFC shrinkage tambahan dapat membantu ranking pada konteks tertentu tetapi bukan pengganti p-value Wald; tetap opsional sesuai protokol. Tidak mengubah split RF.

# Ubah ke TRUE hanya ketika siap menjalankan sensitivitas yang terpisah.
RUN_SENSITIVITY <- FALSE
sensitivity_status <- "NOT_RUN - belum dijalankan; dokumentasikan alasan sebelum QA"
if (RUN_SENSITIVITY) {
  flags <- read.csv(file.path(closure, "FINAL_QC_FLAG_REVIEW.csv"), colClasses = "character")
  stopifnot(setequal(flags$sample_id, metadata$sample_id), !anyDuplicated(flags$sample_id),
            all(tolower(flags$any_qc_flag) %in% c("true", "false")))
  flagged_ids <- flags$sample_id[tolower(flags$any_qc_flag) == "true"]
  stopifnot(length(flagged_ids) == 49L)
  meta_sens <- droplevels(meta_d1[!meta_d1$sample_id %in% flagged_ids, , drop = FALSE])
  counts_sens <- counts[, rownames(meta_sens), drop = FALSE]
  Xs <- model.matrix(~ age + sex + diagnosis, meta_sens)
  stopifnot(ncol(counts_sens) == 240, qr(Xs)$rank == ncol(Xs))
  keep_sens <- rowSums(counts_sens >= 10) >= max(3, ceiling(.10 * ncol(counts_sens)))
  dds_sens <- DESeqDataSetFromMatrix(counts_sens[keep_sens, , drop = FALSE], meta_sens,
                                     ~ age + sex + diagnosis)
  dds_sens <- DESeq(dds_sens, test = "Wald", sfType = "ratio", parallel = FALSE)
  res_sens <- results(dds_sens, contrast = c("diagnosis", "AD", "CON"), alpha = .05)
  keep5 <- rowSums(counts_d1 >= 5) >= min_n_d1
  dds_filter5 <- DESeqDataSetFromMatrix(counts_d1[keep5, , drop = FALSE], meta_d1,
                                        ~ age + sex + diagnosis)
  dds_filter5 <- DESeq(dds_filter5, test = "Wald", sfType = "ratio", parallel = FALSE)
  res_filter5 <- results(dds_filter5, contrast = c("diagnosis", "AD", "CON"), alpha = .05)
  summary_models <- rbind(summary_models, summarize_result(res_sens, dds_sens, "SENS_NO_QC_FLAGS"),
                          summarize_result(res_filter5, dds_filter5, "SENS_COUNT5"))
  sensitivity_status <- "RUN - compare with primary, not replacement"
  print(summary_models)
}
print(sensitivity_status)

# ## 12. Menyimpan hasil untuk visualisasi dan interpretasi
#
# Bukti komputasi bukan sekadar screenshot. Kita simpan hasil yang dapat dibaca ulang agar notebook visualisasi/PPI memakai sumber yang sama. `out` memilih revisi belum ada di `08_RESULTS/M03`; file hasil yang sudah tervalidasi tidak ditimpa. Jalankan bagian ini hanya setelah meninjau warning, model dan tabel.
#
# | File | Kegunaan |
# |---|---|
# | `DESEQ2_RESULTS.csv` | Hasil utama D1 dengan Entrez ID, LFC, p/padj dan label FDR/prioritas. |
# | `D0_FULL_RESULTS.csv`, `D0_MATCHED_RESULTS.csv` | Pembanding asosiasi kasar. |
# | `MODEL_SUMMARY.csv`, `LFC_COMPARISON.csv`, `PREFILTER_AUDIT.csv` | Denominator, perbandingan model, gen masuk/keluar filter. |
# | `dds.rds`, `results_d1.rds` | Objek R model dan hasil, untuk transformasi/visualisasi berikutnya. |
# | `GENE_DIAGNOSTICS.csv`, `SIZE_FACTORS.csv` | Bukti dispersi, konvergensi, Cook, penggantian count bila field ada dan faktor ukuran. |
# | `DISPERSION.png`, `MA.png` | Grafik diagnostik. |
# | `SENS_*.csv` | Hasil sensitivitas bila dijalankan. |
# | `MODEL_DIAGNOSTICS.md`, `R_SESSION_INFO.txt`, `SHA256SUMS.txt` | Catatan metode, lingkungan aktual dan satu manifest integritas. |
#
# `as.data.frame()` mengubah hasil S4 ke tabel; `write.csv()` menyimpan tabel, `saveRDS()` mempertahankan objek R beserta atribut, `png()` membuka device grafik dan `dev.off()` menutupnya. `capture.output()` menangkap keluaran R untuk dokumentasi. File `dds.rds` dapat mengandung data donor; simpan secara privat, bukan langsung bundle publik. Jangan menyebar raw atau individual data sebelum hak redistribusi jelas.
#
# **Gate bukan otomatis:** output bertanda candidate. Tim harus membaca angka, memastikan kontras dan n benar, mengevaluasi warning/NA/diagnostik dan sensitivitas, lalu mencatat interpretasi serta status sesuai aturan kerja ringkas. Manifest bukan pengganti review ilmiah.

root_out <- file.path(project, "08_RESULTS", "M03")
revisions <- file.path(root_out, sprintf("r%02d", 1:999))
out <- revisions[which(!file.exists(revisions))[1]]
stopifnot(length(out) == 1L, !is.na(out), !dir.exists(out))
stopifnot(dir.create(out, recursive = TRUE))
result_table <- function(res) {
  z <- as.data.frame(res)
  z$entrez_id <- rownames(z)
  z$fdr_significant <- !is.na(z$padj) & z$padj < .05
  z$priority_DEG <- z$fdr_significant & is.finite(z$log2FoldChange) & abs(z$log2FoldChange) >= 1
  z[, c("entrez_id", setdiff(names(z), "entrez_id"))]
}
write.csv(result_table(res_d1), file.path(out, "DESEQ2_RESULTS.csv"), row.names = FALSE)
write.csv(result_table(res_d0_full), file.path(out, "D0_FULL_RESULTS.csv"), row.names = FALSE)
write.csv(result_table(res_d0_matched), file.path(out, "D0_MATCHED_RESULTS.csv"), row.names = FALSE)
write.csv(summary_models, file.path(out, "MODEL_SUMMARY.csv"), row.names = FALSE)
write.csv(lfc_comparison, file.path(out, "LFC_COMPARISON.csv"), row.names = FALSE)
write.csv(data.frame(entrez_id = rownames(counts), D1_keep = keep_d1, D0_keep = keep_d0),
          file.path(out, "PREFILTER_AUDIT.csv"), row.names = FALSE)
saveRDS(dds_d1, file.path(out, "dds.rds"))
saveRDS(res_d1, file.path(out, "results_d1.rds"))
if (RUN_SENSITIVITY) {
  write.csv(result_table(res_sens), file.path(out, "SENS_NO_QC_FLAGS.csv"), row.names = FALSE)
  write.csv(result_table(res_filter5), file.path(out, "SENS_COUNT5.csv"), row.names = FALSE)
}
# Simpan nilai diagnostik, tidak mengubah pengaturan DESeq2.
mc <- mcols(dds_d1)
get_field <- function(k) if (k %in% names(mc)) as.vector(mc[[k]]) else rep(NA, nrow(dds_d1))
write.csv(data.frame(entrez_id = rownames(dds_d1), dispersion = dispersions(dds_d1),
                     betaConv = get_field("betaConv"), maxCooks = get_field("maxCooks"),
                     replaced = get_field("replace")), file.path(out, "GENE_DIAGNOSTICS.csv"), row.names = FALSE)
write.csv(data.frame(sample_id = colnames(dds_d1), size_factor = sizeFactors(dds_d1)),
          file.path(out, "SIZE_FACTORS.csv"), row.names = FALSE)
png(file.path(out, "DISPERSION.png"), width = 1200, height = 900, res = 150)
plotDispEsts(dds_d1)
dev.off()
png(file.path(out, "MA.png"), width = 1200, height = 900, res = 150)
plotMA(res_d1, alpha = .05)
dev.off()
writeLines(c("# M03 model diagnostics - candidate, review required",
             "D1 primary: age + sex + diagnosis; AD vs CON; Wald, median ratio, BH FDR 0.05.",
             "D0 full and D0 matched comparisons. Default Cook and independent filtering preserved.",
             paste("Sensitivity:", sensitivity_status),
             "Missing per-donor RIN/PMI/batch/center; residual confounding possible.",
             "No RF/PPI or change to locked split; no automatic status update.",
             "Review model warnings, convergence, counts, NA, and filter threshold before PASS.",
             capture.output(print(summary_models)),
             capture.output(print(S4Vectors::metadata(res_d1)$filterThreshold))),
           file.path(out, "MODEL_DIAGNOSTICS.md"))
writeLines(capture.output(sessionInfo()), file.path(out, "R_SESSION_INFO.txt"))
artifacts <- list.files(out, full.names = TRUE)
writeLines(unlist(lapply(artifacts, function(f) paste(strsplit(system2("sha256sum", shQuote(f), stdout = TRUE)[1], " ")[[1]][1], basename(f), sep = "  "))),
           file.path(out, "SHA256SUMS.txt"))
cat("Candidate results saved:", out, "\nQA review required; STATUS.csv not modified.\n")

# ## 13. Interpretasi, latihan defense, dan handoff
#
# ### Contoh menafsirkan satu baris (fiktif, bukan hasil GSE125583)
# Misal gen X mempunyai baseMean=300, log2FC=1,5, lfcSE=0,5, stat=3, pvalue=0,0027, padj=0,04. Dalam D1, estimasi ekspresi ternormalisasi AD sekitar $2^{1.5}\approx2.83$ kali CON setelah penyesuaian age dan sex. Gen memenuhi FDR dan ambang efek deskriptif. Ini belum menunjukkan gen penyebab AD, spesifik neuroinflamasi, atau target obat tervalidasi. Perlu anotasi fungsi dan interpretasi konteks bulk, region, serta literatur yang relevan. Bila padj=0,08, gen tidak memenuhi ambang FDR protokol walaupun estimasi efek sama.
#
# ### Checkpoint penguasaan individu
# 1. Jelaskan mengapa model NB dengan varians $\mu+\alpha\mu^2$ lebih sesuai dibanding Poisson sederhana untuk data overdispersed. Apa peran size factor?
# 2. Tulis model D1 dan jelaskan arti koefisien diagnosis. Mengapa D0 matched perlu dihitung? Apa arti full rank?
# 3. Jelaskan H0 Wald, SE, p-value dan FDR. Apakah padj=0,05 berarti peluang satu gen false positive 5%? Mengapa |LFC|>=1 hanya filter deskriptif?
# 4. Bedakan prefilter dengan independent filtering dan Cook's distance. Bagaimana membaca NA dan warning konvergensi?
# 5. Apa yang ditunjukkan MA dan dispersion plot? Mengapa keduanya tidak membuktikan tidak ada confounding?
# 6. Pilih tiga baris hasil aktual (up, down, nonprioritas jika ada), tafsirkan arah, besaran, ketidakpastian dan FDR. Jika tidak ada satu kategori, laporkan apa adanya.
# 7. Mengapa DEG full cohort dan VST tidak boleh dipakai untuk memilih fitur RF? Apa batas klaim neuroinflamasi pada bulk postmortem?
#
# ### Catatan hasil praktikum (isi setelah run)
# | Hal yang dicatat | Isian tim |
# |---|---|
# | D1: n, gen lolos filter, jumlah p/padj tersedia | ... |
# | D1: signifikan FDR, prioritas up/down | ... |
# | D0 full dan matched: ringkasan | ... |
# | Temuan diagnostik/warning dan tindak lanjut | ... |
# | Sensitivitas dijalankan? Interpretasi atau alasan ditunda | ... |
# | Batasan dan satu kalimat kesimpulan biologis yang hati-hati | ... |
#
# **Handoff:** setelah review M03, M04 memakai hasil utama D1 untuk PCA VST downstream, volcano dan clustered heatmap; M06 memakai kandidat yang memenuhi kriteria PPI protokol. RF dapat berjalan terpisah dengan split 2026 dan feature selection training-only. Tidak ada klaim hasil yang belum dihitung.
#
# ### Bacaan utama
# - Protokol penelitian v1.1, bagian 4-5 (keputusan desain proyek).
# - Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biology 15:550. [DOI](https://doi.org/10.1186/s13059-014-0550-8).
# - [DESeq2: Analyzing RNA-seq data with DESeq2 (Bioconductor vignette)](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html).
# - Benjamini Y, Hochberg Y (1995). Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing. [DOI](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x).
# - [GSE125583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE125583); [Srinivasan dkk., 2020](https://doi.org/10.1016/j.celrep.2020.107843) (sumber data; bukan validasi independen).

