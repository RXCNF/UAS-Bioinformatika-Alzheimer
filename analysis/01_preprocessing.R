# 01_preprocessing.R
# Diekspor otomatis dari notebook 01_Preprocessing_QC.ipynb (07_ANALYSIS) pada 2026-12-06.
# Isi: M01–M02: pembacaan count, audit metadata, QC, PCA blind, split beku.
# Cell R (%%R) disalin apa adanya; cell Python khusus Colab/Google Drive diganti variabel BIOINF_PROJECT.
# Markdown notebook disalin sebagai komentar. Jangan jalankan ulang untuk menimpa hasil: skrip menulis revisi baru.
# Catatan ekspor: cell R pertama di notebook 01 rusak (teks terduplikasi/terpotong, tidak bisa di-parse) dan diganti
# dengan cell setup yang identik maksudnya dari notebook 02; salah ketik `metadametadatametadatata` diperbaiki menjadi `metadata`.
# Notebook aslinya tidak diubah; mohon perbaiki juga di notebook.
#
# Cara pakai (dari mana saja):
#   Sys.setenv(BIOINF_PROJECT = "path/ke/folder/proyek")   # folder yang berisi 08_RESULTS, 12_QA, 03_DATASET
#   source("analysis/01_preprocessing.R")

# # 01 - Praktikum Preprocessing & Quality Control RNA-seq
# **NeuroTranscript Explorer | K02 Alzheimer | M01-M02 | Edisi pembelajaran v2**
#
# ### Mengapa kita melakukan analisis ini?
# Penyakit Alzheimer (AD) berkaitan dengan perubahan keadaan biologis jaringan otak, termasuk perubahan respons imun dan glia. RNA sequencing (RNA-seq) mengukur banyaknya fragmen RNA yang dapat dipetakan ke gen. Pada **bulk RNA-seq**, sinyal setiap sampel merupakan campuran ekspresi dari sel-sel yang ada di jaringan. Karena itu perbedaan ekspresi dapat mencerminkan perubahan keadaan sel maupun komposisi sel. Ini bukan pengukuran langsung aktivitas mikroglia tertentu, bukan uji diagnostik klinis, dan bukan bukti suatu gen menyebabkan AD.
#
# Studi kasus kita adalah GSE125583: jaringan fusiform gyrus manusia postmortem, donor AD yang dikonfirmasi melalui autopsi dan kontrol neurologis normal. Dataset GEO mencatat 289 subjek, 89 di antaranya pernah dianalisis di GSE95587; kita tidak menambahkan seri kedua sebagai donor baru. Audit M02 telah memastikan 289 donor unik dalam kohort ini, 219 AD dan 70 CON, dengan 30.727 Entrez Gene ID bersama. Informasi studi berasal dari [GEO GSE125583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE125583) dan [Srinivasan dkk., 2020](https://doi.org/10.1016/j.celrep.2020.107843); angka audit berasal dari hasil M02 yang tersimpan, bukan hasil eksekusi notebook edisi ini.
#
# ### Peta perjalanan data
#
# ```text
# GEO: arsip TSV + metadata Matrix/SOFT
#         -> identifikasi sampel dan donor
#         -> pilih count (bukan nRPKM)
#         -> matriks gen x donor + metadata sejajar
#         -> QC ukuran library, gen terdeteksi, korelasi, PCA
#         -> evaluasi kovariat dan desain D0/D1
#         -> split donor terkunci untuk Random Forest
#         -> siap DESeq2 (notebook 02)
# ```
#
# | Istilah | Makna dalam proyek |
# |---|---|
# | GSE | Aksesi seri penelitian; GSE125583. |
# | GSM | Aksesi satu pengukuran/sampel GEO. |
# | Donor/case ID | Unit biologis independen. Dua GSM tidak otomatis berarti dua donor. |
# | Entrez ID | Identifier gen; jangan menukar ID dengan simbol tanpa pemetaan. |
# | Counts | Bilangan cacah nonnegatif hasil pemetaan read pada model gen. |
# | Metadata | Informasi sampel: diagnosis, usia, sex, jaringan dan lain-lain. |
# | QC | Pemeriksaan apakah input layak dianalisis, bukan mencari sampel yang membuat p-value bagus. |
#
# ### Capaian pembelajaran
# Setelah praktikum, mahasiswa mampu menjelaskan pembentukan matriks ekspresi, membaca kode R untuk pemeriksaan integritas, membedakan missing dan nol, memahami normalisasi/VST/PCA, menilai kelayakan desain, serta membedakan inferensi DESeq2 dengan prediksi RF.
#
# **Cara pakai:** baca bagian teori, prediksi output, jalankan satu blok kode, bandingkan dengan hasil audit sebelumnya, lalu jawab checkpoint. Gunakan CPU di Colab. Notebook bersifat read-only terhadap artefak asli, tidak menghitung ulang seluruh akuisisi secara default, tidak melatih model dan tidak mengubah status. Referensi internal: protokol v1.1 bagian 1-3, `08_RESULTS/M02/r02_CLOSURE/FINAL_READBACK_AUDIT.md`.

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

# ## A. Membaca input yang sudah tervalidasi
#
# ### A.1 Matriks ekspresi sebagai data dua dimensi
# Misalkan $K$ adalah matriks counts berukuran $G\times N$ dengan elemen $K_{ij}$ = jumlah read yang dipetakan ke gen $i$ dari donor $j$. Pada dataset ini, $G=30.727$ dan $N=289$. Dengan demikian terdapat $30.727\times289=8.880.103$ nilai counts. Setiap donor memiliki satu profil ekspresi; jumlah gen bukan ukuran sampel independen.
#
# Ilustrasi kecil (angka fiktif untuk memahami format, **bukan hasil GSE125583**):
#
# | Entrez ID | GSM-A | GSM-B | GSM-C |
# |---|---:|---:|---:|
# | 101 | 10 | 20 | 0 |
# | 102 | 500 | 100 | 300 |
# | 103 | 0 | 2 | 5 |
#
# Metadata memiliki satu baris per sampel. Jika urutan metadata adalah GSM-C, GSM-A, GSM-B tetapi kolom matriks GSM-A, GSM-B, GSM-C, model akan memasangkan label yang salah bila kita tidak menyelaraskannya berdasarkan ID. Kesalahan ini dapat merusak seluruh inferensi walaupun kode tidak error.
#
# ### A.2 Bagaimana cell R bekerja
# - `<-` menetapkan nilai pada objek; `file.path()` menyusun path secara aman; `Sys.getenv()` membaca path dari setup Colab.
# - `readRDS()` memuat objek R yang telah disimpan; `read.csv()` memuat tabel metadata. `colClasses="character"` menjaga ID tidak berubah menjadi angka sebelum konversi sengaja dilakukan.
# - `match(colnames(counts), metadata$sample_id)` mengembalikan posisi baris metadata sesuai urutan kolom counts. `metadata[baris, kolom]` adalah cara indexing R; `drop=FALSE` menjaga bentuk objek.
# - `factor(..., levels=...)` menetapkan kategori; CON menjadi referensi diagnosis pada model nanti. `as.numeric()` mengubah usia menjadi variabel numerik.
# - `stopifnot()` menghentikan eksekusi jika kondisi penting tidak terpenuhi: gate, tipe integer, nilai finite/nonnegatif, ID unik dan dimensi/urutan identik.
#
# **Cara membaca output:** gate M00-M02 harus PASS. `dim(counts)` diharapkan 30727 dan 289, `table(metadata$diagnosis)` diharapkan CON 70 dan AD 219 berdasarkan audit terdahulu. Jika berbeda, jangan membetulkan dengan menghapus baris atau mengubah diagnosis; cek file yang dibaca. Distribusi AD:CON sekitar 3,13:1 penting untuk validasi ML, tetapi tidak mengharuskan membuang donor AD dari inferensi.

project <- Sys.getenv("BIOINF_PROJECT", unset = ".")
r01 <- file.path(project, "08_RESULTS", "M02", "r01")
qc_dir <- file.path(project, "08_RESULTS", "M02", "r02_R_QC")
closure <- file.path(project, "08_RESULTS", "M02", "r02_CLOSURE")
stopifnot(dir.exists(project), dir.exists(r01), dir.exists(qc_dir))
status <- read.csv(file.path(project, "12_QA", "STATUS.csv"), stringsAsFactors = FALSE)
stopifnot(all(status$status[match(c("M00", "M01", "M02"), status$module)] == "PASS"))
print(status[status$module %in% c("M00", "M01", "M02"), c("module", "status")])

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

# ### Checkpoint A
# Mengapa jumlah gen tidak sama dengan jumlah donor? Jelaskan mengapa kesesuaian ID lebih penting daripada sekadar kesamaan panjang vektor. Bila ada kolom counts yang tak ditemukan di metadata, apa tindakan yang benar?
#
# ## B. Menelusuri data sumber: dari TSV ke counts
#
# ### B.1 Raw counts, nRPKM dan makna nol
# `ID_REF` merupakan identifier gen; `count` adalah jumlah read unik yang dipetakan pada model gen menurut header data; `VALUE` merupakan nRPKM (RPKM dengan penyesuaian size factor menurut pengirim). RPKM secara umum menyesuaikan count terhadap panjang gen dan kedalaman library, sedangkan count asli belum berada pada skala tersebut. Nilai ternormalisasi dapat pecahan. DESeq2 memerlukan counts asli untuk membangun distribusi cacah serta mengestimasi size factor dan dispersi sendiri. Membulatkan nRPKM bukan cara mengembalikan jumlah read asli.
#
# Sebagai ilustrasi, dua gen dengan count sama tetapi panjang berbeda dapat mempunyai RPKM berbeda. Sebaliknya, dua donor dengan ekspresi relatif sama tetapi kedalaman sequencing berbeda dapat menghasilkan counts berbeda. Count 0 berarti tidak ada read yang terhitung pada gen tersebut dalam pengukuran; tidak membuktikan gen tidak diekspresikan secara biologis, dan tidak identik dengan NA (informasi tidak tersedia).
#
# ### B.2 Dari arsip ke satu sampel
# `metadata$archive_member[1]` menunjuk nama member untuk donor pertama dalam matriks yang sudah diselaraskan. `tempfile()` dan `dir.create()` menyiapkan lokasi sementara; `untar()` mengekstrak satu member; `gzfile()` membaca konten gzip tanpa menulis data baru ke workspace. `readLines()` memperlihatkan header sumber, sedangkan `read.delim()` membaca tabel, melewati komentar `#`. `match()` menyelaraskan gen sebelum membandingkan nilai count satu per satu. `unlink()` di sini hanya menghapus folder sementara yang dibuat cell, bukan file asli Drive.
#
# **Interpretasi:** periksa apakah header menyatakan `count` dan `VALUE` sebagai skala yang berbeda. Pesan identik menunjukkan contoh satu sampel mereproduksi kolom RDS. Ini demonstrasi, bukan pengganti audit semua 289 TSV yang sudah dilakukan pada M02.

archive <- file.path(project, "03_DATASET", "raw", "GSE125583_RAW.tar")
member <- metadata$archive_member[1]
stopifnot(file.exists(archive), grepl("^[A-Za-z0-9_.-]+$", member))
tmp <- tempfile("geo_demo_")
dir.create(tmp)
utils::untar(archive, files = member, exdir = tmp)
raw_file <- file.path(tmp, member)
stopifnot(file.exists(raw_file))
print(readLines(gzfile(raw_file), n = 8))
raw_example <- read.delim(gzfile(raw_file), comment.char = "#", check.names = FALSE)
stopifnot(all(c("ID_REF", "VALUE", "count") %in% names(raw_example)),
          !anyDuplicated(raw_example$ID_REF))
idx <- match(rownames(counts), as.character(raw_example$ID_REF))
stopifnot(!anyNA(idx), all(counts[, 1] == raw_example$count[idx]))
print(head(raw_example))
unlink(tmp, recursive = TRUE)
cat("Satu contoh TSV identik dengan kolom counts.rds. Audit semua TSV ada di M02/r01.\n")

# ### Checkpoint B
# Mengapa count 0 tidak sama dengan NA? Apa yang hilang jika kita membulatkan nRPKM dan menganggapnya counts?
#
# ### Latihan opsional B.3 - Rekonstruksi seluruh matriks dalam R
# Tujuannya memahami bagaimana 289 tabel satu sampel digabungkan menjadi satu matriks. Karena M02 sudah PASS, default `REBUILD_COUNTS <- FALSE`. Untuk sprint hari ini tidak wajib mengulang komputasi ini.
#
# Algoritma:
# 1. Ambil daftar member berdasarkan metadata, pastikan unik dan sama dengan isi TAR.
# 2. Ekstrak ke folder sementara. Alokasikan matriks integer berukuran sama dengan input.
# 3. Untuk tiap donor `j` (`for (j in seq_along(members))`), baca hanya ID dan count, periksa gen unik dan himpunan ID sama, susun nilai berdasarkan `match()`, lalu isi kolom `rebuilt[, j]`.
# 4. `identical(rebuilt, counts)` memeriksa kesamaan nilai, tipe dan atribut matriks. Jika gagal, jangan menyimpan matriks baru untuk menutupi ketidaksesuaian.
#
# Bila diaktifkan, proses hanya membaca arsip dan membandingkan di memori. Metadata sumber telah diaudit pada M02; latihan ini tidak membangun ulang seluruh harmonisasi metadata. Tetap simpan input asli.

REBUILD_COUNTS <- FALSE
if (REBUILD_COUNTS) {
  members <- metadata$archive_member
  stopifnot(length(members) == 289L, !anyDuplicated(members),
            all(grepl("^[A-Za-z0-9_.-]+$", members)),
            setequal(utils::untar(archive, list = TRUE), members))
  tmp_all <- tempfile("geo_all_")
  dir.create(tmp_all)
  utils::untar(archive, files = members, exdir = tmp_all)
  rebuilt <- matrix(0L, nrow(counts), ncol(counts), dimnames = dimnames(counts))
  for (j in seq_along(members)) {
    tab <- read.delim(gzfile(file.path(tmp_all, members[j])), comment.char = "#",
                      colClasses = c("character", "NULL", "integer"), check.names = FALSE)
    stopifnot(!anyDuplicated(tab$ID_REF), setequal(tab$ID_REF, rownames(counts)),
              !anyNA(tab$count), all(tab$count >= 0L))
    rebuilt[, j] <- tab$count[match(rownames(counts), tab$ID_REF)]
  }
  stopifnot(identical(rebuilt, counts))
  unlink(tmp_all, recursive = TRUE)
  cat("Seluruh counts hasil rekonstruksi R identik dengan RDS.\n")
} else {
  cat("Rekonstruksi penuh tidak dijalankan; gunakan hasil M02 tervalidasi.\n")
}

# ## C. Quality Control (QC) eksploratif
#
# ### C.1 Ukuran library, gen terdeteksi dan sparsity
# Kedalaman pengukuran berbeda antar donor. Kita memakai tiga ringkasan sederhana:
#
# $$L_j=\sum_{i=1}^{G}K_{ij},\qquad D_j=\sum_{i=1}^{G}\mathbf{1}(K_{ij}>0)$$
#
# $L_j$ adalah total count pada gen yang tersedia, bukan otomatis jumlah seluruh read mentah sequencer. $D_j$ adalah jumlah gen dengan count positif, bukan jumlah gen berbeda yang secara biologis pasti aktif.
#
# $$S=\frac{\sum_i\sum_j\mathbf{1}(K_{ij}=0)}{GN}$$
#
# Sparsity $S$ adalah proporsi sel matriks bernilai nol. Gen yang seluruh donor bernilai nol tidak memberi informasi untuk membandingkan ekspresi.
#
# **Contoh ilustratif:** counts donor A = (0, 10, 90) dan B = (0, 20, 180). Library size A=100 dan B=200, tetapi masing-masing memiliki 2 gen terdeteksi. Proporsi relatif gen kedua sama (10%). Ini membantu memahami mengapa count mentah antar donor tidak selalu bisa dibandingkan langsung tanpa normalisasi. DESeq2 nanti memakai median-ratio, bukan membagi begitu saja dengan total library.
#
# ### C.2 Deteksi flag yang robust
# Median adalah nilai tengah; MAD (*median absolute deviation*) mengukur penyimpangan dari median dan kurang sensitif terhadap nilai ekstrem dibanding simpangan baku. Audit memakai scaled MAD:
#
# $$\mathrm{MAD}_{scaled}=1.4826\,\mathrm{median}(|x_j-\mathrm{median}(x)|)$$
#
# Flag library/detected gene diperiksa pada skala log dengan batas median $\pm 3\mathrm{MAD}_{scaled}$ bila MAD positif. Korelasi rendah dan PCA ekstrem juga ditinjau pada tahap QC. Batas tersebut aturan pemeriksaan, bukan tes hipotesis atau alasan eksklusi otomatis. Cell berikut menghitung ringkasan dan histogram, **bukan** menghitung ulang semua flag M02.
#
# ### C.3 Membaca kode dan grafik
# `colSums(counts)` menjumlahkan per kolom (donor); `rowSums()` menjumlahkan per gen; `counts > 0` menghasilkan matriks logical; `mean(counts == 0)` menghitung proporsi TRUE. `summary()` menampilkan min, kuartil, median, mean dan max. `hist()` menggambarkan distribusi, bukan hubungan kausal dengan diagnosis. `par(mfrow=...)` mengatur panel plotting R.
#
# **Bandingkan dengan audit M02:** median library sekitar 23,11 juta, sparsity sekitar 26,11%, dan 1.178 gen seluruhnya nol. Histogram lebar atau titik ekstrem perlu dilihat bersama metadata dan indikator lain; jangan menghapus donor hanya karena ekstrem. Kedalaman sequencing yang berbeda bisa teknis maupun terkait mutu sampel, tetapi penyebabnya tidak dapat ditetapkan dari histogram saja.

lib_size <- colSums(counts)
detected <- colSums(counts > 0)
print(summary(lib_size))
print(summary(detected))
cat("Proporsi nol:", mean(counts == 0), "\n")
cat("Gen seluruhnya nol:", sum(rowSums(counts) == 0), "\n")
par(mfrow = c(1, 2))
hist(log2(lib_size), col = "steelblue", main = "Library size", xlab = "log2 reads")
hist(detected, col = "darkcyan", main = "Detected genes", xlab = "Gen count > 0")
par(mfrow = c(1, 1))

# ## D. Metadata, missingness, confounding dan desain statistik
#
# ### D.1 Mengapa metadata merupakan bagian dari model?
# Diagnosis adalah kelompok yang kita bandingkan. Usia dan sex adalah karakteristik donor yang dapat berkaitan dengan ekspresi serta distribusi diagnosis. *Confounding* muncul ketika hubungan antara diagnosis dan ekspresi dapat tercampur dengan hubungan kovariat yang tidak diperhitungkan. Penyesuaian kovariat terukur dapat membantu, tetapi tidak membuktikan efek kausal.
#
# D0 (`~ diagnosis`) mengestimasi asosiasi kasar pada seluruh donor. D1 (`~ age + sex + diagnosis`) mengestimasi asosiasi diagnosis setelah penyesuaian usia dan sex dalam model. Karena satu donor AD kehilangan usia dan sex, D1 memakai 288 complete cases. D0 masih dapat memakai 289 karena tidak membutuhkan dua kovariat itu. RIN (integritas RNA), PMI (interval pascakematian), batch dan center tidak tersedia per donor; nilai tidak boleh diimputasi dari kriteria agregat publikasi. Braak menggambarkan patologi dan tidak otomatis menjadi kovariat utama karena penyesuaian dapat mengubah pertanyaan penelitian.
#
# ### D.2 Matriks desain
# Untuk D1, satu baris ilustratif dari $X$ adalah $(1,\mathrm{age}_j,\mathbf{1}(\mathrm{sex}_j=M),\mathbf{1}(\mathrm{diagnosis}_j=AD))$ dengan F dan CON sebagai referensi. Setiap koefisien merepresentasikan perubahan pada skala model, dengan prediktor lain tetap.
#
# | Model | Kolom desain | n menurut M02 | Rank |
# |---|---|---:|---:|
# | D0 | intercept, diagnosis AD | 289 | 2/2 |
# | D1 | intercept, age, sex M, diagnosis AD | 288 | 4/4 |
#
# Full rank berarti kolom desain tidak merupakan kombinasi linear sempurna satu sama lain. Contoh yang tidak full rank: jika seluruh AD adalah laki-laki dan seluruh kontrol perempuan, dua indikator tersebut sama; efek keduanya tidak dapat diestimasi terpisah. Full rank tidak berarti tidak ada confounding atau korelasi sama sekali.
#
# ### D.3 Cara membaca cell
# `table()` membuat tabulasi silang, `is.na()` mendeteksi nilai hilang, `colSums()` merangkum missing per variabel. `complete.cases()` memilih baris dengan semua variabel yang dibutuhkan, bukan menghapus donor dari data asli. `droplevels()` membuang level kategori kosong. `model.matrix()` membangun $X$ dan `qr(X)$rank` memeriksa rank. `boxplot(age ~ diagnosis)` menggambarkan usia berdasarkan kelompok.
#
# **Interpretasi yang diharapkan dari M02:** 1 missing usia dan 1 missing sex pada donor yang sama, 2 missing Braak, serta RIN/PMI/batch/center tidak tersedia. Usia kontrol rata-rata lebih tinggi pada kohort ini (audit: AD 83,38 vs CON 87,00 tahun). Periksa rank dan n; gunakan D1 sebagai model utama sesuai protokol, D0 sebagai pembanding. Jangan mengklaim nilai kovariat hilang bisa diketahui dari ekspresi.

print(table(metadata$diagnosis, metadata$sex, useNA = "ifany"))
print(colSums(is.na(metadata[, c("age", "sex", "braak_score", "rin", "pmi", "batch", "center")])))
cc <- complete.cases(metadata[, c("age", "sex", "diagnosis")])
meta_d1 <- droplevels(metadata[cc, , drop = FALSE])
X0 <- model.matrix(~ diagnosis, metadata)
X1 <- model.matrix(~ age + sex + diagnosis, meta_d1)
print(data.frame(design = c("D0", "D1"), n = c(nrow(X0), nrow(X1)),
                 rank = c(qr(X0)$rank, qr(X1)$rank), columns = c(ncol(X0), ncol(X1))))
boxplot(age ~ diagnosis, data = metadata, ylab = "Usia (tahun)", col = c("grey80", "lightblue"))

# ### Checkpoint D
# Mengapa D1 mengecualikan satu donor dari fit tetapi D0 tidak? Apa perbedaan perfect confounding dan residual confounding? Mengapa D0 pada subset D1 juga penting untuk pembandingan?
#
# ## E. VST dan Principal Component Analysis (PCA) untuk QC
#
# ### E.1 Mengapa tidak PCA langsung pada raw counts?
# Pada RNA-seq varians count cenderung meningkat ketika mean meningkat. Dalam PCA atas counts mentah, gen dengan skala besar dan perbedaan kedalaman sequencing dapat mendominasi. VST (*variance stabilizing transformation*) menggunakan normalisasi dan hubungan mean-dispersion agar variasi pada skala transformasi lebih sebanding. Untuk nilai tinggi skala VST mendekati log2 normalized counts. VST bukan input NB DESeq2 dan bukan pengganti counts. Lihat [panduan transformasi DESeq2](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html).
#
# Audit terdahulu menggunakan desain intercept-only `~1` dan `blind=TRUE` sehingga estimasi transformasi QC tidak memanfaatkan label diagnosis. Notebook ini membaca matriks tersebut dan menghitung ulang PCA saja. VST inferensial/visualisasi downstream dapat memakai desain dengan `blind=FALSE` setelah model tersedia; jangan menggunakan VST full-cohort ini sebagai fitur RF.
#
# ### E.2 Ide matematis PCA
# Setiap donor adalah titik di ruang gen berdimensi tinggi. Pilih maksimal 500 gen dengan varians terbesar untuk visualisasi sesuai protokol. Susun matriks $Z$ (donor x gen) dan kurangi mean masing-masing kolom. PCA mencari arah ortonormal $v_k$ yang memaksimalkan varians proyeksi dengan kendala $\|v_k\|=1$. Secara ekuivalen:
#
# $$C=\frac{Z^\top Z}{n-1},\qquad Cv_k=\lambda_kv_k,\qquad t_k=Zv_k$$
#
# $\lambda_k$ adalah varians komponen, $t_k$ adalah skor donor, dan proporsi variasi PC ke-$k$ ialah $\lambda_k/\sum_l\lambda_l$. PC1 memuat arah variasi terbesar, PC2 arah terbesar berikutnya yang ortogonal. Tanda skor dapat berbalik tanpa mengubah solusi geometris. PCA tidak memaksimalkan pemisahan AD/CON dan bukan algoritma klasifikasi.
#
# ### E.3 Bedah kode dan interpretasi
# `apply(vst_qc, 1, var)` menghitung varians per gen. `order(-v, as.numeric(...))` mengurutkan varians menurun dengan pemecah tie Entrez ID; `head(...,500)` mengambil 500 gen. `t()` mentransposisikan gen x donor menjadi donor x gen. `prcomp(..., center=TRUE, scale.=FALSE)` melakukan PCA pada data terpusat tanpa membagi setiap gen dengan simpangan bakunya. `pc$x` berisi skor, `pc$sdev^2` nilai varians komponen. Grafik ini sengaja tanpa warna diagnosis.
#
# Audit M02 memperoleh PC1 29,82% dan PC2 15,95% (total sekitar 45,76%). Artinya dua sumbu merangkum variasi pada 500 gen yang dipilih, bukan 45,76% akurasi. Perbedaan tanda sumbu tidak bermasalah. Pemeriksaan terpisah sebelumnya menemukan pola PC2 terkait erat dengan sex tercatat; ini temuan deskriptif yang memotivasi D1, bukan bukti kausal ataupun dasar mengimputasi sex. Kedua kelompok diagnosis muncul pada kedua sisi pola tersebut.

vst_qc <- readRDS(file.path(qc_dir, "VST_QC_MATRIX.rds"))
stopifnot(identical(dimnames(vst_qc), dimnames(counts)), all(is.finite(vst_qc)))
v <- apply(vst_qc, 1, var)
top <- head(order(-v, as.numeric(rownames(vst_qc))), 500)
pc <- prcomp(t(vst_qc[top, , drop = FALSE]), center = TRUE, scale. = FALSE)
explained <- pc$sdev^2 / sum(pc$sdev^2)
print(round(100 * explained[1:2], 2))
plot(pc$x[, 1], pc$x[, 2], pch = 19, cex = 0.7,
     xlab = sprintf("PC1 (%.2f%%)", 100 * explained[1]),
     ylab = sprintf("PC2 (%.2f%%)", 100 * explained[2]),
     main = "Blinded QC PCA")

# ## F. Review flag dan penguncian split donor
#
# ### F.1 Flag, outlier dan keputusan inklusi
# Korelasi Pearson mengukur kemiripan linear profil ekspresi dua donor. Pada QC, korelasi median suatu donor terhadap donor lain yang rendah dapat menandai profil tidak lazim; profil yang berbeda tidak otomatis rusak. QC berbasis PCA, library dan korelasi bersifat penyaringan untuk investigasi.
#
# Audit gabungan M02 mencatat 49 donor dengan sekurang-kurangnya satu flag (35 AD, 14 CON) dan mempertahankan seluruh 289 karena tidak ada bukti kerusakan data, konflik identitas/metadata atau duplikasi profil. Analisis sensitivitas terpisah dapat menguji ketahanan hasil terhadap flag; tidak boleh mengubah eksklusi demi signifikansi.
#
# ### F.2 Inferensi dan prediksi adalah dua pertanyaan berbeda
#
# | DESeq2 (inferensi) | Random Forest (prediksi) |
# |---|---|
# | Mengestimasi asosiasi ekspresi gen dengan diagnosis pada kohort yang memenuhi syarat. | Mengukur kemampuan model mengklasifikasikan donor baru dalam validasi internal. |
# | D1 n=288, D0 n=289. | Train 231, test 58, seed 2026. |
# | Wald dan FDR per gen. | CV training, evaluasi held-out sekali, feature importance training-validation. |
#
# Split di tingkat donor mencegah pengukuran dari orang yang sama muncul di train dan test. Stratifikasi menjaga cakupan kelas. *Data leakage* terjadi jika data/label validasi atau test digunakan untuk mempelajari filter, fitur atau hyperparameter. Karena DESeq2 menggunakan kohort penuh, hasil DEG dan VST QC ini tidak boleh menjadi seleksi fitur RF. Fold CV yang dibekukan juga tidak diacak ulang.
#
# ### F.3 Membaca kode dan output
# `tolower()` menyeragamkan representasi flag; `table(flagged, flags$decision)` menghitung keputusan per kategori. `setequal()` memeriksa himpunan ID tanpa tergantung urutan. `intersect()` mencari donor yang ada di kedua partisi; panjangnya harus nol. `table(split$partition)` menampilkan ukuran partisi tanpa membuka label individual test. Jumlah yang diharapkan: 231 train, 58 test dan 49 flag. Bila tidak cocok, hentikan dan periksa manifest, jangan membuat split baru.

flags <- read.csv(file.path(closure, "FINAL_QC_FLAG_REVIEW.csv"), colClasses = "character")
stopifnot(!anyDuplicated(flags$sample_id), setequal(flags$sample_id, metadata$sample_id))
flagged <- tolower(flags$any_qc_flag) == "true"
print(table(flagged, flags$decision))
split <- read.csv(file.path(r01, "split_manifest.csv"), colClasses = "character")
stopifnot(!anyDuplicated(split$donor_id), setequal(split$sample_id, metadata$sample_id),
          all(split$seed == "2026"),
          length(intersect(split$donor_id[split$partition == "train"],
                           split$donor_id[split$partition == "test"])) == 0L)
print(table(split$partition))

# ## G. Refleksi dan persiapan ke DESeq2
#
# ### Latihan pemahaman (jawab terlebih dahulu tanpa melihat pembahasan)
# 1. Gambarkan perjalanan satu TSV hingga menjadi satu kolom `counts.rds`; apa peran GSM, donor ID dan Entrez ID?
# 2. Berikan contoh perbedaan count 0 dan missing metadata. Mengapa nRPKM tidak boleh dibulatkan?
# 3. Jelaskan apa yang dijumlahkan oleh `colSums` dan `rowSums`. Mengapa ukuran library berbeda tidak otomatis menyatakan ekspresi biologis berbeda?
# 4. Bagaimana membaca dua sumbu PCA dan persen variasi? Apa yang tidak dapat disimpulkan?
# 5. Mengapa 49 flag tidak menjadi 49 eksklusi? Bagaimana D1 dapat membantu menyesuaikan confounding terukur?
# 6. Mengapa 289 donor dapat dipakai dalam D0, 288 dalam D1, tetapi 231/58 pada RF? Berikan contoh leakage.
#
# **Template catatan praktikum:**
#
# | Bagian | Hasil aktual yang muncul | Makna dan keterbatasan | Pertanyaan saya |
# |---|---|---|---|
# | Input | isi setelah run | isi sendiri | ... |
# | QC | isi setelah run | isi sendiri | ... |
# | Desain/PCA | isi setelah run | isi sendiri | ... |
# | Split | isi setelah run | isi sendiri | ... |
#
# `sessionInfo()` mencatat versi R, paket, platform, dan locale. Ini membantu orang lain menelusuri perbedaan hasil tanpa menciptakan audit administratif baru. Notebook ini bersifat read-only dan tidak menghasilkan gate baru. Jangan mempublikasikan data individual sebelum hak redistribusi terkonfirmasi.
#
# **Rujukan:** [GEO GSE125583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE125583); [Srinivasan dkk., 2020](https://doi.org/10.1016/j.celrep.2020.107843); [Love, Huber & Anders, 2014](https://doi.org/10.1186/s13059-014-0550-8); [DESeq2 vignette](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html); protokol v1.1 dan audit final M02. Angka audit disebut untuk pembanding, bukan output baru notebook. Setelah memahami bagian A-F, lanjut `02_DESeq2.ipynb`.

sessionInfo()

