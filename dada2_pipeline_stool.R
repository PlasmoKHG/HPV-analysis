# ----------------------------
# Load required packages
# ----------------------------
message("📦 Loading required packages...")
library(dada2)
library(phyloseq)
library(ggplot2)

# ----------------------------
# Set working directory
# ----------------------------
path <- "/home/bioinfo/bioinfo/stool_samples/data/baseline/selected_fastq"
message("📂 Working directory: ", path)
list.files(path)

# ----------------------------
# Detect forward & reverse reads
# ----------------------------
message("🔎 Detecting FASTQ files...")
fnFs <- sort(list.files(path, pattern="_R1.*fastq.gz|_1.fastq", full.names = TRUE))
fnRs <- sort(list.files(path, pattern="_R2.*fastq.gz|_2.fastq", full.names = TRUE))

if (length(fnFs) == 0 | length(fnRs) == 0) {
  stop("❌ No FASTQ files detected. Check your naming convention and path.")
}

sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)
stopifnot(length(sample.names) == length(fnFs))
message("✅ Found ", length(sample.names), " samples.")

# ----------------------------
# Quality check plots
# ----------------------------
message("📊 Generating quality profile plots for first 2 samples...")
plotQualityProfile(fnFs[1:2])
plotQualityProfile(fnRs[1:2])

# ----------------------------
# Filtering and trimming
# ----------------------------
message("✂️ Filtering and trimming reads...")
filt_path <- file.path(path, "filtered")
if (!dir.exists(filt_path)) dir.create(filt_path)

filtFs <- file.path(filt_path, paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(filt_path, paste0(sample.names, "_R_filt.fastq.gz"))

out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs,
                     truncLen=c(240,180),   # from MultiQC
                     maxN=0, maxEE=c(2,5),
                     truncQ=2,
                     rm.phix=TRUE, compress=TRUE, multithread=TRUE)

head(out)

# ----------------------------
# Learn error rates
# ----------------------------
message("📈 Learning error rates...")
errF <- learnErrors(filtFs, multithread=TRUE)
errR <- learnErrors(filtRs, multithread=TRUE)
plotErrors(errF, nominalQ=TRUE)

# ----------------------------
# Dereplication & denoising
# ----------------------------
message("🔬 Dereplicating and denoising reads...")
derepFs <- derepFastq(filtFs, verbose=TRUE)
derepRs <- derepFastq(filtRs, verbose=TRUE)
names(derepFs) <- sample.names
names(derepRs) <- sample.names

dadaFs <- dada(derepFs, err=errF, multithread=TRUE)
dadaRs <- dada(derepRs, err=errR, multithread=TRUE)

# ----------------------------
# Merge paired reads
# ----------------------------
message("🔗 Merging paired reads...")
mergers <- mergePairs(dadaFs, derepFs, dadaRs, derepRs, verbose=TRUE)
seqtab <- makeSequenceTable(mergers)

# ----------------------------
# Fallback: switch to forward-only if merging fails
# ----------------------------
if (sum(rowSums(seqtab) == 0) > length(sample.names) * 0.3) {
  message("⚠️ Too many samples failed merging. Switching to forward-only analysis...")
  seqtab <- makeSequenceTable(dadaFs)
}

# ----------------------------
# Chimera removal
# ----------------------------
message("🧹 Removing chimeras...")
seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus",
                                    multithread=TRUE, verbose=TRUE)
cat("✅ Fraction of non-chimeric reads: ",
    sum(seqtab.nochim)/sum(seqtab), "\n")

# ----------------------------
# Track reads through pipeline
# ----------------------------
message("📊 Tracking reads through pipeline...")
getN <- function(x) sum(getUniques(x))
track <- cbind(out,
               sapply(dadaFs, getN),
               sapply(dadaRs, getN),
               sapply(mergers, getN),
               rowSums(seqtab.nochim))
colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track) <- sample.names
head(track)

# Save chimera-free ASV table
saveRDS(seqtab.nochim, file.path(path, "seqtab_nochim.rds"))
message("💾 Saved ASV table: seqtab_nochim.rds")

# ----------------------------
# Taxonomic assignment
# ----------------------------
message("📖 Assigning taxonomy...")
silva_train <- "/home/bioinfo/bioinfo/stool_samples/databases/silva_nr99_v138.1_train_set.fa.gz"
silva_species <- "/home/bioinfo/bioinfo/stool_samples/databases/silva_species_assignment_v138.1.fa.gz"

taxa <- assignTaxonomy(seqtab.nochim, silva_train, multithread=TRUE)
taxa <- addSpecies(taxa, silva_species)

# ----------------------------
# Build phyloseq object
# ----------------------------
message("🧬 Building phyloseq object...")
otu_table_phyloseq <- otu_table(seqtab.nochim, taxa_are_rows = FALSE)
tax_table_phyloseq <- tax_table(as.matrix(taxa))

meta <- read.csv("/home/bioinfo/bioinfo/stool_samples/data/baseline/selected_fastq/samples_metadata.csv",
                 row.names=1)
sample_data_phyloseq <- sample_data(meta)

physeq_obj <- phyloseq(otu_table_phyloseq, tax_table_phyloseq, sample_data_phyloseq)

# ----------------------------
# Remove unwanted taxa
# ----------------------------
message("🧹 Removing chloroplast and mitochondrial reads...")
physeq_obj <- subset_taxa(physeq_obj, !Order=="Chloroplast" & !Family=="Mitochondria")

# Rename ASVs
new.names <- paste0("ASV", seq(ntaxa(physeq_obj)))
taxa_names(physeq_obj) <- new.names

# ----------------------------
# Save final Phyloseq object
# ----------------------------
saveRDS(physeq_obj, file.path(path, "phyloseq_final.rds"))
message("✅ Pipeline complete. Final phyloseq object saved as phyloseq_final.rds")

physeq_obj

