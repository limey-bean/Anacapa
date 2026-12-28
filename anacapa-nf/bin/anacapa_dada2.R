#!/usr/bin/env Rscript
# DADA2 denoising for one marker and one read type (Anacapa).
# Rewrite of Anacapa_db/scripts/dada2_unified_script.R.
#
#   anacapa_dada2.R --marker 12S --type paired  --min-length 196 --min-abundance 0 --threads 4 --seed 1 FILES...
#   anacapa_dada2.R --marker 12S --type forward ...                                              FILES...
#
# paired : FILES are <marker>__<sample>__paired_R1.fastq.gz / _R2 files. Writes
#          nochim_merged<M>.txt/.fasta and, with --unmerged, nochim_unmerged<M>.txt,
#          nochim_unmerged<M>F.fasta and nochim_unmerged<M>R.fasta
# forward / reverse : FILES are single_F / single_R files. Writes nochim_<type><M>.txt/.fasta
# Always writes <M>_<type>_read_tracking.tsv.
#
# Changes from the old script: any DADA2 >= 1.6; no package installs at run time;
# single reads are tabled from the denoised output (the old script tabled the
# dereplicated reads, so forward/reverse ASVs were never denoised); seeded;
# works with a single sample; sample names are not mangled by R.

suppressPackageStartupMessages({
  library(dada2)
  library(Biostrings)
})

args <- commandArgs(trailingOnly = TRUE)
opt <- list(marker = NULL, type = NULL, `min-length` = NULL, `min-abundance` = "0",
            threads = "1", seed = "1", unmerged = "true", `min-overlap` = "20", `max-mismatch` = "2",
            `max-ee` = "2", `min-len` = "10", legacy = "false")
files <- character(0)
i <- 1
while (i <= length(args)) {
  a <- args[i]
  if (startsWith(a, "--")) {
    opt[[substring(a, 3)]] <- args[i + 1]
    i <- i + 2
  } else {
    files <- c(files, a)
    i <- i + 1
  }
}
for (k in c("marker", "type")) if (is.null(opt[[k]])) stop("missing --", k)
marker <- opt$marker
type <- opt$type
threads <- as.integer(opt$threads)
min_abundance <- as.numeric(opt$`min-abundance`)
keep_unmerged <- tolower(opt$unmerged) %in% c("true", "1", "yes")
legacy <- tolower(opt$legacy) %in% c("true", "1", "yes")
set.seed(as.integer(opt$seed))
cat("dada2", as.character(packageVersion("dada2")), "| marker", marker, "| type", type, "\n")

sample_name <- function(f) {
  parts <- strsplit(basename(f), "__", fixed = TRUE)[[1]]
  parts[2]
}

as_list <- function(x, nm) {  # dada2 returns a bare object (not a list) for one sample
  if (inherits(x, "derep") || inherits(x, "dada")) x <- list(x)
  names(x) <- nm
  x
}

write_fasta <- function(names, seqs, file) {
  if (length(seqs) == 0) {
    file.create(file)
    return(invisible())
  }
  writeLines(paste0(">", names, "\n", seqs), file)
}

write_table <- function(df, file) {
  write.table(df, file = file, sep = "\t", quote = FALSE, row.names = FALSE)
}

rc <- function(x) as.character(reverseComplement(DNAStringSet(x)))

# seqtab: samples x sequences -> ASV table (one row per ASV) with abundance filter
asv_table <- function(seqtab, label) {
  if (ncol(seqtab) == 0) return(NULL)
  counts <- t(seqtab)
  df <- data.frame(sequence = rownames(counts), counts, check.names = FALSE, stringsAsFactors = FALSE)
  rownames(df) <- NULL
  df <- df[rowSums(counts) > min_abundance, , drop = FALSE]
  if (nrow(df) == 0) return(NULL)
  id <- paste0(label, "_", marker, "_", seq_len(nrow(df)))
  cbind(setNames(data.frame(id, stringsAsFactors = FALSE), paste0(label, "_", marker, "_seq_number")), df)
}

empty_outputs <- function() {
  if (type == "paired") {
    file.create(paste0("nochim_merged", marker, c(".txt", ".fasta")))
  } else {
    file.create(paste0("nochim_", type, marker, c(".txt", ".fasta")))
  }
}

files <- sort(files)
if (type == "paired") {
  fnFs <- files[grepl("__paired_R1\\.fastq\\.gz$", files)]
  fnRs <- files[grepl("__paired_R2\\.fastq\\.gz$", files)]
  samples <- vapply(fnFs, sample_name, "")
  if (!identical(unname(samples), unname(vapply(fnRs, sample_name, "")))) stop("R1 and R2 files do not match")
} else {
  fnFs <- files
  samples <- vapply(fnFs, sample_name, "")
}
samples <- unname(samples)
dir.create("filtered", showWarnings = FALSE)
filtF <- file.path("filtered", paste0(samples, "_F_filt.fastq.gz"))
filtR <- file.path("filtered", paste0(samples, "_R_filt.fastq.gz"))
max_ee <- as.numeric(opt$`max-ee`)
min_len <- as.integer(opt$`min-len`)

if (type == "paired") {
  filt <- filterAndTrim(fnFs, filtF, fnRs, filtR, minLen = min_len, maxN = 0, maxEE = c(max_ee, max_ee),
                        truncQ = 0, rm.phix = TRUE, compress = TRUE, matchIDs = TRUE, multithread = threads)
  ok <- file.exists(filtF) & file.exists(filtR)
} else {
  filt <- filterAndTrim(fnFs, filtF, minLen = min_len, maxN = 0, maxEE = max_ee,
                        truncQ = 0, rm.phix = TRUE, compress = TRUE, multithread = threads)
  ok <- file.exists(filtF)
}
track <- data.frame(sample = samples, input = filt[, 1], filtered = filt[, 2], stringsAsFactors = FALSE)
track_file <- paste0(marker, "_", type, "_read_tracking.tsv")

if (!any(ok)) {
  cat("No reads left after filtering\n")
  write_table(track, track_file)
  empty_outputs()
  quit(save = "no")
}
s_ok <- samples[ok]
errF <- learnErrors(filtF[ok], multithread = threads)
derepF <- as_list(derepFastq(filtF[ok]), s_ok)
dadaF <- as_list(dada(derepF, err = errF, multithread = threads), s_ok)
getN <- function(x) sum(getUniques(x))
track$denoised <- NA
track$denoised[ok] <- vapply(dadaF, getN, 0)

if (type != "paired") {
  # legacy: Anacapa 1.x tabled the dereplicated (not denoised) reads here
  seqtab <- if (legacy) makeSequenceTable(derepF) else makeSequenceTable(dadaF)
  nochim <- removeBimeraDenovo(seqtab, method = "consensus", multithread = threads)
  track$nochim <- NA
  track$nochim[ok] <- rowSums(nochim)[s_ok]
  tab <- asv_table(nochim, type)
  if (is.null(tab)) {
    empty_outputs()
  } else {
    write_table(tab, paste0("nochim_", type, marker, ".txt"))
    write_fasta(tab[[1]], tab$sequence, paste0("nochim_", type, marker, ".fasta"))
  }
  write_table(track, track_file)
  quit(save = "no")
}

errR <- learnErrors(filtR[ok], multithread = threads)
derepR <- as_list(derepFastq(filtR[ok]), s_ok)
dadaR <- as_list(dada(derepR, err = errR, multithread = threads), s_ok)
mergers <- mergePairs(dadaF, derepF, dadaR, derepR, returnRejects = TRUE,
                      minOverlap = as.integer(opt$`min-overlap`), maxMismatch = as.integer(opt$`max-mismatch`))
if (is.data.frame(mergers)) mergers <- setNames(list(mergers), s_ok)
accepted <- lapply(mergers, function(m) m[m$accept, , drop = FALSE])
track$merged <- NA
track$merged[ok] <- vapply(accepted, function(m) sum(m$abundance), 0)

if (sum(track$merged, na.rm = TRUE) > 0) {
  seqtab <- makeSequenceTable(accepted)
  nochim <- removeBimeraDenovo(seqtab, method = "consensus", multithread = threads)
  track$merged_nochim <- NA
  track$merged_nochim[ok] <- rowSums(nochim)[s_ok]
  tab <- asv_table(nochim, "merged")
} else {
  tab <- NULL
}
if (is.null(tab)) {
  file.create(paste0("nochim_merged", marker, c(".txt", ".fasta")))
} else {
  write_table(tab, paste0("nochim_merged", marker, ".txt"))
  write_fasta(tab[[1]], tab$sequence, paste0("nochim_merged", marker, ".fasta"))
}

# Pairs that did not merge. As in Anacapa, keep only those whose F + R length is
# shorter than --min-length (the amplicon is too long for the reads to overlap);
# longer pairs should have merged and are treated as errors.
if (keep_unmerged) {
  min_length <- as.numeric(opt$`min-length`)
  rows <- list()
  for (s in s_ok) {
    m <- mergers[[s]]
    m <- m[!m$accept, , drop = FALSE]
    if (nrow(m) == 0) next
    seqF <- dadaF[[s]]$sequence[m$forward]
    seqR <- dadaR[[s]]$sequence[m$reverse]
    rows[[s]] <- data.frame(sample = s, seqF = seqF, seqR = seqR, abundance = m$abundance,
                            stringsAsFactors = FALSE)
  }
  um <- do.call(rbind, rows)
  track$unmerged_kept <- NA
  track$unmerged_kept[ok] <- 0
  if (!is.null(um) && nrow(um) > 0) {
    um <- um[nchar(um$seqF) + nchar(um$seqR) < min_length, , drop = FALSE]
  }
  if (!is.null(um) && nrow(um) > 0) {
    # chimera check on F + spacer + rc(R), as in Anacapa
    spacer <- "AAAAAAAAAATTCTTAAAAAAAAAA"
    um$joined <- paste0(um$seqF, spacer, rc(um$seqR))
    agg <- tapply(um$abundance, list(um$joined, um$sample), sum)
    agg[is.na(agg)] <- 0
    seqtab_um <- matrix(t(agg), nrow = ncol(agg), dimnames = list(colnames(agg), rownames(agg)))
    storage.mode(seqtab_um) <- "integer"
    nochim_um <- removeBimeraDenovo(seqtab_um, method = "consensus", multithread = threads)
    full <- matrix(0L, nrow = length(s_ok), ncol = ncol(nochim_um), dimnames = list(s_ok, colnames(nochim_um)))
    full[rownames(nochim_um), ] <- nochim_um
    track$unmerged_kept[ok] <- rowSums(full)[s_ok]
    tab_um <- asv_table(full, "unmerged")
    if (!is.null(tab_um)) {
      parts <- strsplit(tab_um$sequence, spacer, fixed = TRUE)
      tab_um$sequenceF <- vapply(parts, `[`, "", 1)
      tab_um$sequenceR <- rc(vapply(parts, `[`, "", 2))  # back to the orientation the R read was sequenced in
      tab_um$sequence <- NULL
      tab_um <- tab_um[, c(1, ncol(tab_um) - 1, ncol(tab_um), 2:(ncol(tab_um) - 2))]
      write_table(tab_um, paste0("nochim_unmerged", marker, ".txt"))
      write_fasta(tab_um[[1]], tab_um$sequenceF, paste0("nochim_unmerged", marker, "F.fasta"))
      write_fasta(tab_um[[1]], tab_um$sequenceR, paste0("nochim_unmerged", marker, "R.fasta"))
    }
  }
}
write_table(track, track_file)
