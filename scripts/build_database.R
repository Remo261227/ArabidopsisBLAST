# Build the local TAIR10.1 BLAST database, annotation cache and demo example.
#
# Usage:
#   Rscript scripts/build_database.R [genome.fna] [genome.gff]
# Or set environment variables ATH_GENOME_FASTA and ATH_GENOME_GFF.
#
# Requires: Biostrings, NCBI BLAST+ (makeblastdb on PATH or BLAST_BIN set).

suppressPackageStartupMessages(library(Biostrings))

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
root <- if (length(file_arg)) {
  normalizePath(file.path(dirname(sub("^--file=", "", file_arg[1])), ".."), winslash = "/", mustWork = FALSE)
} else normalizePath(getwd(), winslash = "/", mustWork = FALSE)

args <- commandArgs(trailingOnly = TRUE)
fna <- if (length(args) >= 1) args[1] else Sys.getenv("ATH_GENOME_FASTA", "")
gff <- if (length(args) >= 2) args[2] else Sys.getenv("ATH_GENOME_GFF", "")
if (!nzchar(fna) || !nzchar(gff)) {
  stop("请提供基因组 FASTA 和 GFF：Rscript scripts/build_database.R <genome.fna> <genome.gff>\n或者设置 ATH_GENOME_FASTA / ATH_GENOME_GFF。")
}
if (!file.exists(fna)) stop("找不到 FASTA：", fna)
if (!file.exists(gff)) stop("找不到 GFF：", gff)

makeblastdb <- function() {
  env <- Sys.getenv("BLAST_BIN", "")
  exe_name <- paste0("makeblastdb", if (.Platform$OS.type == "windows") ".exe" else "")
  if (nzchar(env) && file.exists(file.path(env, exe_name))) return(file.path(env, exe_name))
  found <- Sys.which("makeblastdb")
  if (nzchar(found)) return(unname(found))
  candidates <- c("D:/Program Files/TBtool/TBtools/bin", "/usr/local/bin", "/usr/bin")
  hit <- file.path(candidates, exe_name)
  hit <- hit[file.exists(hit)]
  if (length(hit)) return(hit[1])
  stop("未找到 makeblastdb。请把 BLAST+ 加入 PATH，或设置 BLAST_BIN。")
}

dir.create(file.path(root, "db", "ath_genome"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(root, "db", "custom"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(root, "data"), recursive = TRUE, showWarnings = FALSE)

cat("Reading genome FASTA...\n")
dna <- readDNAStringSet(fna)
ids <- sub("\\s.*$", "", names(dna))
desc <- sub("^\\S+\\s*", "", names(dna))
lens <- data.frame(id = ids, desc = desc, length = width(dna), stringsAsFactors = FALSE)
saveRDS(lens, file.path(root, "db", "ath_lengths.rds"))
names(dna) <- ids

cat("Building BLAST database with makeblastdb...\n")
db_prefix <- file.path(root, "db", "ath_genome", "ref")
status <- system2(makeblastdb(),
  args = c("-in", shQuote(fna), "-dbtype", "nucl", "-parse_seqids",
           "-blastdb_version", "4", "-out", shQuote(db_prefix)),
  stdout = TRUE, stderr = TRUE)
cat(status, sep = "\n")
if (!file.exists(paste0(db_prefix, ".nsq")) && !file.exists(paste0(db_prefix, ".nhr"))) {
  stop("makeblastdb 未生成索引文件，请查看上面的输出。")
}

cat("Parsing GFF gene features...\n")
con <- file(gff, "r"); on.exit(close(con))
genes <- list(); n <- 0L; cds <- list()
repeat {
  lines <- readLines(con, n = 200000, warn = FALSE)
  if (!length(lines)) break
  lines <- lines[!startsWith(lines, "#")]
  if (!length(lines)) next
  f <- strsplit(lines, "\t", fixed = TRUE)
  keep <- vapply(f, length, integer(1)) >= 9L
  f <- f[keep]
  type <- vapply(f, `[`, character(1), 3L)
  gi <- which(type == "gene")
  if (length(gi)) {
    g <- f[gi]
    seqid <- vapply(g, `[`, character(1), 1L)
    lo <- as.integer(vapply(g, `[`, character(1), 4L))
    hi <- as.integer(vapply(g, `[`, character(1), 5L))
    strand <- vapply(g, `[`, character(1), 7L)
    attr <- vapply(g, `[`, character(1), 9L)
    geta <- function(a, key) {
      m <- regexpr(paste0("(^|;)", key, "="), a)
      ifelse(m > 0, sub(paste0("^.*(^|;)", key, "=([^;]*).*$"), "\\2", a), NA_character_)
    }
    locus <- geta(attr, "locus_tag")
    locus[is.na(locus)] <- sub("^gene-", "", geta(attr, "ID")[is.na(locus)])
    sym <- geta(attr, "gene")
    nm <- geta(attr, "Name")
    symbol <- ifelse(!is.na(sym) & sym != locus, sym, ifelse(!is.na(nm) & nm != locus, nm, ""))
    genes[[length(genes) + 1L]] <- data.frame(id = seqid, name = locus, acc = symbol,
      strand = strand, lo = lo, hi = hi, stringsAsFactors = FALSE)
    n <- n + length(gi)
    cat("  gene lines:", n, "\n")
  }
  ci <- which(type == "CDS")
  if (length(ci)) {
    g <- f[ci]
    attr <- vapply(g, `[`, character(1), 9L)
    lt <- ifelse(grepl("locus_tag=", attr), sub("^.*locus_tag=([^;]*).*$", "\\1", attr), NA_character_)
    keep_cds <- !is.na(lt) & lt == "AT1G01010"
    if (any(keep_cds)) {
      g <- g[keep_cds]
      cds[[length(cds) + 1L]] <- data.frame(seqid = vapply(g, `[`, character(1), 1L),
        lo = as.integer(vapply(g, `[`, character(1), 4L)),
        hi = as.integer(vapply(g, `[`, character(1), 5L)),
        strand = vapply(g, `[`, character(1), 7L), stringsAsFactors = FALSE)
    }
  }
}
genes <- do.call(rbind, genes)
cat("Genes:", nrow(genes), "\n")
saveRDS(genes, file.path(root, "db", "ath_genes.rds"))

cat("Building demo example AT1G01010...\n")
cds <- do.call(rbind, cds); cds <- cds[order(cds$lo), ]
pieces <- character(nrow(cds))
for (i in seq_len(nrow(cds))) pieces[i] <- as.character(subseq(dna[[cds$seqid[1]]], cds$lo[i], cds$hi[i]))
cdsseq <- paste(pieces, collapse = "")
if (cds$strand[1] == "-") cdsseq <- as.character(reverseComplement(DNAString(cdsseq)))
prot <- as.character(translate(DNAString(cdsseq), if.fuzzy.codon = "X"))
prot_clean <- sub("\\*$", "", prot)
cat("CDS length:", nchar(cdsseq), " Protein length:", nchar(prot_clean), "\n")
saveRDS(list(cds = cdsseq, protein = prot_clean), file.path(root, "data", "example_AT1G01010.rds"))
cat("Done.\n")