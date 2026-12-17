#!/usr/bin/env Rscript
# ============================================================
# wheat_GO_enrichment.R
# TaeGO wheat module
# Hypergeometric ORA with explicit BH family + six-source wheat GO annotation
# ============================================================
# Annotation resource:
#   IWGSC official + InterProScan + eggNOG-mapper + GeneTribe
#   rice/maize/Arabidopsis 1-to-its-best homolog GO projections,
#   unified by GO ancestor propagation (true-path rule).
#
# Statistical settings retained from the archived TGT Single Sample
# calibration used for this project:
#   hypergeometric ORA; BP/MF/CC analysed separately; BH adjustment;
#   minGSSize=5; maxGSSize=1200; FDR<0.05.
#
# This is not an exact copy of TGT's historical annotation snapshot.
# ============================================================

suppressMessages({
  library(GO.db)
  library(dplyr)
  library(AnnotationDbi)
})

TAEGO_VERSION <- "2.1.0"
FDR_CUTOFF <- 0.05

get_script_dir <- function() {
  a <- commandArgs(FALSE)
  m <- grep("^--file=", a, value = TRUE)
  if (length(m) > 0) return(dirname(normalizePath(sub("^--file=", "", m[1]))))
  getwd()
}


empty_result <- function() {
  data.frame(
    ONTOLOGY = character(),
    ID = character(),
    Description = character(),
    GeneRatio = character(),
    BgRatio = character(),
    pvalue = numeric(),
    p.adjust = numeric(),
    qvalue = numeric(),
    Count = integer(),
    geneID = character(),
    N=integer(), n=integer(), M=integer(), k=integer(), FoldEnrichment=numeric(),
    eligible_terms=integer(), hit_terms=integer(), BH_standard=numeric(),
    BH_legacy=numeric(), adjust_scope=character(),
    stringsAsFactors = FALSE
  )
}

safe_version <- function(pkg) {
  if (requireNamespace(pkg, quietly = TRUE)) as.character(packageVersion(pkg)) else "MISSING"
}

write_kv_tsv <- function(path, keys, values) {
  df <- data.frame(metric = keys, value = as.character(values), stringsAsFactors = FALSE)
  write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE)
}

DIR <- get_script_dir()
source(file.path(DIR,"ora.R"))
opts <- ora_options()
MIN_GS <- opts$min
MAX_GS <- opts$max
DATA_DIR <- normalizePath(file.path(DIR, "..", "data"), mustWork = TRUE)
ANNOT_FILE <- file.path(DATA_DIR, "wheat_union6_propagated_gene2go.tsv")
ANIMAL_EXCLUSIVE_FILE <- file.path(DATA_DIR, "wheat_animal_exclusive_go_2024-09-08.tsv")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript wheat_GO_enrichment.R <foreground.txt> <output_prefix> [background.txt]")
}
fg_file <- args[1]
out_prefix <- args[2]
bg_file <- if (length(args) >= 3) args[3] else NA_character_

all_csv <- paste0(out_prefix, "_all.csv")
sig_csv <- paste0(out_prefix, "_sig.csv")
summary_tsv <- paste0(out_prefix, "_input_summary.tsv")
unmapped_txt <- paste0(out_prefix, "_unmapped_genes.txt")
metadata_tsv <- paste0(out_prefix, "_run_metadata.tsv")
animal_filter_summary_tsv <- paste0(out_prefix, "_animal_filter_summary.tsv")
animal_blocked_tsv <- paste0(out_prefix, "_animal_blocked_pairs.tsv")

cat("============================================\n")
cat("TaeGO wheat GO enrichment\n")
cat("Per-aspect ORA; six-source annotation\n")
cat("============================================\n")

audit_file <- file.path(DATA_DIR,"wheat_plant_taxon_audit_2024-09-08.tsv")
origin_file <- file.path(DATA_DIR,"origins.bin.gz")
audit_sha <- check_sha(audit_file,"019114804c9c5da2289e0e17949790486a9434686491538d5b4c863ed4e4d941")
block_sha <- check_sha(ANIMAL_EXCLUSIVE_FILE,"bd41d8803074652b5b2a86cb197e9ae77c9c63c051dfbd39e52b5498fe267db2")
ann_sha <- check_sha(ANNOT_FILE,"64aac2f8e67155afdcd20db252c793fbf653193dd67b945cc40a94905e14a8bc")
origin_sha <- check_sha(origin_file,"cdfd9970cd6071126c85600d1c74e24517e641c0e892e75d23ac21615908208c")
fg_info <- read_gene_list(fg_file)
fg <- fg_info$genes
cat("[1/6] Reading six-source propagated annotation...\n")
annot <- read.table(
  ANNOT_FILE,
  sep = "\t",
  quote = "",
  col.names = c("gene", "go"),
  stringsAsFactors = FALSE
)
raw_annotation_pairs <- nrow(annot)
raw_annotation_genes <- length(unique(annot$gene))
# Two bytes per frozen row: sources in the original input and sources via ancestors.
con <- gzfile(origin_file,"rb")
masks <- readBin(con, "raw", n=2L*nrow(annot)+1L)
close(con)
if (length(masks)!=2L*nrow(annot)) stop("Invalid provenance length")
ix <- which(annot$gene %in% fg)
sources <- c("IWGSC","InterPro","eggNOG","RiceHom","AtHom","MaizeHom")
lookup <- vapply(0:63, function(m) paste(sources[bitwAnd(m,2^(0:5))!=0],collapse=";"),character(1))
trace <- annot[ix,]
trace$input_sources <- lookup[as.integer(masks[2L*ix-1L])+1L]
trace$ancestor_sources <- lookup[as.integer(masks[2L*ix])+1L]
rm(masks,ix)
annot <- annot %>% distinct(gene,go)
cat(sprintf("      annotation: %d raw pairs, %d raw genes\n", raw_annotation_pairs, raw_annotation_genes))

cat("[2/6] Resolving GO namespaces and names...\n")
go_info <- AnnotationDbi::select(
  GO.db,
  keys = unique(annot$go),
  columns = c("ONTOLOGY", "TERM"),
  keytype = "GOID"
)
ns_map <- c(BP = "biological_process", MF = "molecular_function", CC = "cellular_component")
go_info$namespace <- ns_map[go_info$ONTOLOGY]
annot <- annot %>%
  left_join(go_info, by = c("go" = "GOID")) %>%
  dplyr::filter(!is.na(namespace)) %>%
  distinct(gene, go, .keep_all = TRUE)

if (!file.exists(ANIMAL_EXCLUSIVE_FILE)) {
  stop(
    "Required animal-exclusive GO resource is missing: ",
    ANIMAL_EXCLUSIVE_FILE,
    ". Refusing to run unfiltered wheat enrichment."
  )
}

cat("[3/6] Applying official animal-only GO taxon filter...\n")
animal_go <- read.delim(
  ANIMAL_EXCLUSIVE_FILE,
  header = TRUE,
  stringsAsFactors = FALSE,
  quote = "",
  comment.char = "",
  check.names = FALSE
)
required_animal_columns <- c(
  "GO", "GO_name", "status", "constraint_details", "go_release",
  "target_taxon", "animal_constraint_taxa", "animal_constraint_names",
  "filter_rule"
)
if (!all(required_animal_columns %in% names(animal_go))) {
  stop(
    "Animal-exclusive GO resource has an incompatible schema; found: ",
    paste(names(animal_go), collapse = ", ")
  )
}
if (anyDuplicated(animal_go$GO) > 0) {
  stop("Animal-exclusive GO resource contains duplicate GO identifiers.")
}
if (any(animal_go$status != "BLOCK_IN_TAXON")) {
  stop("Animal-exclusive GO resource contains a status other than BLOCK_IN_TAXON.")
}
if (any(animal_go$go_release != "2024-09-08") ||
    any(animal_go$target_taxon != "NCBITaxon:4565")) {
  stop("Animal-exclusive GO resource has an unexpected GO release or target taxon.")
}
if (any(animal_go$filter_rule != "BLOCK_IN_TAXON+RO:0002162+NCBI_animal_taxon")) {
  stop("Animal-exclusive GO resource contains an unsupported filter rule.")
}

audit <- read.delim(audit_file,quote="",comment.char="",stringsAsFactors=FALSE)
if (anyDuplicated(audit$GO) || !setequal(unique(annot$go),audit$GO) ||
    !setequal(intersect(animal_go$GO,audit$GO),audit$GO[audit$animal_exclusive==1L])) {
  stop("GO.db, plant coverage and animal constraints disagree; use the frozen versions.")
}
trace$wheat_status <- audit$status[match(trace$go,audit$GO)]
trace$decision <- ifelse(is.na(trace$wheat_status),"unresolved_GO",
                         ifelse(trace$go %in% animal_go$GO,"removed_animal","retained"))
animal_go_map <- animal_go %>%
  dplyr::select(
    GO, GO_name, constraint_details, animal_constraint_taxa,
    animal_constraint_names, filter_rule
  ) %>%
  distinct()

annot_with_animal_filter <- annot %>%
  left_join(animal_go_map, by = c("go" = "GO"), relationship = "many-to-one")

animal_blocked_pairs <- annot_with_animal_filter %>%
  dplyr::filter(!is.na(filter_rule)) %>%
  dplyr::select(
    gene, go, namespace, TERM, GO_name, constraint_details,
    animal_constraint_taxa, animal_constraint_names, filter_rule
  )

animal_filter_summary <- data.frame(
  metric = c(
    "annotation_pairs_before_go_db_filter",
    "annotation_genes_before_go_db_filter",
    "valid_go_pairs_after_go_db_filter",
    "valid_go_genes_after_go_db_filter",
    "animal_exclusive_pairs_removed",
    "animal_exclusive_genes_affected",
    "animal_exclusive_go_terms_removed",
    "pairs_retained_after_animal_filter",
    "genes_retained_after_animal_filter",
    "animal_filter_resource",
    "animal_filter_rule",
    "go_release",
    "target_taxon"
  ),
  value = c(
    raw_annotation_pairs,
    raw_annotation_genes,
    nrow(annot),
    length(unique(annot$gene)),
    nrow(animal_blocked_pairs),
    length(unique(animal_blocked_pairs$gene)),
    length(unique(animal_blocked_pairs$go)),
    nrow(annot_with_animal_filter) - nrow(animal_blocked_pairs),
    length(unique(annot_with_animal_filter$gene[is.na(annot_with_animal_filter$filter_rule)])),
    basename(ANIMAL_EXCLUSIVE_FILE),
    "BLOCK_IN_TAXON+RO:0002162+NCBI_animal_taxon",
    "2024-09-08",
    "NCBITaxon:4565"
  ),
  stringsAsFactors = FALSE
)
write.table(
  animal_filter_summary,
  animal_filter_summary_tsv,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
write.table(
  animal_blocked_pairs,
  animal_blocked_tsv,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

annot <- annot_with_animal_filter %>%
  dplyr::filter(is.na(filter_rule)) %>%
  dplyr::select(-GO_name, -constraint_details, -animal_constraint_taxa,
                -animal_constraint_names, -filter_rule)
annot_genes <- unique(annot$gene)
cat(sprintf(
  "      removed %d animal-exclusive pairs (%d genes; %d GO terms); retained %d pairs\n",
  nrow(animal_blocked_pairs),
  length(unique(animal_blocked_pairs$gene)),
  length(unique(animal_blocked_pairs$go)),
  nrow(annot)
))

cat("[4/6] Reading foreground/background...\n")
rm(annot_with_animal_filter)
if (!is.na(bg_file)) {
  bg_info <- read_gene_list(bg_file)
  bg_requested <- bg_info$genes
  bg <- intersect(bg_requested, annot_genes)
  bg_source <- "custom"
  bg_raw_count <- bg_info$raw_count
  bg_unique_count <- bg_info$unique_count
  cat(sprintf("      custom background: %d unique input; %d annotated genes\n",
              bg_info$unique_count, length(bg)))
} else {
  bg <- annot_genes
  bg_source <- "all_annotated_wheat_genes"
  bg_raw_count <- NA_integer_
  bg_unique_count <- length(bg)
  cat(sprintf("      default background: %d annotated genes\n", length(bg)))
}

fg_in <- intersect(fg, bg)
unmapped <- setdiff(fg, bg)
trace$in_effective_background <- trace$gene %in% bg
write_tsv(trace,paste0(out_prefix,"_foreground_sources.tsv"))
reason <- ifelse(endsWith(unmapped,"LC"),"LC_not_covered",
                 ifelse(unmapped %in% annot_genes,"outside_background",
                        ifelse(unmapped %in% trace$gene,"no_retained_GO","not_in_annotation")))
write_tsv(data.frame(gene=unmapped,reason=as.character(reason)),paste0(out_prefix,"_unmapped_reasons.tsv"))
if (any(endsWith(fg,"LC"))) message("LC IDs are not covered by this frozen annotation: ",sum(endsWith(fg,"LC")))
writeLines(unmapped, unmapped_txt, useBytes = TRUE)
write_kv_tsv(
  summary_tsv,
  c(
    "foreground_raw_lines", "foreground_nonempty", "foreground_unique",
    "foreground_duplicates_removed", "foreground_mapped_to_effective_background",
    "foreground_unmapped", "background_source", "background_raw_lines",
    "background_unique_input_or_default", "background_effective_annotated"
  ),
  c(
    fg_info$raw_count, fg_info$nonempty_count, fg_info$unique_count,
    fg_info$duplicate_count, length(fg_in), length(unmapped), bg_source,
    bg_raw_count, bg_unique_count, length(bg)
  )
)
cat(sprintf("      foreground: %d unique; %d mapped; %d unmapped\n",
            length(fg), length(fg_in), length(unmapped)))

write_kv_tsv(
  metadata_tsv,
  c(
    "taego_version", "module", "foreground_sha256", "background_sha256", "annotation_resource", "statistical_test",
    "multiple_testing", "correction_scope", "min_gene_set_size",
    "max_gene_set_size", "fdr_cutoff", "animal_filter",
    "animal_filter_resource", "animal_filter_rule", "target_taxon",
    "go_taxon_release","annotation_sha256","audit_sha256","filter_sha256","origins_sha256", "R", "qvalue", "GO.db", "dplyr",
    "AnnotationDbi"
  ),
  c(
    TAEGO_VERSION, "wheat", fg_info$sha256, if (is.na(bg_file)) "default" else bg_info$sha256,
    basename(ANNOT_FILE), "hypergeometric_ORA",
    "Benjamini-Hochberg", paste0("per_aspect_",opts$scope), MIN_GS,
    MAX_GS, FDR_CUTOFF, "official_GO_taxon_constraints_animal_only",
    basename(ANIMAL_EXCLUSIVE_FILE),
    "BLOCK_IN_TAXON+RO:0002162+NCBI_animal_taxon", "NCBITaxon:4565",
    "2024-09-08",ann_sha,audit_sha,block_sha,origin_sha,as.character(getRversion()),
    safe_version("qvalue"), safe_version("GO.db"), safe_version("dplyr"),
    safe_version("AnnotationDbi")
  )
)

cat(sprintf("[5/6] Enrichment (sets %d-%d, BH %s within BP/MF/CC)...\n",MIN_GS,MAX_GS,opts$scope))
res <- ora_all(annot$gene,annot$go,annot$ONTOLOGY,setNames(go_info$TERM,go_info$GOID),
               fg_in,bg,out_prefix,opts)
res$wheat_status <- audit$status[match(res$ID,audit$GO)]
res$wheat_conflict <- startsWith(res$wheat_status,"BLOCK_")
if (anyNA(res$wheat_status) || any(res$ID %in% animal_go$GO)) stop("Unexpected GO in wheat results")
cat("[6/6] Writing results...\n")
res_sig <- if (nrow(res) == 0) res else res %>% dplyr::filter(p.adjust < FDR_CUTOFF)
write.csv(res, all_csv, row.names = FALSE)
write.csv(res_sig, sig_csv, row.names = FALSE)

cat("============================================\n")
cat(sprintf("Completed: %d reported GO hits; %d significant at FDR<%.2f\n",
            nrow(res), nrow(res_sig), FDR_CUTOFF))
if (nrow(res) > 0) {
  cat(sprintf("  BP: %d (significant %d)\n", sum(res$ONTOLOGY == "BP"), sum(res_sig$ONTOLOGY == "BP")))
  cat(sprintf("  MF: %d (significant %d)\n", sum(res$ONTOLOGY == "MF"), sum(res_sig$ONTOLOGY == "MF")))
  cat(sprintf("  CC: %d (significant %d)\n", sum(res$ONTOLOGY == "CC"), sum(res_sig$ONTOLOGY == "CC")))
}
cat(sprintf("All results: %s\nSignificant results: %s\n", all_csv, sig_csv))
cat(sprintf(
  "Input summary: %s\nUnmapped genes: %s\nRun metadata: %s\nAnimal filter summary: %s\nAnimal blocked pairs: %s\n",
  summary_tsv, unmapped_txt, metadata_tsv, animal_filter_summary_tsv,
  animal_blocked_tsv
))
cat("============================================\n")
if (!length(fg_in)) stop("No mapped foreground genes; see unmapped reasons.")
