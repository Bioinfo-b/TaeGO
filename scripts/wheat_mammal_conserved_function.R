#!/usr/bin/env Rscript
# ============================================================
# TaeGO 2.1.0 Part B: animal-derived conserved-function GO projection to wheat
#
# Scientific question (restored from the original Part B design):
#   use detailed human/mouse GO knowledge to annotate orthologous wheat genes,
#   then perform GO over-representation analysis in WHEAT gene space.
#
# Primary mapping:
#   direct OMA wheat <-> human/mouse pairwise orthology only.
#   1:1, 1:n, m:1 and m:n are preserved as OMA relation types; relay routes
#   (rice/maize/Arabidopsis) are retained as provenance/support but do not
#   create or upgrade primary direct orthology.
#
# Primary GO-transfer evidence policy:
#   IDA, IEP, IGI, IMP, IPI; GO:0005515 excluded. These restrictions mirror
#   the experimentally supported source-annotation subset used by the GOA
#   orthology-projection reference GO_REF:0000107. TaeGO uses OMA rather than
#   Ensembl Compara and therefore does NOT claim to reproduce that pipeline.
#
# Reference analysis:
#   allEvidence keeps all OrgDb GOALL associations as a sensitivity/reference
#   output. Human and mouse are analysed independently.
#
# Enrichment framework:
#   wheat-space hypergeometric ORA, BP/MF/CC separate BH correction,
#   Defaults 5-1200. Standard BH includes eligible zero-hit terms.
#
# Usage (internal R interface):
#   Rscript wheat_mammal_conserved_function.R <foreground> <output_prefix>
#           [background|-] <human|mouse|both>
# ============================================================

suppressMessages({
  library(GO.db)
  library(dplyr)
  library(org.Hs.eg.db)
  library(org.Mm.eg.db)
  library(AnnotationDbi)
})

TAEGO_VERSION <- "2.1.0"
FDR_CUTOFF <- 0.05
GOA_PRIMARY_CODES <- c("IDA","IEP","IGI","IMP","IPI")
PROTEIN_BINDING_GO <- "GO:0005515"
TAXON_GO_RELEASE <- "2024-09-08"
TARGET_TAXON <- "NCBITaxon:4565"
TAXON_COMPATIBILITY_FILE <- "wheat_go_taxon_compatibility_2024-09-08.tsv"
TAXON_COMPATIBILITY_SHA256 <- "61cdf7c9ec918e8c35f32315a6863454f4f61d8d4384aefecc572c7710adf95e"
GO_COMPUTED_TAXON_CONSTRAINTS_SHA256 <- "9b1ee1894fb6abc1e784326ea7c6dece211263b7173e31d0544d78d15c935856"
GO_TAXON_GROUPINGS_SHA256 <- "648cb63eccfb0ffc89073f0c5659adbba1640f37cc39ea9a6255a36e5be4611f"
WHEAT_NCBI_TAXONOMY_SHA256 <- "e22f0f7b21aabcf71f5967848115eb18be1d8c0dce21de45cb2ef2d43d031571"

get_script_dir <- function() {
  a <- commandArgs(FALSE)
  m <- grep("^--file=", a, value=TRUE)
  if (length(m) > 0) return(dirname(normalizePath(sub("^--file=", "", m[1]))))
  getwd()
}


as_flag <- function(x) {
  toupper(trimws(as.character(x))) %in% c("1","TRUE","T","YES","Y")
}

split_semicolon_ids <- function(x) {
  if (is.na(x) || !nzchar(trimws(x))) return(character())
  ids <- trimws(unlist(strsplit(x, ";", fixed=TRUE)))
  unique(ids[nzchar(ids)])
}

safe_version <- function(pkg) {
  if (requireNamespace(pkg, quietly=TRUE)) as.character(packageVersion(pkg)) else "MISSING"
}

write_kv_tsv <- function(path, keys, values) {
  write.table(
    data.frame(metric=keys, value=as.character(values), stringsAsFactors=FALSE),
    path, sep="\t", quote=FALSE, row.names=FALSE
  )
}

empty_result <- function() {
  data.frame(
    ONTOLOGY=character(), ID=character(), Description=character(),
    GeneRatio=character(), BgRatio=character(), pvalue=numeric(),
    p.adjust=numeric(), qvalue=numeric(), Count=integer(), geneID=character(),
    N=integer(), n=integer(), M=integer(), k=integer(), FoldEnrichment=numeric(),
    eligible_terms=integer(), hit_terms=integer(), BH_standard=numeric(),
    BH_legacy=numeric(), adjust_scope=character(),
    stringsAsFactors=FALSE
  )
}

read_route_projection <- function(path) {
  raw <- read.table(path, header=TRUE, sep="\t", quote="", stringsAsFactors=FALSE,
                    check.names=FALSE, comment.char="")
  required <- c(
    "wheat_v21", "target_omaid", "target_ensembl_gene", "target_uniprot",
    "direct_present", "direct_rel_type", "rice_support", "rice_rel_type",
    "maize_support", "maize_rel_type", "arabidopsis_support",
    "arabidopsis_rel_type", "relay_support_n"
  )
  if (!all(required %in% colnames(raw))) {
    stop("Route-separated projection table has incompatible schema: ", basename(path))
  }

  ids <- lapply(raw$target_ensembl_gene, function(x) {
    values <- split_semicolon_ids(x)
    if (length(values)) values else ""
  })
  expanded <- raw[rep(seq_len(nrow(raw)), lengths(ids)),c(required,intersect("evidence_routes",names(raw)))]
  expanded$target_ensembl_gene <- unlist(ids,use.names=FALSE)
  for (col in c("direct_present","rice_support","maize_support","arabidopsis_support")) {
    expanded[[col]] <- as_flag(expanded[[col]])
  }
  if (!"evidence_routes" %in% names(expanded)) expanded$evidence_routes <- ""
  distinct(expanded)
}

get_animal_go <- function(orgdb,evidence_mode,keys_ens) {
  df <- AnnotationDbi::select(
    orgdb,
    keys=keys_ens,
    columns=c("GOALL","EVIDENCEALL","ONTOLOGYALL"),
    keytype="ENSEMBL"
  )
  df <- df[!is.na(df$ENSEMBL) & !is.na(df$GOALL) & !is.na(df$ONTOLOGYALL), ]
  g <- data.frame(
    target_ensembl_gene=df$ENSEMBL,
    GO=df$GOALL,
    EVIDENCE=df$EVIDENCEALL,
    ONTOLOGY=df$ONTOLOGYALL,
    stringsAsFactors=FALSE
  )

  if (evidence_mode == "experimental") {
    g <- g %>% dplyr::filter(EVIDENCE %in% GOA_PRIMARY_CODES, GO != PROTEIN_BINDING_GO)
  } else if (evidence_mode != "allEvidence") {
    stop("Unknown evidence mode: ", evidence_mode)
  }

  g %>% distinct()
}

build_projected_wheat_go <- function(route, animal_go) {
  # Only direct OMA pairwise orthology is used to create the primary annotation.
  # Relay routes are preserved in the provenance columns below but never create
  # primary projected annotations on their own.
  direct <- route %>%
    dplyr::filter(direct_present, nzchar(target_ensembl_gene)) %>%
    distinct()

  # Both inputs are already unique. Store row keys instead of copying every
  # UniProt string and route column across millions of background links.
  projected_full <- inner_join(
    data.frame(wheat_v21=direct$wheat_v21,target_ensembl_gene=direct$target_ensembl_gene,
               route_id=seq_len(nrow(direct))),
    data.frame(target_ensembl_gene=animal_go$target_ensembl_gene, GO=animal_go$GO,
               ONTOLOGY=animal_go$ONTOLOGY, annotation_id=seq_len(nrow(animal_go))),
    by="target_ensembl_gene",relationship="many-to-many")
  wheat_go <- projected_full %>%
    dplyr::select(wheat=wheat_v21, go=GO, ont=ONTOLOGY) %>%
    distinct()

  list(full=projected_full, wheat_go=wheat_go,direct=direct)
}

expand_foreground <- function(links,fg,direct,annotations) {
  i <- which(links$wheat_v21 %in% fg)
  ans <- cbind(direct[links$route_id[i],c("wheat_v21","target_ensembl_gene","target_omaid",
    "target_uniprot","direct_rel_type","rice_support","rice_rel_type","maize_support",
    "maize_rel_type","arabidopsis_support","arabidopsis_rel_type","relay_support_n","evidence_routes")],
    annotations[links$annotation_id[i],c("GO","EVIDENCE","ONTOLOGY")])
  rownames(ans) <- NULL
  ans
}

read_taxon_compatibility <- function(path) {
  if (!file.exists(path) || file.info(path)$size <= 0) {
    stop("Missing frozen taxon compatibility resource: ", path)
  }

  x <- read.table(
    path,
    header=TRUE,
    sep="\t",
    quote="",
    stringsAsFactors=FALSE,
    check.names=FALSE,
    comment.char=""
  )

  required <- c(
    "GO", "GO_name", "status", "constraint_details",
    "go_release", "target_taxon"
  )

  if (!all(required %in% colnames(x))) {
    stop("Frozen taxon compatibility resource has incompatible schema: ", path)
  }

  if (any(is.na(x$GO)) || any(!nzchar(trimws(x$GO)))) {
    stop("Frozen taxon compatibility resource contains empty GO identifiers")
  }

  if (anyDuplicated(x$GO)) {
    stop("Frozen taxon compatibility resource contains duplicate GO identifiers")
  }

  if (any(x$go_release != TAXON_GO_RELEASE)) {
    stop(
      "Frozen taxon compatibility resource GO release mismatch; expected ",
      TAXON_GO_RELEASE
    )
  }

  if (any(x$target_taxon != TARGET_TAXON)) {
    stop(
      "Frozen taxon compatibility resource target taxon mismatch; expected ",
      TARGET_TAXON
    )
  }

  supported_status <- c(
    "ALLOW",
    "ALLOW_NO_CONSTRAINT",
    "BLOCK_IN_TAXON",
    "BLOCK_NEVER_IN_TAXON"
  )

  bad_status <- unique(x$status[!(x$status %in% supported_status)])

  if (length(bad_status) > 0) {
    stop(
      "unsupported taxon compatibility status in frozen resource: ",
      paste(bad_status, collapse=",")
    )
  }

  x %>%
    dplyr::select(
      GO, GO_name, status, constraint_details, go_release, target_taxon
    ) %>%
    distinct()
}

apply_taxon_compatibility <- function(projected, compatibility) {
  allowed_status <- c("ALLOW","ALLOW_NO_CONSTRAINT")

  raw_go <- unique(c(
    as.character(projected$full$GO),
    as.character(projected$wheat_go$go)
  ))

  raw_go <- raw_go[
    !is.na(raw_go) &
    nzchar(trimws(raw_go))
  ]

  missing_go <- setdiff(raw_go, compatibility$GO)

  if (length(missing_go) > 0) {
    stop(
      "GO term(s) missing from frozen taxon compatibility resource: ",
      paste(head(sort(missing_go), 20), collapse=","),
      if (length(missing_go) > 20) " ..." else ""
    )
  }

  used_status <- compatibility$status[
    match(raw_go, compatibility$GO)
  ]

  bad_status <- unique(
    used_status[
      is.na(used_status) |
      !(used_status %in% c(
        "ALLOW",
        "ALLOW_NO_CONSTRAINT",
        "BLOCK_IN_TAXON",
        "BLOCK_NEVER_IN_TAXON"
      ))
    ]
  )

  if (length(bad_status) > 0) {
    stop(
      "unsupported taxon compatibility status encountered during projection"
    )
  }

  st <- compatibility$status[match(projected$full$GO,compatibility$GO)]
  annotated_full <- data.frame(taxon_status=st)
  annotated_wheat_go <- projected$wheat_go
  annotated_wheat_go$taxon_status <- compatibility$status[match(annotated_wheat_go$go,compatibility$GO)]
  if (anyNA(st) || anyNA(annotated_wheat_go$taxon_status)) stop("Missing GO compatibility")
  filtered_full <- projected$full[st %in% allowed_status,,drop=FALSE]
  filtered_wheat_go <- projected$wheat_go[annotated_wheat_go$taxon_status %in% allowed_status,,drop=FALSE]
  list(
    raw_full = projected$full,
    raw_wheat_go = projected$wheat_go,
    taxon_full = annotated_full,
    taxon_wheat_go = annotated_wheat_go,
    full = filtered_full,
    wheat_go = filtered_wheat_go
  )
}


build_taxon_filter_audit <- function(projected) {
  formal_status <- c(
    "ALLOW",
    "ALLOW_NO_CONSTRAINT",
    "BLOCK_IN_TAXON",
    "BLOCK_NEVER_IN_TAXON"
  )

  provenance_counts <- projected$taxon_full %>%
    dplyr::count(
      taxon_status,
      name = "projection_rows_with_provenance"
    )

  pair_counts <- projected$taxon_wheat_go %>%
    dplyr::group_by(taxon_status) %>%
    dplyr::summarise(
      projected_wheat_GO_pairs = dplyr::n(),
      projected_wheat_genes = dplyr::n_distinct(wheat),
      GO_terms = dplyr::n_distinct(go),
      .groups = "drop"
    )

  audit <- data.frame(
    taxon_status = formal_status,
    stringsAsFactors = FALSE
  ) %>%
    dplyr::left_join(
      provenance_counts,
      by = "taxon_status",
      relationship = "one-to-one"
    ) %>%
    dplyr::left_join(
      pair_counts,
      by = "taxon_status",
      relationship = "one-to-one"
    )

  count_columns <- c(
    "projection_rows_with_provenance",
    "projected_wheat_GO_pairs",
    "projected_wheat_genes",
    "GO_terms"
  )

  for (column in count_columns) {
    audit[[column]][is.na(audit[[column]])] <- 0L
    audit[[column]] <- as.integer(audit[[column]])
  }

  audit
}

run_wheat_space_ora <- function(wheat_go, foreground, background_requested=NULL,prefix) {
  if (nrow(wheat_go) == 0) return(list(all=empty_result(), background=character(), foreground=character()))

  annotated_wheat <- unique(wheat_go$wheat)
  bg_use <- if (is.null(background_requested)) annotated_wheat else intersect(background_requested, annotated_wheat)
  fg_use <- intersect(foreground, bg_use)

  go_name <- AnnotationDbi::select(GO.db,keys=unique(wheat_go$go),columns="TERM",keytype="GOID")
  res <- ora_all(wheat_go$wheat,wheat_go$go,wheat_go$ont,setNames(go_name$TERM,go_name$GOID),
                 fg_use,bg_use,prefix,opts)
  list(all=res, background=bg_use, foreground=fg_use)
}

write_result_pair <- function(res, all_path, sig_path) {
  sig <- if (nrow(res) == 0) res else res %>% dplyr::filter(!is.na(p.adjust), p.adjust < FDR_CUTOFF)
  write.csv(res, all_path, row.names=FALSE)
  write.csv(sig, sig_path, row.names=FALSE)
  nrow(sig)
}

DIR <- get_script_dir()
source(file.path(DIR,"ora.R"))
opts <- ora_options()
MIN_GS <- opts$min
MAX_GS <- opts$max
DATA_DIR <- normalizePath(file.path(DIR, "..", "data"), mustWork=TRUE)

TAXON_COMPATIBILITY_SHA256 <- check_sha(file.path(DATA_DIR,TAXON_COMPATIBILITY_FILE),TAXON_COMPATIBILITY_SHA256)
taxon_compatibility <- read_taxon_compatibility(
  file.path(DATA_DIR, TAXON_COMPATIBILITY_FILE)
)

args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript wheat_mammal_conserved_function.R <foreground> <output_prefix> [background|-] <human|mouse|both>")
}
fg_file <- args[1]
out_prefix <- args[2]
bg_arg <- if (length(args) >= 3) args[3] else "-"
target_arg <- if (length(args) >= 4) args[4] else "both"
if (!(target_arg %in% c("human","mouse","both"))) stop("target must be human, mouse, or both")
selected_targets <- if (target_arg == "both") c("human","mouse") else target_arg

fg_info <- read_gene_list(fg_file)
foreground <- fg_info$genes
if (bg_arg != "-" && nzchar(bg_arg)) {
  bg_info <- read_gene_list(bg_arg)
  background_requested <- bg_info$genes
  background_mode <- "custom"
} else {
  bg_info <- NULL
  background_requested <- NULL
  background_mode <- "all_wheat_genes_with_projected_GO_per_species_and_evidence_mode"
}

write_kv_tsv(
  paste0(out_prefix, "_input_summary.tsv"),
  c("foreground_raw_lines","foreground_nonempty","foreground_unique","foreground_duplicates_removed","background_mode"),
  c(fg_info$raw_count, fg_info$nonempty_count, fg_info$unique_count, fg_info$duplicate_count, background_mode)
)

write_kv_tsv(
  paste0(out_prefix, "_run_metadata.tsv"),
  c(
    "taego_version","module","foreground_sha256","background_sha256","dplyr","scientific_question","primary_mapping","relay_policy",
    "target_statistical_unit","projection_evidence_primary","projection_excluded_term_primary",
    "reference_evidence_mode","statistical_test","multiple_testing","correction_scope",
    "min_gene_set_size","max_gene_set_size","fdr_cutoff",
        "taxon_qc",
        "target_taxon",
        "go_taxon_release",
        "taxon_compatibility_file",
        "taxon_compatibility_sha256",
        "go_computed_taxon_constraints_sha256",
        "go_taxon_groupings_sha256",
        "wheat_ncbi_taxonomy_sha256",
        "targets",
    "R","qvalue","GO.db","org.Hs.eg.db","org.Mm.eg.db","AnnotationDbi"
  ),
  c(
    TAEGO_VERSION,"wheat-mammal",fg_info$sha256,
    if (is.null(bg_info)) "default" else bg_info$sha256,safe_version("dplyr"),
    "animal_GO_projected_to_orthologous_wheat_then_wheat_space_ORA",
    "direct_OMA_pairwise_orthologs","relay_support_only_not_primary_projection",
    "wheat_gene","IDA|IEP|IGI|IMP|IPI",PROTEIN_BINDING_GO,
    "allEvidence","hypergeometric_ORA","Benjamini-Hochberg",paste0("per_aspect_",opts$scope),
    MIN_GS,MAX_GS,FDR_CUTOFF,
        "enabled",
        TARGET_TAXON,
        TAXON_GO_RELEASE,
        TAXON_COMPATIBILITY_FILE,
        TAXON_COMPATIBILITY_SHA256,
        GO_COMPUTED_TAXON_CONSTRAINTS_SHA256,
        GO_TAXON_GROUPINGS_SHA256,
        WHEAT_NCBI_TAXONOMY_SHA256,
        paste(selected_targets, collapse = ","),
    as.character(getRversion()),safe_version("qvalue"),safe_version("GO.db"),
    safe_version("org.Hs.eg.db"),safe_version("org.Mm.eg.db"),safe_version("AnnotationDbi")
  )
)

any_mapped <- FALSE
for (species in selected_targets) {
  cat(sprintf("[%s] reading route-separated OMA mapping...\n", species))
  route_path <- file.path(DATA_DIR, sprintf("wheat_mammal_%s_routes.tsv", species))
  if (!file.exists(route_path)) {
    stop("Missing required route-separated mapping table: ", route_path,
         ". Restore the matching mammalian mappings before running this module.")
  }
  expected <- c(human="a3716ed8a4364258c8540b2a4f1538eeea4b43c5e1461555fec6db713d7b6cd5",
                mouse="6a2bb4d45e2e09c298cf55a9b401b5a897047003df4b52f83528fdc1754f6be1")
  route_sha <- check_sha(route_path,expected[[species]])
  route <- read_route_projection(route_path)
  orgdb <- if (species == "human") org.Hs.eg.db else org.Mm.eg.db

  donors <- unique(route$target_ensembl_gene[route$direct_present & nzchar(route$target_ensembl_gene)])
  keys_ens <- intersect(donors,keys(orgdb,keytype="ENSEMBL"))
  if (!length(keys_ens)) stop("No direct Ensembl IDs recognized by OrgDb")
  bridge <- AnnotationDbi::select(orgdb,keys=keys_ens,columns="ENTREZID",keytype="ENSEMBL")
  links <- unique(bridge[!is.na(bridge$ENTREZID),c("ENSEMBL","ENTREZID")])
  degree <- tabulate(match(links$ENSEMBL,donors),nbins=length(donors))
  write_tsv(data.frame(ENSEMBL=donors,entrez_count=degree,
                       status=ifelse(degree==0,"missing",ifelse(degree>1,"ambiguous","unique"))),
            sprintf("%s_%s_donor_bridge.tsv",out_prefix,species))

  # Mapping audit for the user's foreground preserves direct and relay evidence.
  mapping_audit <- route %>% dplyr::filter(wheat_v21 %in% foreground) %>% distinct()
  write.table(mapping_audit, sprintf("%s_%s_mapping_audit.tsv", out_prefix, species),
              sep="\t", quote=FALSE, row.names=FALSE)

  relay_only <- mapping_audit %>% dplyr::filter(!direct_present, relay_support_n > 0)
  write.table(relay_only, sprintf("%s_%s_relay_only.tsv", out_prefix, species),
              sep="\t", quote=FALSE, row.names=FALSE)

  for (evidence_mode in c("experimental","allEvidence")) {
    cat(sprintf("[%s/%s] projecting animal GO to wheat...\n", species, evidence_mode))
    animal_go <- get_animal_go(orgdb,evidence_mode,keys_ens)
    projected_raw <- build_projected_wheat_go(route, animal_go)
    projected <- apply_taxon_compatibility(
      projected_raw,
      taxon_compatibility
    )


    taxon_audit <- build_taxon_filter_audit(projected)

    write.table(
      taxon_audit,
      sprintf(
        "%s_%s_%s_taxon_filter_audit.tsv",
        out_prefix,
        species,
        evidence_mode
      ),
      sep="\t",
      quote=FALSE,
      row.names=FALSE
    )

    raw_projected_wheat_GO_pairs <- nrow(projected$raw_wheat_go)
    taxon_allowed_wheat_GO_pairs <- nrow(projected$wheat_go)

    taxon_block_in_taxon_wheat_GO_pairs <- sum(
      projected$taxon_wheat_go$taxon_status == "BLOCK_IN_TAXON"
    )

    taxon_block_never_in_taxon_wheat_GO_pairs <- sum(
      projected$taxon_wheat_go$taxon_status == "BLOCK_NEVER_IN_TAXON"
    )

    taxon_blocked_wheat_GO_pairs <-
      taxon_block_in_taxon_wheat_GO_pairs +
      taxon_block_never_in_taxon_wheat_GO_pairs

    foreground_projection_raw <- expand_foreground(projected$raw_full,foreground,projected_raw$direct,animal_go)

    write.table(
      foreground_projection_raw,
      sprintf(
        "%s_%s_%s_foreground_projected_gene2go_raw.tsv",
        out_prefix,
        species,
        evidence_mode
      ),
      sep="\t",
      quote=FALSE,
      row.names=FALSE
    )

    foreground_projection <- expand_foreground(projected$full,foreground,projected_raw$direct,animal_go)
    write.table(
      foreground_projection,
      sprintf("%s_%s_%s_foreground_projected_gene2go.tsv", out_prefix, species, evidence_mode),
      sep="\t", quote=FALSE, row.names=FALSE
    )

    prefix <- sprintf("%s_%s_%s",out_prefix,species,evidence_mode)
    ora <- run_wheat_space_ora(projected$wheat_go,foreground,background_requested,prefix)
    support <- projected$full[,c("GO","target_ensembl_gene")]
    if (!is.null(background_requested)) {
      support <- support[projected$full$wheat_v21 %in% ora$background,,drop=FALSE]
    }
    ora$all <- donor_support(ora$all,foreground_projection,support,ora$foreground)
    rm(support)
    any_mapped <- any_mapped || length(ora$foreground)>0
    if (!length(ora$foreground)) message(prefix,": no mapped foreground; not a negative test")
    all_path <- sprintf("%s_%s_%s_all.csv", out_prefix, species, evidence_mode)
    sig_path <- sprintf("%s_%s_%s_sig.csv", out_prefix, species, evidence_mode)
    n_sig <- write_result_pair(ora$all, all_path, sig_path)

    unmapped <- setdiff(foreground, ora$background)
    writeLines(unmapped, sprintf("%s_%s_%s_unmapped_genes.txt", out_prefix, species, evidence_mode), useBytes=TRUE)

    write_kv_tsv(
      sprintf("%s_%s_%s_summary.tsv", out_prefix, species, evidence_mode),
      c(
        "route_sha256","analysis_status","LC_input_count",
        "projection_rows_with_provenance",
        "raw_projection_rows_with_provenance",
        "raw_projected_wheat_GO_pairs",
        "taxon_allowed_wheat_GO_pairs",
        "taxon_blocked_wheat_GO_pairs",
        "taxon_block_in_taxon_wheat_GO_pairs",
        "taxon_block_never_in_taxon_wheat_GO_pairs",
        "projected_wheat_GO_pairs",
        "projected_wheat_genes",
        "effective_background_wheat_genes",
        "foreground_unique",
        "foreground_in_effective_background",
        "foreground_unmapped",
        "reported_GO_hits",
        "significant_GO_terms_FDR_lt_0.05"
      ),
      c(
        route_sha,if (!length(ora$foreground)) "NO_MAPPED_FOREGROUND" else if (!nrow(ora$all)) "NO_HITS" else "TESTED",
        sum(endsWith(foreground,"LC")),
        nrow(projected$full),
        nrow(projected$raw_full),
        raw_projected_wheat_GO_pairs,
        taxon_allowed_wheat_GO_pairs,
        taxon_blocked_wheat_GO_pairs,
        taxon_block_in_taxon_wheat_GO_pairs,
        taxon_block_never_in_taxon_wheat_GO_pairs,
        nrow(projected$wheat_go),
        length(unique(projected$wheat_go$wheat)),
        length(ora$background),
        length(foreground),
        length(ora$foreground),
        length(unmapped),
        nrow(ora$all),
        n_sig
      )
    )

    rm(projected,projected_raw,animal_go,foreground_projection,foreground_projection_raw)
    invisible(gc())
    cat(sprintf(
      "  %s/%s: projected wheat-GO=%d, effective background=%d, foreground=%d/%d, hits=%d, significant=%d\n",
      species,evidence_mode,taxon_allowed_wheat_GO_pairs,length(ora$background),
      length(ora$foreground),length(foreground),nrow(ora$all),n_sig
    ))
  }
}

if (!any_mapped) stop("No mapped foreground in any selected analysis; see summary tables.")
cat("TaeGO animal-derived wheat GO projection analysis completed.\n")
