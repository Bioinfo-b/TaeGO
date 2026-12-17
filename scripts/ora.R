# One wheat gene is one observation. Size eligibility is fixed before looking
# at foreground overlaps. A zero overlap contributes P=1 to the standard BH family.
file_sha <- function(path) {
  got <- system2("sha256sum", stdin=normalizePath(path,mustWork=TRUE), stdout=TRUE)
  if (length(got)!=1L || !is.null(attr(got,"status")) ||
      !grepl("^[0-9a-f]{64}  -$",got)) stop("Failed to hash: ",path)
  substr(got,1,64)
}

check_sha <- function(path, expected) {
  if (file_sha(path)!=expected) stop("Unexpected resource: ",path)
  expected
}

read_gene_list <- function(path) {
  digest <- file_sha(path)
  raw <- readLines(path, warn=FALSE)
  if (digest!=file_sha(path)) stop("Input changed while reading: ",path)
  cleaned <- trimws(raw)
  cleaned <- cleaned[!is.na(cleaned) & nzchar(cleaned)]
  genes <- unique(cleaned)
  list(raw_count=length(raw), nonempty_count=length(cleaned),
       unique_count=length(genes), duplicate_count=length(cleaned)-length(genes),
       genes=genes, sha256=digest)
}

write_tsv <- function(x,path) {
  write.table(x, path, sep="\t", quote=FALSE, row.names=FALSE)
}

ora_options <- function() {
  scope <- Sys.getenv("TAEGO_ADJUST_SCOPE","standard")
  low <- as.integer(Sys.getenv("TAEGO_MIN_GS","5"))
  high <- as.integer(Sys.getenv("TAEGO_MAX_GS","1200"))
  if (!scope %in% c("standard","legacy") || is.na(low) || is.na(high) ||
      low < 1L || high < low) stop("Invalid adjustment scope or gene-set size range")
  list(scope=scope, min=low, max=high)
}

# Input vectors are the unique gene-GO pairs of one ontology.
ora_aspect <- function(genes, terms, titles, fore, bg, aspect, opts) {
  keep <- genes %in% bg
  genes <- genes[keep]
  terms <- terms[keep]
  universe <- unique(genes)
  N <- length(universe)
  n <- sum(universe %in% fore)
  ids <- sort(unique(terms))
  index <- match(terms,ids)
  hit <- genes %in% fore
  M <- tabulate(index,nbins=length(ids))
  k <- tabulate(index[hit],nbins=length(ids))
  eligible <- M>=opts$min & M<=opts$max
  active <- eligible & k>0L
  m <- sum(eligible)
  h <- sum(active)
  state <- if (!N) "NO_BACKGROUND" else if (!n) "NO_MAPPED_FOREGROUND" else
    if (!m) "NO_ELIGIBLE_TERMS" else if (!h) "NO_HITS" else "TESTED"
  audit <- data.frame(ONTOLOGY=aspect,N=N,n=n,eligible=m,hit=h,zero_hit=m-h,
                      adjustment=opts$scope,status=state)
  if (!h) return(list(rows=NULL,audit=audit))
  hit_genes <- split(genes[hit],terms[hit])
  ids <- ids[active]
  k <- k[active]
  M <- M[active]
  p <- stats::phyper(k-1,M,N-M,n,lower.tail=FALSE)
  standard <- stats::p.adjust(p,method="BH",n=m)
  legacy <- stats::p.adjust(p,method="BH")
  full <- opts$scope=="standard"
  q_input <- if (full) c(p,rep(1,m-h)) else p
  q <- tryCatch(qvalue::qvalue(q_input,lambda=0.05,pi0.method="bootstrap")$qvalues[seq_len(h)],
                error=function(e) rep(NA_real_,h))
  labels <- unname(titles[ids])
  if (anyNA(labels)) stop("Missing GO name in tested family")
  rows <- data.frame(ONTOLOGY=aspect, ID=ids, Description=labels,
      GeneRatio=paste(k,n,sep="/"), BgRatio=paste(M,N,sep="/"), pvalue=p,
      p.adjust=if (full) standard else legacy, qvalue=q, Count=k,
      geneID=unname(vapply(hit_genes[ids],paste,character(1),collapse="/")),
      N=N,n=n,M=M,k=k,FoldEnrichment=(k/n)/(M/N),eligible_terms=m,hit_terms=h,
      BH_standard=standard,BH_legacy=legacy,adjust_scope=opts$scope)
  list(rows=rows,audit=audit)
}

ora_all <- function(genes,terms,ontology,titles,fore,bg,prefix,opts) {
  parts <- lapply(c("BP","MF","CC"),function(aspect) {
    ii <- which(ontology==aspect)
    ora_aspect(genes[ii],terms[ii],titles,fore,bg,aspect,opts)
  })
  audit <- do.call(rbind,lapply(parts,"[[","audit"))
  write_tsv(audit,paste0(prefix,"_families.tsv"))
  result <- do.call(rbind,lapply(parts,"[[","rows"))
  if (is.null(result)) {
    message("No reportable hits; see ",prefix,"_families.tsv for the reason.")
    return(empty_result())
  }
  result[order(result$p.adjust,result$pvalue,result$ID),,drop=FALSE]
}

# Unique Ensembl donor contributions in the effective foreground. A gene
# supported by two donors contributes once to each donor, once to Count.
donor_support <- function(res, foreground_links, bg_links, fg) {
  res$donors_background <- res$donors_foreground <- integer(nrow(res))
  res$max_donor_fraction <- numeric(nrow(res))
  res$single_donor <- logical(nrow(res))
  res$source_ensembl <- character(nrow(res))
  if (!nrow(res)) return(res)
  idx <- match(bg_links$GO,res$ID)
  b <- unique(data.frame(i=idx, donor=bg_links$target_ensembl_gene)[!is.na(idx),])
  res$donors_background <- tabulate(b$i,nbins=nrow(res))
  x <- foreground_links[foreground_links$wheat_v21 %in% fg &
                       foreground_links$GO %in% res$ID,
                       c("GO","wheat_v21","target_ensembl_gene")]
  x <- unique(x)
  z <- split(x$target_ensembl_gene,x$GO)[res$ID]
  if (any(lengths(z)==0)) stop("Missing foreground donor for projected GO")
  res$donors_foreground <- unname(vapply(z,function(v) length(unique(v)),integer(1)))
  res$max_donor_fraction <- unname(vapply(z,function(v) max(table(v)),numeric(1))) / res$Count
  res$single_donor <- res$donors_foreground==1L
  res$source_ensembl <- unname(vapply(z,function(v) paste(sort(unique(v)),collapse=";"),character(1)))
  res
}
