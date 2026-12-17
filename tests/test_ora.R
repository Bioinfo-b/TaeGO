source("scripts/ora.R")
for (p in list.files("scripts",pattern="[.]R$",full.names=TRUE)) parse(file=p)
opts <- list(scope="standard",min=2,max=2)
# Six in the background; A hits both draws, B and C have no hits.
z <- function(fg,bg,settings=opts) ora_aspect(letters[1:7],c("A","A","B","B","C","C","D"),
    c(A="first",B="second",C="third",D="other"),fg,bg,"BP",settings)
res <- z(c("a","b","g"),letters[1:6])
stopifnot(res$audit$eligible==3,res$audit$zero_hit==2,res$rows$N==6,res$rows$n==2,
          abs(res$rows$pvalue-1/15)<1e-10,abs(res$rows$p.adjust-3/15)<1e-10)
opts$scope <- "legacy"
stopifnot(abs(z(c("a","b"),letters[1:6])$rows$p.adjust-1/15)<1e-10,
          z("z",letters)$audit$status=="NO_MAPPED_FOREGROUND",
          z("a",character())$audit$status=="NO_BACKGROUND",
          z("g",letters)$audit$status=="NO_HITS",
          z("a","a")$audit$status=="NO_ELIGIBLE_TERMS")
fg <- data.frame(wheat_v21=c("a","a","b","b","g"),GO="A",
                 target_ensembl_gene=c("x","x","x","y","z"))
out <- donor_support(res$rows,fg,fg,c("a","b"))
stopifnot(out$donors_foreground==2, out$donors_background==3, out$max_donor_fraction==1,
          !out$single_donor)
cat("ORA_TEST=PASS\n")

local({
  f <- tempfile("TaeGO input space ")
  on.exit(unlink(f))
  writeLines(c("abc","abc"," "), f)
  d <- read_gene_list(f)
  stopifnot(d$duplicate_count==1L, identical(d$genes,"abc"))
  writeLines("abc", f)
  stopifnot(file_sha(f)=="edeaaff3f1774ad2888673770c6d64097e391bc362d7d6fb34982ddf0efd18cb",
            d$sha256!=file_sha(f))
})
cat("INPUT_TRACE=PASS\n")
