# TaeGO 2.1.0 Methods and Evidence Contract

## 1. Overview

TaeGO is a wheat-focused Gene Ontology enrichment framework for *Triticum aestivum* gene sets.

TaeGO provides two analysis modes:

1. wheat: functional enrichment using a wheat gene-to-GO annotation resource.
2. wheat-mammal: conserved functional projection from human or mouse functional knowledge to wheat genes through direct OMA orthology.

Both workflows perform final enrichment analysis in wheat gene space.

The methods described here define the scientific scope, annotation sources, statistical framework and interpretation boundaries of TaeGO 2.1.0.

For installation and command examples, see [INSTALL.md](INSTALL.md) and
[docs/USAGE.md](docs/USAGE.md). This document records the analysis contract;
it is not a substitute for the user-facing installation guide.

## 2. Wheat GO enrichment framework

The wheat workflow performs Gene Ontology over-representation analysis using a wheat-focused gene-to-GO annotation resource.

The analysis workflow:

1. Input wheat gene identifiers are processed and mapped to wheat functional annotations.
2. Gene-to-GO relationships are constructed in wheat gene space.
3. GO enrichment is performed using hypergeometric over-representation analysis.
4. Biological categories are reported separately for Biological Process, Molecular Function and Cellular Component.

## 3. Wheat functional annotation resource

TaeGO uses an expanded wheat annotation resource assembled from multiple traceable sources:

- IWGSC RefSeq v2.1 functional annotation.
- InterProScan-derived functional annotation.
- eggNOG-mapper functional annotation.
- Rice, maize and Arabidopsis GO information transferred through 1-to-its-best homolog mapping.

These sources are combined at the wheat gene-to-GO level before enrichment analysis.

The archived June protocol reports InterProScan 5.76-107.0, eggNOG-mapper
2.1.13 (eggNOG 5.0.2), rice IRGSP-1.0 and Arabidopsis TAIR10 (Ensembl
Plants r62), maize GAMER B73 RefGen v4, and GeneTribe best homologs
(archived forward rows labelled RBH only; multiple wheat queries can
share a donor). See [source audit and reconstruction limits](docs/SIX_SOURCES.md).
The six input tables
were not regenerated from sequence. Starting from their concatenation,
3,938,476 records yield 3,116,380 distinct pairs. Gene-level masks retain
overlapping source support. These are not six independent experiments.

## 4. GO term propagation

The frozen resource uses GO.db 3.20.0 BP, MF and CC ancestor maps, retaining
each input term and removing the synthetic 'all' node. This reproduces
the historical expansion; it is not a new traversal restricted to is_a
and part_of. Inputs may already contain inherited terms. Missing GO names or
ontology assignments are excluded. See [filtering and reconstruction](docs/WHEAT_GO_TAXON_FILTER.md).

## 5. Statistical framework

Use the tested gene universe for a custom background. For each ontology,
intersect it with genes having at least one retained annotation in that
ontology (N), then restrict the foreground to this universe (n). For each
term, count distinct background (M) and foreground (k) wheat genes.
Default size eligibility 5 <= M <= 1200 is a historical choice, not a
universal biological cutoff. Set bounds before viewing results. The
one-sided probability is stats::phyper(k-1, M, N-M, n, lower.tail=FALSE).

Apply Benjamini-Hochberg within each ontology per species and evidence
view. Standard mode includes zero overlaps at P=1 via p.adjust(n=m),
where m counts all eligible terms. Legacy mode adjusts only hits and
can be anticonservative. It does not restore historical annotations.
CSV files report positive hits; use adjusted P < 0.05. The auxiliary
qvalue estimate (lambda 0.05) may be unavailable and is not a decision
criterion. Separate analyses do not control pooled FDR. No correction
for LD, gene length or correlated homoeologs is implied.

## 6. Wheat-mammal conserved functional projection

The wheat-mammal workflow transfers conserved functional knowledge from experimentally studied mammalian species to wheat genes.

The workflow direction is:

    human/mouse functional knowledge
              ↓
       direct OMA orthology
              ↓
          wheat genes
              ↓
     wheat-space GO enrichment

The final enrichment analysis remains in wheat gene space. Mammalian genes are not used as the statistical testing unit.

Human and mouse are analyzed independently. Selecting both species does not merge their GO annotation spaces before statistical testing.

## 7. OMA orthology mapping

TaeGO uses direct OMA pairwise orthology as the primary animal-wheat relationship source.

OMA relationship types including 1:1, 1:n, m:1 and m:n are retained as relationship information rather than filtered by an artificial sequence identity or coverage threshold.

Supporting plant routes are retained as provenance information only. Relay relationships do not create direct wheat-mammal orthology.

The mapping output preserves orthology provenance and identifier relationships used during functional projection.

## 8. GO evidence handling

Human and mouse GO annotations are obtained from validated Bioconductor OrgDb resources.

The primary conserved-function projection uses experimentally supported evidence categories:

    IDA, IEP, IGI, IMP, IPI

Both modes use GOALL and EVIDENCEALL via Ensembl IDs in OrgDb 3.20.0;
terms may themselves be inherited. Experimental mode also excludes
GO:0005515. The evidence subset is informed by GO_REF:0000107; this
is not the GOA pipeline. allEvidence is a sensitivity analysis including
electronic evidence. Both exclude positive and negative wheat taxon conflicts.
Ambiguous Entrez bridges are counted, not eliminated. The number of donor
genes is reported separately. One donor may project to many wheat genes;
these are not independent demonstrations of conservation.

The evidence selection is designed to prioritize experimentally supported functional knowledge during projection.

## 9. Interpretation boundary

Animal-derived GO projection represents conserved functional annotation support for wheat genes.

These annotations should not be interpreted as direct evidence that wheat possesses species-specific mammalian phenotypes.

The strongest interpretations concern conserved molecular and cellular functions shared across species.

TaeGO does not introduce arbitrary biological filtering rules without documented methodological support.

## 10. Runtime and software references

TaeGO 2.1.0 specifies a reference R/Bioconductor runtime defined in environment.yml.

The environment file pins the principal runtime packages used for validation;
it is not a complete lockfile for every transitive package. Record
`taego info` with each analysis.

Core software components include:

- R stats for the hypergeometric tail and BH correction; qvalue for auxiliary estimates.
- GO.db for Gene Ontology hierarchy information.
- AnnotationDbi and organism annotation packages for functional annotation access.

## 11. References

- [GO taxon constraints](https://geneontology.org/docs/taxon-constraints/), [GO enrichment](https://geneontology.org/docs/go-enrichment-analysis/), [GO_REF:0000107](https://geneontology.org/GO_REF/0000107).
- [GeneTribe](https://doi.org/10.1016/j.molp.2020.09.019); [eggNOG-mapper v2](https://doi.org/10.1093/molbev/msab293); [InterPro2GO](https://www.ebi.ac.uk/GOA/InterPro2GO).
- [Benjamini & Hochberg 1995](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x); [Bourgon et al. 2010](https://pubmed.ncbi.nlm.nih.gov/20460310/).

- Yu G, Wang L-G, Han Y, He Q-Y. 2012. [clusterProfiler: an R Package for Comparing Biological Themes Among Gene Clusters](https://doi.org/10.1089/omi.2011.0118). *OMICS* 16:284-287.
- [Gene Ontology Consortium. Gene Ontology annotation and data resources](https://geneontology.org/docs/go-annotations/).
- Altenhoff AM et al. 2015. [The OMA orthology database in 2015: function predictions, better plant support, synteny view and other improvements](https://doi.org/10.1093/nar/gku1158). *Nucleic Acids Research* 43:D240-D249.
- Altenhoff AM et al. 2024. [OMA orthology in 2024](https://doi.org/10.1093/nar/gkad1020). *Nucleic Acids Research* 52:D513-D521.

The above references describe software, databases and comparative genomics resources used by TaeGO. TaeGO defines its own analysis workflow and functional projection framework.
