# Wheat source evidence and rebuild limits

The input is a frozen annotation, not a live sequence search. Counts below
refer to the archived concatenation before GO.db expansion and filtering.
Rows can overlap between sources. Source membership is not evidence strength.

| Source | Wheat genes | Rows | Retained upstream output and verified extraction |
|---|---:|---:|---|
| IWGSC | 63,251 | 157,677 | RefSeq v2.1 CSV: f.type = Gene Ontology; g2.identifier and f.name |
| InterPro | 74,519 | 240,581 | InterProScan 5.76-107.0 TSV field 14; extract GO IDs |
| eggNOG | 37,070 | 2,112,240 | eggNOG-mapper annotations field 10 (GOs); split GO IDs |
| RiceHom | 54,025 | 311,481 | IRGSP-1.0, archived rice GO and wheat_rice.one2one |
| AtHom | 18,695 | 177,127 | TAIR10, archived Arabidopsis GO and wheat_arabidopsis.one2one |
| MaizeHom | 58,146 | 939,370 | maize-GAMER B73 v4, Zm00001d IDs and wheat_maize.one2one |

## What is evidenced

The two sequence annotation programs read wheat_clean2.fa. Strip transcript
suffixes for comparison at the gene level. The InterProScan log reports
129,714 unique sequences; this is not a count of genes with GO. The June
protocol reports --goterms --iprlookup for InterProScan, eggNOG-mapper
2.1.13, eggNOG DB 5.0.2 and DIAMOND 2.0.11. The actual mapper command
specified protein input and 36 CPUs; the logged DIAMOND blastp stage used
--sensitive --iterate -e 0.001 --top 3 and format 6 with qcovhsp and scovhsp.
No explicit plant-only taxonomic scope appears in the logged mapper command.
Do not equate protein query species with the taxonomic scope of transferred GO.

The June protocol reports GeneTribe core -e 1e-5 -b 75. These also match
[documented defaults](https://chenym1.github.io/genetribe/tutorial/homoinfer.html);
-b is a BSR-based score threshold, not percent identity. The execution
command has not been independently recovered. The protocol mentioned both
RBH and SBH, but all retained forward one2one rows are labelled RBH, match
the corresponding RBH files byte for byte, and the SBH files are empty.

| Wheat to | Query rows | Distinct targets | Targets with projected GO | Reverse one2one rows | Matching reverse one2one pairs |
|---|---:|---:|---:|---:|---:|
| Rice | 64,425 | 17,453 | 14,339 | 86 | 77 |
| Arabidopsis | 18,790 | 5,296 | 5,272 | 112 | 100 |
| Maize | 59,339 | 17,255 | 17,114 | 147 | 122 |

Each forward query has a single target, but many queries share a target.
All projected wheat genes occur in the corresponding forward file; no
two wheat genes with the same donor disagree on that source's GO set.
These checks do not establish reciprocal best alignment or orthology.
The reverse one2one and one2many files together contain all forward
pairs: rice 64,425/64,425, Arabidopsis 18,790/18,790 and maize 59,339/59,339.
This measures agreement between retained files, not independent validation
of the underlying sequence search. The one2many files are used only for
this check; they add no GO projection edges.

The audit reconstructed all six sets from the upstream outputs listed
above, with zero extra and zero missing gene-GO pairs for each source.
The six archived TSVs also matched the source-specific two-column streams
from the original concatenation byte for byte (3,938,476 labelled rows
before cross-source deduplication). This check preceded GO propagation.

The inspected archive contains a nonempty wheat_maize.blast. Its reverse
.blast was empty and the reverse .blast2 starts with a LAST version header.
Rice and Arabidopsis raw BLAST outputs were not located in the inventory.
Sequence-level replay is unverified. No mappings are discarded on this basis.
The mammal workflow uses direct OMA, independent of the plant relay labels.

## Verification

Use the historical project root as PROJECT. Requires Python 3.10+.
Run from the matching source checkout. This is a developer check; the inputs
are not required for end-user enrichment.

    python3 tools/check_six_sources.py "$PROJECT/03_annotation/merged/all6_sources_gene2go.tsv" "$PROJECT/02_homology/input" --project "$PROJECT"

Without --project, check the pinned merged file, source counts and consistency
of six directional mapping files. With --project, independently parse the six
retained upstream outputs and compare unordered gene-GO sets in both
directions against the labelled concatenation and the separated files.
The maize check starts at the v4 donor table, not at original GAMER models.
A difference may reflect parsing, identifiers or missing archived inputs.
Review it before changing a public annotation. No alignments are rerun.
See [downstream reconstruction](WHEAT_GO_TAXON_FILTER.md).
