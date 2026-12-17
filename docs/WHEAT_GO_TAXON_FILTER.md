# Wheat GO filtering and source recovery

The v2.0.0 taxon table covered all 15,411 GO IDs observed in unfiltered
mammalian projections, but only 10,006 of 14,157 valid wheat terms. The
release checks coverage against the entire annotation before enrichment.
The GO 2024-09-08 snapshot is unchanged.

## Policy

- The compatibility statuses are TaeGO derivations, not labels published by GO.
  Resolve NCBI taxon ancestry and grouping unions in the
  [GO imports](https://release.geneontology.org/2024-09-08/ontology/imports/).
  Check positive in_taxon requirements and never_in_taxon exclusions for
  Triticum aestivum (4565). Verify the existing projection statuses.
- For wheat enrichment, exclude only BLOCK_IN_TAXON terms with a positive
  RO:0002162 restriction to Metazoa (33208) or its descendants. Match IDs,
  never names. Remove individual gene–GO pairs after ancestor expansion.
  Compatible ancestors may remain even when their only child input was excluded.
  Report other wheat conflicts in the CSV without discarding plant evidence.
  Retention does not establish that the process occurs in wheat.
- The projection workflow separately allows only ALLOW and ALLOW_NO_CONSTRAINT.
  Missing classification is an error, not equivalent to no restriction.

## Frozen regression

The union exclusion list has 2,115 terms, of which 1,062 occur in wheat.
Compared with v2.0.0, 236 more terms are excluded (2,770 pairs). 6,159,480
pairs in 90,331 genes remain. The 5,722-ID fixture maps 2,024 IDs and has
5,049 hits, including 8 significant terms under standard BH and 17 under
hit-only BH. This fixture tests regression, not biological accuracy.

## Rebuild

Use Python 3.10+, extracted GO.db 3.20.0 GO.sqlite, three official imports
named in tools/build_taxon.py and the original v2.0.0 annotation. The latter
is available under the installed share/taego/2.0.0/data directory. Raw
six-source and OMA caches belong to the development archive. The source
checkout alone does not contain those inputs. Run from the repository root:

    python3 tools/build_taxon.py imports GO.sqlite data/wheat_union6_propagated_gene2go.tsv regenerated
    diff regenerated/wheat_plant_taxon_audit_2024-09-08.tsv data/wheat_plant_taxon_audit_2024-09-08.tsv
    diff regenerated/wheat_animal_exclusive_go_2024-09-08.tsv data/wheat_animal_exclusive_go_2024-09-08.tsv
    python3 tools/trace_sources.py all6_sources_gene2go.tsv GO.sqlite data/wheat_union6_propagated_gene2go.tsv recovered
    python3 tools/check_oma.py oma
    cp recovered/origins.bin.gz data/
    python3 tools/build_installer.py dist

The source index is a gzip stream of two unsigned bytes per original row:
input and ancestor masks, with bits 0–5 in order IWGSC, InterPro, eggNOG,
RiceHom, AtHom, MaizeHom. A term may have both kinds of support. An input
term is not necessarily a direct experiment. Do not reorder the original
table. The R script pins both SHA256 values. For byte-identical packaged
resources use the release data files; compression versions can affect hashes.
The trace tool also writes the excluded input-to-ancestor relationships and
source counts. Source supports overlap and should not be summed.
