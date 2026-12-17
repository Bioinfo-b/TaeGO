# 🌾 TaeGO

**TaeGO — Triticum aestivum Gene Ontology toolkit**

Release **v2.1.0** · Linux x86_64

[![Latest release](https://img.shields.io/github/v/release/Bioinfo-b/TaeGO?label=Latest%20release&sort=semver)](https://github.com/Bioinfo-b/TaeGO/releases/latest)
[![Platform](https://img.shields.io/badge/platform-Linux%20x86__64-informational)](https://github.com/Bioinfo-b/TaeGO)
[![Repository checks](https://github.com/Bioinfo-b/TaeGO/actions/workflows/repository-checks.yml/badge.svg)](https://github.com/Bioinfo-b/TaeGO/actions/workflows/repository-checks.yml)

TaeGO is a Linux command-line toolkit for Gene Ontology (GO) analysis of
*Triticum aestivum* gene sets. It keeps the final enrichment statistics in
wheat gene space and provides two workflows:

- **`taego wheat`** — wheat-focused GO enrichment using an expanded,
  provenance-traceable wheat annotation resource.
- **`taego wheat-mammal`** — projects experimentally supported human or mouse
  functional knowledge to wheat through direct OMA orthology, then performs
  enrichment in wheat gene space.

Human and mouse are analyzed independently when `--target both` is selected.

## Installation

### Quick install (Linux x86_64)

Use Bash with Git, curl, GNU coreutils, tar, gzip and micromamba available.
Run the block as a regular user in a writable directory with a **new**
checkout and environment name. It installs R and Bioconductor first, then
the analysis scripts and data from the [v2.1.0 installer](https://github.com/Bioinfo-b/TaeGO/releases/tag/v2.1.0).
The source archive alone lacks the full annotation and its source index.

```bash
(
  set -euo pipefail
  git clone --depth 1 --branch v2.1.0 https://github.com/Bioinfo-b/TaeGO.git TaeGO-2.1.0
  cd TaeGO-2.1.0
  pkg=TaeGO-2.1.0-Linux-x86_64.sh
  curl -fL --retry 4 --retry-all-errors --connect-timeout 30 -o "$pkg" \
    "https://github.com/Bioinfo-b/TaeGO/releases/download/v2.1.0/$pkg"
  sha256sum -c "$pkg.sha256"
  micromamba create -y -n taego-2.1.0 -f environment.yml
  micromamba run -n taego-2.1.0 bash scripts/install_bioc_data.sh
  micromamba run -n taego-2.1.0 bash "$pkg"
  micromamba run -n taego-2.1.0 taego -v
  micromamba run -n taego-2.1.0 taego validate
  micromamba run -n taego-2.1.0 taego doctor --strict
)
```

The tagged checkout already contains the checksum. Use curl 7.71+ for
`--retry-all-errors`. After a successful install, activate the environment
in a micromamba-initialized shell and confirm that `taego -v` reports **2.1.0**:

```bash
micromamba activate taego-2.1.0
command -v taego
taego -v
```

Alternatively, prefix each command with `micromamba run -n taego-2.1.0`.
See [INSTALL.md](INSTALL.md) for local files and shared installations.

**Statistical change:** standard BH now includes all eligible terms in each
ontology, including zero overlaps. Both workflows report both adjustments.
Use `--adjust-scope legacy` only for a comparison on the updated resources.
See [taxon filtering](docs/WHEAT_GO_TAXON_FILTER.md) and [methods](METHODS.md).

## ⚡ Quick start

### Wheat GO enrichment

Prepare a plain-text file containing one canonical wheat gene ID per line
(without a header), for example `genes.txt`, then run:

```bash
mkdir -p results
taego wheat -i genes.txt -o results/wheat_demo
```

Optional custom background:

```bash
taego wheat -i genes.txt -b background.txt -o results/wheat_with_background
```

### Wheat–mammal conserved-function projection

Each target produces two sets of results: `experimental` (primary analysis)
and `allEvidence` (sensitivity analysis). Run human and mouse independently:

```bash
taego wheat-mammal -i genes.txt -o results/mammal_human -t human
taego wheat-mammal -i genes.txt -o results/mammal_mouse -t mouse
```

Or run both analyses as separate outputs:

```bash
taego wheat-mammal -i genes.txt -o results/mammal_demo -t both
```

See [docs/USAGE.md](docs/USAGE.md) for input rules, output files, and common
examples.

## 📥 Input and 📤 output

Input files are one gene identifier per line. Empty lines and duplicate IDs are
handled by the analysis scripts; keep identifiers in the canonical IWGSC
RefSeq v2.1 wheat namespace. A background file, when supplied, must use the
same wheat identifier namespace. Use the tested gene universe for custom
backgrounds. The frozen annotation does not cover low-confidence (LC) IDs;
do not remove the LC suffix to force a match.

Wheat runs commonly produce:

```text
<prefix>_all.csv
<prefix>_sig.csv
<prefix>_input_summary.tsv
<prefix>_unmapped_genes.txt
<prefix>_unmapped_reasons.tsv
<prefix>_foreground_sources.tsv
<prefix>_families.tsv
<prefix>_run_metadata.tsv
<prefix>_complete
```

Check `_families.tsv` for test status and the full BH denominator. The
`_all.csv` table shows positive overlaps only. For mammalian projections,
look for separate files per target and evidence mode.

Mammal projection runs additionally produce projected annotation tables,
mapping audit files, and run summaries. The final statistical unit for both
workflows is the wheat gene.

## 🔧 Useful commands

```bash
taego -h
taego wheat -h
taego wheat-mammal -h
taego info
taego citation
```

## 📚 Documentation

- [INSTALL.md](INSTALL.md) — isolated installation and verification.
- [docs/USAGE.md](docs/USAGE.md) — input format, commands, outputs, and
  interpretation guide.
- [METHODS.md](METHODS.md) — scientific methods, annotation sources, and
  references.
- [docs/MAPPING_SCHEMA.md](docs/MAPPING_SCHEMA.md) — wheat–mammal mapping
  fields and provenance semantics.
- [Six-source evidence](docs/SIX_SOURCES.md) — protocol, mapping checks and limits.
- [CHANGELOG.md](CHANGELOG.md) — release history.

## 🧬 Scientific scope

The wheat workflow uses a six-source wheat gene-to-GO resource with GO
ancestor propagation and hypergeometric over-representation analysis. The
wheat–mammal workflow uses direct OMA relationships and experimentally
supported mammalian GO annotations as a conserved-function projection.

Animal-derived terms indicate conserved functional annotation support; they are
not evidence of a wheat-specific mammalian phenotype.

## Support

For a reproducible bug report, include the output of `taego -v`, `taego info`,
the exact command, and the relevant error message. Please open an issue at
<https://github.com/Bioinfo-b/TaeGO/issues>.
