# TaeGO 2.1.0 — installation

Use Linux x86_64, Bash, GNU coreutils, tar, gzip, curl and micromamba.
The installer contains scripts and runtime data. R and Bioconductor are
separate dependencies. Use a new environment for each version.

## First install

Download the matching source and release files. In a shell with Git and
micromamba initialized, run the following commands one at a time.
When using a local source export with both installer files already present,
start in that directory at the checksum step.

    git clone --depth 1 --branch v2.1.0 https://github.com/Bioinfo-b/TaeGO.git TaeGO-2.1.0
    cd TaeGO-2.1.0
    base=https://github.com/Bioinfo-b/TaeGO/releases/download/v2.1.0
    curl -fLO "${base}/TaeGO-2.1.0-Linux-x86_64.sh"

The tagged repository includes the installer checksum, which is also
distributed as a release asset. Verify it before installation:

    sha256sum -c TaeGO-2.1.0-Linux-x86_64.sh.sha256
    micromamba create -n taego-2.1.0 -f environment.yml -y
    micromamba activate taego-2.1.0
    bash scripts/install_bioc_data.sh
    bash TaeGO-2.1.0-Linux-x86_64.sh --prefix "$CONDA_PREFIX"
    "$CONDA_PREFIX/bin/taego" validate
    "$CONDA_PREFIX/bin/taego" info
    "$CONDA_PREFIX/bin/taego" doctor --strict

Stop on an error. In particular, Conda post-link downloads can fail while
the solver reports success. The bootstrap uses Bioconda data package metadata,
mirror fallback and MD5 checks. Check availability of the pinned packages on
your platform. The environment specification is not a full dependency lock.

## Example

    "$CONDA_PREFIX/bin/taego" wheat -i tests/fixtures/wheat_animal_go_genes.txt -o results/example

Choose a new output prefix for each run. See docs/USAGE.md. If the executable
is not found, check the active prefix and use the absolute path. For shared
installations use a separate prefix and verify directory traversal, data
readability and both commands as an ordinary user before changing any
system-wide link. Keep the previous environment available for reproduction.

## Building an installer

The installer builder requires the annotation and source index in data/.
See docs/WHEAT_GO_TAXON_FILTER.md for the rebuild steps. Do not commit local
outputs, large runtime inputs, private caches or credentials. Rebuilding the
executable requires regenerating the matching installer checksum.
