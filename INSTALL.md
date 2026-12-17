# TaeGO 2.1.0 — installation

Use Linux x86_64, Bash, Git, GNU coreutils, tar, gzip, curl 7.71+ and micromamba.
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
    curl -fLO --retry 4 --retry-all-errors --connect-timeout 30 "${base}/TaeGO-2.1.0-Linux-x86_64.sh"

The tagged repository includes the installer checksum, which is also
distributed as a release asset. Verify it before installation:

    sha256sum -c TaeGO-2.1.0-Linux-x86_64.sh.sha256
    micromamba create -n taego-2.1.0 -f environment.yml -y
    micromamba activate taego-2.1.0
    bash scripts/install_bioc_data.sh
    bash TaeGO-2.1.0-Linux-x86_64.sh --prefix "$CONDA_PREFIX"
    "$CONDA_PREFIX/bin/taego" -v
    "$CONDA_PREFIX/bin/taego" validate
    "$CONDA_PREFIX/bin/taego" info
    "$CONDA_PREFIX/bin/taego" doctor --strict

Stop on an error. In particular, Conda post-link downloads can fail while
the solver reports success. The bootstrap uses Bioconda data package metadata,
mirror fallback and MD5 checks. Check availability of the pinned packages on
your platform. The environment specification is not a full dependency lock.

## Shared installations

An administrator can install into a new, administrator-owned prefix. Use a
trusted checkout of the matching tag and verify the installer checksum as
above. Run these commands from that checkout. Set `prefix` to a new absolute
path; do not reuse an existing environment.

```bash
(
  set -euo pipefail
  umask 022
  prefix=/usr/local/taego/envs/taego-2.1.0
  test ! -e "$prefix"
  test ! -L "$prefix"
  sha256sum -c TaeGO-2.1.0-Linux-x86_64.sh.sha256
  micromamba create -y -p "$prefix" -f environment.yml
  micromamba run -p "$prefix" bash scripts/install_bioc_data.sh
  bash TaeGO-2.1.0-Linux-x86_64.sh --prefix "$prefix"
  "$prefix/bin/taego" validate
  "$prefix/bin/taego" doctor --strict
)
```

Before replacing a shared link, run the following as an ordinary user from
a readable directory. Use the same prefix as above:

```bash
prefix=/usr/local/taego/envs/taego-2.1.0
"$prefix/bin/taego" -v
"$prefix/bin/taego" validate
"$prefix/bin/taego" doctor --strict
```

For a first installation, after the user checks pass, run as administrator
with the same prefix. This command refuses to replace an existing entry:

```bash
prefix=/usr/local/taego/envs/taego-2.1.0
ln -sT "$prefix/bin/taego" /usr/local/bin/taego
```

For upgrades, record the current link target before switching it to the
verified version. As an ordinary user, check the public command:

```bash
command -v taego
taego -v
taego validate
taego doctor --strict
```

Check `command -v taego` for an older environment earlier on PATH. Retire
the old prefix only after running jobs finish and verification succeeds.

## Example

For an activated user environment, from the tagged checkout:

    "$CONDA_PREFIX/bin/taego" wheat -i tests/fixtures/wheat_animal_go_genes.txt -o results/example

Choose a new output prefix for each run. See docs/USAGE.md. If the executable
is not found, check the active prefix and use the absolute path. For shared
installations, use the absolute path to the verified executable and write
results to a user-owned directory.

## Building an installer

The installer builder requires the annotation and source index in data/.
See docs/WHEAT_GO_TAXON_FILTER.md for the rebuild steps. Do not commit local
outputs, large runtime inputs, private caches or credentials. Rebuilding the
executable requires regenerating the matching installer checksum.
