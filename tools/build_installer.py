#!/usr/bin/env python3
"""Build from an explicit whitelist. Run in a clean release checkout."""
from pathlib import Path
from hashlib import sha256
from io import BytesIO
import gzip, tarfile, re, sys

root=Path(__file__).resolve().parents[1]
version=(root/"VERSION").read_text().strip()
if not re.fullmatch(r"[0-9]+[.][0-9]+[.][0-9]+(?:-rc[.][0-9]+)?",version):
    raise ValueError("Invalid version")
files="""VERSION CITATION.cff bin/taego environment.yml README.md INSTALL.md METHODS.md CHANGELOG.md
docs/SIX_SOURCES.md docs/WHEAT_GO_TAXON_FILTER.md docs/MAPPING_SCHEMA.md docs/USAGE.md
manifest/runtime_versions.tsv manifest/build_info.txt
scripts/ora.R scripts/wheat_GO_enrichment.R scripts/wheat_mammal_conserved_function.R
data/wheat_union6_propagated_gene2go.tsv data/origins.bin.gz
data/wheat_animal_exclusive_go_2024-09-08.tsv data/wheat_go_taxon_compatibility_2024-09-08.tsv
data/wheat_plant_taxon_audit_2024-09-08.tsv data/wheat_mammal_human_routes.tsv
data/wheat_mammal_mouse_routes.tsv""".split()
header=(root/"tools/installer-header.sh").read_text().replace("@VERSION@",version)
if not header.endswith("__TAEGO_PAYLOAD_BELOW__\n"): raise ValueError("Invalid marker")
for file in files:
    if not (root/file).is_file(): raise FileNotFoundError(file)
out=Path(sys.argv[1]) if len(sys.argv)>1 else root.parent
out.mkdir(exist_ok=True,parents=True)
installer=out/f"TaeGO-{version}-Linux-x86_64.sh"
checks=[]
with installer.open("xb") as dest:
    dest.write(header.encode())
    with gzip.GzipFile(filename="",mode="wb",fileobj=dest,mtime=0,compresslevel=6) as gz, tarfile.open(mode="w|",fileobj=gz) as tar:
        for name in sorted(files)+["SHA256SUMS"]:
            data=("".join(checks).encode() if name=="SHA256SUMS" else (root/name).read_bytes())
            info=tarfile.TarInfo("payload/release/"+name)
            info.mode=0o755 if name=="bin/taego" else 0o644
            info.size=len(data)
            tar.addfile(info,BytesIO(data))
            checks.append(f"{sha256(data).hexdigest()}  {name}\n")
installer.chmod(0o755)
check=f"{sha256(installer.read_bytes()).hexdigest()}  {installer.name}\n"
installer.with_suffix(".sh.sha256").write_text(check)
print(check,end="")
