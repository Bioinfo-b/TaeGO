#!/usr/bin/env python3
"""Verify release default runs for the 5,722-ID fixture, including negative controls."""
from pathlib import Path
import csv,sys,hashlib
from collections import Counter

folder=Path(sys.argv[1])
def read(name):
    with (folder/name).open() as f:
        yield from csv.DictReader(f,delimiter="," if name.endswith(".csv") else "\t")

def check(test,label):
    if not test: raise SystemExit("FAIL "+label)

def metrics(name):
    return {r["metric"]:r["value"] for r in read(name)}

root=Path(__file__).resolve().parents[1]
fixture_sha=hashlib.sha256((root/"tests/fixtures/wheat_animal_go_genes.txt").read_bytes()).hexdigest()
with (root/"data/wheat_animal_exclusive_go_2024-09-08.tsv").open() as f:
    forbidden={r["GO"] for r in csv.DictReader(f,delimiter="\t")}
check(len(forbidden)==2115,"exclusion list")
for m in ["wheat","mammal"]:
    md=metrics(m+"_run_metadata.tsv")
    check(md["foreground_sha256"]==fixture_sha and md["background_sha256"]=="default",m+" inputs")
    check((folder/(m+"_complete")).read_text().strip()=="TaeGO "+(root/"VERSION").read_text().strip(),m)
f=metrics("wheat_animal_filter_summary.tsv")
check(f["animal_exclusive_pairs_removed"]=="35785" and f["pairs_retained_after_animal_filter"]=="6159480","filter totals")
check(metrics("wheat_input_summary.tsv")["foreground_mapped_to_effective_background"]=="2024","plant mapped")
check(sum(r["reason"]=="LC_not_covered" for r in read("wheat_unmapped_reasons.tsv"))==3342,"LC")
controls={}
for r in read("wheat_foreground_sources.tsv"):
    if r["go"] in ("GO:0008066","GO:0009507","GO:0048544","GO:0030594","GO:0001745","GO:0002119"):
        controls.setdefault((r["go"],r["decision"]),set()).add(r["gene"])
blocked=controls["GO:0030594","removed_animal"]
check(len(blocked)==10 and blocked<=controls["GO:0008066","retained"],"receptor preservation")
for g in ("GO:0009507","GO:0048544"): check(controls[g,"retained"],g)
for g in ("GO:0001745","GO:0002119"): check(controls[g,"removed_animal"],g)
check(len({r["go"] for r in read("wheat_animal_blocked_pairs.tsv")})==1062,"unique animal GO")
for sp,missing,ambiguous in (("human",46,26),("mouse",36,25)):
    c=Counter(r["status"] for r in read(f"mammal_{sp}_donor_bridge.tsv"))
    check((c["missing"],c["ambiguous"])==(missing,ambiguous),sp+" bridge")
expected={"wheat":(5049,8,17),"mammal_human_experimental":(4006,0,0),
          "mammal_human_allEvidence":(5556,0,0),"mammal_mouse_experimental":(3326,0,33),
          "mammal_mouse_allEvidence":(5936,33,49)}
for prefix,counts in expected.items():
    rows=list(read(prefix+"_all.csv"))
    sg={r["ID"] for r in read(prefix+"_sig.csv")}
    check((len(rows),len(sg),sum(float(r["BH_legacy"])<.05 for r in rows))==counts,prefix)
    check(sg=={r["ID"] for r in rows if float(r["BH_standard"])<.05},prefix+" significant set")
    check(all(r["p.adjust"]==r["BH_standard"] and int(r["k"])==len(set(r["geneID"].split("/"))) for r in rows),prefix+" counts")
    if prefix=="wheat":
        check(not any(r["ID"] in forbidden for r in rows),"animal leak")
    else:
        check(all(0<float(r["max_donor_fraction"])<=1 for r in rows),"donor fraction")
        for r in read(prefix+"_foreground_projected_gene2go.tsv"):
            check("direct" in r["evidence_routes"].split("|"),"relay-only donor")
            if prefix.endswith("_experimental"):
                check(r["GO"]!="GO:0005515" and r["EVIDENCE"] in {"IDA","IEP","IGI","IMP","IPI"},"evidence")
    print(prefix,*counts)
print("REGRESSION=PASS")
