#!/usr/bin/env python3
"""Rebuild Part A constraints; never infer taxon status from a GO label."""
import argparse
import csv
import hashlib
import re
import sqlite3
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
DATE = "2024-09-08"
WHEAT = "NCBITaxon:4565"
ANIMAL = "NCBITaxon:33208"
RULE = "BLOCK_IN_TAXON+RO:0002162+NCBI_animal_taxon"
# https://release.geneontology.org/2024-09-08/ontology/imports/
INPUTS = {
    "go-computed-taxon-constraints.obo": "9b1ee1894fb6abc1e784326ea7c6dece211263b7173e31d0544d78d15c935856",
    "go-taxon-groupings.obo": "648cb63eccfb0ffc89073f0c5659adbba1640f37cc39ea9a6255a36e5be4611f",
    "ncbitaxon_import.obo": "b79d8319867b9972cc248577c60602af83dfcc32137a21f35b7951855a78a99e",
}
def verify(path, expected):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1048576), b""):
            h.update(chunk)
    if h.hexdigest() != expected:
        raise ValueError(f"Unexpected snapshot: {path}")

def terms(path):
    for block in path.read_text(encoding="utf-8").split("[Term]\n")[1:]:
        yield block.splitlines()[0].split()[1], block

def infer(folder):
    for filename, sha in INPUTS.items():
        verify(folder / filename, sha)
    parents, names = defaultdict(set), {}
    for filename in ("ncbitaxon_import.obo", "go-taxon-groupings.obo"):
        for tax, block in terms(folder / filename):
            parents[tax].update(re.findall(r"^is_a: (\S+)", block, re.M))
            for child in re.findall(r"^union_of: (\S+)", block, re.M):
                parents[child].add(tax)
            label = re.search(r"^name: (.+)$", block, re.M)
            if label:
                names[tax] = label[1].split(" <")[0]

    @lru_cache(None)
    def lineage(tax):
        return {tax}.union(*(lineage(p) for p in parents[tax]))

    wheat = lineage(WHEAT)
    if "NCBITaxon:33090" not in wheat or ANIMAL in wheat:
        raise ValueError("Invalid plant lineage")
    result = {}
    for go, block in terms(folder / "go-computed-taxon-constraints.obo"):
        pos = set(re.findall(r"RO:0002162 (\S+)", block))
        neg = set(re.findall(r"RO:0002161 (\S+)", block))
        if not pos and not neg:
            raise ValueError(f"Unparsed constraints: {go}")
        status = ("BLOCK_NEVER_IN_TAXON" if wheat & neg else
                  "BLOCK_IN_TAXON" if pos - wheat else "ALLOW")
        animals = sorted(t for t in pos if ANIMAL in lineage(t))
        details = [f"RO:{rel}|{t}|{t in wheat}" for rel,taxa in
                   (("0002161",neg), ("0002162",pos)) for t in sorted(taxa)]
        result[go] = (status, ";".join(details), ";".join(animals),
                      ";".join(names[t] for t in animals))
    return result

def build(folder, db, annotation, out):
    verify(db, "a20386d939b63e94e50cfcb5c2e154ed17d7996611482b54d96807258cacc7ef")
    verify(annotation, "64aac2f8e67155afdcd20db252c793fbf653193dd67b945cc40a94905e14a8bc")
    status = infer(folder)
    with sqlite3.connect(db.as_uri()+"?mode=ro", uri=True) as con:
        labels = dict(con.execute("SELECT go_id,term FROM go_term WHERE ontology IN ('BP','MF','CC')"))
    with annotation.open() as f:
        plant = {line.rstrip().split("\t")[1] for line in f} & labels.keys()
    reference = DATA / f"wheat_go_taxon_compatibility_{DATE}.tsv"
    verify(reference, "61cdf7c9ec918e8c35f32315a6863454f4f61d8d4384aefecc572c7710adf95e")
    with reference.open() as f:
        mammal = {r["GO"]:r for r in csv.DictReader(f, delimiter="\t")}
    common = ["GO","GO_name","status","constraint_details","go_release","target_taxon"]
    audit = [common+["animal_exclusive"]]
    block = [common+["animal_constraint_taxa","animal_constraint_names","filter_rule"]]
    for go in sorted(plant | mammal.keys()):
        state, detail, taxa, names = status.get(go, ("ALLOW_NO_CONSTRAINT","","",""))
        if go in mammal and state != mammal[go]["status"]:
            raise ValueError(f"Part B reference mismatch for {go}")
        row = [go,labels[go],state,detail,DATE,WHEAT]
        remove = state == "BLOCK_IN_TAXON" and bool(taxa)
        if go in plant:
            audit.append(row+[int(remove)])
        if remove:
            block.append(row+[taxa,names,RULE])
    if len(audit)!=14158 or len(block)!=2116 or sum(r[-1] for r in audit[1:])!=1062:
        raise ValueError("Review changed coverage before replacing the frozen resources")
    out.mkdir(parents=True,exist_ok=True)
    for base,rows in [("wheat_plant_taxon_audit",audit),("wheat_animal_exclusive_go",block)]:
        with (out/f"{base}_{DATE}.tsv").open("w",encoding="utf-8",newline="") as f:
            for row in rows:
                f.write("\t".join(map(str,row))+"\n")
        print(base,len(rows)-1)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("imports", "go_sqlite", "annotation", "out"):
        parser.add_argument(key,type=Path)
    args=parser.parse_args()
    build(args.imports,args.go_sqlite.resolve(),args.annotation,args.out)
