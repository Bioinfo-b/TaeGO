#!/usr/bin/env python3
"""Rebuild direct and relay edges from archived OMA/GeneTribe caches.
Argument: extracted directory with ids.tsv, 06_partB, 01_data, 02_homology.
This checks the historical CACHED edges; no claim about upstream completeness.
"""
import csv, re, sys
from pathlib import Path
from collections import defaultdict, Counter

DATA=Path(__file__).resolve().parents[1]/"data"
plants={"WHEAT":"direct","ORYSJ":"rice","MAIZE":"maize","ARATH":"arabidopsis"}
def lines(p):
    with p.open() as f:
        yield from csv.reader(f,delimiter="\t")

def audit(root):
    plant={}
    animals=defaultdict(set)
    plant_conflicts=set()
    for row in lines(root/"ids.tsv"):
        if len(row)!=2: continue
        code,e=row
        sp=code[:5]
        if sp in ("HUMAN","MOUSE"):
            if re.match(r"^ENS(?:MUS)?G\d+(?:\.\d+)?$",e): animals[code].add(e.split(".")[0])
            continue
        if sp=="WHEAT" and e.startswith("TraesCS") and "01G" in e and "." not in e: g=e
        elif sp=="ORYSJ" and e.startswith("OS") and "G" in e and "T" not in e and "-" not in e: g="Os"+e[2:].lower()
        elif sp=="ARATH" and e.startswith("AT") and "." not in e and len(e)>4 and e[2] in "12345CM": g=e
        elif sp=="MAIZE" and e.startswith("Zm00001d") and "_" not in e: g=e
        else: continue
        if plant.setdefault(code,g)!=g: plant_conflicts.add(code)
    convert=defaultdict(set)
    last={}
    for row in lines(root/"01_data/id_mapping/wheat_3G_2G_1G_idmap.txt"):
        if len(row)>=3:
            convert[row[2]].add(row[0])
            last[row[2]]=row[0]
    print("plant OMA IDs with multiple genes",len(plant_conflicts),
          "v1 IDs with multiple v2.1 IDs",sum(len(v)>1 for v in convert.values()))
    print("conflicting plant IDs",sorted(plant_conflicts), "ambiguous wheat mapping",
          [(k,sorted(v)) for k,v in convert.items() if len(v)>1])
    bad=0
    for species in ("human","mouse"):
        edges=defaultdict(lambda:defaultdict(set))
        for sp,route in plants.items():
            mapping=defaultdict(set)
            if route!="direct":
                for row in lines(root/f"02_homology/input/wheat_{route}.one2one"):
                    if len(row)>1 and row[1] and not row[1].startswith("gene-"):
                        mapping[row[1]].add(row[0])
            raw=list(lines(root/f"06_partB/rawpairs_{sp}_{species.upper()}.tsv"))
            loss=Counter()
            for a,b,rt in raw:
                if a in plant_conflicts: loss["ambiguous_plant_hit"]+=1
                g=plant.get(a)
                if not g:
                    loss["no_ensembl"]+=1
                    continue
                ws=([last[g]] if g in last else []) if route=="direct" else mapping.get(g,[])
                if not ws: loss["no_wheat"]+=1
                if route=="direct" and len(convert[g])>1: loss["multiple_wheat"]+=1
                for w in ws: edges[w,b][route].add(rt)
            print(species,route,"raw",len(raw),"duplicates",len(raw)-len(set(map(tuple,raw))),
                  "rebuilt",sum(route in e for e in edges.values()),dict(loss))
        with (DATA/f"wheat_mammal_{species}_routes.tsv").open() as f:
            rows=list(csv.DictReader(f,delimiter="\t"))
        ref={(r["wheat_v21"],r["target_omaid"]):r for r in rows}
        delta=Counter(duplicate_keys=len(rows)-len(ref),only_release=len(ref.keys()-edges.keys()),
                      only_rebuilt=len(edges.keys()-ref.keys()))
        for key in ref.keys() & edges.keys():
            r=ref[key]
            if animals[key[1]] != set(filter(None,r["target_ensembl_gene"].split(";"))):
                delta["ensembl"]+=1
            for route in plants.values():
                flags="direct_present" if route=="direct" else route+"_support"
                rels=edges[key].get(route,set())
                if bool(rels)!=bool(int(r[flags])):delta[route+"_flag"]+=1
                if rels!=set(filter(None,r[route+"_rel_type"].split(";"))):delta[route+"_type"]+=1
            if len(edges[key].keys()-{"direct"})!=int(r["relay_support_n"]):delta["relay_n"]+=1
            if set(re.split("[;|,]",r["evidence_routes"]))!=edges[key].keys():delta["routes"]+=1
        print(species,"release",len(rows),"reconstructed",len(edges),"differences",dict(delta))
        bad+=sum(delta.values())
    if bad: raise SystemExit("Review route differences")
    print("OMA_EDGES_AND_ENSEMBL=PASS; UniProt not checked")
if __name__=="__main__":audit(Path(sys.argv[1]))
