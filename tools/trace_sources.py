#!/usr/bin/env python3
"""Recover source membership and verify the entire propagated table, one gene at a time."""
from collections import Counter,defaultdict
from itertools import groupby
import argparse,gzip,sqlite3
from pathlib import Path
from build_taxon import verify,DATA,DATE

SOURCES = ("IWGSC","InterPro","eggNOG","RiceHom","AtHom","MaizeHom")
BITS = {s:1<<i for i,s in enumerate(SOURCES)}

def rebuild(raw,db,reference,out):
    verify(raw,"5a6cdfc74948771592ae5f2d667f2a8daa608301c5c533cdce8af21ed7eb2271")
    verify(db,"a20386d939b63e94e50cfcb5c2e154ed17d7996611482b54d96807258cacc7ef")
    verify(reference,"64aac2f8e67155afdcd20db252c793fbf653193dd67b945cc40a94905e14a8bc")
    ancestors=defaultdict(set)
    with sqlite3.connect(db.resolve().as_uri()+"?mode=ro",uri=True) as con:
        for ns in ("bp","cc","mf"):
            for child,parent in con.execute(f"""SELECT c.go_id,p.go_id FROM go_{ns}_offspring r
                JOIN go_term c ON c._id=r._offspring_id JOIN go_term p ON p._id=r._id
                WHERE p.go_id!='all'"""):
                ancestors[child].add(parent)
    genes=defaultdict(dict)
    labels={}
    with raw.open() as f:
        for line in f:
            x,g,src=line.rstrip().split("\t")
            row=genes[x]
            row[labels.setdefault(g,g)]=row.get(g,0)|BITS[src]
    excluded={line.split("\t")[0] for line in (DATA/f"wheat_animal_exclusive_go_{DATE}.tsv").read_text().splitlines()[1:]}
    valid={line.split("\t")[0] for line in (DATA/f"wheat_plant_taxon_audit_{DATE}.tsv").read_text().splitlines()[1:]}
    out.mkdir(parents=True,exist_ok=False)
    mask_counts=Counter()
    flag_counts=Counter()
    source_genes=Counter()
    cases=Counter()
    total=0
    mismatch=Counter()
    with reference.open() as f, gzip.GzipFile(out/"origins.bin.gz","wb",compresslevel=6,mtime=0) as dest, gzip.open(
            out/"blocked_origins.tsv.gz","wt") as report:
        report.write("gene\tfiltered_GO\tinput_GO\troute\tsources\n")
        for x,rows in groupby(f,lambda l:l.split("\t",1)[0]):
            observed=[l.rstrip().split("\t")[1] for l in rows]
            row=genes.pop(x,{})
            seen=0
            expanded=defaultdict(int)
            for g,m in row.items():
                seen|=m
                mask_counts[m]+=1
                for parent in ancestors[g]:
                    expanded[parent]|=m
                for t in sorted((ancestors[g]|{g}) & excluded & valid):
                    route="input" if t==g else "ancestor"
                    src=";".join(s for s,b in BITS.items() if m&b)
                    report.write(f"{x}\t{t}\t{g}\t{route}\t{src}\n")
                    cases[t,g,route,src]+=1
            source_genes[seen]+=1
            rebuilt=row.keys()|expanded.keys()
            mismatch["missing_in_release"]+=len(rebuilt-set(observed))
            mismatch["extra_in_release"]+=len(set(observed)-rebuilt)
            total+=len(observed)
            buf=bytearray()
            for g in observed:
                pair=(row.get(g,0),expanded.get(g,0))
                buf.extend(pair)
                flag_counts[("filtered" if g in excluded else "retained") if g in valid else "invalid",*pair]+=1
            dest.write(buf)
    print("observed pairs",total,"unmatched genes",len(genes),"delta",mismatch)
    print("source multiplicity", {i:sum(n for m,n in mask_counts.items() if bin(m).count("1")==i) for i in range(1,7)})
    print("genes by source", {s:sum(n for m,n in source_genes.items() if m&b) for s,b in BITS.items()})
    if genes or any(mismatch.values()) or total!=6684264:
        raise ValueError("Annotation mismatch; do not use source masks")
    with (out/"sources.tsv").open("w") as f:
        print("layer","source","input_pairs","ancestor_pairs","union_pairs","sole_source_pairs",sep="\t",file=f)
        for layer in ["filtered","retained","invalid"]:
            for s,b in BITS.items():
                ns=[sum(n for (z,a,p),n in flag_counts.items() if z==layer and cond(a,p))
                    for cond in (lambda a,p:a&b,lambda a,p:p&b,lambda a,p:(a|p)&b,lambda a,p:(a|p)==b)]
                print(layer,s,*ns,sep="\t",file=f)
    print("filtered direct-only,ancestor-only,both",
          [sum(n for (z,a,p),n in flag_counts.items() if z=="filtered" and (bool(a),bool(p))==k)
           for k in [(1,0),(0,1),(1,1)]])
    print("GO:0030594", [(k,n) for k,n in cases.items() if k[0]=="GO:0030594"])

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ["raw","go_sqlite","reference","out"]:
        parser.add_argument(key,type=Path)
    a=parser.parse_args()
    rebuild(a.raw,a.go_sqlite,a.reference,a.out)
