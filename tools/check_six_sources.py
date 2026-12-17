#!/usr/bin/env python3
"""Read the archived input tables. No BLAST jobs or file changes are made."""
import argparse
import csv
import hashlib
import re
from collections import Counter, defaultdict
from pathlib import Path

SOURCES = {
    'IWGSC':'merged/iwgsc_gene2go.tsv',
    'InterPro':'interproscan/interpro_gene2go.tsv',
    'eggNOG':'eggnog/eggnog_gene2go.tsv',
    'RiceHom':'merged/homolog_rice_gene2go.tsv',
    'AtHom':'merged/homolog_arabidopsis_gene2go.tsv',
    'MaizeHom':'merged/homolog_maize_gene2go.tsv',
}
DONORS = {'RiceHom':'rice', 'AtHom':'arabidopsis', 'MaizeHom':'maize'}
GOS = re.compile(rb'GO:[0-9]{7}(?![0-9])')

def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda:stream.read(2**20), b''):
            h.update(block)
    return h.hexdigest()

def rows(path):
    with path.open('rb') as stream:
        for row in stream:
            if row.strip() and not row.startswith(b'#'):
                yield row.rstrip(b'\r\n').split(b'\t')

def mapping(d, sp, reverse=False):
    p = d/((sp+'_wheat' if reverse else 'wheat_'+sp)+'.one2one')
    labels = Counter()
    pairs = {}
    for w,g,r,*_ in rows(p):
        if w in pairs:
            raise ValueError('Duplicate query in '+p.name)
        pairs[w]=g
        labels[r.decode()]+=1
    print(p.name,'rows',len(pairs),'unique_targets',len(set(pairs.values())),dict(labels))
    return pairs

def audit(merged, homology):
    if digest(merged) != '5a6cdfc74948771592ae5f2d667f2a8daa608301c5c533cdce8af21ed7eb2271':
        raise ValueError('Unexpected six-source concatenation')
    sums={s:hashlib.sha256() for s in SOURCES}
    counts=Counter()
    genes=defaultdict(set)
    projections=defaultdict(lambda:defaultdict(set))
    for w,go,label in rows(merged):
        s=label.decode()
        sums[s].update(w+b'\t'+go+b'\n')
        counts[s]+=1
        genes[s].add(w)
        if s in DONORS:
            projections[s][w].add(go)
    for s in SOURCES:
        print(s,'genes',len(genes[s]),'rows',counts[s],'TSV_SHA256',sums[s].hexdigest())
    for s,sp in DONORS.items():
        direct=mapping(homology,sp)
        reverse=mapping(homology,sp,True)
        if (homology/f'{sp}_wheat.one2many').is_file():
            rev_pairs={(w,g) for g,w,*_ in rows(homology/f'{sp}_wheat.one2many')}
            overlap=sum(reverse.get(g)==w or (w,g) in rev_pairs for w,g in direct.items())
            print(sp,'reverse_including_one2many_overlap',overlap)
            if overlap!=len(direct):
                raise ValueError('Incomplete reverse coverage: '+sp)
        else:
            print(sp,'reverse_including_one2many_overlap NOT_CHECKED')
        missing=genes[s]-direct.keys()
        grouped=defaultdict(set)
        for w,g in direct.items():
            grouped[g].add(frozenset(projections[s].get(w,())))
        conflict=sum(len(sets)>1 for sets in grouped.values())
        print(sp,'reverse_one2one_overlap',sum(reverse.get(g)==w for w,g in direct.items()),
              'missing_queries',len(missing),'inconsistent_GO_sets',conflict,
              'donors_with_GO',sum(any(sets) for sets in grouped.values()))
        if missing or conflict:
            raise ValueError('Mapping inconsistent with projection: '+sp)
    print('SIX_TABLE_INTERNAL_CONSISTENCY=PASS')
    return {s:h.hexdigest() for s,h in sums.items()}

def upstream(root,s,homology):
    a=root/'03_annotation'
    genes=root/'01_data'
    if s in DONORS:
        sp=DONORS[s]
        file='maize_gamer/maize_v4_gene2go.tsv' if sp=='maize' else sp+'_go_raw.tsv'
        support=defaultdict(set)
        for row in rows(genes/'go_annotation'/file):
            if len(row)>1 and GOS.fullmatch(row[1]):
                support[row[0]].add(row[1])
        for w,g,*_ in rows(homology/f'wheat_{sp}.one2one'):
            for go in support.get(g,()):
                yield w,go
    elif s=='IWGSC':
        path=genes/'genomes/wheat/functional_annot/iwgsc_refseqv2.1_functional_annotation.csv'
        with path.open(encoding='utf-8-sig',newline='') as f:
            for row in csv.DictReader(f):
                if row['f.type']=='Gene Ontology':
                    for go in GOS.findall(row['f.name'].encode()):
                        yield row['g2.identifier'].encode(),go
    else:
        ips=s=='InterPro'
        path=a/('interproscan/wheat_clean2.fa.tsv' if ips else 'eggnog/wheat_egg.emapper.annotations')
        col=13 if ips else 9
        for row in rows(path):
            if len(row)>col:
                for go in GOS.findall(row[col]):
                    yield row[0].split(b'.')[0],go

def compare(root,merged,homology,expected):
    fail=[]
    for s,rel in SOURCES.items():
        f=root/'03_annotation'/rel
        try:
            flat_hash=digest(f)
            identical=flat_hash==expected[s]
            print(s,'TSV_vs_merged_bytes',identical,'SHA256',flat_hash)
            ref=set((w,go) for w,go in rows(f))
            if not identical:
                flat=ref
                ref=set((w,go) for w,go,label in rows(merged) if label==s.encode())
                print(s,'only_in_flat',len(flat-ref),'only_in_merged',len(ref-flat))
                if flat!=ref:
                    fail.append(s+':flat')
                del flat
            predicted=set(upstream(root,s,homology))
            print(s,'predicted',len(predicted),'archived',len(ref),
                  'predicted_only',len(predicted-ref),'archived_only',len(ref-predicted))
            if predicted!=ref:
                fail.append(s+':extraction')
                for kind,delta in [('predicted_only',predicted-ref),('archived_only',ref-predicted)]:
                    if delta:
                        print(s,kind,'example',min(delta))
            del ref,predicted
        except (OSError,ValueError,KeyError,IndexError,csv.Error) as e:
            print('REVIEW',s,str(e))
            fail.append(s+':read')
    if fail:
        raise SystemExit('UPSTREAM_REVIEW='+','.join(fail))
    print('SIX_SOURCE_PAIR_SETS=PASS (from retained outputs, not sequence reruns)')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('merged',type=Path)
    parser.add_argument('homology',type=Path)
    parser.add_argument('--project',type=Path,help='Optional development root containing the original upstream outputs')
    opts=parser.parse_args()
    if opts.project:
        for sp in DONORS.values():
            if not (opts.homology/f'{sp}_wheat.one2many').is_file():
                raise SystemExit('Full audit requires reverse one2many: '+sp)
    expected=audit(opts.merged,opts.homology)
    if opts.project:
        compare(opts.project,opts.merged,opts.homology,expected)
