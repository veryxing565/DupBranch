"""Count ancestral events and present-day gene assignments separately."""
import csv
import sys
from collections import defaultdict
from .compact import NAMES
from .position import NA


def summary(db, info, a, start, path, records):
    sp = a.species
    mode = a.wgd_prior or info['wgd_prior']
    tested = db.execute('select count(*) from genes where sp=? and tested=1',(sp,)).fetchone()[0]
    events, genes, counts = defaultdict(set), defaultdict(set), defaultdict(int)
    edited, filled = set(), set()
    for x in records(db, sp, set(path), info['reviews'], edited=edited):
        eid, gene = x['eid'], x['gene']
        prior = mode == 'on' and x['can']
        if prior:
            filled.add(eid)
        events['wgd' if prior else x['label']].add(eid)
        genes['wgd' if prior else x['call']].add(gene)
        counts[gene] += 1
    total = sum(map(len, events.values()))
    typed = set().union(*(genes[t] for t in NAMES if t != NA))
    meta = dict(species=sp, after=start, wgd_prior=mode, tested=tested,
                events=total, duplicated=len(counts), no_type=len(counts)-len(typed),
                multiple=sum(n>1 for n in counts.values()), prior_events=len(filled),
                reviewed_events=len(edited))
    if a.tsv:
        w = csv.writer(sys.stdout, delimiter='\t', lineterminator='\n')
        w.writerow([*meta,'type','type_events','type_genes'])
        for t in NAMES:
            w.writerow([*meta.values(),t,len(events[t]),len(genes[t])])
        return
    hint = mode if set(path).intersection(info['registered']) else 'inactive'
    print(f'{sp}  |  After {start}  |  WGD prior: {hint}')
    print(f'{total:,} events  |  {len(counts):,} duplicated genes out of {tested:,} tested')
    print(f'{"Type":<16}{"Events":>9}{"Genes":>10}')
    for t, name in NAMES.items():
        print(f'{name:<16}{len(events[t]):>9,}{len(genes[t]):>10,}')
    print(f"Genes with no assigned type: {meta['no_type']:,}")
    print('Genes can appear in several rows. Unclassified includes partial histories.')
    if a.detail:
        print(f"Genes with multiple events: {meta['multiple']:,}")
        print(f'Events assigned by prior: {len(filled):,}')
    if edited:
        print(f'Reviewed events: {len(edited):,}')
