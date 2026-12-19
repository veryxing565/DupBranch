"""One branch placement, one pooled decision and one trace per event member."""
from collections import Counter,defaultdict
from fractions import Fraction
from .data import rows,pack,writer
from .position import observe,NA
from .prior import EVENT_EXTRA, LINK_EXTRA, event_view, link_view

def normalize(scores):
    n=sum(scores.values())
    return {k:Fraction(v,n)for k,v in scores.items()} if n else {}

def decide(evidence,known=False):
    # Equal species budgets within each lineage. Missing recipient evidence
    # spends half a vote, without changing the call in an uncontested case.
    species=defaultdict(Counter);daughter={};units=Counter()
    for x in evidence:
        if not x['votes']:continue
        s=x['species'];daughter[s]=x['daughter'];units[s]+=1
        v=Counter(x['votes']);total=sum(v.values())
        for p in x.get('pairs',()):
            if p.get('direct') is False and p['label']=='transposed':
                v['transposed']-=Fraction(1,2)
        species[s].update({k:Fraction(n,total) for k,n in v.items()})
    per=defaultdict(Counter);size=Counter(daughter.values())
    for s,ballot in species.items():
        per[daughter[s]].update({k:n/units[s] for k,n in ballot.items()})
    score=Counter()
    for d,ballot in per.items():score.update({k:n/size[d] for k,n in ballot.items()})
    weights={k:round(float(v),6)for k,v in normalize(score).items()}
    if not score:return NA,'no_diagnostic_position',weights
    winners=[k for k,n in score.items()if n==max(score.values())]
    if len(winners)!=1:return NA,'tied_evidence',weights
    label=winners[0]
    if label=='segmental' and known and sum(bool(v.get('segmental')) for v in per.values())>=2:
        origins=defaultdict(set)
        for x in evidence:
            for pair in x.get('pairs',()):
                if pair['label']=='segmental':
                    origins[pair.get('origin','local')].add(x['daughter'])
        strong=origins['extended']|origins['same_ancestor']
        if len(strong)>len(origins['insertion']) and (origins['extended'] or len(strong)>=2):
            return 'wgd','stem_supported_block',weights
        return 'segmental','stem_local_block',weights
    if label=='transposed':
        # A short copied interval can mimic a transposed singleton after gene loss.
        carriers=defaultdict(set)
        for x in evidence:
            for p in x['pairs']:
                for og in p.get('carried',()):
                    carriers[x['split'],og].add(x['daughter'])
        if any(len(v)>=2 for v in carriers.values()):
            return 'segmental','replicated_neighbor',weights
        # The two arms are comparable within a split, never across unrelated families.
        donors=defaultdict(set);partial=defaultdict(set)
        for x in evidence:
            for p in x['pairs']:
                if p['label']==label:
                    dest=donors if p.get('direct',True) else partial
                    dest[x['split']].add(p['donor'])
        for split,arms in partial.items():donors.setdefault(split,arms)
        if any(len(v)>1 for v in donors.values()):return NA,'donor_conflict',weights
    return label,'plurality' if len(score)>1 else 'concordant' if len(per)>1 else 'one_lineage',weights

def later(f,g,sp,arm,observed,bygene):
    """Nested, supported duplication. No chaining through newly inferred members."""
    if not observed:return ''
    opts=[]
    for h in bygene[sp,g]:
        if h.og!=f.og or h.sid==f.sid:continue
        opposite=h.b if g in h.a.get(sp,())else h.a
        if not observed.intersection(opposite.get(sp,())):continue
        if all(id_ in arm.get(s,()) for s,id_ in h.leaves):opts.append((len(h.leaves),h.sid))
    return min(opts)[1] if opts else ''

def infer(event,fs,db,tree,bygene,controls,single):
    n=fs[0].node;branch=tree.edge[n];known,chrom,families=controls
    wgd_branch=branch in known
    evidence=[];obs={};panels=[] if single else list(tree.outgroups(n))
    for f in fs:
        for sp in sorted(f.a.keys()|f.b.keys()):
            if single and sp!=single:continue
            x=observe(db,f,sp,panels,chrom.get((n,sp),()) if not single else (),wgd_branch)
            x.update(species=sp,split=f.sid,daughter=tree.daughter.get((n,sp),sp))
            evidence.append(x);obs[f.sid,sp]=x
    label,basis,weights=decide(evidence,wgd_branch)
    # External chromosome correspondences are independent of the archived classifier.
    supported={f.sid for f in fs if (n,f.og+':'+f.vertex) in families} if not single else set()
    if supported and wgd_branch:
        label,basis='wgd','external_chromosome_family'
    accept={label}
    if label=='wgd':accept.add('segmental')
    replicated=defaultdict(set)
    if basis=='replicated_neighbor':
        for x in evidence:
            for p in x['pairs']:
                for og in p.get('carried',()):replicated[x['split'],og].add(x['daughter'])
    supporters=defaultdict(set);direct=defaultdict(set)
    for x in evidence:
        for p in x['pairs']:
            shared=bool(replicated) and any(len(replicated[x['split'],g])>=2 for g in p.get('carried',()))
            if p['label'] in accept or shared:
                sid,sp=x['split'],x['species']
                supporters[sid].add(sp)
                for letter in ('a','b'):direct[sid,sp,letter].update(p[letter])
    links=defaultdict(list)
    for f in fs:
        for arm,side in [('a',f.a),('b',f.b)]:
            for sp,genes in sorted(side.items()):
                if single and sp!=single:continue
                x=obs[f.sid,sp]
                witnesses=direct[f.sid,sp,arm]
                for g in sorted(genes):
                    proof='';kind='unresolved'
                    if label!=NA:
                        if g in witnesses:kind='observed_locus'
                        elif f.sid in supported:kind='chromosome_family'
                        elif witnesses:
                            proof=later(f,g,sp,side,witnesses,bygene)
                            kind='nested_split' if proof else 'unlinked_copy'
                        elif supporters[f.sid]-{sp} and not x['votes']:
                            kind='other_species'
                        else:kind='discordant_or_missing'
                    called=label if kind in {'observed_locus','nested_split','other_species','chromosome_family'} else NA
                    links[sp,g].append((f.sid,arm,called,kind,proof))
    decision=dict(event=event,node=n,branch=branch,depth=tree.depth[n],label=label,basis=basis,
                  known_wgd=int(wgd_branch),scores=weights,observations=len(evidence),
                  voting_species=sorted({x['species']for x in evidence if x['votes']}),
                  voting_daughters=sorted({x['daughter']for x in evidence if x['votes']}),
                  split_ids=[f.sid for f in fs],families=sorted({f.og for f in fs}))
    return decision,evidence,links

def encode(d,keys):
    return [pack(d[k]) if isinstance(d[k],(dict,list,tuple))else d[k]for k in keys.split()]

def ancestors(f,bygene):
    # At one species-tree edge, only strict containment in one gene-tree arm proves order.
    if not f.leaves:return []
    k=min(f.leaves,key=lambda k:(len(bygene[k]),k))
    older=set()
    for h in bygene[k]:
        if h.node!=f.node or h.og!=f.og or h.eid==f.eid or len(h.leaves)<=len(f.leaves):continue
        arm=h.a if k[1] in h.a.get(k[0],()) else h.b
        if all(g in arm.get(s,())for s,g in f.leaves):older.add(h.eid)
    return sorted(older)

def classify(events,bygene,db,tree,controls,out,single=None,mode='on'):
    fields='event node branch depth label basis known_wgd scores observations voting_species voting_daughters split_ids families'
    obsfields='event split species daughter state sites votes pairs'
    linkfields='species gene event branch depth event_type candidate evidence split_ids arms later_splits known_wgd'
    eligible_count=applied_count=0
    fields+=' '+EVENT_EXTRA
    linkfields+=' '+LINK_EXTRA
    record=Counter();assigned=Counter();types=Counter()
    with (writer(out/'events.tsv',fields)as ev,
          writer(out/'observations.tsv',obsfields)as obs,
          writer(out/'links.tsv',linkfields)as link,
          writer(out/'splits.tsv','split event family vertex branch older_same_branch')as split):
        for eid,fs in sorted(events.items()):
            if single and not any(single in f.a or single in f.b for f in fs):continue
            d,observations,links=infer(eid,fs,db,tree,bygene,controls,single)
            d=event_view(d,mode)
            eligible_count+=d['prior_eligible']
            applied_count+=d['prior_applied']
            types[d['label']]+=1;ev(encode(d,fields))
            for f in fs:split([f.sid,eid,f.og,f.vertex,d['branch'],pack(ancestors(f,bygene))])
            for x in observations:obs(encode(dict(event=eid,**x),obsfields))
            for (sp,g),ls in sorted(links.items()):
                raw=d['label_without_prior']
                row=dict(event_type=raw, candidate=raw if any(a[2]!=NA for a in ls) else NA,
                         evidence='|'.join(a[3] for a in ls))
                view=link_view(row,d['prior_eligible'],mode)
                view.update(species=sp,gene=g,event=eid,branch=d['branch'],depth=d['depth'],
                            split_ids='|'.join(a[0] for a in ls),arms='|'.join(a[1] for a in ls),
                            later_splits='|'.join(a[4] for a in ls),known_wgd=d['known_wgd'])
                link(encode(view,linkfields))
                record[sp]+=1
                if view['candidate']!=NA:assigned[sp]+=1
    return dict(types=dict(types),links=dict(record),typed=dict(assigned),wgd_prior=mode,
                prior_eligible=eligible_count,prior_applied=applied_count)
