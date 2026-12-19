"""Read-only species, single-gene and set queries. All output goes to stdout."""
from collections import defaultdict
import csv
import json
import sys

from .tables import source
from .compact import compact,one_line
from .position import NA
from .enrichment import Member, TYPES, combine, analyze


def identifiers(path):
    result=[]
    for i,s in enumerate(path.read_text(encoding='utf-8-sig').splitlines(),1):
        s=s.strip()
        if not s or s.startswith('#'):continue
        if len(s.split())!=1:raise ValueError(f'{path}:{i} expected one ID per line without a header')
        result.append(s)
    if not result:raise ValueError(f'No gene IDs in {path}')
    return result


def resolve(db,names,species):
    allowed={species}if species else None
    matches={}
    missing=[]
    for g in dict.fromkeys(names):
        pairs=list(db.execute('select sp,gene from genes where gene=? union select sp,gene from aliases where alias=?',(g,g)))
        if species:pairs=[p for p in pairs if p[0]==species]
        if not pairs:
            missing.append(g)
            continue
        choices={p[0] for p in pairs}
        allowed=choices if allowed is None else allowed&choices
        matches[g]=pairs
    if missing:raise ValueError(f'{len(missing)} IDs not in catalog/species, including '+', '.join(missing[:6]))
    if not allowed:raise ValueError('Mixed species in gene list. Supply IDs for a single species.')
    if len(allowed)!=1:raise ValueError('Ambiguous IDs. Choose --species from '+', '.join(sorted(allowed)[:10]))
    sp=next(iter(allowed))
    out=set()
    for alias,pairs in matches.items():
        selected=[p[1]for p in pairs if p[0]==sp]
        if len(selected)!=1:raise ValueError(f'Ambiguous alias {alias} in {sp}')
        out.add(selected[0])
    return sp,out


def route(info,sp,start):
    edges={r['child_node']:(r['parent_node'],r['branch_id'])for r in info['branches']}
    start=start or info['after']
    node=sp
    path=[]
    while node!=info['after']:
        if node not in edges:raise ValueError('Species outside classified subtree')
        node,branch=edges[node]
        path.append(branch)
        if node==start:return start,path[::-1]
    raise ValueError('Choose an internal node on this species path within the build range')


def records(db,sp,branches,reviews,gene=None,edited=None,universe=None):
    sql="""select l.gene,l.call,l.proof,l.sids,l.arms,e.*
           from links l join events e on e.eid=l.eid where l.sp=?"""
    args=[sp]
    if gene is not None:
        sql+=' and l.gene=?'
        args.append(gene)
    for x in db.execute(sql,args):
        if x['branch'] not in branches or (universe is not None and x['gene'] not in universe):continue
        label,note=reviews.get(x['eid'],('',''))
        if label:
            if edited is not None:edited.add(x['eid'])
            if label=='reject':continue
            x=dict(x,label=label,call=label,proof='manual',basis='manual',can=0)
        yield x


def one_gene(db,sp,gene,start,path,mode,tsv,detail,reviews):
    grouped=defaultdict(list)
    edited=set()
    for x in records(db,sp,set(path),reviews,gene,edited):
        apply=x['can'] and mode=='on'
        details=[]
        older=set()
        for sid,side in zip(x['sids'].split('|'),x['arms'].split('|'),strict=True):
            og,v,old=db.execute('select og,vertex,older from splits where sid=?',(sid,)).fetchone()
            older.update(json.loads(old))
            details.append(f'{og}/{v}[{side.upper()}]')
        grouped[x['branch']].append(dict(branch=x['branch'],event=x['eid'],family=','.join(details),
            member='wgd' if apply else x['call'],event_type='wgd' if apply else x['label'],
            evidence='wgd_prior_only' if apply else x['proof'],basis='wgd_prior_only' if apply else x['basis'],
            no_prior=x['call'],note=' '.join(reviews.get(x['eid'],('',''))[1].split()),voters=','.join(json.loads(x['voters'])),older=older))
    n=sum(map(len,grouped.values()))
    types={x['member'] for ls in grouped.values() for x in ls}-{NA}
    h=['branch','event','family','member','event_type','evidence','basis','no_prior','voters','older','unordered_with','note']
    if tsv:
        w=csv.writer(sys.stdout,delimiter='\t',lineterminator='\n')
        w.writerow(['species','gene','wgd_prior',*h])
        if not n:w.writerow([sp,gene,mode,'','no_supported_event']+['']*(len(h)-2))
    elif detail:
        print(f'{sp} / {gene}    events={n}    WGD prior={mode}')
        print('Types: '+(', '.join(sorted(types)) or 'none'))
        print(start)
    else:
        excluded=sum(reviews[eid][0]=='reject' for eid in edited)
        count = '1 event' if n == 1 else f'{n} events'
        suffix = f'  |  Excluded by review: {excluded}' if excluded else ''
        print(f'{gene}  |  {sp}  |  After {start}  |  {count}  |  WGD prior: {mode}{suffix}')
        if not n:print('No supported duplications on this path.')
    for branch in path:
        ls=grouped.get(branch,[])
        same={x['event']:x['older'] for x in ls}
        if detail and not tsv:print(' +-- '+branch)
        for x in sorted(ls,key=lambda x:(len(same.keys()&x['older']),x['event'])):
            older=same.keys()&x['older']
            ties=set(same)-{x['event']}-older-{k for k,s in same.items() if x['event']in s}
            x['older']=','.join(sorted(older))
            x['unordered_with']=','.join(sorted(ties))
            if tsv:
                w.writerow([sp,gene,mode]+[x[k] for k in h])
            elif not detail:one_line(x)
            else:
                print(f" |    {x['member']}  {x['event']}  {x['family']}")
                print(f" |    event={x['event_type']} ({x['basis']})  gene={x['evidence']}")
                if x['note']:print(' |    note: '+x['note'])
                if x['voters']:print(" |    voting species: "+x['voters'])
                if x['older']:print(" |    after: "+x['older'])
                if ties:print(" |    unresolved order with: "+x['unordered_with'])
    if detail and not tsv:
        print(' +-- '+gene)
        if not n:print('No supported event on this path. An earlier duplication may have gone undetected.')


def get_members(db,sp,path,universe,reviews,edited):
    data={}
    for x in records(db,sp,set(path),reviews,edited=edited,universe=universe):
        g=x['gene']
        if g not in data:data[g]=[set(),set(),False]
        hit,possible,_=data[g]
        if x['call']!=NA:hit.add(x['call'])
        elif x['can']:data[g][2]=True
        elif x['label']!=NA:possible.add(x['label'])
        else:possible.update(TYPES if x['known'] else TYPES[1:])
    return data


def project(data,mode):
    result={}
    for g,(hit,possible,can) in data.items():
        if can:
            if mode=='on':hit=hit|{'wgd'}
            else:possible=possible|set(TYPES)
        result[g]=Member(frozenset(hit),frozenset(possible-hit),bool(possible),can and mode=='on')
    return result


def collapse(units,targets,groups):
    split=defaultdict(set)
    dropped=0
    for g in units:
        og=groups[g]
        if not og or ';' in og:dropped+=1
        else:split[og].add(g)
    result={}
    selected=set()
    mixed=0
    for og,gs in split.items():
        if gs&targets and gs-targets:
            mixed+=1
            dropped+=len(gs)
            continue
        if gs<=targets:selected.add(og)
        result[og]=combine([units[g] for g in gs])
    return result,selected,mixed,dropped

def show_set(db,a,info,sp,start,path,names,chosen):
    groups={g:og for g,og in db.execute('select gene,og from genes where sp=? and tested=1',(sp,))}
    if a.background:
        _,bg=resolve(db,identifiers(a.background),sp)
        if not bg<=groups.keys():raise ValueError('Background contains annotation-only genes not tested by OrthoFinder')
    elif a.controls:
        _,controls=resolve(db,identifiers(a.controls),sp)
        if chosen&controls:raise ValueError('Overlapping controls and targets. Use --background for an inclusive universe.')
        if not controls<=groups.keys():raise ValueError('Untested control IDs')
        bg=controls|(chosen&groups.keys())
    else:bg=set(groups)
    edited=set()
    raw=get_members(db,sp,path,bg|(chosen&groups.keys()),info['reviews'],edited)
    focus=chosen&raw.keys()
    if focus-bg:
        raise ValueError(f'Background is missing {len(focus-bg)} duplicated target IDs. Include them or supply a disjoint --controls list.')
    missing=len(chosen-groups.keys())
    n0=len(chosen&groups.keys())-len(focus)
    if not focus or len(raw)==len(focus):
        raise ValueError(f'No valid comparison. {len(focus)} duplicated targets, {len(raw)-len(focus)} duplicated controls. Check IDs and start node.')
    registered=bool(set(info['registered'])&set(path))
    default=info['wgd_prior']
    modes=[a.wgd_prior or default]
    if not a.wgd_prior and any(v[2]for v in raw.values()):
        modes.append('off' if default=='on' else 'on')
    meta=dict(species=sp,after=start,unit=a.unit,input_ids=len(names),duplicates=len(names)-len(chosen),
              annotation_only=missing,no_supported_event=n0,tested=len(bg),duplicated_genes=len(raw),
              selected_genes=len(focus),reviewed_events=len(edited))
    if getattr(a,'family_test',None):
        from .familytest import matrix,show
        ages={}
        for row in records(db,sp,set(path),info['reviews'],universe=set(raw)):
            g=row['gene']
            ages[g]=max(ages.get(g,0),len(path)-path.index(row['branch']))
        data=matrix(groups,[project(raw,m) for m in ('off','on')],focus,ages)
        return show(data,a.family_test,registered,modes if a.tsv or a.detail else modes[:1],meta,a.tsv)
    short=[]
    if a.detail and not a.tsv:
        if edited:print(f'Applied {len(edited)} event reviews')
        print(f'{sp}  after={start}  unit={a.unit}  input={len(names)}  duplicates={meta["duplicates"]}')
        print(f'Excluded from set: {missing} not tested, {n0} without supported duplication')
        print(f'Duplicated background: {len(raw)} of {len(bg)} tested genes, selected={len(focus)}')
    w=csv.writer(sys.stdout,delimiter='\t',lineterminator='\n')
    for i,mode in enumerate(modes):
        units=project(raw,mode)
        targets=focus
        mixed=dropped=0
        if a.unit=='family':
            units,targets,mixed,dropped=collapse(units,targets,groups)
        vals=analyze(units,targets,registered)
        n=len(targets)
        r=len(units)-n
        un_a=sum(units[g].unresolved for g in targets)
        un_r=sum(v.unresolved for v in units.values())-un_a
        prior_a=sum(units[g].prior for g in targets)
        prior_r=sum(v.prior for v in units.values())-prior_a
        common=dict(meta,prior=mode,mixed_families=mixed,dropped_genes=dropped,
                    N_A=n,N_B=n+r,unknown_A=un_a,unknown_rest=un_r,prior_A=prior_a,prior_rest=prior_r)
        if a.tsv:
            if i==0:w.writerow([*common,*vals[0]])
            for v in vals:w.writerow([*common.values(),*('NA' if k is None else k for k in v.values())])
            continue
        if not a.detail:
            short.append((common,vals))
            continue
        if a.unit=='family' and not i:
            print(f'Mixed orthogroups excluded={mixed}, total excluded genes={dropped}')
        print(f'\nWGD prior {mode}   A={n}   B={n+r}   rest={r}   with unknown A/rest={un_a}/{un_r}   prior-filled={prior_a}/{prior_r}')
        print('Type        A    rest      C   C_rest     Fisher P      BH q   C bounds (unknown)    Tip C  Direction')
        def fmt(x):return 'NA' if x is None else f'{x:+.2f}'
        def prob(p):return 'NA' if p is None else f'{p:.3g}' if p else '<1e-300'
        for v in vals:
            bounds='NA' if v['C_min'] is None else f"[{fmt(v['C_min'])},{fmt(v['C_max'])}]"
            flag=v['direction']
            if v['q'] is not None and v['q']<0.05 and flag in ('higher','lower'):flag+='*'
            print(f"{v['type']:<10} {v['a']:>3} {v['c']:>7} {fmt(v['C']):>6} {fmt(v['C_rest']):>8} {prob(v['p']):>12} {prob(v['q']):>9}  {bounds:>17} {v['tip_C']:>8}  {flag} {v['sensitivity']}")
    if short:compact(short,len(edited),bool(a.background or a.controls),a.unit=='gene' and len({groups[g] for g in focus})<len(focus))
    elif not a.tsv:
        print('\nC compares A to all B. C_rest compares A to B minus A. Both use log2 odds (+0.5).')
        print('Fisher uses disjoint, raw counts. * BH q<0.05 for observed calls only.')
        print('Bounds allow unresolved recorded events to change labels. They are not confidence intervals.')
        print('Tip C: fewest extra A or rest hits to reach/cross zero under the outer bounds.')
        print('No correction for family dependence or missed events. NA means not estimable.')


    if a.detail and not a.tsv and a.unit=='gene' and len({groups[g] for g in focus})<len(focus):
        print('Related genes share histories. For whole-family sets use --family-test ordinary or matched.')

def search(a):
    if a.gene is None and not a.gene_set:
        if not a.species:
            raise ValueError('Choose --species NAME, --gene ID or --set FILE')
        if a.background or a.controls or a.unit!='gene' or a.family_test:
            raise ValueError('Background and family options require --set')
        from .species import summary
        with source(a,[]) as (db,info):
            if not db.execute('select 1 from genes where sp=? limit 1',(a.species,)).fetchone():
                raise ValueError('Unknown species. Check names in summary.tsv')
            start,path=route(info,a.species,a.after)
            return summary(db,info,a,start,path,records)
    if getattr(a,'family_test',None) and (a.gene or a.unit!='gene'):
        raise ValueError('--family-test requires --set and gene-weighted output')
    if a.gene is not None and not a.gene.strip():raise ValueError('Empty gene ID')
    if a.gene and (a.background or a.controls or a.unit!='gene'):
        raise ValueError('--background, --controls and --unit family apply only to --set')
    names=[a.gene]if a.gene else identifiers(a.gene_set)
    with source(a,names) as (db,info):
        sp,chosen=resolve(db,names,a.species)
        start,path=route(info,sp,a.after)
        if a.gene:one_gene(db,sp,next(iter(chosen)),start,path,a.wgd_prior or info['wgd_prior'],a.tsv,a.detail,info['reviews'])
        else:show_set(db,a,info,sp,start,path,names,chosen)
