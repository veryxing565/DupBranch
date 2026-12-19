"""Gene-weighted enrichment with exchangeable whole orthogroups."""
from collections import Counter,defaultdict
from bisect import bisect_right
from .enrichment import TYPES,adjust
import csv,sys

def arraylib():
    try:import numpy as np
    except ImportError:raise ValueError('Family tests require NumPy. Install dupbranch[match].')
    return np

def matrix(groups,units,targets,age,available=None):
    """Keep family membership and bin definitions independent of prior filling."""
    np=arraylib()
    by=defaultdict(list)
    sizes=Counter(groups.values())
    for g in units[0]:
        o=groups[g]
        if not o or ';' in o:raise ValueError('A single orthogroup is required for each eligible gene')
        by[o].append(g)
    rows=[];og=[];bins=[];labels=[]
    for o,gs in sorted(by.items()):
        t=sum(g in targets for g in gs)
        if 0<t<len(gs):raise ValueError('The family test needs whole target families among eligible genes')
        labels.append(t>0);og.append(o)
        oldest=max(age.get(g,0)for g in gs)
        b=(bisect_right([2,3,4,5,7,10,15,25,50],sizes[o]),bisect_right([1,2,4],oldest))
        if available is not None:b+=(bisect_right([.5,.9],available.get(o,0)),)
        bins.append(b)
        row=[len(gs)]
        for view in units:
            for field in ['hits','possible']:
                calls=Counter(v for g in gs for v in getattr(view[g],field))
                row.extend(calls[x] for x in TYPES)
        rows.append(row)
    return np.array(og),np.array(rows,dtype=float),np.array(labels,dtype=bool),bins

def strata(labels,bins,design):
    slots=defaultdict(list)
    for i,key in enumerate(bins):slots[key].append(i)
    keep=[ids for ids in slots.values() if 0<sum(labels[ids])<len(ids)]
    if design=='ordinary':keep=[list(range(len(labels)))]
    elif design=='overlap' and keep:keep=[sorted(i for ids in keep for i in ids)]
    elif design not in ('matched','overlap'):raise ValueError('Invalid family test design')
    if not keep or any(not 0<sum(labels[ix])<len(ix) for ix in keep):
        raise ValueError('No comparable target and background families')
    return keep

def samples(a,k,reps,rng):
    # Floyd sampling without replacement, independently in each row.
    np=arraylib();n=len(a)
    if k>n//2:return a.sum(0)-samples(a,n-k,reps,rng)
    result=np.zeros((reps,a.shape[1]))
    if not k:return result
    for start in range(0,reps,512):
        b=min(512,reps-start);idx=np.empty((b,k),dtype=int)
        if k>15:
            idx=np.argpartition(rng.random((b,n)),k-1,axis=1)[:,:k]
        else:
            for i in range(k):
                j=n-k+i;v=rng.integers(0,j+1,size=b)
                idx[:,i]=np.where((idx[:,:i]==v[:,None]).any(1),j,v)
        result[start:start+b]=a[idx].sum(1)
    return result

def evaluate(data,design,registered,reps=9999,seed=901,extra=0):
    """Test sum of gene residuals against fixed stratum rates under family exchangeability."""
    np=arraylib();og,y,t,bins=data;parts=strata(t,bins,design)
    rng=np.random.default_rng(seed);check_rng=np.random.default_rng(seed+1000003);ix=np.sort(np.concatenate(parts))
    n=int(y[ix][t[ix],0].sum());N=int(y[ix,0].sum())
    obs=y[ix][t[ix]].sum(0);tot=y[ix].sum(0)
    up=np.zeros(y.shape[1]);down=up.copy()
    fitted=np.zeros(y.shape[1]);null=np.zeros((reps+extra,y.shape[1]))
    # First column of null stores target size, other columns store residuals.
    for ids in parts:
        a=y[ids];m=t[ids];k=int(m.sum())
        rate=a.sum(0)/a[:,0].sum()
        frac=a[m,0].sum()/a[:,0].sum()
        up+=(1-frac)*a[m].sum(0)
        down+=frac*a[~m].sum(0)
        fitted+=a[m,0].sum()*rate
        score=a-a[:,0,None]*rate
        score[:,0]=a[:,0]
        null[:reps]+=samples(score,k,reps,rng)
        if extra:null[reps:]+=samples(score,k,extra,check_rng)
    def odds(x,s):return (x+.5)/(max(0,s-x)+.5)
    def ei(a,b):return float(np.log2(odds(a,n)/odds(b,N)))
    rows=[]
    for mode,offset in [('off',1),('on',11)]:
        block=[]
        for j,name in enumerate(TYPES):
            h=j+offset;u=h+5;x=obs[h];v=fitted[h]*N/n
            a=int(obs[u]);b=int(tot[u]-a)
            diff=x-fitted[h];sim=null[:reps,h]
            state='ok'
            if name=='wgd' and not registered:state='no_WGD_branch'
            elif tot[h] in (0,N):state='no_variation'
            elif float(np.ptp(sim))<1e-10:state='no_permutation_variation'
            score=lo=hi=p=None
            if state=='ok':
                score=ei(x,v)
                if design=='matched':
                    lo=ei(x,v+fitted[u]*N/n);hi=ei(x+a,v)
                else:lo=ei(x,v+b);hi=ei(x+a,v+a)
                p=(1+int((abs(sim)>=abs(diff)-1e-9).sum()))/(reps+1)
            cap=down[u] if diff>0 else up[u]
            tip=None if state!='ok' or not cap or abs(diff)>cap+1e-9 else min(1.,abs(diff)/cap)
            row=dict(tipping_fraction=tip,sign_fixed=int(state=='ok' and abs(diff)>cap+1e-9),design=design,prior=mode,type=name,targets=n,universe=N,target_OGs=int(t[ix].sum()),total_OGs=len(ix),
                     set_hits=int(x),background_hits=int(tot[h]),reference_rate=float(fitted[h]/n),
                     EI=score,p=p,q=None,possible_set=a,possible_rest=b,EI_min=lo,EI_max=hi,
                     direction=('higher' if diff>1e-9 else 'lower' if diff< -1e-9 else 'equal') if state=='ok' else state,
                     status=state)
            if score is not None and score*diff<0:row['direction']='sparse'
            block.append(row)
        test=[r for r in block if r['p'] is not None]
        for r,q in zip(test,adjust([r['p']for r in test])):r['q']=q
        rows.extend(block)
    return rows,ix,null

def show(data,design,reg,modes,meta,tsv):
    rows,ix,_=evaluate(data,design,reg)
    rows=[r for r in rows if r['prior'] in modes]
    if tsv:
        w=csv.writer(sys.stdout,delimiter='\t',lineterminator='\n')
        w.writerow([*meta,*rows[0]])
        for r in rows:w.writerow([*meta.values(),*['NA' if a is None else a for a in r.values()]])
    else:
        from .compact import NAMES
        for mode in modes:
            block=[v for v in rows if v['prior']==mode]
            r=block[0]
            print(f"{meta['species']}  |  After {meta['after']}  |  WGD prior: {mode}")
            print(f"Targets: {r['targets']:,}/{meta['input_ids']:,} IDs in {r['target_OGs']:,} families")
            print(f"{design.capitalize()} background: {r['universe']:,} genes including targets")
            if meta['reviewed_events']:
                print(f"Reviewed events: {meta['reviewed_events']}")
            print(f"{'Type':<12}{'Hits':>6}{'Target':>9}{'Expected':>10}{'EI':>8}{'q':>10}  Result")
            for v in block:
                ei='-' if v['EI'] is None else f"{v['EI']:+.2f}"
                q='-' if v['q'] is None else f"{v['q']:.3g}"
                label={'no_WGD_branch':'No registered WGD','no_variation':'No variation',
                       'no_permutation_variation':'No variation','sparse':'Sparse data',
                       'higher':'Enriched','lower':'Depleted','equal':'No difference'}[v['direction']]
                if v['q'] is not None and v['q']>=.05:
                    label='Not significant'
                elif v['q'] is not None and not v['sign_fixed']:
                    label+='*'
                print(f"{NAMES[v['type']]:<12}{v['set_hits']:>6,}{v['set_hits']/v['targets']:>9.1%}{v['reference_rate']:>10.1%}{ei:>8}{q:>10}  {label}")
            print('EI: log2 odds ratio vs background. q: BH-adjusted within this query.')
            if any(v['q'] is not None and v['q']<.05 and not v['sign_fixed'] for v in block):
                print('* Unclassified events could reverse the direction.')
