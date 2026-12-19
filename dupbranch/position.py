"""One radius for ordered neighbor comparisons and the adjacent/proximal boundary."""
from collections import defaultdict,Counter
from functools import lru_cache
from typing import NamedTuple
from .data import rows
import json

NA='unclassified'

class Site(NamedTuple):
    chrom:str
    lo:int
    hi:int
    members:tuple
    arm:str

class Genome:
    def __init__(self,path,gap_limit=10,window=10):
        self.gap_limit=gap_limit
        self.window=window
        self.genes=defaultdict(dict);self.rank=defaultdict(dict)
        self.group=defaultdict(lambda:defaultdict(list));self.chrom={}
        for r in rows(path):
            s,g=r['species'],r['gene_id']
            if g in self.genes[s]:raise ValueError('Duplicate model '+g)
            self.genes[s][g]=None
            if r['anchored']!='1' or not r['gene_rank'] or not r['seqid']:continue
            c=r['seqid'];i=int(r['gene_rank']);ogs=json.loads(r['orthogroups'])
            og=ogs[0] if len(ogs)==1 else ''
            if i in self.rank[s,c]:raise ValueError('Duplicate chromosome rank')
            self.chrom[s,c]=r['chromosome']
            self.rank[s,c][i]=(og,g)
            self.genes[s][g]=(c,i)
            if og:self.group[s][og].append((c,i))
    def sites(self,s,a,b):
        # Never bridge an intervening opposite arm. Missing models and unplaced genes differ.
        items=[]
        for arm,side in [('A',a),('B',b)]:
            for g in side:
                if g not in self.genes[s]:raise ValueError('Unknown gene '+s+' '+g)
                p=self.genes[s][g]
                if p:items.append((*p,arm,g))
        runs=[]
        for c,i,arm,g in sorted(items):
            if runs and runs[-1].chrom==c and arm==runs[-1].arm and i-runs[-1].hi<=self.gap_limit+1:
                l=runs.pop()
                runs.append(Site(c,l.lo,i,(*l.members,g),arm))
            else:runs.append(Site(c,i,i,(g,),arm))
        return [l for l in runs if l.arm=='A'],[l for l in runs if l.arm=='B']

    @lru_cache(100000)
    def flank(self,s,c,lo,hi):
        ranks=self.rank[s,c]
        result=[]
        for start,sign in [(lo,-1),(hi,1)]:
            last=ranks[start][0]
            for dx in range(1,self.window+1):
                i=start+sign*dx;og=ranks.get(i,('',))[0]
                # Adjacent runs are a single anchor. Discontinuous same-family anchors are allowed.
                if og and og!=last:result.append((og,i,dx*sign))
                last=og
        return tuple(result)
    def markers(self,s,l):
        return self.flank(s,l.chrom,l.lo,l.hi)

    def block(self,s,x,y):
        """Focal pair plus two distinct, ordered, nonoverlapping anchor pairs."""
        a=self.markers(s,x);b=self.markers(s,y)
        if len(a)<2 or len(b)<2:return ()
        possible=defaultdict(list)
        for og,j,dy in b:possible[og].append((j,dy))
        if x.chrom==y.chrom:
            cut=(x.hi+y.lo)//2 if x.lo<y.lo else (y.hi+x.lo)//2
        found=[]
        for og,i,dx in a:
            for j,dy in possible.get(og,()):
                if x.chrom==y.chrom and ((i<=cut)!=(x.lo<=cut) or (j<=cut)!=(y.lo<=cut)):continue
                sign=1 if dx*dy>0 else -1
                for old,ii,jj,d in found:
                    if d==sign and (i-ii)*(j-jj)*sign>0:
                        return ((old,ii,jj),(og,i,j))
                found.append((og,i,j,sign))
        return ()

    @lru_cache(250000)
    def context(self,s,c,lo,hi,og,ref):
        """Return ancestral sites spanned, and whether a different empty site is spanned."""
        index=self.group[ref];sides=[[],[]]
        for f,i,offset in self.flank(s,c,lo,hi):
            if f==og:continue
            v=index.get(f,())
            if len(v)==1:sides[int(offset>0)].append((*v[0],f))
        empty=False;occupied=set()
        for a,l,f in sides[0]:
            for b,r,h in sides[1]:
                if a!=b or f==h or abs(l-r)>2*self.window:continue
                low,high=sorted((l,r))
                hits=[(sc,i) for sc,i in index.get(og,()) if sc==a and low<i<high]
                if hits:occupied.update(hits)
                else:empty=True
        return frozenset(occupied),empty

    def bracket(self,s,c,lo,hi,og,ref):
        sites,empty=self.context(s,c,lo,hi,og,ref)
        if sites and not empty:return 'occupied'
        return 'empty' if empty and not sites else ''

    def polarize(self,s,og,x,y,panels):
        # Direct observations take priority. The relaxed path needs two references.
        partial=defaultdict(list)
        for panel in panels:
            votes=defaultdict(list)
            for ref in panel:
                if og not in self.group[ref]:continue
                a=self.bracket(s,x.chrom,x.lo,x.hi,og,ref)
                b=self.bracket(s,y.chrom,y.lo,y.hi,og,ref)
                if a==b:continue
                for donor,left,right,recipient in [('A',a,b,y),('B',b,a,x)]:
                    if left!='occupied':continue
                    if right=='empty':votes[donor].append(ref)
                    elif not right:
                        # The receiving region must be observable, not a scaffold gap.
                        if self.context(s,recipient.chrom,recipient.lo,recipient.hi,og,ref)[0]:continue
                        mapped={f for f,_,_ in self.markers(s,recipient)
                                if f!=og and f in self.group[ref]}
                        if len(mapped)>=2:partial[donor].append(ref)
            if votes:
                top=max(map(len,votes.values()))
                wins=[k for k,v in votes.items() if len(v)==top]
                return (wins[0],votes[wins[0]]) if len(wins)==1 else ('',[])
        if len(partial)==1:
            donor,refs=next(iter(partial.items()))
            if len(set(refs))>=2:return donor,refs
        return '',[]

    @lru_cache(16000)
    def chromosome_pair(self,s,c,h):
        """Independent low-copy families distributed along both chromosomes."""
        a,b=self.rank[s,c],self.rank[s,h]
        if c==h or min(len(a),len(b))<10*self.window:return None
        if len(a)>len(b):return self.chromosome_pair(s,h,c)
        ma,mb=max(a),max(b);families=set()
        bins=defaultdict(list)
        for i,(f,g) in a.items():
            if not f or f in families:continue
            locs=self.group[s].get(f,())
            if not 2<=len(locs)<=4:continue
            ys=[j for chrom,j in locs if chrom==h]
            if len(ys)!=1:continue
            families.add(f)
            x=(i-1)*8//ma;y=(ys[0]-1)*8//mb
            for sign in (1,-1):
                for offset in (-1,0,1):bins[sign,x-sign*y+offset].append((x,y))
        return any(len(pairs)>=max(8,min(len(a),len(b))*.25) and
                   min(len({x for x,y in pairs}),len({y for x,y in pairs}))>=4
                   for pairs in bins.values())

    @lru_cache(4096)
    def partners(self,s,c):
        if len(self.rank[s,c])<10*self.window:return frozenset()
        return frozenset(h for sp,h in self.chrom if sp==s and h!=c
                         and self.chromosome_pair(s,c,h))

    def extension(self,s,x,y,og):
        # Ordered continuation beyond the central block. Exclude reused loci.
        w=self.window
        if x.chrom==y.chrom and gap(x,y)<=10*w:return False
        for side in (-1,1):
            seen=[]
            for d in range(w+1,5*w+1):
                i=(x.lo if side<0 else x.hi)+side*d
                f=self.rank[s,x.chrom].get(i,('',))[0]
                if not f or f==og:continue
                for c,j in self.group[s].get(f,()):
                    if c!=y.chrom:continue
                    off=j-y.lo if j<y.lo else j-y.hi
                    if not w<abs(off)<=5*w:continue
                    if any(g!=f and old*off>0 and abs(old)<abs(off) for g,old in seen):return True
                    seen.append((f,off))
        return False

    def block_origin(self,s,og,x,y,panels):
        # A second, empty ancestral neighborhood indicates insertion of a block.
        if x.chrom!=y.chrom:
            partners=self.partners(s,x.chrom)
            if y.chrom in partners:return 'extended'
            if partners and self.partners(s,y.chrom):return 'local'
        same=False
        for panel in panels:
            for ref in panel:
                if og not in self.group[ref]:continue
                a,e=self.context(s,x.chrom,x.lo,x.hi,og,ref)
                b,h=self.context(s,y.chrom,y.lo,y.hi,og,ref)
                if (a and h) or (b and e):return 'insertion'
                if a & b:same=True
            if same:break
        if self.extension(s,x,y,og):return 'extended'
        return 'same_ancestor' if same else 'local'

def gap(a,b):
    if a.chrom!=b.chrom:return None
    return max(b.lo-a.hi,a.lo-b.hi)-1

def observe(db,split,sp,panels,chromosomes,registered=False):
    a,b=db.sites(sp,split.a.get(sp,()),split.b.get(sp,()))
    if not a or not b:return dict(state='missing',votes={},pairs=[],sites=[len(a),len(b)])
    # Each locus on the smaller arm contributes at most one informative pair.
    # Restrict distant evidence to pairs with no competing local boundary at that locus.
    by=defaultdict(list)
    for x in a:
        for y in b:
            d=gap(x,y);key=x if len(a)<=len(b)else y
            by[key].append((d if d is not None else float('inf'),x,y))
    pairs=[];counts=Counter()
    for arr in by.values():
        candidates=[]
        for d,x,y in sorted(arr):
            if d<=db.gap_limit:
                kind='tandem' if d==0 else 'proximal'
                candidates=[(0,x,y,kind,{'gap':d})]
                break
            chromosomes_pair=tuple(sorted((db.chrom[sp,x.chrom],db.chrom[sp,y.chrom])))
            if chromosomes_pair in chromosomes:
                candidates.append((1,x,y,'wgd',{'chromosomes':chromosomes_pair}))
                continue
            block=db.block(sp,x,y)
            if block:
                detail={'anchors':block}
                if registered:detail['origin']=db.block_origin(sp,split.og,x,y,panels)
                candidates.append((2,x,y,'segmental',detail))
            elif panels and not any(k[0]<=2 for k in candidates):
                donor,refs=db.polarize(sp,split.og,x,y,panels)
                if donor:
                    z=y if donor=='A' else x
                    direct=any(db.bracket(sp,z.chrom,z.lo,z.hi,split.og,r)=='empty' for r in refs)
                    candidates.append((3,x,y,'transposed',{'donor':donor,'refs':refs,'direct':direct}))
        if candidates:
            pr,x,y,label,detail=min(candidates,key=lambda p:(p[0],not p[4].get('direct',True),p[1],p[2]))
            if label=='transposed' and len({r[4]['donor']for r in candidates if r[4]['direct']==detail['direct']})>1:continue
            if label in ('transposed','segmental'):
                # A shared adjacent family can mark a very short copied interval.
                # Ignore self hits and very large repeat families.
                left={f:i for f,i,_ in db.markers(sp,x) if f!=split.og and len(db.group[sp][f])==2}
                same={f for f,i,_ in db.markers(sp,y) if f in left and (x.chrom!=y.chrom or i!=left[f])}
                if same:detail['carried']=sorted(same)
            counts[label]+=1
            pairs.append(dict(a=x.members,b=y.members,label=label,**detail))
    return dict(state='informative' if counts else 'distant',votes=dict(counts),pairs=pairs,sites=[len(a),len(b)])

