"""Finite-set contrasts. All denominators are counts of distinct units."""
from dataclasses import dataclass
from math import exp, lgamma, log2, fsum

TYPES=('wgd','tandem','proximal','segmental','transposed')


def fisher(a,b,c,d):
    """Two-sided conditional hypergeometric test, probability ordering."""
    if min(a,b,c,d)<0:raise ValueError('Negative cell')
    n,m,k=a+b,c+d,a+c
    lo,hi=max(0,k-m),min(n,k)
    if lo==hi:return 1.0
    def logchoose(n,k):
        return lgamma(n+1)-lgamma(k+1)-lgamma(n-k+1)
    def weight(j):
        return logchoose(n,j)+logchoose(m,k-j)
    threshold=weight(a)+1e-9
    mode=max(lo,min(hi,((n+1)*(k+1))//(n+m+2)))
    top=weight(mode)
    w=[weight(j) for j in range(lo,hi+1)]
    return min(1.,fsum(exp(v-top) for v in w if v<=threshold)/fsum(exp(v-top) for v in w))


def adjust(ps):
    """Benjamini-Hochberg adjusted p values, in input order."""
    q=[1.]*len(ps)
    running=1.
    for rank,i in reversed(list(enumerate(sorted(range(len(ps)),key=ps.__getitem__),1))):
        running=min(running,ps[i]*len(ps)/rank)
        q[i]=running
    return q


def effects(x,n,y,r):
    """Proposal C versus the full universe B and a disjoint contrast versus B minus A."""
    def odds(k,size):
        return (k+.5)/(size-k+.5)
    return log2(odds(x,n)/odds(x+y,n+r)),log2(odds(x,n)/odds(y,r))


@dataclass(frozen=True)
class Member:
    hits: frozenset
    possible: frozenset
    unresolved: bool
    prior: bool


def combine(members):
    hits=frozenset().union(*(m.hits for m in members))
    possible=frozenset().union(*(m.possible for m in members))-hits
    return Member(hits,possible,any(m.unresolved for m in members),any(m.prior for m in members))


def tipping(x,n,y,r,ux,uy):
    # The sign of the proposal's C is the sign of an integer cross-product.
    # One added hit in A shifts that product by 2*r, one in rest by -2*(n+1).
    diff=(2*x+1)*r-2*y*(n+1)
    if diff==0:return 'equal'
    size,avail,group=(2*(n+1),uy,'rest') if diff>0 else (2*r,ux,'A')
    need=(abs(diff)+size-1)//size
    return f'{group}+{need}' if need<=avail else 'stable'


def analyze(units,targets,registered):
    """Unknown assignments are allowed only on recorded, unresolved links.
    Both effects are monotone increasing in x and decreasing in y. Letting
    related genes vary independently gives outer, not probabilistic, limits.
    """
    n=len(targets)
    r=len(units)-n
    if not n or not r or not targets<=units.keys():
        raise ValueError('Need at least one eligible target and one other eligible background unit')
    result=[]
    for t in TYPES:
        x=y=ux=uy=0
        for g,v in units.items():
            if t in v.hits:
                if g in targets:x+=1
                else:y+=1
            elif t in v.possible:
                if g in targets:ux+=1
                else:uy+=1
        row=dict(type=t,a=x,b=n-x,c=y,d=r-y,u_set=ux,u_rest=uy,C=None,C_rest=None,
                 C_min=None,C_max=None,rest_min=None,rest_max=None,p=None,q=None,
                 direction='not_testable',sensitivity='NA',tip_C='NA')
        if t=='wgd' and not registered:
            row['direction']='no_WGD_branch'
        else:
            low,low_rest=effects(x,n,y+uy,r)
            high,high_rest=effects(x+ux,n,y,r)
            if x+y in (0,n+r):
                # A pseudocount alone would manufacture an effect.
                row['direction']='no_variation'
                row['p']=1.0
                row['sensitivity']='unresolved' if ux+uy else 'NA'
            else:
                c,d=effects(x,n,y,r)
                sign=x*r-y*n
                direction='equal' if not sign else 'higher' if sign>0 else 'lower'
                if sign and (sign*c<=0 or sign*d<=0):direction='sparse'
                if not ux+uy:sensitivity='unchanged'
                elif low>0 and low_rest>0 and x*r>(y+uy)*n:sensitivity='higher_all'
                elif high<0 and high_rest<0 and (x+ux)*r<y*n:sensitivity='lower_all'
                else:sensitivity='uncertain'
                row.update(C=c,C_rest=d,C_min=low,C_max=high,rest_min=low_rest,rest_max=high_rest,
                           p=fisher(x,n-x,y,r-y),direction=direction,sensitivity=sensitivity,
                           tip_C=tipping(x,n,y,r,ux,uy))
        result.append(row)
    tested=[x for x in result if x['p'] is not None]
    for x,q in zip(tested,adjust([x['p']for x in tested])):
        x['q']=q
    return result
