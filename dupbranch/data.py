"""Input boundary. No inferred mechanism, previous evidence grade or position is read."""
import csv, hashlib, json
from collections import defaultdict
from pathlib import Path
from contextlib import contextmanager
from dataclasses import dataclass

csv.field_size_limit(100_000_000)

def rows(path):
    with Path(path).open(encoding='utf-8-sig',newline='') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            if None in r or None in r.values():raise ValueError('Malformed table '+str(path))
            yield r

def sha(path):
    with path.open('rb') as f:
        h=hashlib.sha256()
        for part in iter(lambda:f.read(1024**2),b''):h.update(part)
        return h.hexdigest()

def pack(v):
    return json.dumps(v,ensure_ascii=False,separators=(',',':'),sort_keys=True)

@contextmanager
def writer(path,fields):
    with path.open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(fields.split())
        yield w.writerow

class Tree:
    def __init__(self,p):
        self.parent={};self.children=defaultdict(list);self.leaves={};self.edge={}
        self.depth={}
        for r in rows(p):
            a,b=r['parent_node'],r['child_node']
            if b in self.parent:raise ValueError('Repeated child')
            self.parent[b]=a;self.children[a].append(b)
            self.edge[b]=r['branch_id']
        roots=set(self.children)-set(self.parent)
        if len(roots)!=1:raise ValueError('Expected one root')
        self.root,=roots
        def visit(n,d):
            self.depth[n]=d
            ch=sorted(self.children.get(n,[]))
            self.leaves[n]=set.union(*(visit(k,d+1)for k in ch)) if ch else {n}
            return self.leaves[n]
        visit(self.root,0)
        if len(self.depth)!=len(self.parent)+1:raise ValueError('Disconnected tree')
        self.daughter={(n,s):k for n,ch in self.children.items() for k in ch for s in self.leaves[k]}
    def path(self,after,node):
        path=[]
        while node!=after:
            if node not in self.parent:raise ValueError('Start node must be an ancestor')
            path.append(node);node=self.parent[node]
        return path[::-1]
    def outgroups(self,n):
        while n in self.parent:
            p=self.parent[n]
            yield sorted(self.leaves[p]-self.leaves[n])
            n=p

@dataclass(slots=True)
class Split:
    sid:str
    eid:str
    node:str
    og:str
    vertex:str
    a:dict
    b:dict
    leaves:frozenset

def arms(txt):
    a=defaultdict(set)
    for sp,g in json.loads(txt):a[sp].add(g)
    return {s:frozenset(gs)for s,gs in a.items()}

def placement(tree,n,a,b,support,matched,min_support=0.5):
    if n not in tree.parent or not matched:return 'unmatched_tree'
    if not (set(a)|set(b))<=tree.leaves[n]:return 'outside_clade'
    if any(a[s]&b[s]for s in a.keys()&b.keys()):return 'arm_overlap'
    paired=a.keys()&b.keys()
    if not paired or support<min_support:return 'insufficient_retention'
    if n in tree.children and len({tree.daughter[n,s]for s in paired})<2:
        return 'one_daughter'
    return 'supported'

def load_splits(src,tree,after,reject,min_support=0.5):
    keep=set(tree.parent) if after==tree.root else set()
    if after not in tree.children:raise ValueError('Invalid ancestral node')
    todo=list(tree.children[after])
    while todo:
        n=todo.pop();keep.add(n);todo.extend(tree.children.get(n,()))
    events=defaultdict(list);index={};by_gene=defaultdict(list)
    for r in rows(src/'family_duplications.tsv'):
        n=r['reported_species_node']
        if n not in keep:continue
        sid,eid=r['family_duplication_id'],r['event_id']
        a,b=arms(r['copy_a']),arms(r['copy_b'])
        status=placement(tree,n,a,b,float(r['orthofinder_support']or 0),r['resolved_tree_status']=='matched',min_support)
        if status!='supported':
            reject([sid,eid,n,status]);continue
        if not eid or not sid or sid in index:raise ValueError('Missing or repeated split identifier')
        if events[eid] and events[eid][0].node!=n:raise ValueError('Incompatible branches in event')
        leaves=frozenset((s,g)for side in (a,b)for s,gs in side.items()for g in gs)
        f=Split(sid,eid,n,r['orthogroup'],r['gene_tree_node'],a,b,leaves)
        index[sid]=f;events[eid].append(f)
        for k in leaves:by_gene[k].append(f)
    return events,index,by_gene

def controls(source,corr,tree):
    known=set();chrom=defaultdict(set);families=set()
    if source.is_file():known={r['branch_id']for r in rows(source)}
    if corr:
        for r in rows(corr):
            n=r['node']
            if tree.edge.get(n) not in known or r['passes']!='1':continue
            for side in ('left','right'):
                sp=r[side+'_target']
                chrom[n,sp].add(tuple(sorted(r[side+'_chromosome_'+x] for x in ('1','2'))))
            for item in r['common_events'].split(';'):
                if item:families.add((n,item))
    return known,chrom,families

