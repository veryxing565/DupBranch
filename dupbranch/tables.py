"""Portable, tab-delimited DupBranch results, one row per gene and event."""
from collections import Counter,defaultdict
from contextlib import closing,contextmanager
import csv
import json
import sqlite3
from .data import writer,pack
from .catalog import opened,setup
from .enrichment import TYPES
from .position import NA

FIELDS=('species gene event branch type review_type note orthogroups tested evidence '
        'event_type basis prior_eligible wgd_prior lineage wgd_nodes family_nodes '
        'older voting_species aliases gene_events species_genes')
SUMMARY=('species after wgd_prior genes tested duplicated multiple no_type partial complete '
         'wgd tandem proximal segmental transposed prior_only events unclassified_events')
VALID=set(TYPES)|{NA}
REVIEW=VALID|{'reject'}


def clean(value):
    return value.strip().lower()


def add_review(changes,eid,label,note):
    label=clean(label)
    note=note.strip()
    if not label and not note:return
    if not eid:
        raise ValueError('A reviewed row must have an event ID.')
    if label and label not in REVIEW:
        raise ValueError(f'Invalid review_type for {eid}. Use one of: '+', '.join(sorted(REVIEW)))
    if eid in changes:
        previous,comment=changes[eid]
        if previous and label and previous!=label:
            raise ValueError(f'Conflicting review_type values for {eid}: {previous} / {label}')
        if note and comment and comment!=note:
            raise ValueError(f'Conflicting notes for {eid}')
        label,note=label or previous,note or comment
    changes[eid]=(label,note)


def get_reviews(db,path):
    changes={}
    if path:
        with path.open(encoding='utf-8-sig',newline='') as f:
            rd=csv.DictReader(f,delimiter='\t')
            if not {'event','review_type'}<=set(rd.fieldnames or []):
                raise ValueError('The review file needs event and review_type columns')
            for x in rd:
                if None in x or None in x.values():raise ValueError(f'Bad review row {rd.line_num}')
                add_review(changes,x['event'],x['review_type'],x.get('note',''))
        if not changes:raise ValueError('The review file contains no edits')
        for eid,(label,note) in changes.items():
            row=db.execute('select known from events where eid=?',(eid,)).fetchone()
            if not row:raise ValueError('Unknown review event '+eid)
            if label=='wgd' and not row[0]:raise ValueError('WGD review outside registered branches: '+eid)
    return changes


def lineage(info,sp):
    parents={r['child_node']:(r['parent_node'],r['branch_id']) for r in info['branches']}
    chain=[sp]
    wgd=[]
    custom=[]
    while chain[-1]!=info['after']:
        child=chain[-1]
        parent,branch=parents[child]
        if branch in info['registered']:wgd.append(child)
        if branch!=parent+'->'+child:custom.append([child,branch])
        chain.append(parent)
    return chain[::-1],wgd[::-1],custom


def export_tables(source,out,split=False):
    with opened(source) as (db,info), writer(out/'summary.tsv',SUMMARY) as summary:
        mode=info['wgd_prior']
        aliases=defaultdict(list)
        split_info={}
        def split_detail(sids,arms):
            details=[]
            older=set()
            for sid,side in zip(sids.split('|'),arms.split('|'),strict=True):
                if sid not in split_info:
                    og,v,previous=db.execute('select og,vertex,older from splits where sid=?',(sid,)).fetchone()
                    split_info[sid]=(og+'/'+v,json.loads(previous))
                family,earlier=split_info[sid]
                details.append(family+'['+side.upper()+']')
                older.update(earlier)
            return ';'.join(details),';'.join(sorted(older))
        def write_species(sp,total,put):
            chain,wgd,custom=lineage(info,sp)
            if any('>' in name or ';' in name for name in chain):
                raise ValueError('Node IDs cannot contain > or ; in the portable table')
            trace='>'.join(chain) if not custom else pack([chain,custom])
            stems=';'.join(wgd)
            stats=Counter(genes=total)
            event_labels={}
            aliases.clear()
            for gene,alias in db.execute('select gene,alias from aliases where sp=?',(sp,)):
                aliases[gene].append(alias)
            cur=db.execute("""select l.gene,l.eid,l.call,l.proof,l.sids,l.arms,e.branch,e.depth,
                e.label,e.basis,e.can,e.voters from links l join events e on l.eid=e.eid
                where l.sp=? order by l.gene,e.depth,l.eid""",(sp,))
            x=next(cur,None)
            for gene,tested,groups in db.execute('select gene,tested,og from genes where sp=? order by gene',(sp,)):
                stats['tested']+=tested
                labels=set()
                unknown=0
                evidence_wgd=False
                items=[]
                while x and x['gene']==gene:
                    apply=mode=='on' and x['can']
                    event_labels[x['eid']]='wgd' if apply else x['label']
                    label='wgd' if apply else x['call']
                    if label!=NA:labels.add(label)
                    else:unknown+=1
                    evidence_wgd|=x['call']=='wgd'
                    family,previous=split_detail(x['sids'],x['arms'])
                    items.append([sp,gene,x['eid'],x['branch'],label,'','',groups,tested,x['proof'],
                                  x['label'],x['basis'],x['can'],mode,trace,stems,family,previous,
                                  ';'.join(json.loads(x['voters']))])
                    x=next(cur,None)
                n=len(items)
                if n:
                    stats['duplicated']+=1
                    stats['multiple']+=int(n>1)
                    stats['no_type' if not labels else 'partial' if unknown else 'complete']+=1
                    stats['prior_only']+=int('wgd' in labels and not evidence_wgd)
                    stats.update(labels)
                else:
                    items=[[sp,gene,'','','','','',groups,tested,'','','',0,mode,trace,stems,'','','']]
                for row in items:put(row+[';'.join(sorted(aliases[gene])),n,total])
            if x:raise ValueError('Inconsistent link order')
            stats['events']=len(event_labels)
            stats['unclassified_events']=sum(label==NA for label in event_labels.values())
            summary([sp,info['after'],mode]+[stats[k] for k in SUMMARY.split()[3:]])
        sizes=list(db.execute('select sp,count(*) from genes group by sp order by sp'))
        if split:
            folder=out/'results'
            folder.mkdir()
            for sp,total in sizes:
                if '/' in sp or '\\' in sp or ':' in sp:raise ValueError('Unsafe species file name')
                with writer(folder/(sp+'.tsv'),FIELDS)as put:write_species(sp,total,put)
        else:
            with writer(out/'results.tsv',FIELDS)as put:
                for sp,total in sizes:write_species(sp,total,put)
    print('Results: summary.tsv, '+('results/*.tsv' if split else 'results.tsv')+' and dupbranch.sqlite')


def parse_trace(trace,sp,stems):
    if trace.startswith('['):
        chain,overrides=json.loads(trace)
        custom=dict(overrides)
    else:chain,custom=trace.split('>'),{}
    if len(chain)<2 or chain[-1]!=sp or len(chain)!=len(set(chain)):
        raise ValueError('Invalid lineage for '+sp)
    known=set(stems.split(';')) if stems else set()
    if not known<=set(chain[1:]):raise ValueError('Invalid WGD node in '+sp)
    edges=[dict(parent_node=p,child_node=c,branch_id=custom.get(c,p+'->'+c)) for p,c in zip(chain,chain[1:])]
    return chain[0],edges,[r['branch_id']for r in edges if r['child_node']in known]


def select_species(path,names,specified):
    if specified:return specified
    wanted=set(names)
    choices=defaultdict(set)
    with path.open(encoding='utf-8-sig',newline='')as f:
        rd=csv.reader(f,delimiter='\t')
        h=next(rd)
        gi,si=h.index('gene'),h.index('species')
        ai=h.index('aliases')if 'aliases'in h else None
        for r in rd:
            if len(r)!=len(h):raise ValueError(f'Malformed record at line {rd.line_num}')
            if r[gi] in wanted:choices[r[gi]].add(r[si])
            if ai is not None and r[ai]:
                for key in r[ai].split(';'):
                    if key in wanted:choices[key].add(r[si])
    missing=wanted-choices.keys()
    if missing:raise ValueError('Unknown gene IDs: '+', '.join(sorted(missing)[:5]))
    species=set.intersection(*choices.values())
    if len(species)!=1:raise ValueError('Mixed species or ambiguous gene IDs. Supply --species for a single species.')
    return next(iter(species))


def load_table(db,path,sp):
    meta=None
    changes={}
    counts={}
    defs={}
    events={}
    split_id={}
    node_data=None
    valid_proof={'observed_locus','nested_split','other_species','chromosome_family'}
    with path.open(encoding='utf-8-sig',newline='')as f:
        rd=csv.reader(f,delimiter='\t')
        h=next(rd)
        keys=[h.index(k) for k in ('species','event','review_type','note')]
        si,ei,ri,ni=keys
        for values in rd:
            if len(values)!=len(h):raise ValueError(f'Malformed table line {rd.line_num}')
            if values[ri] or values[ni]:add_review(changes,values[ei],values[ri],values[ni])
            if values[si]!=sp:continue
            x=dict(zip(h,values))
            gene=x['gene']
            eid=x['event']
            mode=x['wgd_prior']
            attrs=(x['lineage'],x['wgd_nodes'],mode,x['species_genes'])
            if node_data is None:
                if mode not in ('on','off'):raise ValueError('Invalid WGD mode')
                node_data=attrs
                start,br,reg=parse_trace(x['lineage'],sp,x['wgd_nodes'])
                meta=dict(after=start,branches=br,registered=reg,wgd_prior=mode)
                depths={e['branch_id']:i for i,e in enumerate(br,1)}
            if node_data!=attrs:raise ValueError('Inconsistent species metadata for '+sp)
            record=(x['tested'],x['orthogroups'],x['aliases'],int(x['gene_events']))
            if not gene or record[0] not in ('0','1') or record[3]<0:raise ValueError('Bad gene fields near '+gene)
            if gene not in defs:
                defs[gene]=record
                counts[gene]=0
                db.execute('insert into genes values(?,?,?,?)',(sp,gene,*record[:2]))
                for alias in x['aliases'].split(';'):
                    if alias:db.execute('insert into aliases values(?,?,?)',(alias,sp,gene))
            elif defs[gene]!=record or not eid:raise ValueError('Conflicting gene rows for '+gene)
            if not eid:
                if record[3] or x['type'] or x['branch']:raise ValueError('Event ID missing for '+gene)
                continue
            counts[gene]+=1
            branch=x['branch']
            can=int(x['prior_eligible'])
            label=x['event_type']
            if branch not in depths or label not in VALID or can not in (0,1):
                raise ValueError('Invalid event fields at '+eid)
            if can and (label!=NA or branch not in reg or x['basis']!='no_diagnostic_position'):
                raise ValueError('Inconsistent prior for '+eid)
            state=branch,label,x['basis'],can,x['voting_species']
            if eid not in events:
                events[eid]=state
                voters=pack(x['voting_species'].split(';')if x['voting_species']else [])
                db.execute('insert into events values(?,?,?,?,?,?,?,?)',
                           (eid,branch,depths[branch],label,x['basis'],int(branch in reg),can,voters))
            elif events[eid]!=state:raise ValueError('Conflicting event rows for '+eid)
            raw=label if valid_proof.intersection(x['evidence'].split('|')) else NA
            if x['type']!=('wgd' if can and mode=='on' else raw):
                raise ValueError('Keep original type intact and enter changes in review_type at '+eid)
            sids=[]
            sides=[]
            older=x['older'].split(';') if x['older'] else []
            for token in x['family_nodes'].split(';'):
                if not token.endswith(('[A]','[B]')) or '/' not in token:raise ValueError('Invalid family_nodes at '+eid)
                og,v=token[:-3].rsplit('/',1)
                key=eid,og,v,x['older']
                if key not in split_id:
                    split_id[key]=str(len(split_id))
                    db.execute('insert into splits values(?,?,?,?)',(split_id[key],og,v,pack(older)))
                sids.append(split_id[key])
                sides.append(token[-2].lower())
            try:
                db.execute('insert into links values(?,?,?,?,?,?,?)',
                           (sp,gene,eid,raw,x['evidence'],'|'.join(sids),'|'.join(sides)))
            except sqlite3.IntegrityError as exc:raise ValueError(f'Duplicate {gene} / {eid}')from exc
    if meta is None:raise ValueError('Species missing from results: '+sp)
    if len(defs)!=int(node_data[3]) or any(n!=defs[g][3] for g,n in counts.items()):
        raise ValueError('Incomplete species table. Preserve all rows, use review_type=reject to exclude events.')
    for eid,(label,note) in changes.items():
        if eid in events and label=='wgd' and events[eid][0] not in reg:
            raise ValueError('WGD review outside registered branches: '+eid)
    db.execute('create index gene_name on genes(gene)')
    db.execute('create index aliases_name on aliases(alias)')
    meta['reviews']={k:v for k,v in changes.items() if k in events}
    return meta


@contextmanager
def source(a,names):
    path=a.run
    if path.is_dir() or path.suffix.lower() in ('.sqlite','.db','.sqlite3'):
        with opened(path) as (db,info):
            info['reviews']=get_reviews(db,a.review)
            yield db,info
        return
    with path.open(encoding='utf-8-sig',newline='')as f:
        h=next(csv.reader(f,delimiter='\t'),[])
    if not set(FIELDS.split())<=set(h) or len(set(h))!=len(h):
        raise ValueError('Use a DupBranch results.tsv, a results directory, or dupbranch.sqlite. A summary table lacks event links.')
    sp=select_species(path,names,a.species)
    with closing(sqlite3.connect(':memory:')) as db:
        setup(db)
        db.row_factory=sqlite3.Row
        info=load_table(db,path,sp)
        for eid,pair in get_reviews(db,a.review).items():
            add_review(info['reviews'],eid,*pair)
        yield db,info
