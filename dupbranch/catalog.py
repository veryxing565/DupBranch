"""An immutable read-only search catalog plus two human-readable tables."""
import json
import sqlite3
from contextlib import contextmanager, closing
from .data import pack, rows, writer
from .position import NA

SCHEMA=1
NAME='dupbranch.sqlite'


@contextmanager
def opened(path):
    path=path/NAME if path.is_dir() else path
    with closing(sqlite3.connect(path.resolve().as_uri()+'?mode=ro',uri=True)) as con:
        con.row_factory=sqlite3.Row
        if con.execute('pragma user_version').fetchone()[0]!=SCHEMA:
            raise ValueError('Expected a DupBranch 0.7 catalog')
        meta=json.loads(con.execute('select info from run').fetchone()[0])
        yield con,meta


def setup(db):
    db.executescript("""
        pragma journal_mode=off;
        pragma synchronous=off;
        pragma temp_store=memory;
        pragma cache_size=-131072;
        pragma user_version=1;
        create table run(info text);
        create table genes(sp text,gene text,tested integer,og text,primary key(sp,gene)) without rowid;
        create table aliases(alias text,sp text,gene text);
        create table events(eid text primary key,branch text,depth integer,label text,basis text,
            known integer,can integer,voters text) without rowid;
        create table splits(sid text primary key,og text,vertex text,older text) without rowid;
        create table links(sp text,gene text,eid text,call text,proof text,sids text,arms text,
            primary key(sp,gene,eid)) without rowid;
        """)


def compile_catalog(source,raw,out,registered):
    info=json.loads((raw/'run.json').read_text())
    info['branches']=list(rows(source/'branches.tsv'))
    info['registered']=sorted(registered)
    info['schema']=SCHEMA
    print('Indexing gene histories...',flush=True)
    with closing(sqlite3.connect(out/NAME)) as db:
        setup(db)
        db.execute('insert into run values(?)',(pack(info),))
        db.executemany('insert into splits values(?,?,?,?)',
            ((x['split'],x['family'],x['vertex'],x['older_same_branch'])for x in rows(raw/'splits.tsv')))
        db.executemany('insert into events values(?,?,?,?,?,?,?,?)',
            ((x['event'],x['branch'],x['depth'],x['label_without_prior'],x['basis_without_prior'],
              x['known_wgd'],x['prior_eligible'],x['voting_species'])for x in rows(raw/'events.tsv')))
        with writer(raw/'event_summary.tsv','event branch label basis label_without_prior prior_applied families voting_species') as put:
            for x in rows(raw/'events.tsv'):
                put([x[k] for k in ('event','branch','label','basis','label_without_prior','prior_applied')]+
                    [';'.join(json.loads(x[k]))for k in ('families','voting_species')])
        counts={}
        def links():
            for x in rows(raw/'links.tsv'):
                key=x['species'],x['gene']
                c=counts.get(key)
                if c is None:c=counts[key]=[0,0,set(),0]
                c[0]+=1
                if x['candidate']==NA:c[1]+=1
                else:c[2].add(x['candidate'])
                c[3]+=int(x['prior_applied'])
                yield (*key,x['event'],x['candidate_without_prior'],x['evidence_without_prior'],x['split_ids'],x['arms'])
        db.executemany('insert into links values(?,?,?,?,?,?,?)',links())
        children={e['parent_node'] for e in info['branches']}
        tips={e['child_node'] for e in info['branches']}-children
        allowed=set()
        todo=[info['after']]
        while todo:
            node=todo.pop()
            if node in tips:allowed.add(node)
            todo.extend(e['child_node']for e in info['branches']if e['parent_node']==node)
        if info['single']:allowed={info['single']}
        with writer(raw/'gene_summary.tsv','species gene tested events unknown types prior_events orthogroups')as put:
            def genes():
                for x in rows(source/'gene_id_map.tsv'):
                    s,g=x['species'],x['gene_id']
                    if s not in allowed:continue
                    n,unknown,types,priors=counts.pop((s,g),(0,0,set(),0))
                    og=';'.join(json.loads(x['orthogroups']))
                    tested=int(x.get('tested',1))
                    put([s,g,tested,n,unknown,';'.join(sorted(types)),priors,og])
                    for alias in json.loads(x.get('aliases','[]')):
                        db.execute('insert into aliases values(?,?,?)',(alias,s,g))
                    yield s,g,tested,og
            db.executemany('insert into genes values(?,?,?,?)',genes())
        if counts:raise ValueError(f'Links outside input map: {len(counts)}')
        db.execute('create index gene_name on genes(gene)')
        db.execute('create index sequence_name on aliases(alias)')
        db.commit()
        if db.execute('pragma quick_check').fetchone()[0]!='ok':
            raise ValueError('Database integrity check failed')

