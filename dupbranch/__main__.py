import argparse, json, tempfile, shutil, sqlite3
from collections import defaultdict
from pathlib import Path
from . import __version__
from .data import rows,writer,pack,sha,Tree,load_splits,controls
from .catalog import compile_catalog,opened,NAME
from .tables import export_tables
from .engine import classify,encode
from .prior import LINK_EXTRA, eligible, link_view, gene_view
from .position import Genome,NA

def build(a,out):
    src=a.input;tree=Tree(src/'branches.tsv')
    if a.single and a.single not in tree.leaves.get(a.after,()):raise ValueError('Invalid comparison species')
    files=[src/f for f in ('branches.tsv','gene_id_map.tsv','family_duplications.tsv')]
    stem=src/'wgd_controls.tsv'
    if stem.is_file():files.append(stem)
    if a.correspondences:files.append(a.correspondences)
    hashes={p.name:sha(p)for p in files}
    with writer(out/'branches.tsv','branch_id parent_node child_node depth')as write:
        for n,p in sorted(tree.parent.items()):write([tree.edge[n],p,n,tree.depth[n]])
    with writer(out/'excluded.tsv','split event reported_node reason')as write:
        ev,index,bygene=load_splits(src,tree,a.after,write,getattr(a,'min_support',0.5))
    print(f'Classifying {len(ev):,} supported events after {a.after}...',flush=True)
    db=Genome(src/'gene_id_map.tsv',getattr(a,'gap',10),getattr(a,'window',10))
    mode=getattr(a,'wgd_prior',None) or 'on'
    ctrl=controls(stem,a.correspondences,tree)
    if ctrl[0]-set(tree.edge.values()):raise ValueError('Unknown WGD branch in controls')
    if a.correspondences and not ctrl[0]:raise ValueError('Specify a WGD node with --wgd or supply controls')
    print('WGD prior: '+(mode if ctrl[0] else 'inactive (no registered branch)'),flush=True)
    info=classify(ev,bygene,db,tree,ctrl,out,a.single,mode)
    info.update(min_support=getattr(a,'min_support',0.5),gap=db.gap_limit,window=db.window,
                registered=sorted(ctrl[0]))
    info.update(version=__version__,after=a.after,single=a.single,inputs=hashes)
    (out/'run.json').write_text(json.dumps(info,sort_keys=True,indent=2)+'\n')
    print(f"Classified: {len(ev)-info['types'].get(NA,0):,}  |  Unclassified: {info['types'].get(NA,0):,}",flush=True)

def query(a,out):
    src=a.run;info=json.loads((src/'run.json').read_text())
    tree=Tree(src/'branches.tsv');start=a.after or info['after']
    if info['single'] and info['single']!=a.species:raise ValueError('Single-species control mismatch')
    if a.species not in tree.leaves[info['after']]:raise ValueError('Not a descendant species')
    tree.path(info['after'],start)
    path={tree.edge[n]for n in tree.path(start,a.species)}
    wanted=set(a.genes.read_text(encoding='utf-8-sig').split()) if a.genes else None
    mode=getattr(a,'wgd_prior',None) or info.get('wgd_prior','on')
    # rc.1 catalogs do not store a reversible view. Reconstruct eligibility using raw events.
    legacy=None
    if 'wgd_prior' not in info:
        legacy={x['event'] for x in rows(src/'events.tsv') if x['branch'] in path and eligible(x)}
    records=defaultdict(list)
    for x in rows(src/'links.tsv'):
        if x['species']!=a.species or x['branch'] not in path:continue
        if wanted is not None and x['gene'] not in wanted:continue
        can=x['event'] in legacy if legacy is not None else x['prior_eligible']=='1'
        records[x['gene']].append(link_view(x,can,mode))
    if wanted is not None:
        (out/'not_in_history.txt').write_text(''.join(k+'\n'for k in sorted(wanted-records.keys())))
    older={x['split']:set(json.loads(x['older_same_branch'])) for x in rows(src/'splits.tsv') if x['branch'] in path}
    count=applied=0
    with (writer(out/'genes.tsv','gene events typed missing complete types types_without_prior prior_events wgd_status')as gene,
          writer(out/'history.tsv','gene event branch depth event_type candidate evidence split_ids arms later_splits known_wgd same_branch_count older_same_branch unresolved_order '+LINK_EXTRA)as history):
        for g,ls in sorted(records.items()):
            typed=sum(x['candidate']!=NA for x in ls)
            labels=sorted({x['candidate']for x in ls}-{NA})
            gene([g,len(ls),typed,len(ls)-typed,int(typed==len(ls)),';'.join(labels)]+gene_view(ls))
            events={x['event']for x in ls}
            prior={x['event']:events&set.union(*(older[s]for s in x['split_ids'].split('|'))) for x in ls}
            for x in sorted(ls,key=lambda r:(int(r['depth']),len(prior[r['event']]),r['event'])):
                eid=x['event']
                peers={r['event'] for r in ls if r['branch']==x['branch'] and r['event']!=eid}
                tied=peers-prior[eid]-{e for e in peers if eid in prior[e]}
                history([x[k]for k in 'gene event branch depth event_type candidate evidence split_ids arms later_splits known_wgd'.split()]
                      +[len(peers)+1,pack(sorted(prior[eid])),pack(sorted(tied))]+encode(x,LINK_EXTRA))
                applied+=x['prior_applied']
                count+=1
    (out/'query.json').write_text(pack(dict(version=__version__,source_version=info['version'],wgd_prior=mode,
        prior_links=applied,source=sha(src/'events.tsv'),
        species=a.species,after=start,genes=len(records),links=count))+'\n')
    print(a.species,len(records),count)


def pipeline(a,out):
    if not 0<=a.min_support<=1 or a.gap<0 or a.window<1:
        raise ValueError('Use support 0..1, nonnegative gap and positive window')
    print('DupBranch '+__version__+'  |  Build', flush=True)
    if a.from_run:
        if (a.input or a.orthofinder or a.annotations or a.wgd_controls or a.wgd or a.chromosomes
                or a.correspondences or a.after or a.single or a.keep_work or a.wgd_prior is not None
                or a.min_support!=0.5 or a.window!=10 or a.gap!=10):
            raise ValueError('--from-run reuses stored calls. Only -o and --split-table apply.')
        with opened(a.from_run) as (db,info):
            with sqlite3.connect(out/NAME) as dest:
                db.backup(dest)
            dest.close()
        export_tables(out,out,a.split_table)
        return
    work=out/'work'
    work.mkdir()
    src=work/'inputs'
    raw=work/'classified'
    raw.mkdir()
    src.mkdir()
    if a.input:
        if a.orthofinder or a.annotations or a.chromosomes:
            raise ValueError('Choose raw input or --input for a normalized catalog, not both')
        for name in ('branches.tsv','family_duplications.tsv','gene_id_map.tsv','wgd_controls.tsv'):
            if name!='wgd_controls.tsv' or (a.input/name).exists():
                shutil.copyfile(a.input/name,src/name)
    else:
        if not a.orthofinder or not a.annotations:
            raise ValueError('Supply the OrthoFinder results directory and annotation directory')
        from .orthofinder import import_data
        import_data(a,src)
    tree=Tree(src/'branches.tsv')
    if not a.input and not a.chromosomes:
        print('Using GFF sequence IDs for order. Supply --chromosomes to mask unplaced scaffolds.')
    a.after=a.after or tree.root
    if a.after not in tree.children:raise ValueError('Choose an internal node shown by dupbranch map')
    if a.wgd_controls:shutil.copyfile(a.wgd_controls,src/'wgd_controls.tsv')
    if a.wgd:
        existing=src/'wgd_controls.tsv'
        values={r['branch_id']:r.get('reference','') for r in rows(existing)} if existing.is_file() else {}
        for node in a.wgd:
            if node not in tree.edge:raise ValueError(f'No incoming branch for {node}')
            values[tree.edge[node]]='user supplied'
        with writer(existing,'branch_id reference') as put:
            for item in sorted(values.items()):put(item)
    a.input=src
    build(a,raw)
    info=json.loads((raw/'run.json').read_text())
    compile_catalog(src,raw,out,info['registered'])
    export_tables(out,out,a.split_table)
    if not a.keep_work:shutil.rmtree(work)


def parser():
    p=argparse.ArgumentParser(prog='dupbranch',usage='dupbranch COMMAND [options]',
        description='Classify duplications and trace gene histories across species.',
        epilog='Use dupbranch COMMAND -h for examples and options.')
    sub=p.add_subparsers(dest='cmd',required=True,title='Commands',metavar='COMMAND')
    p._action_groups.insert(0,p._action_groups.pop())
    p._optionals.title='Options'
    p.add_argument('--version',action='version',version='DupBranch '+__version__)
    b=sub.add_parser('build',help='Classify duplications from OrthoFinder and GFF3',
        usage='dupbranch build RESULTS GFF [options]',add_help=False,
        epilog='Example: dupbranch build Results_Jan01 annotations --after N0 --wgd N2')
    g=b.add_argument_group('Required inputs')
    g.add_argument('orthofinder',type=Path,nargs='?',metavar='RESULTS',help='OrthoFinder Results_* directory')
    g.add_argument('annotations',type=Path,nargs='?',metavar='GFF',help='Directory of SPECIES.gff3 or SPECIES.gff3.gz files')
    g=b.add_argument_group('Analysis')
    g.add_argument('-o','--out',type=Path,default=Path('dupbranch-results'),metavar='DIR',help='New output directory (default: dupbranch-results)')
    g.add_argument('--after',metavar='NODE',help='Start below this node (default: root)')
    g.add_argument('--wgd',action='append',metavar='NODE',help='Register a WGD on the branch entering NODE. Repeat as needed.')
    g.add_argument('--wgd-prior',choices=['on','off'],help='Fill uncertain events on registered branches (default: on)')
    g=b.add_argument_group('Optional evidence')
    for flag,desc in [('chromosomes','Chromosome assignments'),('wgd-controls','WGD branch registry'),('correspondences','Shared chromosome pairs from AWGDS')]:
        g.add_argument('--'+flag,type=Path,metavar='TSV',help=desc)
    g=b.add_argument_group('Advanced')
    g.add_argument('--min-support',type=float,default=0.5,metavar='P',help='Minimum OrthoFinder support (default: 0.5)')
    g.add_argument('--gap',type=int,default=10,metavar='N',help='Maximum intervening genes for proximal copies (default: 10)')
    g.add_argument('--window',type=int,default=10,metavar='N',help='Flanking genes per side (default: 10)')
    g.add_argument('--split-table',action='store_true',help='Write one results table per species')
    g.add_argument('--keep-work',action='store_true',help='Keep intermediate files')
    g.add_argument('--input',type=Path,metavar='DIR',help='Use normalized inputs in place of RESULTS and GFF')
    g.add_argument('--from-run',type=Path,metavar='DIR',help='Re-export an existing catalog without reclassification')
    g.add_argument('--single',metavar='NAME',help='Restrict evidence to one species for comparison')
    m=sub.add_parser('map',help='Find node names on the species tree',add_help=False,
        usage='dupbranch map SOURCE [--node NODE] [-o FILE.svg]')
    m.add_argument_group('Required input').add_argument('source',type=Path,metavar='SOURCE',help='OrthoFinder results, labeled Newick or build directory')
    g=m.add_argument_group('Display')
    g.add_argument('--node',help='Show the subtree starting at NODE')
    g.add_argument('-o','--out',type=Path,metavar='FILE.svg',help='Save an SVG instead of printing the tree')
    q=sub.add_parser('search',help='Summarize a species, trace a gene or test a gene set',add_help=False,
        usage='dupbranch search [RUN] (--species NAME | --gene ID | --set FILE) [options]',
        epilog='Example: dupbranch search --set targets.txt --family-test matched')
    g=q.add_argument_group('Query')
    g.add_argument('run',type=Path,nargs='?',metavar='RUN',default=Path('dupbranch-results'),help='Build directory, SQLite or results.tsv (default: dupbranch-results)')
    g.add_argument('--species',metavar='NAME',help='Summarize events or specify the species for gene IDs')
    what=g.add_mutually_exclusive_group()
    what.add_argument('--gene',metavar='ID',help='Trace one gene or OrthoFinder sequence')
    what.add_argument('--set','--genes',type=Path,dest='gene_set',metavar='FILE',help='Test a gene set (one ID per line)')
    g=q.add_argument_group('Scope')
    g.add_argument('--after',metavar='NODE',help='Start below a node within the build range')
    g.add_argument('--wgd-prior',choices=['on','off'],help='Override the saved WGD prior')
    g.add_argument('--review',type=Path,metavar='TSV',help='Apply event corrections for this query only')
    g=q.add_argument_group('Gene sets only')
    bg=g.add_mutually_exclusive_group()
    bg.add_argument('--background',type=Path,metavar='FILE',help='Use background IDs including targets')
    bg.add_argument('--controls',type=Path,metavar='FILE',help='Use comparison IDs excluding targets')
    g.add_argument('--family-test',choices=('ordinary','matched'),help='Permute whole families. Matched also controls for size and duplication depth.')
    g.add_argument('--unit',choices=('gene','family'),default='gene',help='Counting unit for Fisher tests (default: gene)')
    g=q.add_argument_group('Output')
    g.add_argument('--detail',action='store_true',help='Show additional evidence or statistics')
    g.add_argument('--tsv',action='store_true',help='Print tab-separated results')
    for cmd in (b,m,q):
        cmd.add_argument_group('Help').add_argument('-h','--help',action='help',help='Show this help and exit')
    return p

def main():
    p=parser()
    a=p.parse_args()
    try:
        if a.cmd=='search':
            from .search import search
            return search(a)
        if a.cmd=='map':
            from .display import show
            return show(a)
        dest=a.out.absolute()
        if dest.exists() or dest.is_symlink():p.error('Use a new output directory')
        dest.parent.mkdir(parents=True,exist_ok=True)
        with tempfile.TemporaryDirectory(dir=dest.parent)as stage:
            work=Path(stage)/'catalog'
            work.mkdir()
            pipeline(a,work)
            if dest.exists()or dest.is_symlink():p.error('Output path already exists')
            work.rename(dest)
            print(f"Saved to {a.out}/")
    except (OSError,ValueError,KeyError,sqlite3.Error) as exc:
        p.exit(2,f'dupbranch {a.cmd}: {exc}\n')
if __name__=='__main__':main()
