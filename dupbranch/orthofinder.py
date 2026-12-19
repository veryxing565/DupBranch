"""Direct OrthoFinder/GFF3 import. The normalized files are transient."""
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
from urllib.parse import unquote
import csv
import json

from .data import writer, pack, rows
from .newick import (read_species_tree, GFF_SUFFIXES, EMPTY_SEQUENCE, _text, _attrs,
                     _attr_list, _list, _newick, _resolved_parts, _compare_parts, _rows)


def tree_file(source):
    return source / 'Species_Tree/SpeciesTree_rooted_node_labels.txt' if source.is_dir() else source


def gff(path):
    coords, parents, aliases = {}, defaultdict(set), defaultdict(set)
    lookup = defaultdict(set)
    with _text(path) as handle:
        for num, line in enumerate(handle, 1):
            if line.startswith("##FASTA"): break
            if line.startswith("#") or not line.strip(): continue
            cols = line.rstrip('\r\n').split('\t', 8)
            if len(cols) != 9: raise ValueError(f'{path}:{num} expected 9 GFF3 columns')
            seq, _, kind, start, end, _, _, _, raw = cols
            kind = kind.lower()
            if kind not in ('gene','pseudogene','transcript','cds') and not kind.endswith('rna'):
                continue
            attr = _attrs(raw)
            name = unquote(attr.get('ID',''))
            if kind in ('gene','pseudogene'):
                if not name or name in coords or int(start)<1 or int(end)<int(start):
                    raise ValueError(f'{path}:{num} missing, duplicated or invalid gene {name!r}')
                coords[name] = (unquote(seq), int(start), int(end))
                for k in ('gene_id','locus_tag'):
                    aliases[name].update(_attr_list(attr.get(k,'')))
            elif kind=='cds':
                for parent in _attr_list(attr.get('Parent','')):
                    for k in ('protein_id','transcript_id','ID'):
                        lookup[parent].update(_attr_list(attr.get(k,'')))
            elif name:
                parents[name].update(_attr_list(attr.get('Parent','')))
                for k in ('transcript_id','protein_id'):
                    lookup[name].update(_attr_list(attr.get(k,'')))
    if not coords: raise ValueError(f'{path} contains no gene features with ID')
    for tx in parents.keys() | lookup.keys():
        for g in parents.get(tx, (tx,)):
            if g in coords:
                aliases[g].add(tx)
                aliases[g].update(lookup[tx])
    index = {g:g for g in coords}
    for gene, names in aliases.items():
        for a in names:
            if a and index.setdefault(a,gene)!=gene:
                index[a] = None
    return coords, index


def group_members(of, species):
    by_sp = defaultdict(dict)
    for assigned, name in [(True, 'Orthogroups.tsv'),(False,'Orthogroups_UnassignedGenes.tsv')]:
        path = of / 'Orthogroups' / name
        if not assigned and not path.exists(): continue
        with _text(path) as f:
            reader = csv.reader(f, delimiter='\t')
            h = next(reader, [])
            if not h or h[0]!='Orthogroup' or set(h[1:])!=set(species) or len(h)!=1+len(species):
                raise ValueError('Orthogroup table headers must match all species tree tips')
            for line in reader:
                if len(line)!=len(h) or not line[0]:raise ValueError(f'Malformed group in {path}')
                for s,cell in zip(h[1:],line[1:]):
                    for token in _list(cell):
                        if token in by_sp[s]: raise ValueError(f'Duplicate sequence {s}/{token}')
                        by_sp[s][token]=line[0] if assigned else ''
    return by_sp


def genes(of, directory, species, chromosomes, dest):
    chrom=defaultdict(dict)
    if chromosomes:
        for r in _rows(chromosomes,'species','seqid','chromosome'):
            s,c=r['species'],r['seqid']
            if s not in species or c in chrom[s]: raise ValueError(f'Bad chromosome mapping {s}/{c}')
            chrom[s][c]=r['chromosome']
        if set(chrom)!=set(species): raise ValueError('Provide chromosome rows for every species')
    groups=group_members(of,species)
    tokens={}
    def register(k,key):
        if tokens.setdefault(k,key)!=key:tokens[k]=None
    report={}
    fields='species gene_id seqid chromosome gene_rank anchored orthogroups tested aliases'
    files={p.name:p for p in directory.iterdir() if p.is_file()}
    with writer(dest/'gene_id_map.tsv',fields) as put:
        for sp in sorted(species):
            matches=[files[sp+x] for x in GFF_SUFFIXES if sp+x in files]
            if len(matches)!=1:raise ValueError(f'Expected exactly one {sp}.gff3[.gz] in {directory}')
            coords,idx=gff(matches[0])
            used,extra={},defaultdict(set)
            for seq,og in groups.pop(sp,{}).items():
                raw=seq.removeprefix(sp+'_')
                g=idx.get(seq,idx.get(raw))
                if not g:
                    raise ValueError(f'{sp}: cannot uniquely map {seq} to a GFF3 gene. Check transcript/protein IDs.')
                if g in used:
                    raise ValueError(f'{sp}: multiple protein records for {g}. Supply one isoform per gene.')
                used[g]=og
                if seq!=g:extra[g].add(seq)
                key=(sp,g)
                for alias in {seq,sp+'_'+seq,sp+'_'+raw}:register(alias,key)
            if not used: raise ValueError(f'{sp}: no OrthoFinder members found')
            rank=Counter()
            anchored=0
            for g,(seq,start,end) in sorted(coords.items(),key=lambda x:(x[1],x[0])):
                rank[seq]+=1
                c=chrom[sp].get(seq,'') if chromosomes else seq
                placed=c.lower() not in EMPTY_SEQUENCE
                anchored+=placed
                put([sp,g,seq,c,rank[seq],int(placed),pack([used[g]] if used.get(g) else []),
                     int(g in used),pack(sorted(extra.get(g,())))])
            if not anchored:raise ValueError(f'{sp}: no anchored features. Check seqid and chromosome names.')
            report[sp]=dict(annotated=len(coords),tested=len(used),positioned=anchored)
    return tokens,report


def trees(of):
    folder=of/'Resolved_Gene_Trees'
    all_trees=folder/'Resolved_Gene_Trees.txt'
    data={}
    if all_trees.is_file():
        with _text(all_trees) as stream:
            for line in stream:
                k,sep,tree=line.strip().partition(':')
                if not sep or k in data:raise ValueError(f'Bad tree record in {all_trees}')
                data[k]=tree.strip()
    else:
        for f in folder.glob('OG*.txt'):
            name=f.stem.removesuffix('_tree')
            if name in data:raise ValueError(f'Duplicate tree for {name}')
            data[name]=f
    if not data: raise ValueError('OrthoFinder Resolved_Gene_Trees required for checking duplications')
    return data


def import_data(a,dest):
    of=a.orthofinder
    tree=read_species_tree(tree_file(of))
    with writer(dest/'branches.tsv','branch_id parent_node child_node') as put:
        nodes=[tree.root]
        for n in nodes:
            for c in tree.children[n]:
                put([n+'->'+c,n,c])
                nodes.append(c)
    print('Reading GFF3 and orthogroups',flush=True)
    tokens,summary=genes(of,a.annotations,tree.leaves[tree.root],a.chromosomes,dest)
    resolved=trees(of)
    table=of/'Gene_Duplication_Events/Duplications.tsv'
    fields='family_duplication_id event_id orthogroup gene_tree_node reported_species_node orthofinder_support copy_a copy_b resolved_tree_status'
    prev=None
    seen=set()
    counts=Counter()
    print('Checking OrthoFinder gene-tree splits',flush=True)
    with writer(dest/'family_duplications.tsv',fields) as put:
        for r in _rows(table,'Orthogroup','Species Tree Node','Gene Tree Node','Genes 1','Genes 2','Support'):
            og,node,gt=r['Orthogroup'],r['Species Tree Node'],r['Gene Tree Node']
            if node not in tree.leaves or not gt or (og,gt) in seen:
                raise ValueError(f'Unknown species node or repeated split {node}/{og}/{gt}')
            seen.add((og,gt))
            support=float(r['Support'].rstrip('%'))
            if support>1 or r['Support'].endswith('%'):support/=100
            if not 0<=support<=1:raise ValueError(f'Invalid support for {og}/{gt}')
            if og!=prev:
                record=resolved.get(og)
                if not record: raise ValueError(f'No resolved gene tree for {og}')
                if isinstance(record,Path):record=record.read_text(encoding='utf-8-sig').strip()
                parts=_resolved_parts(_newick(record))
                prev=og
            x,y=_list(r['Genes 1']),_list(r['Genes 2'])
            # Reconciled tables can retain one-sided rows. They fail the split check below.
            state=_compare_parts(parts,gt,x,y)
            counts[state]+=1
            sides=[]
            for arm in (x,y):
                keys=[]
                for k in arm:
                    key=tokens.get(k)
                    if not key:raise ValueError(f'{og}: missing or ambiguous OrthoFinder ID {k}')
                    keys.append(key)
                if len(keys)!=len(set(keys)):raise ValueError(f'Repeated gene at {og}/{gt}')
                sides.append(pack(sorted(keys)))
            sid='DBF-'+sha256(f'{og}|{gt}'.encode()).hexdigest()[:20]
            eid='DBE-'+sha256(sid.encode()).hexdigest()[:20]
            put([sid,eid,og,gt,node,support,*sides,state])
    if seen and not counts['matched']:raise ValueError('No duplication matches a resolved tree. Check identifiers.')
    (dest/'import.json').write_text(json.dumps(dict(species=summary,splits=counts),indent=2))
    print('Gene tree checks: '+', '.join(f"{k.replace('_',' ')} {v:,}" for k,v in counts.items() if v),flush=True)
    return tree.root
