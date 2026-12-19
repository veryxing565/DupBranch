"""One row per input gene, paired WGD policies. No enrichment tests or new calls."""
import json
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from .data import Tree, rows, sha, writer, pack
from .position import NA

FIELDS = ("species gene orthogroups anchored registered_wgd_branches "
          "events unknown_off unknown_on types_off types_on wgd_off wgd_on "
          "prior_events wgd_only_by_prior both_arms_off both_arms_on")
METRICS = ("input_genes has_event multi_event any_off any_on complete_multi_off "
           "complete_multi_on wgd_off wgd_on wgd_only_by_prior both_arms_off both_arms_on "
           "prior_with_other_types with_any_unknown_off with_any_unknown_on")


@dataclass(slots=True)
class Counts:
    events: int = 0
    missing: int = 0
    added: int = 0
    types: set = field(default_factory=set)
    wgd_splits: list = field(default_factory=list)


def matrix(a, out):
    src = a.run
    info = json.loads((src / 'run.json').read_text())
    if 'wgd_prior' not in info:
        raise ValueError("matrix requires a reversible catalog from 0.6.0-rc.2 or later")
    for name in ('gene_id_map.tsv', 'wgd_controls.tsv'):
        path = a.input / name
        if (sha(path) if path.is_file() else None) != info['inputs'].get(name):
            raise ValueError(f"Input differs from catalog: {name}")
    controls = a.input / 'wgd_controls.tsv'
    known = {r['branch_id'] for r in rows(controls)} if controls.is_file() else set()
    tree = Tree(src / 'branches.tsv')
    species = {info['single']} if info['single'] else tree.leaves[info['after']]
    paths = {s: ';'.join(tree.edge[n] for n in tree.path(info['after'], s)
                         if tree.edge[n] in known) for s in species}
    histories = defaultdict(Counts)
    # A surviving opposite arm must be in this species and this exact family split.
    # The other arm need not have been assigned the same member-level label.
    arms = defaultdict(set)
    for x in rows(src / 'links.tsv'):
        sp = x['species']
        g = histories[sp, x['gene']]
        g.events += 1
        raw = x['candidate_without_prior']
        prior = x['prior_eligible'] == '1'
        g.added += int(prior)
        if raw == NA:
            g.missing += 1
        else:
            g.types.add(raw)
        if x['event_type_without_prior'] == 'wgd' or prior:
            for sid, arm in zip(x['split_ids'].split('|'), x['arms'].split('|'), strict=True):
                arms[sp, sid].add(arm)
                if raw == 'wgd' or prior:
                    g.wgd_splits.append((sid, prior))
    summary = {s:Counter() for s in species}
    seen = set()
    with writer(out / 'genes.tsv', FIELDS) as write:
        for row in rows(a.input / 'gene_id_map.tsv'):
            sp, gene = row['species'], row['gene_id']
            if sp not in species:
                continue
            key = (sp, gene)
            if key in seen:
                raise ValueError(f'Duplicate gene key {key}')
            seen.add(key)
            g = histories.pop(key, None) or Counts()
            strict = 'wgd' in g.types
            inclusive = strict or bool(g.added)
            labels = g.types | ({'wgd'} if inclusive else set())
            paired = {prior for sid, prior in g.wgd_splits if arms[sp, sid] == {'a', 'b'}}
            paired_off, paired_on = False in paired, bool(paired)
            prior_only = inclusive and not strict
            write([sp, gene, row['orthogroups'], row['anchored'], paths[sp], g.events,
                   g.missing, g.missing - g.added, ';'.join(sorted(g.types)), ';'.join(sorted(labels)),
                   int(strict), int(inclusive), g.added, int(prior_only), int(paired_off), int(paired_on)])
            metrics = (1, g.events > 0, g.events > 1, bool(g.types), bool(labels),
                       g.events > 1 and not g.missing, g.events > 1 and g.missing == g.added,
                       strict, inclusive, prior_only, paired_off, paired_on,
                       prior_only and bool(g.types), g.missing > 0, g.missing > g.added)
            summary[sp].update(dict(zip(METRICS.split(), map(int, metrics), strict=True)))
    if histories:
        raise ValueError(f'{len(histories)} species/gene keys absent from input map')
    with writer(out / 'species.tsv', 'species registered_wgd_branches ' + METRICS) as write:
        for sp, c in sorted(summary.items()):
            write([sp, paths[sp]] + [c[name] for name in METRICS.split()])
    (out / 'matrix.json').write_text(pack(dict(version=info['version'], after=info['after'],
        policies=['off','on'], inputs=info['inputs'], links=sha(src / 'links.tsv'),
        genes=len(seen), species=len(species))) + '\n')
    print(len(species), 'species', len(seen), 'genes')
