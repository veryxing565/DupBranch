"""Compact English output for gene histories and enrichment analyses."""
from .position import NA

NAMES = {
    'wgd': 'WGD', 'tandem': 'Tandem', 'proximal': 'Proximal',
    'segmental': 'Segmental', 'transposed': 'Transposed', NA: 'Unclassified'
}
PROOF = {
    'wgd_prior_only': 'prior only',
    'other_species': 'supported by other species',
    'observed_locus': 'observed position',
    'nested_split': 'nested duplication',
    'chromosome_family': 'chromosome correspondence',
    'manual': 'manual review',
    'unlinked_copy': 'uncertain copy assignment',
    'discordant_or_missing': 'missing or conflicting evidence',
    'unresolved': 'insufficient evidence',
    'tied_evidence': 'tied votes',
    'donor_conflict': 'conflicting donor assignments'
}


def one_line(x):
    proof = x['evidence'].split('|')
    reason = next((k for k in ('manual', 'wgd_prior_only', 'observed_locus',
                               'chromosome_family', 'nested_split', 'other_species')
                   if k in proof), proof[0])
    if reason == 'unresolved' and x['basis'] in PROOF:
        reason = x['basis']
    evidence = PROOF.get(reason, reason)
    if x['unordered_with']:
        evidence += ', order on this branch unresolved'
    if x.get('note'):
        evidence += ', ' + x['note']
    print(f"  +-- {x['branch']}  {NAMES[x['member']]} ({evidence})  {x['event']}")


def statement(v):
    if v['direction'] == 'no_WGD_branch':
        return 'No registered WGD'
    if v['C'] is None:
        return 'No variation'
    if v['direction'] == 'sparse':
        return 'Inconsistent direction'
    if v['q'] >= 0.05 or v['direction'] == 'equal':
        return 'Not significant'
    return 'Enriched' if v['direction'] == 'higher' else 'Depleted'


def compact(lines, edited, custom, related=False):
    info, vals = lines[0]
    n = info['N_A']
    hint = ('No registered WGD' if vals[0]['direction'] == 'no_WGD_branch'
            else 'WGD prior: ' + info['prior'])
    print(f"{info['species']}  |  After {info['after']}  |  {hint}" +
          (f"  |  Reviewed events: {edited}" if edited else ''))
    unit = 'genes' if info['unit'] == 'gene' else 'families'
    selected = f"Targets: {n}/{info['input_ids']} IDs" if unit == 'genes' else f"Target families: {n}"
    bg = 'Custom background' if custom else 'Background'
    print(f"{selected}  |  {bg}: {info['N_B']} {unit} including targets")
    if info['duplicates'] or info['annotation_only']:
        print(f"Duplicate IDs: {info['duplicates']}  |  Untested: {info['annotation_only']}  |  "
              f"No supported duplication: {info['no_supported_event']}")
    if info['dropped_genes']:
        print(f"Mixed families excluded: {info['mixed_families']}  |  Total genes excluded: {info['dropped_genes']}")
    print(f"{'Type':<12}{'Hits':>6}{'Target':>9}{'Expected':>10}{'EI':>8}{'q':>10}  Result")
    for v in vals:
        estimate = '-' if v['C'] is None else f"{v['C']:+.2f}"
        sig = '-' if v['C'] is None else f"{v['q']:.3g}" if v['q'] else '<1e-300'
        print(f"{NAMES[v['type']]:<12}{v['a']:>6,}{v['a']/n:>9.1%}{(v['a']+v['c'])/info['N_B']:>10.1%}{estimate:>8}{sig:>10}  {statement(v)}")
    if info['unknown_A'] + info['unknown_rest']:
        note = (f"At least one unclassified event in {info['unknown_A']}/{n} targets."
                if info['unknown_A'] else 'At least one unclassified event in the remaining background.')
        affected = [NAMES[v['type']] for v in vals if v['sensitivity'] == 'uncertain'
                    and statement(v) in ('Enriched', 'Depleted')]
        if affected:
            note += ' Direction may change for ' + ', '.join(affected) + '.'
        print(note)
    if len(lines) == 2:
        changed = [NAMES[x['type']] for x, y in zip(vals, lines[1][1]) if
                   (x['C'] is not None and y['C'] is not None and x['C'] * y['C'] < 0)
                   or statement(x) != statement(y)]
        if changed:
            print('Sensitive to the WGD prior: ' + ', '.join(changed) + '.')
    print('EI: log2 odds ratio vs background. Fisher test, q < 0.05 (FDR).' + (' Whole families? Use --family-test ordinary.' if related else ''))
