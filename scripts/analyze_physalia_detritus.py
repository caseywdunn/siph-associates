#!/usr/bin/env python3
"""Summarize predeclared detritus-associated genera in existing classifier reports."""
from __future__ import annotations

import csv
import hashlib
import json
import platform
import statistics
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

GENERA = ('Pseudoalteromonas', 'Alteromonas', 'Vibrio')
OUT = Path('figures/physalia_detritus')
INPUTS: dict[str, str] = {}


def record(path: Path) -> None:
    INPUTS[str(path)] = hashlib.sha256(path.read_bytes()).hexdigest()


def table(path: Path) -> list[dict]:
    record(path)
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def kraken_tree(path: Path) -> tuple[dict, dict]:
    """Use indentation ancestry, including bacterial intermediate ranks."""
    record(path)
    taxa, stack = {}, []
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip('\n').split('\t')
            if len(fields) != 8:
                raise ValueError(f'{path}: expected minimizer report with 8 columns')
            _, clade, direct, _, _, rank, taxid, name = fields
            depth = len(name) - len(name.lstrip(' '))
            while stack and stack[-1][0] >= depth:
                stack.pop()
            bacterial = taxid == '2' or any(t == '2' for _, t in stack)
            if taxid in taxa:
                raise ValueError(f'{path}: duplicate taxon {taxid}')
            taxa[taxid] = dict(name=name.strip(), rank=rank, clade=int(clade),
                               direct=int(direct), bacterial=bacterial)
            stack.append((depth, taxid))
    if not {'0', '1', '2'} <= taxa.keys():
        raise ValueError(f'{path}: missing unclassified, root or Bacteria')
    genera = {x['name']: x for x in taxa.values() if x['bacterial'] and x['rank'] == 'G'}
    if len(genera) != sum(x['bacterial'] and x['rank'] == 'G' for x in taxa.values()):
        raise ValueError(f'{path}: duplicate bacterial genus name')
    if sum(x['direct'] for x in taxa.values() if x['bacterial']) != taxa['2']['clade']:
        raise ValueError(f'{path}: bacterial tree does not sum to Bacteria clade')
    return taxa, genera


def write_tsv(path: Path, rows: list[dict]) -> None:
    with path.open('w') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    context = table(Path('figures/coauthor_metadata/specimen_context.tsv'))
    context = [r for r in context if r['host_genus'] == 'Physalia']
    assert len(context) == 151 and len({r['sample_id'] for r in context}) == 151
    rows, databases = [], set()
    for meta in context:
        sample = meta['sample_id']
        taxa, genera = kraken_tree(Path(f'data/results/screens/kraken/{sample}.report.tsv'))
        bracken = table(Path(f'data/results/screens/bracken/{sample}.G.tsv'))
        assert len({r['taxonomy_id'] for r in bracken}) == len(bracken)
        assert all(r['taxonomy_lvl'] == 'G' and r['taxonomy_id'] in taxa for r in bracken)
        bacterial = [r for r in bracken if taxa[r['taxonomy_id']]['bacterial']]
        assert all(taxa[r['taxonomy_id']]['name'] == r['name'] for r in bacterial)
        estimates = {r['name']: int(r['new_est_reads']) for r in bacterial}
        denominator = sum(estimates.values())
        count = sum(estimates.get(g, 0) for g in GENERA)
        kraken_count = sum(genera.get(g, {}).get('clade', 0) for g in GENERA)
        kraken_bacteria = taxa['2']['clade']
        total = taxa['0']['clade'] + taxa['1']['clade']
        assert denominator > 0 and 0 <= count <= denominator
        assert 0 <= kraken_count <= kraken_bacteria <= total
        provenance_path = Path(f'data/results/provenance/kraken_bracken/{sample}.json')
        record(provenance_path)
        provenance = json.loads(provenance_path.read_text())
        databases.add(provenance['database']['path'])
        row = {k: meta[k] for k in ['sample_id','species_current','ocean_region','tissue_group','flowcells','single_flowcell_eligible']}
        row.update(screened_fragments=total, kraken_bacterial_fragments=kraken_bacteria,
                   kraken_bacterial_fraction=kraken_bacteria / total,
                   bracken_bacterial_genus_fragments=denominator,
                   candidate_bracken_fragments=count,
                   candidate_bracken_fraction=count / denominator,
                   candidate_kraken_fraction=kraken_count / kraken_bacteria,
                   majority_bracken=count / denominator > 0.5,
                   majority_kraken=kraken_count / kraken_bacteria > 0.5,
                   largest_bracken_bacterial_genus=max(estimates, key=estimates.get))
        for genus in GENERA:
            row[genus + '_bracken_fraction'] = estimates.get(genus, 0) / denominator
        rows.append(row)
    assert len(databases) == 1
    write_tsv(OUT / 'specimen_profiles.tsv', rows)
    by_sample = {r['sample_id']: r for r in rows}
    groups = defaultdict(list)
    for r in rows:
        groups[('all', 'all')].append(r)
        groups[('species', r['species_current'])].append(r)
        groups[('region', r['ocean_region'])].append(r)
        groups[('species_region', r['species_current'] + ' / ' + r['ocean_region'])].append(r)
    for member in table(Path('figures/coauthor_metadata/contrast_membership.tsv')):
        if member['contrast'] not in ('utriculus_pacific_regions','sw_pacific_host_species'):
            continue
        r = by_sample[member['sample_id']]
        groups[(member['contrast'] + '_all', member['group'])].append(r)
        if member['single_flowcell_eligible'].lower() == 'true':
            groups[(member['contrast'] + '_single_flowcell', member['group'])].append(r)
    summaries = []
    for (scope, group), values in sorted(groups.items()):
        assert len(values) == len({r['sample_id'] for r in values})
        f = [r['candidate_bracken_fraction'] for r in values]
        summaries.append(dict(scope=scope, group=group, specimens=len(values),
                              bracken_majority=sum(r['majority_bracken'] for r in values),
                              kraken_majority=sum(r['majority_kraken'] for r in values),
                              median_bracken_fraction=statistics.median(f),
                              min_bracken_fraction=min(f), max_bracken_fraction=max(f)))
    write_tsv(OUT / 'group_summary.tsv', summaries)
    summary = dict(specimens=len(rows), genera=GENERA, database=next(iter(databases)),
                   majority_bracken=sum(r['majority_bracken'] for r in rows),
                   majority_kraken=sum(r['majority_kraken'] for r in rows),
                   classification_disagreements=sum(r['majority_kraken'] != r['majority_bracken'] for r in rows),
                   median_bracken_fraction=statistics.median(r['candidate_bracken_fraction'] for r in rows))
    (OUT / 'profile_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    record(Path(__file__))
    record(Path('docs/physalia_detritus_review_plan.md'))
    record(Path('workflow/scripts/kraken_bracken.py'))
    (OUT / 'profile_provenance.json').write_text(json.dumps(dict(
        completed_utc=datetime.now(timezone.utc).isoformat(), python=platform.python_version(),
        command='python3 scripts/analyze_physalia_detritus.py', input_sha256=INPUTS,
        checks=['151 unique Physalia libraries', 'bacterial tree direct counts sum to clade',
                'unique genus estimates', 'all Bracken taxa reconcile to Kraken taxonomy',
                'all fractions bounded', 'one common database'],
        interpretation='Classifier-relative bacterial fragments, not bacterial biomass or evidence of post-mortem growth.'
    ), indent=2) + '\n')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
