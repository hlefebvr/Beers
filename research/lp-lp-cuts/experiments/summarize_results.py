"""Create research tables from complete saved experiment files."""
import json
from pathlib import Path
import numpy as np


def eligible(data,root,random_only=True):
    return [r for r in data['records'] if r['status']=='optimal' and
            ((r['domain']=='root')==root) and
            (not random_only or r['instance'].startswith('random_'))]


def stats(rows,method):
    gaps=[r for r in rows if r['optimum']-r['methods']['hpr']['bound']>1e-6]
    closure=[(r['methods'][method]['bound']-r['methods']['hpr']['bound'])/
             (r['optimum']-r['methods']['hpr']['bound']) for r in gaps]
    return {'gaps':len(gaps),'closed':sum(abs(r['methods'][method]['bound']-r['optimum'])<1e-6 for r in gaps),
            'mean':100*float(np.mean(closure)) if closure else 0.,
            'better_mc':sum(r['methods'][method]['bound']>r['methods']['mccormick']['bound']+1e-6 for r in rows),
            'rejections':sum(len(r['methods'][method]['numerical_rejections']) for r in rows),
            'failures':sum(len(r['methods'][method].get('lp_failures',[])) for r in rows)}


def table(data,methods,random_only=True):
    roots,locals=eligible(data,True,random_only),eligible(data,False,random_only)
    result=[f'Cases: {len(roots)} root and {len(locals)} local domains. Nonzero HPR gaps are counted separately.',
            '', '| Method | Root gaps closed | Mean root gap closure | Local gaps closed | Mean local gap closure | Better than McCormick, root/local | Rejections | LP failures |',
            '|---|---:|---:|---:|---:|---:|---:|---:|']
    for m in methods:
        if m not in roots[0]['methods']:
            continue
        a,b=stats(roots,m),stats(locals,m)
        result.append(f"| {m} | {a['closed']}/{a['gaps']} | {a['mean']:.2f}% | {b['closed']}/{b['gaps']} | {b['mean']:.2f}% | {a['better_mc']}/{b['better_mc']} | {a['rejections']+b['rejections']} | {a['failures']+b['failures']} |")
    return '\n'.join(result)


def main():
    chunks=['# Completed small-instance experiments',
            'Generated instances and constructed examples are reported separately. '
            '“Closed” means within 1e-6 absolute leader objective. At most 8 rounds '
            'and 6 heuristic splits were used; response coefficients are capped at 1000. '
            'Rejected cuts are never applied. On LP failure, the last successful bound '
            '(or HPR fallback) is retained. Timings are diagnostic, not controlled solver performance.',
            'Rejections count events across attempted splits and rounds, not affected instances. '
            'Mean closure is rounded: 100.00% can coexist with gaps above the absolute closing tolerance. '
            'Unclassified no-candidate returns and primary-certificate fallbacks are not all counted '
            'as rejection events; LP failures refer to relaxation/bound solves.',
            'Local domains consist of two children split at the first leader-coordinate midpoint '
            'and one central box with half the original width in every coordinate. These are '
            'predefined domain checks, separate from the spatial-tree experiment.']
    specifications=[('benchmark60.json','Broad comparison, 60 generated instances',
                     ['mccormick','value','response','cover','minorant','hinge','partition','combined','mc_response','mc_combined']),
                    ('regularization24.json','Matched coefficient-selection comparison, 24 generated instances',
                     ['mccormick','response','response_norm','partition','partition_norm','mc_response_norm','mc_partition_norm']),
                    ('regularized60.json','Extended coefficient-selection check, 60 generated instances',
                     ['mccormick','value','response_norm','partition_norm','mc_response_norm','mc_partition_norm'])]
    for filename,title,methods in specifications:
        target=Path('results',filename)
        if target.exists():
            data=json.loads(target.read_text())
            assert len(data['records'])==4*(data['configuration']['seeds']+4)
            chunks += ['## '+title, f'Source: [{filename}]({filename}).',table(data,methods)]
    tree_path=Path('results/tree.json')
    if tree_path.exists():
        rows=json.loads(tree_path.read_text())['records']
        chunks += ['## Spatial-tree demonstration',
                   '13 cases (10 generated plus 3 constructed), 150 evaluated nodes maximum, '
                   '2 cut rounds per eligible node. Incumbents are computed from genuine follower '
                   'and optimistic response LPs. The search does not use the oracle optimum.']
        tree_table=['| Family | Root-only solved | Local solved | Root-only / local total nodes | Root-only / local numerical rejections |',
                    '|---|---:|---:|---:|---:|']
        for family in ['none','value','response','minorant','partition']:
            root=[r for r in rows if r['family']==family and not r['local_cuts']]
            local=[r for r in rows if r['family']==family and r['local_cuts']]
            solved=lambda a:f"{sum(r['status']=='optimal' for r in a)}/{len(a)}" if a else '—'
            nodes=lambda a:str(sum(r['nodes'] for r in a)) if a else '—'
            rejected=lambda a:str(sum(r.get('numerical_rejections',0) for r in a)) if a else '—'
            tree_table.append(f'| {family} | {solved(root)} | {solved(local)} | {nodes(root)} / {nodes(local)} | {rejected(root)} / {rejected(local)} |')
        chunks.append('\n'.join(tree_table))
        chunks += ['The large minorant rejection count is a negative result: near-tangent '
                   'directions occur often in descendants. These counts argue against enabling '
                   'the current rank-one prototype indiscriminately. The strongest policy '
                   'coefficient-selection variants are not included in this tree run.']
    public_path=Path('results/public7.json')
    if public_path.exists():
        public=json.loads(public_path.read_text())
        assert len(public['records'])==28
        chunks += ['## Seven public continuous BOLIB examples',
                   'All seven source reference values match the optimal-face oracle. These are '
                   'tiny examples with one leader variable, including related variants. '
                   'McCormick closes all five positive root gaps and all 18 positive local gaps; '
                   'the response cuts match that baseline here and provide no stronger bound.',
                   table(public,['mccormick','value','response_norm','partition_norm',
                                 'minorant','mc_response_norm','mc_partition_norm'],random_only=False),
                   'Box value envelopes are unsupported on 3 root and 5 local boxes because '
                   'an enclosing-box vertex has no feasible follower. Those boxes are not '
                   'silently truncated; the method retains its HPR bound. Response policies '
                   'use the actual joint relaxation and still close the five positive root gaps. '
                   'See [public7.json](public7.json) and [source provenance](../docs/public_benchmarks.md).']
    chunks += ['## Scope',
               'These results establish useful subsets and numerical limitations on small cases. '
               'They do not establish publication novelty, broad benchmark superiority, or native '
               'HiGHS end-to-end speedups. See the public-instance experiment separately.']
    Path('results/SUMMARY.md').write_text('\n\n'.join(chunks)+'\n')


if __name__=='__main__':
    main()
