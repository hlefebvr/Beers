"""Reproducible small-instance root/node comparison with per-cut oracle checks.

Example: python3 -m experiments.benchmark --seeds 60 --rounds 8 --nodes
Results are a research diagnostic, not a production solver performance claim.
"""
import argparse
from dataclasses import asdict
import json
from pathlib import Path
import platform
import time
import numpy as np
import scipy

from bilevel_cuts.cuts import (
    affine_response_cut, vertex_envelope_cut, direction_cover_cuts,
    improving_directions, relaxation, solve_relaxation)
from bilevel_cuts.examples import coupled_tent, absolute_coupling, policy_infeasibility, xor_response
from bilevel_cuts.instances import random_instance
from bilevel_cuts.oracle import enumerate_regions, max_cut_violation, optimize_bilevel
from bilevel_cuts.baselines import solve_kkt_relaxation
from bilevel_cuts.hinges import hinge_response_cuts, candidate_splits
from bilevel_cuts.partition import split_response_cut
from bilevel_cuts.direction_minorant import direction_minorant_cut


METHODS = ['hpr', 'triangle', 'mccormick', 'value', 'response', 'cover',
           'combined', 'hinge', 'partition', 'minorant', 'mc_value', 'mc_response',
           'mc_combined', 'mc_hinge', 'mc_partition', 'mc_minorant',
           'response_norm','partition_norm','mc_response_norm','mc_partition_norm']


def run_method(p, method, lo, hi, regions, rounds, tolerance=1e-7):
    started = time.perf_counter()
    cuts, trace = [], []
    separation_time = validation_time = 0.
    largest_violation = -np.inf
    rejections = []
    failures = []
    def safely_generate(generator,*args,**kwargs):
        try:
            return generator(*args,**kwargs)
        except ArithmeticError as error:
            rejections.append({'generator':generator.__name__,'reason':str(error)})
            return None
    uses_mc = method.startswith('mc_') or method == 'mccormick'
    base = method[3:] if method.startswith('mc_') else method
    regularized=base.endswith('_norm')
    if regularized:
        base=base[:-5]
    directions = None
    if base in ('cover', 'combined'):
        directions = improving_directions(p)
    for iteration in range(rounds + 1):
        try:
            if uses_mc or base == 'triangle':
                result = solve_kkt_relaxation(p, cuts=cuts, x_lower=lo, x_upper=hi,
                                             strong_duality=uses_mc)
            else:
                result = solve_relaxation(p, lo, hi, cuts)
        except (ValueError,ArithmeticError) as error:
            failures.append({'iteration':iteration,'reason':str(error)})
            if not trace:
                fallback=solve_relaxation(p,lo,hi)
                if not fallback.success:
                    raise RuntimeError('Both baseline and HPR failed') from error
                trace.append(float(fallback.fun))
            break
        if not result.success:
            failures.append({'iteration':iteration,'reason':result.message})
            if not trace:
                fallback=solve_relaxation(p,lo,hi)
                if not fallback.success:
                    raise RuntimeError('Both method and HPR failed')
                trace.append(float(fallback.fun))
            break
        z = result.x[:len(p.c)]
        trace.append(float(result.fun))
        if iteration == rounds or base in ('hpr', 'triangle', 'mccormick'):
            break
        sep_started = time.perf_counter()
        G, h = ((result.domain_G, result.domain_h) if uses_mc
                else relaxation(p, lo, hi, cuts))
        proposed = []
        if base in ('value', 'combined'):
            proposed.append(safely_generate(vertex_envelope_cut,p,z,lo,hi))
        if base in ('response', 'combined'):
            proposed.append(safely_generate(affine_response_cut,p,z,G,h,norm_limit=1000.,
                                            regularize=regularized,objective_tolerance=1e-6))
        if base == 'minorant':
            proposed.append(safely_generate(direction_minorant_cut,p,z,G,h))
        if base in ('hinge', 'partition'):
            choices = []
            for a,beta in candidate_splits(p,z,max_splits=6):
                if base == 'hinge':
                    candidate = safely_generate(hinge_response_cuts,p,z,a,beta,G,h,norm_limit=1000.)
                else:
                    cut = safely_generate(split_response_cut,p,z,a,beta,G,h,norm_limit=1000.,
                                           regularize=regularized,objective_tolerance=1e-6)
                    candidate = [cut] if cut is not None else []
                if candidate:
                    choices.append(candidate)
            if choices:
                proposed.extend(max(choices,key=lambda cs:max(c.violation(z) for c in cs)))
        if base in ('cover', 'combined'):
            # Slack caps must be over original z coordinates; lifted McCormick
            # bounds can be used after projection by an LP but omitted here.
            Gp, hp = relaxation(p, lo, hi, cuts)
            proposed.extend(direction_cover_cuts(p, Gp, hp, directions))
        accepted = [c for c in proposed if c is not None and c.violation(z)>tolerance]
        separation_time += time.perf_counter() - sep_started
        if not accepted:
            break
        validation_started = time.perf_counter()
        checked = []
        for cut in accepted:
            valid = max_cut_violation(p, cut.alpha, cut.beta, lo, hi, regions)
            largest_violation = max(largest_violation, valid.value)
            if valid.value > tolerance:
                rejections.append({'generator':cut.family,'reason':'Oracle validity check failed',
                                   'max_violation':valid.value})
                continue
            checked.append(cut)
        validation_time += time.perf_counter() - validation_started
        cuts.extend(checked)
        if not checked:
            break
    return {'bound': trace[-1], 'trace': trace, 'cuts': len(cuts),
            'regularized_cuts':sum(c.metadata.get('regularized',False) for c in cuts),
            'max_cut_l1':max((float(np.sum(np.abs(c.alpha))+abs(c.beta)) for c in cuts),default=0.),
            'elapsed_s': time.perf_counter()-started,
            'separation_s': separation_time, 'validation_s': validation_time,
            'numerical_rejections':rejections,
            'lp_failures':failures,
            'max_oracle_violation': None if not np.isfinite(largest_violation) else largest_violation}


def benchmark(seeds, rounds, nodes, methods=METHODS,checkpoint=None,completed_records=()):
    completed={}
    for row in completed_records:
        key=(row['instance'],row['domain'])
        if key in completed:
            raise ValueError('Duplicate completed domain in checkpoint')
        if row['status']=='optimal' and set(row['methods'])!=set(methods):
            raise ValueError('Checkpoint methods differ from requested methods')
        completed[key]=row
    reused=set()
    instances = [coupled_tent(), absolute_coupling(), policy_infeasibility(), xor_response()]
    instances += [random_instance(s, n_x=1+s%3, n_y=1+(s//3)%3,
                                  n_extra=2+s%4, n_upper=s%3) for s in range(seeds)]
    records = []
    for idx, p in enumerate(instances):
        regions = enumerate_regions(p)
        domains = [('root', None, None)]
        if nodes:
            # Two first-level children plus one deeper, strictly local box.
            midpoint = (p.x_lower+p.x_upper)/2
            left_hi, right_lo = p.x_upper.copy(), p.x_lower.copy()
            left_hi[0], right_lo[0] = midpoint[0], midpoint[0]
            domains += [('left', p.x_lower, left_hi), ('right', right_lo, p.x_upper),
                        ('deep', .75*p.x_lower+.25*p.x_upper,
                         .25*p.x_lower+.75*p.x_upper)]
        for domain, lo, hi in domains:
            optimum = optimize_bilevel(p, lo, hi, regions)
            key=(p.name,domain)
            if key in completed:
                prior=completed[key]
                if prior['status']!=optimum.status or (optimum.success and
                   abs(prior['optimum']-optimum.value)>1e-6):
                    raise ValueError('Checkpoint optimum/status mismatch: '+str(key))
                records.append(prior)
                reused.add(key)
                continue
            if not optimum.success:
                records.append({'instance': p.name, 'domain': domain, 'status': optimum.status})
                continue
            row = {'instance': p.name, 'domain': domain, 'status': 'optimal',
                   'optimum': optimum.value, 'nx': p.n_x, 'ny': p.n_y,
                   'follower_rows': p.n_rows, 'methods': {}}
            for method in methods:
                row['methods'][method] = run_method(p, method, lo, hi, regions, rounds)
                if row['methods'][method]['bound'] > optimum.value+1e-6:
                    raise ArithmeticError(f'Bound exceeds optimum: {p.name}/{domain}/{method}')
            records.append(row)
            if checkpoint is not None:
                with checkpoint.open('a') as output:
                    output.write(json.dumps(row,allow_nan=False)+'\n')
        print(f'{idx+1}/{len(instances)} {p.name}', flush=True)
    if reused!=set(completed):
        raise ValueError('Checkpoint includes domains outside the requested experiment')
    return records


def summarize(records):
    summary = {}
    for domain in ('root', 'left', 'right', 'deep'):
        selected = [r for r in records if r['status']=='optimal' and r['domain']==domain]
        if not selected:
            continue
        for method in selected[0]['methods']:
            eligible = [r for r in selected if r['optimum']-r['methods']['hpr']['bound']>1e-6]
            closure = [(r['methods'][method]['bound']-r['methods']['hpr']['bound']) /
                       (r['optimum']-r['methods']['hpr']['bound']) for r in eligible]
            summary[f'{domain}/{method}'] = {
                'instances': len(selected), 'nonzero_hpr_gap': len(eligible),
                'improved': sum(r['methods'][method]['bound']>r['methods']['hpr']['bound']+1e-6 for r in selected),
                'closed': sum(abs(r['methods'][method]['bound']-r['optimum'])<1e-6 for r in eligible),
                'mean_gap_closed': float(np.mean(closure)) if closure else None,
                'median_gap_closed': float(np.median(closure)) if closure else None,
                'median_elapsed_s': float(np.median([r['methods'][method]['elapsed_s'] for r in selected])),
                'numerical_rejections':sum(len(r['methods'][method]['numerical_rejections']) for r in selected),
                'lp_failures':sum(len(r['methods'][method]['lp_failures']) for r in selected),
                'cuts': sum(r['methods'][method]['cuts'] for r in selected)}
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--seeds', type=int, default=30)
    parser.add_argument('--rounds', type=int, default=8)
    parser.add_argument('--nodes', action='store_true')
    parser.add_argument('--output', default='results/benchmark.json')
    parser.add_argument('--methods', nargs='+', choices=METHODS, default=METHODS)
    parser.add_argument('--resume',action='store_true',
                        help='Reuse completed progress rows with the same seeds/rounds/domains/methods')
    args = parser.parse_args()
    if 'hpr' not in args.methods:
        args.methods.insert(0, 'hpr')
    started = time.perf_counter()
    checkpoint = Path(args.output).with_suffix('.progress.jsonl')
    checkpoint.parent.mkdir(parents=True,exist_ok=True)
    completed=[]
    if args.resume:
        completed=[json.loads(line) for line in checkpoint.read_text().splitlines() if line.strip()]
    else:
        checkpoint.write_text('')
    records = benchmark(args.seeds, args.rounds, args.nodes, args.methods,checkpoint,completed)
    output = {'configuration': vars(args), 'versions': {'python': platform.python_version(),
              'numpy': np.__version__, 'scipy': scipy.__version__},
              'elapsed_s': time.perf_counter()-started,
              'resumed_domains':len(completed),
              'summary': summarize(records), 'records': records}
    output['configuration']['response_coefficient_limit'] = 1000.
    output['configuration']['regularization_objective_tolerance'] = 1e-6
    output['configuration']['certificate_lp_time_limit_s'] = 5.0
    target = Path(args.output)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(output, indent=2, allow_nan=False)+'\n')
    print(json.dumps(output['summary'], indent=2), flush=True)


if __name__ == '__main__':
    main()
