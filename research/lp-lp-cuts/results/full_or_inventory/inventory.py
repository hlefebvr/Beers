#!/usr/bin/env python3
"""Inventory every OR AUX/MPS pair and hashes; no solver imports or calls."""
import argparse
from collections import Counter, defaultdict
import gzip
import hashlib
import itertools
import json
from pathlib import Path
import re


def digest(data):
    return hashlib.sha256(data).hexdigest()


def aux_section(lines, begin, end):
    return [line.strip() for line in lines[lines.index(begin)+1:lines.index(end)] if line.strip()]


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source',type=Path,default=Path('/home/tkleinert/repositories/bobilib/interdiction/multidimensional-knapsack-interdiction/or'))
    ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args();source=args.source.absolute();out=args.output;out.mkdir(parents=True,exist_ok=True)
    entries=sorted(source.iterdir())
    aux={p.name[:-4]:p for p in entries if p.name.endswith('.aux')}
    mps=defaultdict(list)
    for p in entries:
        if p.name.endswith('.mps.gz'):mps[p.name[:-7]].append(p)
        elif p.name.endswith('.mps'):mps[p.name[:-4]].append(p)
    unexpected=[p.name for p in entries if not p.name.endswith(('.aux','.mps','.mps.gz'))]
    orphan_aux=sorted(set(aux)-set(mps));orphan_mps=sorted(set(mps)-set(aux))
    assert not unexpected and not orphan_aux and not orphan_mps,(unexpected,orphan_aux,orphan_mps)
    assert all(len(v)==1 for v in mps.values())
    manifest,records=[],[]
    aliases,raw_pairs,normalized_pairs=defaultdict(list),defaultdict(list),defaultdict(list)
    for stem in sorted(aux):
        a,p=aux[stem],mps[stem][0];ab,pb=a.read_bytes(),p.read_bytes();plain=gzip.decompress(pb) if p.suffix=='.gz' else pb
        alines=ab.decode('utf-8').splitlines();n=int(alines[alines.index('@NUMVARS')+1]);nc=int(alines[alines.index('@NUMCONSTRS')+1])
        avars=aux_section(alines,'@VARSBEGIN','@VARSEND');aconst=aux_section(alines,'@CONSTRSBEGIN','@CONSTRSEND')
        assert len(avars)==n and len(aconst)==nc and len(set(aconst))==nc
        rowtypes={};inrows=False
        for line in plain.decode('iso-8859-1').splitlines():
            tag=line.strip()
            if tag=='ROWS':inrows=True;continue
            if inrows and tag=='COLUMNS':break
            if inrows and tag and not tag.startswith('*'):
                kind,name=tag.split();assert name not in rowtypes;rowtypes[name]=kind
        constraints={name:kind for name,kind in rowtypes.items() if kind!='N'}
        assert set(aconst)<=set(constraints)
        leader_rows=sorted(set(constraints)-set(aconst))
        named_resources=[name for name in aconst if re.fullmatch(r'KF\d+',name)]
        named_gates=[name for name in aconst if re.fullmatch(r'I\d+',name)]
        raw_estimate=nc-n
        # Ignore display names/paths only, retaining all model payload and ordering.
        anorm=list(alines)
        for tag in ['@NAME','@MPS']:
            if tag in anorm:anorm[anorm.index(tag)+1]='<INSTANCE_NAME>'
        pnorm='\n'.join('<INSTANCE_NAME>' if re.match(r'^NAME\s+',line) else line for line in plain.decode('iso-8859-1').splitlines())+'\n'
        norm=digest(('\n'.join(anorm)+'\n').encode()+b'\x00'+pnorm.encode('iso-8859-1'))
        pair=digest(ab+b'\x00'+plain)
        for path,content in [(a,ab),(p,pb)]:
            stat=path.stat();manifest.append({'path':str(path),'resolved_path':str(path.resolve()),'bytes':len(content),'sha256':digest(content),'symlink':path.is_symlink(),'device':stat.st_dev,'inode':stat.st_ino})
        aliases[(str(a.resolve()),str(p.resolve()))].append(stem)
        raw_pairs[pair].append(stem);normalized_pairs[norm].append(stem)
        records.append({'stem':stem,'absolute_stem':str(source/stem),'aux':str(a),'mps':str(p),
            'aux_sha256':digest(ab),'mps_sha256':digest(pb),'decompressed_mps_sha256':digest(plain),
            'exact_pair_payload_sha256':pair,'name_normalized_pair_sha256':norm,
            'follower_items_from_aux_numvars':n,'follower_constraints_from_aux_numconstrs':nc,
            'raw_resource_count_estimate_aux_constraints_minus_vars':raw_estimate,
            'raw_named_KF_resource_rows':len(named_resources),'raw_named_I_gate_rows':len(named_gates),
            'mps_constraint_row_count':len(constraints),'leader_budget_row_count_from_mps_minus_aux_rows':len(leader_rows),
            'leader_row_names':leader_rows,'all_aux_rows_exist_in_mps':True,
            'raw_resource_estimate_matches_KF_and_one_I_per_item':len(named_resources)==raw_estimate and len(named_gates)==n})
    n=len(records)
    expected_grid={f'OR{m}x{items}-{fraction}_{rep}.dat-{budget}'
                   for m,items,fraction,rep,budget in itertools.product(
                       [5,10,30],[100,250,500],['0.25','0.50','0.75'],range(1,11),[0,50,100])}
    assert set(aux)==expected_grid, 'source name grid differs from complete declared OR grid'
    distribution=lambda key:dict(sorted(Counter(str(r[key]) for r in records).items(),key=lambda z:int(z[0])))
    cells=Counter((r['follower_items_from_aux_numvars'],r['raw_resource_count_estimate_aux_constraints_minus_vars'],r['leader_budget_row_count_from_mps_minus_aux_rows']) for r in records)
    duplicates=lambda groups:[v for v in groups.values() if len(v)>1]
    siblings={p.name:len(list(p.glob('*.aux'))) for p in sorted(source.parent.iterdir()) if p.is_dir()}
    summary={'source':str(source),'selection':'ALL source-directory AUX/MPS pairs; no runtime, size, resource or observed-outcome exclusions',
        'cases':n,'aux_files':len(aux),'mps_files':sum(map(len,mps.values())),'manifest_files':len(manifest),
        'filename_grid_complete':True,'filename_grid':'3 OR row groups * 3 item sizes * 3 fractions * 10 replicas * 3 budget suffixes = 810',
        'missing_aux':orphan_mps,'missing_mps':orphan_aux,'unexpected_entries':unexpected,
        'symlinks':sum(p.is_symlink() for p in entries),'unique_absolute_stems':len({r['absolute_stem'] for r in records}),
        'resolved_pair_alias_groups':duplicates(aliases),'exact_pair_duplicate_groups':duplicates(raw_pairs),
        'name_normalized_pair_duplicate_groups':duplicates(normalized_pairs),
        'deduplication_policy':'Hashes and alias groups are reported only; ALL named cases remain in the cohort.',
        'name_normalization_scope':'Only MPS NAME display line and AUX @NAME/@MPS display values are replaced; this is a byte-structural duplicate check, not algebraic equivalence.',
        'total_source_file_bytes':sum(r['bytes'] for r in manifest),'items':distribution('follower_items_from_aux_numvars'),
        'raw_resource_estimates':distribution('raw_resource_count_estimate_aux_constraints_minus_vars'),
        'leader_budget_rows':distribution('leader_budget_row_count_from_mps_minus_aux_rows'),
        'item_resource_leader_cells':[{'items':i,'raw_follower_resources':f,'leader_budget_rows':l,'cases':v} for (i,f,l),v in sorted(cells.items())],
        'resource_count_caution':'AUX NUMCONSTRS minus NUMVARS is a raw estimate, cross-checked with KF and I row names only. This is NOT strict native canonical/KKT binding or an activation certificate.',
        'all_raw_resource_estimates_match_named_KF_and_gate_counts':all(r['raw_resource_estimate_matches_KF_and_one_I_per_item'] for r in records),
        'sibling_aux_counts_not_added_to_or_cohort':siblings,
        'nominal_timeout_budget':{'arms':2,'seed_count':1,'seconds_per_instance':300,'jobs':3,'solver_threads':1,
           'total_solver_seconds':2*n*300,'ideal_occupied_wall_seconds':2*n*300/3,'ideal_occupied_wall_hours':2*n*300/3/3600,
           'caution':'Nominal all-timeout solver-budget ceiling at full utilization; runner/startup/preflight/finalization overhead adds wall time. No empirical runtime estimate is inferred.'}}
    result={'summary':summary,'records':records}
    (out/'full-or-inventory.json').write_text(json.dumps(result,indent=2)+'\n')
    (out/'full-or-file-manifest.json').write_text(json.dumps({'source':str(source),'files':manifest},indent=2)+'\n')
    (out/'full-or-stems.txt').write_text('\n'.join(r['stem'] for r in records)+'\n')
    (out/'full-or-absolute-stems.txt').write_text('\n'.join(r['absolute_stem'] for r in records)+'\n')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':
    main()
