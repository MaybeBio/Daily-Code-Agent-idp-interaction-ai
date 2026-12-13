"""Resumable FINCHES IDR:folded-surface calculations using the author's API.

The caller selects scientific regions and structure assemblies. No candidate,
domain boundary, confidence cutoff or shuffle budget is inferred here.
"""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import tempfile
import time

from draw_checkpoints import Checkpoints, CheckpointBusy, atomic_json, digest, locked, shuffled_pair
from finches_batch import Finches

AA = set('ACDEFGHIKLMNPQRSTVWY')
METRIC = 'mean of native surface-patch epsilon over exposed residues and complete IDR windows'


def integer(value, minimum=1):
    return type(value) is int and value >= minimum


def validate(plan):
    if plan.get('version') != 1 or not plan.get('pairs') or not isinstance(plan['pairs'], list):
        raise ValueError('Expected version=1 and a nonempty pairs list')
    if type(plan.get('seed')) is not int:
        raise ValueError('Explicit integer seed required')
    names = []
    for pair in plan['pairs']:
        names.append(pair['id'])
        if not isinstance(pair['id'], str) or not pair['id']:
            raise ValueError('Nonempty pair id required')
        idr, fd = pair['idr'], pair['folded']
        full = idr['full_sequence']
        if not full or set(full)-AA or not integer(idr['start']) or not integer(idr['end']):
            raise ValueError('Canonical IDR sequence and integer original bounds required')
        if not idr['start'] <= idr['end'] <= len(full) or not idr.get('region_source'):
            raise ValueError('IDR bounds/source invalid')
        sequence = full[idr['start']-1:idr['end']]
        if 'sequence' in idr and idr['sequence'] != sequence:
            raise ValueError('IDR sequence differs from original-protein interval')
        window = pair.get('window', plan.get('window', 31))
        n_null = pair.get('n_null', plan.get('n_null'))
        if not integer(window) or window % 2 != 1 or len(sequence) < window:
            raise ValueError('Window must be positive, odd and fit the IDR')
        if not integer(n_null, 0):
            raise ValueError('Explicit nonnegative n_null required')
        if not fd.get('source') or not fd.get('full_sequence') or set(fd['full_sequence'])-AA:
            raise ValueError('Canonical folded-partner sequence and structure source required')
        chains = fd.get('chains', [{'chain': fd.get('chain', 'A')}])
        if not chains or len({x['chain'] for x in chains}) != len(chains):
            raise ValueError('Unique explicit structure chain selections required')
        for name in ['patch_radius_A', 'surface_threshold', 'probe_radius_A']:
            value = pair.get(name, plan.get(name, {'patch_radius_A':12., 'surface_threshold':.1, 'probe_radius_A':1.4}[name]))
            if isinstance(value, bool) or not isinstance(value, (float, int)) or value <= 0:
                raise ValueError(f'Invalid {name}')
    if len(set(names)) != len(names):
        raise ValueError('Duplicate pair ids')
    return plan


def prepare_structure(spec, output, plan_directory):
    """Extract explicitly selected chains/ranges, preserving canonical mappings."""
    import mdtraj as md
    from finches.utils.folded_domain_utils import THREE_TO_ONE
    source = Path(spec['pdb']).expanduser()
    source = source if source.is_absolute() else plan_directory/source
    source = source.resolve(strict=True)
    traj = md.load_pdb(str(source))
    if traj.n_frames != 1:
        raise ValueError('Select one structural model explicitly')
    canonical = spec['full_sequence']
    selections = {x['chain']: x for x in spec.get('chains', [{'chain':spec.get('chain','A')}])}
    atoms, positions, chain_ids, residue_ids, letters = [], [], [], [], []
    found = set()
    for chain in traj.topology.chains:
        chain_id = chain.chain_id
        if chain_id not in selections:
            continue
        found.add(chain_id)
        cfg = selections[chain_id]
        residues = [r for r in chain.residues if r.is_protein or
                    {'N','CA','C'} <= {a.name for a in r.atoms}]
        try:
            sequence = ''.join(THREE_TO_ONE[r.name] for r in residues)
        except KeyError as exc:
            raise ValueError(f'Unsupported modified residue {exc}; select a supported chemical model') from exc
        mapping = cfg.get('positions')
        if mapping is None:
            start = cfg.get('start', 1)
            if not integer(start) or canonical[start-1:start-1+len(sequence)] != sequence:
                raise ValueError('Structure sequence needs an explicit validated canonical mapping')
            mapping = list(range(start, start+len(sequence)))
        if (len(mapping) != len(sequence) or any(not integer(v) or v > len(canonical) for v in mapping)
                or len(set(mapping)) != len(mapping)
                or ''.join(canonical[v-1] for v in mapping) != sequence):
            raise ValueError('Structure-to-canonical mapping mismatch')
        ranges = cfg.get('ranges')
        if ranges is not None and any(not isinstance(r, list) or len(r)!=2 or
                not integer(r[0]) or not integer(r[1]) or r[0]>r[1] for r in ranges):
            raise ValueError('Invalid original-protein selection ranges')
        for residue, pos, aa in zip(residues, mapping, sequence):
            if ranges is not None and not any(a<=pos<=b for a,b in ranges):
                continue
            atoms.extend(a.index for a in residue.atoms)
            positions.append(pos);chain_ids.append(chain_id);residue_ids.append(residue.resSeq);letters.append(aa)
    if found != set(selections) or not positions:
        raise ValueError('Selected chain or structure unit is absent/empty')
    prepared = traj.atom_slice(atoms)
    output.mkdir(parents=True, exist_ok=True)
    pdb = output/'structure.pdb'
    handle, temporary = tempfile.mkstemp(dir=output,suffix='.pdb')
    os.close(handle)
    try:
        prepared.save_pdb(temporary)
        os.replace(temporary,pdb)
    finally:
        Path(temporary).unlink(missing_ok=True)
    metadata = {'pdb':str(source), 'pdb_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
                'sequence':''.join(letters), 'canonical_positions':positions,
                'chain_ids':chain_ids, 'source_residue_numbers':residue_ids,
                'prepared_pdb_sha256':hashlib.sha256(pdb.read_bytes()).hexdigest(),
                'source':spec['source'], 'assembly_context':spec.get('assembly_context','as explicitly selected')}
    atomic_json(output/'structure.json',metadata)
    return pdb, metadata


def save_matrix(path, **arrays):
    import numpy as np
    with tempfile.NamedTemporaryFile(dir=path.parent, suffix='.npz', delete=False) as f:
        temporary = Path(f.name)
        try:
            np.savez_compressed(f, **arrays);f.flush();os.fsync(f.fileno())
            os.replace(temporary,path)
        finally:
            temporary.unlink(missing_ok=True)


def run(plan, output, plan_directory):
    import numpy as np
    from finches.utils.folded_domain_utils import FoldedDomain
    validate(plan)
    output = Path(output);output.mkdir(parents=True,exist_ok=True)
    backend = Finches(plan)
    runner_hash = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    frozen = {'plan':plan,'backend':backend.identity,'runner_sha256':runner_hash,'metric':METRIC,
              'null_model':'IDR composition-preserving shuffles; structure, surface and patch geometry fixed'}
    with locked(output/'plan.lock',unit='plan'):
        if (output/'plan.json').exists() and json.loads((output/'plan.json').read_text()) != frozen:
            raise ValueError('Output belongs to different inputs/methods; choose a new directory')
        atomic_json(output/'plan.json',frozen)
    reports, errors, busy = [], [], []
    for pair in plan['pairs']:
        try:
            setting=lambda key,default:pair.get(key,plan.get(key,default))
            directory=output/'structures'/digest(pair['folded'])
            pdb, structure=prepare_structure(pair['folded'],directory,Path(plan_directory))
            fd=FoldedDomain(str(pdb),probe_radius=setting('probe_radius_A',1.4),
                            surface_thresh=setting('surface_threshold',.1),sasa_mode=setting('sasa_mode','v1'))
            if fd.sequence != structure['sequence'] or not fd.surface_indices:
                raise ValueError('Prepared structure sequence/surface invalid')
            radius=setting('patch_radius_A',12.)
            # Geometry is unchanged across shuffles. Reuse the author's computed
            # neighbours instead of repeating all-pairs graph distances per draw.
            original_neighbours=fd.get_nearest_neighbour_res
            original_neighbours(distance_thresh=radius)
            fd.get_nearest_neighbour_res=lambda distance_thresh=radius: None if distance_thresh==radius else original_neighbours(distance_thresh)
            identity={'pair':pair,'structure':structure,'settings':{k:v for k,v in plan.items() if k!='pairs'},
                      'backend':backend.identity,'runner_sha256':runner_hash,'metric':METRIC}
            store=Checkpoints(output/'checkpoints',identity)
            window=setting('window',31);n_null=setting('n_null',None)
            idr=pair['idr'];sequence=idr['full_sequence'][idr['start']-1:idr['end']]
            centres=np.arange(window//2+1,len(sequence)-window//2+1)+idr['start']-1
            results=[]
            for unit in ['observed',*[f'null:{i}' for i in range(n_null)]]:
                def compute():
                    t0=time.monotonic()
                    seq=sequence if unit=='observed' else shuffled_pair(sequence,'A',identity=identity,seed=plan['seed'],draw=int(unit.split(':')[1]))[0]
                    patches, values, mean_vector=fd.calculate_idr_surface_patch_interactions(
                        seq,backend.model.IMC_object,idr_tile_size=window,patch_radius=radius)
                    exposed=np.asarray(fd.surface_vector,dtype=bool)
                    if (values.shape!=(len(fd),len(centres)) or not np.isfinite(values[exposed]).all()
                            or not np.isfinite(mean_vector).all()):
                        raise ValueError('Native surface matrix has invalid dimensions or exposed values')
                    result={'unit':unit,'mean_surface_window_epsilon':float(values[exposed].mean()),
                            'min_surface_window_epsilon':float(values[exposed].min()),
                            'n_surface_residues':int(exposed.sum()),'n_idr_windows':len(centres),
                            'seconds':time.monotonic()-t0}
                    if unit=='observed':
                        matrix=store.directory/'observed.npz'
                        save_matrix(matrix,values=values,idr_centres_protein=centres,
                                    folded_positions_protein=np.asarray(structure['canonical_positions']),
                                    folded_chain_ids=np.asarray(structure['chain_ids']),
                                    surface_mask=exposed,sasa_A2=fd.sasa,mean_vector=mean_vector)
                        atomic_json(store.directory/'patches.json', {str(k):v for k,v in patches.items()})
                        result.update(matrix=str(matrix.resolve()),matrix_sha256=hashlib.sha256(matrix.read_bytes()).hexdigest())
                    return result
                result=store.compute(unit,compute)
                if unit=='observed':
                    matrix=Path(result['matrix'])
                    if not matrix.is_file() or hashlib.sha256(matrix.read_bytes()).hexdigest()!=result['matrix_sha256']:
                        raise ValueError('Observed matrix missing or changed')
                results.append(result)
                print(json.dumps({'pair':pair['id'],**result}),flush=True)
            observed=results[0];nulls=[r['mean_surface_window_epsilon'] for r in results[1:]]
            reports.append({'id':pair['id'],'idr':idr,'folded':pair['folded'],'structure':structure,
                            'window':window,'patch_radius_A':radius,'metric':METRIC,'results':results,
                            'n_null':len(nulls),'n_le':sum(x<=observed['mean_surface_window_epsilon'] for x in nulls),
                            'n_ge':sum(x>=observed['mean_surface_window_epsilon'] for x in nulls)})
        except CheckpointBusy as exc:
            busy.append({'id':pair['id'],**exc.as_dict()})
        except Exception as exc:
            errors.append({'id':pair['id'],'error':f'{type(exc).__name__}: {exc}'})
    status={'state':'failed' if errors else 'blocked' if busy else 'completed','mode':'idr_folded_surface',
            'expected_pairs':len(plan['pairs']),'completed_pairs':len(reports),'errors':errors,'busy':busy,
            'metric':METRIC,'pairs':reports,'backend':backend.identity,'runner_sha256':runner_hash}
    atomic_json(output/'summary.json',status)
    fields=['pair_id','unit','mean_surface_window_epsilon','min_surface_window_epsilon','n_surface_residues','n_idr_windows','seconds']
    with (output/'scores.tsv').open('w') as stream:
        writer=csv.DictWriter(stream,fieldnames=fields,delimiter='\t');writer.writeheader()
        for report in reports:
            for result in report['results']:
                writer.writerow({'pair_id':report['id'],**{k:result[k] for k in fields if k!='pair_id'}})
    atomic_json(output/'status.json',{k:v for k,v in status.items() if k!='pairs'})
    return status


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,required=True);parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--plan-only',action='store_true')
    args=parser.parse_args();plan=json.loads(args.input.read_text());validate(plan)
    if args.plan_only:
        print(json.dumps({'mode':'idr_folded_surface','pairs':len(plan['pairs']),'state':'plan_valid'}));return
    status=run(plan,args.output,args.input.resolve().parent)
    print(json.dumps({k:v for k,v in status.items() if k not in ['pairs','backend']}))
    raise SystemExit(0 if status['state']=='completed' else 1)


if __name__=='__main__':
    main()
