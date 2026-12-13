#!/usr/bin/env python3
"""Generate sequence-specific AF2 model_3_ptm representations with the author fork."""
import argparse
import hashlib
import importlib.metadata
import importlib.util
import json
import os
from pathlib import Path
import re
import sys
from execution import configure_platform


def code_identity():
    identity = {'versions': {name:importlib.metadata.version(name) for name in
                ['jax','jaxlib','dm-haiku','numpy','tensorflow-cpu','colabfold','alphafold-colabfold']}}
    for package in ['colabfold','alphafold']:
        root = Path(importlib.util.find_spec(package).origin).parent
        digest = hashlib.sha256()
        for filename in sorted(root.rglob('*.py')):
            digest.update(str(filename.relative_to(root)).encode())
            digest.update(filename.read_bytes())
        identity[package+'_source_sha256'] = digest.hexdigest()
    return identity


def validate(directory, identifier, length):
    import numpy as np
    files = {}
    for kind, shape in [('single', (length,384)), ('pair', (length,length,128)), ('structure', (length,384))]:
        matches = list(directory.glob(f'{identifier}_{kind}_repr*.npy'))
        if len(matches) != 1:
            raise ValueError(f'{identifier}/{kind}: expected one representation, found {len(matches)}')
        data = np.load(matches[0], allow_pickle=False, mmap_mode='r')
        if data.shape != shape or not np.isfinite(data).all():
            raise ValueError(f'{matches[0]}: invalid shape or nonfinite values: {data.shape}, expected {shape}')
        with matches[0].open('rb') as stream:
            if hasattr(hashlib, 'file_digest'):
                digest = hashlib.file_digest(stream,'sha256').hexdigest()
            else:
                hasher = hashlib.sha256()
                for chunk in iter(lambda: stream.read(1024 * 1024), b''):
                    hasher.update(chunk)
                digest = hasher.hexdigest()
        files[kind] = {'path': str(matches[0].resolve()), 'shape': list(data.shape), 'sha256': digest}
    return files


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fasta', type=Path, required=True, help='One monomer, canonical amino acids; no silent truncation')
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--af2-data', type=Path, default=Path(sys.prefix)/'opt/af2-data')
    parser.add_argument('--msa-mode', choices=['mmseqs2_uniref_env','mmseqs2_uniref','single_sequence','custom'], default='mmseqs2_uniref_env')
    parser.add_argument('--a3m', type=Path, help='Required for custom MSA; query must exactly match the submitted FASTA')
    parser.add_argument('--recycles', type=int, default=3)
    parser.add_argument('--platform', choices=['cpu','gpu','auto'], default='auto')
    parser.add_argument('--threads', type=int, default=8)
    args = parser.parse_args()
    # Preserve network/proxy configuration. Batch execution supplies a completed
    # MSA and bounds network work independently from the GPU job.
    os.environ['MPLBACKEND'] = 'Agg'
    configure_platform(args.platform, args.threads)
    from Bio import SeqIO
    records = list(SeqIO.parse(args.fasta, 'fasta'))
    if len(records) != 1:
        raise ValueError('Submit exactly one monomer FASTA record per representation directory')
    identifier = records[0].id
    sequence = str(records[0].seq).upper()
    if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', identifier) or not sequence or set(sequence)-set('ACDEFGHIKLMNPQRSTVWY'):
        raise ValueError('Use a simple protein ID and a nonempty canonical amino-acid sequence')
    if args.recycles < 0 or args.threads < 1:
        raise ValueError('Invalid recycle/thread count')
    weight = args.af2_data/'params/params_model_3_ptm.npz'
    with weight.open('rb') as stream:
        if hasattr(hashlib, 'file_digest'):
            weight_sha = hashlib.file_digest(stream,'sha256').hexdigest()
        else:
            hasher = hashlib.sha256()
            for chunk in iter(lambda: stream.read(1024 * 1024), b''):
                hasher.update(chunk)
            weight_sha = hasher.hexdigest()
    provenance = {'id': identifier, 'sequence': sequence, 'sequence_sha256': hashlib.sha256(sequence.encode()).hexdigest(),
                  'model': 'model_3_ptm', 'weight_sha256': weight_sha, 'recycles': args.recycles,
                  'msa_mode': args.msa_mode, 'seed': 0, 'templates': False, 'dropout': False, 'code':code_identity()}
    queries = [(identifier, sequence, None)]
    if args.msa_mode == 'custom':
        if not args.a3m:
            raise ValueError('--a3m is required for custom MSA')
        a3m = args.a3m.read_text()
        first_sequence = ''.join(line.strip() for line in a3m.split('>',2)[1].splitlines()[1:])
        if first_sequence != sequence:
            raise ValueError('A3M query differs from FASTA; use matching inputs')
        provenance['a3m_sha256'] = hashlib.sha256(a3m.encode()).hexdigest()
        queries = [(identifier, sequence, [a3m])]
    manifest = args.out/'representation.json'
    if manifest.exists():
        saved = json.loads(manifest.read_text())
        if saved['provenance'] != provenance:
            raise ValueError('Existing representation belongs to a different sequence or model configuration')
        observed = validate(args.out, identifier, len(sequence))
        if observed != saved['arrays']:
            raise ValueError('Saved representation checksum differs')
        print(json.dumps({'status':'reused','manifest':str(manifest.resolve())}))
        return
    if args.out.exists() and any(args.out.iterdir()):
        raise ValueError('Output directory is nonempty without a completed manifest; use a new directory')
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out/'submitted.fasta').write_text(f'>{identifier}\n{sequence}\n')
    from colabfold.batch import run
    from colabfold.utils import setup_logging
    setup_logging(args.out/'log.txt')
    try:
        run(queries=queries, result_dir=args.out, num_models=1, is_complex=False, num_recycles=args.recycles,
            model_order=[3], model_type='alphafold2_ptm', msa_mode=args.msa_mode, use_templates=False,
            num_relax=0, data_dir=args.af2_data, random_seed=0, num_seeds=1,
            keep_existing_results=False, save_representations=True, save_all=False,
            save_distogram=False, zip_results=False, user_agent='PhaSeAgent/CoDropleT', use_dropout=False)
        arrays = validate(args.out, identifier, len(sequence))
    except Exception as error:
        (args.out/'status.json').write_text(json.dumps({'status':'failed','error':str(error),'provenance':provenance},indent=2)+'\n')
        raise
    manifest.write_text(json.dumps({'status':'completed','provenance':provenance,'arrays':arrays},indent=2)+'\n')
    (args.out/'status.json').write_text(json.dumps({'status':'completed','manifest':str(manifest.resolve())},indent=2)+'\n')
    print(json.dumps({'status':'completed','manifest':str(manifest.resolve()),'length':len(sequence)}))


if __name__ == '__main__':
    main()
