#!/usr/bin/env python3
"""Validate generated AF2 representations and run the trained author CoDropleT model."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import pickle
import sys

from generate_representations import validate
from execution import configure_platform


def audit(path):
    with path.open(newline='') as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise ValueError('Pair CSV is empty')
    expected = {'raw_id','id_1','len_1','dir_1','seq_1','id_2','len_2','dir_2','seq_2'}
    if not expected <= set(rows[0]):
        raise ValueError(f'Missing CSV fields: {sorted(expected-set(rows[0]))}')
    identities, ids = {}, set()
    for row in rows:
        raw = int(row['raw_id'])
        if raw in ids:
            raise ValueError(f'Duplicate raw_id: {raw}')
        ids.add(raw)
        for side in ['1','2']:
            name, sequence = row[f'id_{side}'], row[f'seq_{side}']
            directory, length = Path(row[f'dir_{side}']).resolve(), int(row[f'len_{side}'])
            if length != len(sequence) or not sequence or set(sequence)-set('ACDEFGHIKLMNPQRSTVWY'):
                raise ValueError(f'{name}: sequence length/alphabet differs from declaration')
            identity = (sequence, str(directory))
            if name in identities and identities[name] != identity:
                raise ValueError(f'{name}: ID reused with inconsistent sequence/directory')
            if name not in identities:
                manifest = json.loads((directory/'representation.json').read_text())
                if manifest['status'] != 'completed' or manifest['provenance']['id'] != name or manifest['provenance']['sequence'] != sequence:
                    raise ValueError(f'{name}: representation provenance differs from CSV')
                if validate(directory,name,length) != manifest['arrays']:
                    raise ValueError(f'{name}: representation integrity differs')
                identities[name] = identity
            row[f'dir_{side}'] = str(directory)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--csv', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--checkpoint', type=Path, default=Path(sys.prefix)/'opt/codroplet/params/params.pkl')
    parser.add_argument('--platform', choices=['cpu','gpu','auto'], default='auto')
    parser.add_argument('--threads', type=int, default=8)
    args = parser.parse_args()
    if args.threads < 1:
        raise ValueError('Thread count must be positive')
    configure_platform(args.platform, args.threads)
    rows = audit(args.csv)
    with args.checkpoint.open('rb') as stream:
        if hasattr(hashlib, 'file_digest'):
            checkpoint_sha = hashlib.file_digest(stream,'sha256').hexdigest()
        else:
            hasher = hashlib.sha256()
            for chunk in iter(lambda: stream.read(1024 * 1024), b''):
                hasher.update(chunk)
            checkpoint_sha = hasher.hexdigest()
    if args.out.exists() and any(args.out.iterdir()):
        raise ValueError('Output directory is nonempty; preserve existing results and use a new directory')
    args.out.mkdir(parents=True, exist_ok=True)
    csv_path = args.out/'audited-input.csv'
    with csv_path.open('w',newline='') as stream:
        writer = csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    # Import the trained author's model only after all inputs and resources pass audit.
    from CoDropleT.run_model import main as run_model
    try:
        run_model(argparse.Namespace(test_csv=csv_path, model_ckpt=args.checkpoint,
                                     results_dir=args.out, batch_size=1))
        import numpy as np
        observed = {}
        for line in (args.out/'output.txt').read_text().splitlines():
            raw, score = line.split(',')
            raw, score = int(raw), float(score)
            if raw in observed or not np.isfinite(score) or not 0 <= score <= 1:
                raise ValueError('Duplicate ID, nonfinite or out-of-range score')
            observed[raw] = score
        if set(observed) != {int(row['raw_id']) for row in rows}:
            raise ValueError('Model output IDs do not cover the requested pair set exactly')
        # This file was produced above by the trusted local model in this invocation.
        with (args.out/'profiles.pkl').open('rb') as stream:
            profiles = pickle.load(stream)
        for row in rows:
            raw = int(row['raw_id'])
            if raw not in profiles or np.asarray(profiles[raw]).shape != (int(row['len_1'])+int(row['len_2']),) or not np.isfinite(profiles[raw]).all():
                raise ValueError(f'{raw}: profile length or values differ')
    except Exception as error:
        (args.out/'status.json').write_text(json.dumps({'status':'failed','error':str(error),'checkpoint_sha256':checkpoint_sha},indent=2)+'\n')
        raise
    (args.out/'status.json').write_text(json.dumps({'status':'completed','pairs':len(rows),'batch_size':1,
        'checkpoint':str(args.checkpoint.resolve()),'checkpoint_sha256':checkpoint_sha,
        'scores':observed,'profile_semantics':'author approximate pre-sigmoid position output, not residue probability'},indent=2)+'\n')
    print(json.dumps({'status':'completed','pairs':len(rows),'output':str(args.out.resolve())}))


if __name__ == '__main__':
    main()
