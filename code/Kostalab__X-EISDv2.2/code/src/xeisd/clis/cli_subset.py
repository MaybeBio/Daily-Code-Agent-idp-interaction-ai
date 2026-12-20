r"""
Extract structures from an optimization run or a grid-search score table.

USAGE:
    $ xeisd subset -pdbs PDBS -ne COUNT \
        [-i OPTIMIZE_INDICES] [-r SCORE_TABLE] [--sort-by COLUMN] \
        [--random-seed SEED] [-of OUTPUT_FOLDER]
"""
import argparse
import csv
import gzip
import heapq
import json
import math
import os
import shutil

import numpy as np
from idpconfgen.libs.libio import (
    extract_from_tar,
    make_folder_or_cwd,
    read_path_bundle,
    )
from natsort import os_sorted

from xeisd import Path, log
from xeisd.libs import libcli
from xeisd.libs.libcli import get_cli_command
from xeisd.logger import S, T, init_files


LOGFILESNAME = '.xeisd_subset'
TMPDIR = '__tmpsubset__'

_name = 'subset'
_help = 'Extract structures from optimize results or score grid tables.'

_prog, _des, _usage = libcli.parse_doc_params(__doc__)

ap = libcli.CustomParser(
    prog=_prog,
    description=libcli.detailed.format(_des),
    usage=_usage,
    formatter_class=argparse.RawDescriptionHelpFormatter,
    )

ap.add_argument(
    '-i', '--indices',
    help='Path to indices.csv from optimize. Grid-search tables contain their own indices.',
    )

libcli.add_argument_pdb_files(ap)

ap.add_argument(
    '-ne', '--num-ensembles', required=True, type=int,
    help='Number of conformers or ensembles to extract.',
    )

ap.add_argument(
    '-r', '--results',
    help=(
        'Optimize results.csv (with --indices), or a grid-search CSV or CSV.GZ '
        'from score. Selects the top rows when supplied.'
        ),
    )

ap.add_argument(
    '--sort-by',
    help=(
        'Rank by this column. Scores use highest first; RMSE and chi-square use '
        'lowest first. Defaults to the weighted score when available, otherwise '
        'the total or sum of module scores. Dual-backend grids require a column.'
        ),
    )

libcli.add_argument_random_seed(ap)
libcli.add_argument_output_folder(ap)


def _ranked_rows(results, indices, count, sort_by):
    """Select the best rows while retaining only the requested number in memory."""
    opener = gzip.open if str(results).endswith('.gz') else open
    with opener(results, 'rt', newline='') as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames or []
        if indices is None:
            if 'tes_index' in fields:
                member_fields = ['tes_index']
            elif {'tes_index_1', 'tes_index_2'}.issubset(fields):
                member_fields = ['tes_index_1', 'tes_index_2']
            else:
                raise ValueError('Provide --indices for optimize results, or supply a grid-search table.')
        else:
            member_fields = []

        if sort_by is not None and sort_by not in fields:
            raise ValueError(f'Column {sort_by!r} is absent from {results}. Available columns: {fields}')
        if sort_by is None:
            sort_by = next((key for key in (
                'rw_total_score', 'saxs_rw_score', 'cs_rw_score', 'total_score',
                ) if key in fields), None)
        if sort_by is None and {'crysol_saxs_score', 'pepsi_saxs_score'}.issubset(fields):
            raise ValueError('Choose a backend column with --sort-by for a dual-backend grid.')
        score_fields = [sort_by] if sort_by is not None else [
            column for column in fields if column.endswith('_score')
            ]
        if not score_fields:
            raise ValueError('The results table needs a score column or an explicit --sort-by.')
        ascending = sort_by is not None and any(
            token in sort_by.split('_') for token in ('rmse', 'chi2')
            )

        def rank_rows():
            rows_read = 0
            for position, row in enumerate(reader):
                rows_read += 1
                score = sum(float(row[column]) for column in score_fields)
                if not math.isfinite(score):
                    raise ValueError(f'Nonfinite ranking value on row {position + 1} of {results}.')
                # Earlier rows win ties, including in sorted grid summaries.
                yield (-score if ascending else score, -position, row)
            if indices is not None and rows_read != len(indices):
                raise ValueError('Results and indices must have the same number of rows.')

        ranked = heapq.nlargest(count, rank_rows())
    if not ranked:
        raise ValueError(f'No rows found in {results}.')
    selected = [
        (indices[-position] if indices is not None else [int(row[key]) for key in member_fields], row)
        for _, position, row in ranked
        ]
    log.info(S(f"Selected {len(selected)} ensembles by {' + '.join(score_fields)}"))
    return selected, fields


def main(
        indices,
        pdb_files,
        num_ensembles,
        random_seed=0,
        results=None,
        sort_by=None,
        output_folder=None,
        tmpdir=TMPDIR,
        func=None,
        ):
    """Extract PDBs for selected final ensembles or exhaustive grid hits."""
    if num_ensembles < 1:
        raise ValueError('--num-ensembles must be at least 1.')
    if not pdb_files:
        raise ValueError('--pdb-files is required.')
    if indices is None and results is None:
        raise ValueError('Provide --indices or a grid-search table via --results.')
    if sort_by is not None and results is None:
        raise ValueError('--sort-by requires --results.')
    output_folder = make_folder_or_cwd(output_folder)
    init_files(log, Path(output_folder, LOGFILESNAME))
    log.info(T('Command'))
    log.info(S(get_cli_command()))

    indices_list = None
    if indices is not None:
        with open(indices, newline='') as handle:
            indices_list = [[int(value) for value in row] for row in csv.reader(handle) if row]
        if not indices_list:
            raise ValueError(f'No conformer rows found in indices file: {indices}')

    if results is not None:
        selected, fields = _ranked_rows(results, indices_list, num_ensembles, sort_by)
    else:
        rng = np.random.RandomState(random_seed)
        count = min(len(indices_list), num_ensembles)
        selected = [(indices_list[i], None) for i in rng.choice(
            len(indices_list), size=count, replace=False)]
        log.info(S(f'Randomly selected {count} ensembles'))

    log.info(T('Reading conformer ensemble paths'))
    try:
        pdbs2operate = extract_from_tar(pdb_files, output=tmpdir, ext='.pdb')
        archive_input = True
    except (OSError, TypeError):
        pdbs2operate = list(read_path_bundle(pdb_files, ext='pdb'))
        archive_input = False
    try:
        pdbs2operate = os_sorted(pdbs2operate)
        paths = []
        for members, row in selected:
            if any(index < 0 or index >= len(pdbs2operate) for index in members):
                raise ValueError('A selected index is outside the supplied PDB pool.')
            sources = [pdbs2operate[index] for index in members]
            if row is not None and indices is None:
                keys = ('pdb_name',) if len(members) == 1 else ('pdb_name_1', 'pdb_name_2')
                if any(row.get(key) and row[key] != os.path.basename(source)
                       for key, source in zip(keys, sources)):
                    raise ValueError('Grid member names do not match the supplied PDB pool and index order.')
            paths.append(sources)

        for rank, sources in enumerate(paths, start=1):
            folder = Path(output_folder, f'ensemble_{rank}')
            folder.mkdir(exist_ok=True)
            for source in sources:
                shutil.copy2(source, folder)
        if results is not None:
            with open(Path(output_folder, 'selected_results.csv'), 'w', newline='') as handle:
                writer = csv.DictWriter(handle, fieldnames=[
                    'subset_folder', 'subset_member_indices', 'subset_pdb_names', *fields,
                    ])
                writer.writeheader()
                for rank, ((members, row), sources) in enumerate(zip(selected, paths), start=1):
                    writer.writerow({
                        'subset_folder': f'ensemble_{rank}',
                        'subset_member_indices': json.dumps(members),
                        'subset_pdb_names': json.dumps([os.path.basename(path) for path in sources]),
                        **row,
                        })
    finally:
        if archive_input:
            shutil.rmtree(tmpdir)
    log.info(T('Finished'))
    log.info(S(f'command: {get_cli_command()}'))


if __name__ == '__main__':
    libcli.maincli(ap, main)
