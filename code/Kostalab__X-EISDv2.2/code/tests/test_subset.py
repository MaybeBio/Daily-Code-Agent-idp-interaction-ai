"""Verify grid extraction and joint optimizer ranking."""
import csv
import gzip
import json

from xeisd.clis import cli_subset


def test_subset_selects_lowest_rmse_from_compressed_grid(tmp_path):
    pool = tmp_path / 'pool'
    pool.mkdir()
    for name in ('p1.pdb', 'p2.pdb', 'p10.pdb'):
        (pool / name).write_text(name)
    results = tmp_path / 'pairs.csv.gz'
    with gzip.open(results, 'wt') as handle:
        handle.write('tes_index_1,tes_index_2,pdb_name_1,pdb_name_2,saxs_rmse\n'
                     '0,1,p1.pdb,p2.pdb,0.2\n0,2,p1.pdb,p10.pdb,0.1\n')
    output = tmp_path / 'selected'
    cli_subset.main(**vars(cli_subset.ap.parse_args([
        '-pdbs', str(pool), '-ne', '1', '-r', str(results),
        '--sort-by', 'saxs_rmse', '-of', str(output),
        ])))
    assert sorted(path.name for path in (output / 'ensemble_1').iterdir()) == ['p1.pdb', 'p10.pdb']
    with (output / 'selected_results.csv').open() as handle:
        row = next(csv.DictReader(handle))
    assert row['subset_folder'] == 'ensemble_1'
    assert json.loads(row['subset_member_indices']) == [0, 2]
    assert json.loads(row['subset_pdb_names']) == ['p1.pdb', 'p10.pdb']
    assert row['saxs_rmse'] == '0.1'


def test_subset_ranks_joint_runs_by_weighted_total(tmp_path):
    results = tmp_path / 'results.csv'
    results.write_text('saxs_rw_score,cs_rw_score,rw_total_score,w_1,w_2\n'
                       '10,1,11,0.4,0.6\n8,5,13,0.6,0.4\n')
    ranked, _ = cli_subset._ranked_rows(results, [[0, 1], [0, 2]], 1, None)
    assert ranked[0][0] == [0, 2]
    assert ranked[0][1]['w_1'] == '0.6'
