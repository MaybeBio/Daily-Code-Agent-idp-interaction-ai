"""
build_release.py — assemble the ResponseNet release from the BENDER-MT NAS folder.
Code is copied with the NAS root replaced by the BENDER_MT_ROOT environment variable; data and models keep the NAS
folder layout, so setting BENDER_MT_ROOT to this repository's root lets every script find its inputs.
    python tools/build_release.py
"""
import os
import re
import shutil

NAS = '/Volumes/User Homes/Nu Project/BENDER-MT'
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

CODE = ['ml_stage2/' + f for f in sorted(os.listdir(f'{NAS}/code/ml_stage2'))
        if not f.startswith('.') and f.endswith(('.py', '.sh'))]
CODE += ['ml_stage1.py', 'figfont.py', 'amend5_evaluate.py', 'amend5s_evaluate.py', 'amend5s_score.py']

A = 'analysis/ml_stage2'
H = 'analysis/heldout_temperature'
DATA = [f'{A}/{f}' for f in ('labels.csv', 'labels_v2.csv', 'aux_targets.csv', 'descriptors.csv',
                              'mmseqs_clusters_30.tsv', 'construct_predictions.csv', 'construct_predictions.sha256',
                              'fig1_data.csv')]
for sub in ('benchmarks', 'gaivi_summary', 'interpret'):
    DATA += [f'{A}/{sub}/{f}' for f in sorted(os.listdir(f'{NAS}/{A}/{sub}')) if not f.startswith('.')]
DATA += [f'{A}/esm/esm_scores.csv']
DATA += [f'{A}/runs_gaivi/core_tie_s{s}/{f}' for s in range(5) for f in ('fold_0.pt', 'metrics.csv')]
DATA += [f'{A}/runs/main_viral_s{s}/{f}' for s in range(3) for f in ('fold_0.pt', 'metrics.csv')]
DATA += [f'{H}/amendment5/{f}' for f in ('series_list.csv', 'digitised_cytr.csv', 'digitised_p53.csv')]
DATA += [f'{H}/amendment5/results/{f}' for f in ('amend5_results.csv', 'amend5_summary.txt')]
DATA += [f'{H}/amendment5s/raw/measured_series.csv']
DATA += [f'{H}/amendment5s/results/{f}' for f in ('model_slopes.csv', 'curves.csv', 'score.csv', 'score_summary.txt')]
DATA += ['manuscript_ml/ISMB2027/latex/figures/renders/meta.json']
DATA += [f'{H}/capped_forcing/capped_model_params.csv']


def port(src):
    s = open(src).read()
    s = s.replace("'/Volumes/User Homes/Nu Project/BENDER-BIO/BENDER_BIO.csv'", "os.environ['BENDER_BIO_CSV']")
    s = s.replace("'/Volumes/User Homes/Nu Project/BENDER-MT/analysis/ml_stage2'",
                  "os.path.join(os.environ['BENDER_MT_ROOT'], 'analysis/ml_stage2')")
    s = s.replace("'/Volumes/User Homes/Nu Project/BENDER-MT'", "os.environ['BENDER_MT_ROOT']")
    s = s.replace('"/Volumes/User Homes/Nu Project/BENDER-MT', '"$BENDER_MT_ROOT')
    if src.endswith('.py') and "os.environ" in s and not re.search(r'^import os\b', s, re.M):
        s = re.sub(r'^(import |from )', r'import os\n\1', s, count=1, flags=re.M)
    s = s.replace("os.environ.get('CX_WORK', '/private/tmp/claude-501/s/708260035816/scratchpad/cx')",
                  "os.environ.get('CX_WORK', '/tmp/chimerax_work')")
    s = s.replace("'/private/tmp/claude-501/s/708260035816/scratchpad/cx'", "os.environ.get('CX_WORK', '/tmp/chimerax_work')")
    s = s.replace("os.path.expanduser('~/Downloads/Scripts/CALVADOS IDP/input/residues_CALVADOS2.csv')",
                  "os.environ.get('ML2_RESIDUES', 'residues_CALVADOS2.csv')")
    assert '/Volumes/' not in s and '/private/' not in s and '~/Downloads' not in s, src
    return s


def main():
    for f in CODE:
        dst = f'{REPO}/code/{f}'
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        open(dst, 'w').write(port(f'{NAS}/code/{f}'))
        shutil.copymode(f'{NAS}/code/{f}', dst)
    total = 0
    for f in DATA:
        dst = f'{REPO}/{f}'
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        shutil.copyfile(f'{NAS}/{f}', dst)
        total += os.path.getsize(dst)
    print(f'{len(CODE)} code files, {len(DATA)} data files, {total / 1e6:.1f} MB')


if __name__ == '__main__':
    main()
