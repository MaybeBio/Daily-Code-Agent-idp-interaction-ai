#!/usr/bin/env python3
"""Rerun the analysis scripts and check that they reproduce the stored results.

    python3 check_reproduction.py            run every script that needs no network
    python3 check_reproduction.py --list     list every script with what it needs, run nothing
    python3 check_reproduction.py network    run only the scripts whose command contains "network"
    python3 check_reproduction.py --keep     keep the temporary working copy (its path is printed)

Nothing in this folder is changed. The scripts run in a temporary copy; every file a script writes there
is compared with the stored file of the same name, and the copy is reset before the next script.

Result of each script:
    identical     every file it wrote is byte-for-byte the stored file
    same content  the files differ only in packaging: the date line or the embedded font files of a PDF, the
                  container of a workbook with identical cells, or numbers that agree to 9 significant digits
    DIFFERENT     at least one file has different content (the files are listed)
    FAILED        the script stopped with an error
    skipped       an input that is not part of this archive is missing (the reason is given)

Scripts that contact a public server, among them the FuzDrop submission that drives a web browser, are
never run here; --list shows them. The exit status is 0 when nothing is DIFFERENT or FAILED.
"""
import io, os, re, shutil, subprocess, sys, tempfile, time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
P1, P2 = '01_protein_table', '02_analyses'
RAW = 'raw-output archive'            # the second archive of the Zenodo record, unpacked over this folder

# Raw server outputs: large, read-only inputs. They are linked into the working copy, not copied.
RAW_DIRS = ['01_protein_table/ridao_manual', '01_protein_table/membrane_control/membrane_control_ridao', '01_protein_table/membrane_control/iupred_cache',
            '01_protein_table/AFflecto', '01_protein_table/AFflecto_HMGB2', '02_analyses/RIDAO', '02_analyses/results/iupred_cache_u2os']

# (folder to run in, command line, kind, inputs that are not in this archive, what the script does)
# kind: run = runs offline | network = contacts a public server | browser = contacts a public server through a web browser (Google Chrome)
SCRIPTS = [
    # ---- part 1: from the list of TNTome proteins to one table per protein, in run order
    (P1, '01_extract_ids.py', 'run', [], 'UniProt accessions of the TNTome from eLife supplementary file 1'),
    (P1, '02_fetch_sequences.py', 'network', [], 'Sequences and annotations of the TNTome proteins from UniProt'),
    (P1, '03_parse_ridao.py ridao_manual/MDP_MODE ridao_summary.tsv', 'run', ['01_protein_table/ridao_manual/MDP_MODE'],
     'Per-protein disorder summary (PPIDR, class, CH-CDF) from the per-residue RIDAO output'),
    (P1, '04_filter_fasta_by_disorder.py ridao_summary.tsv sequences/tnt_proteins.fasta', 'run', [], 'Sequences of the highly disordered proteins, for FuzDrop'),
    (P1, '05_extract_extremes.py', 'run', [], 'The most disordered (PPIDR > 97%) and the most ordered (PPIDR < 0.5%) proteins'),
    (P1, '06_run_d2p2.py top_disordered_ids.txt d2p2_output', 'network', [], 'D2P2 consensus disorder of the highly disordered proteins'),
    (P1, '07_recover_d2p2_missing.py d2p2_output/d2p2_summary.tsv sequences/tnt_proteins.fasta d2p2_recovery', 'network', [],
     'D2P2 query by sequence for the proteins not found by accession'),
    (P1, '08_run_fuzdrop.py top_disordered.fasta', 'browser', [], 'FuzDrop submission through Chrome, one sequence at a time, with no input from a person'),
    (P1, '09_extract_drivers.py', 'run', [], 'Accessions of the predicted LLPS drivers (pLLPS >= 0.60)'),
    (P1, '10_run_string_analysis.py driver_ids.txt string_results', 'network', [], 'STRING network and enrichment of the drivers (fixed version 12.0)'),
    (P1, '11_build_master_table.py', 'run', [], 'Master table: one row per protein with every result of this part'),
    (P1, '12_run_elm_analysis.py', 'network', [], 'ELM motif search for the most disordered proteins'),
    (P1, '13_recover_elm_missing.py', 'network', [], 'ELM search repeated for the proteins that failed'),
    (P1, '14_generate_elm_table.py', 'run', [], 'Table of ELM motif counts of the most disordered proteins (Table 7)'),
    (P1, '14b_annotate_extremes.py', 'run', [], 'Annotated list of the most disordered and most ordered proteins (Table 4)'),
    (P1, '15_make_enrichment_table.py', 'run', [], 'Table of the top STRING enrichment terms per category (Table 9)'),
    (P1, '16_fetch_alphafold.py', 'network', [], 'AlphaFold Database models of the most disordered proteins'),
    (P1, '17_fetch_alphafold_ordered.py', 'network', [], 'AlphaFold Database models of the most ordered proteins'),
    (P1, '18_analyze_afflecto.py', 'run', ['01_protein_table/AFflecto'], 'Radius of gyration and per-residue flexibility of the AFflecto ensembles (Figure 10)'),
    (P1, '19_generate_figures.py', 'run', [], 'Figures 1, 3-6, 11-14, S1 and S3, drawn from the master table'),
    (P1, 'membrane_control/step1_parse_atlas.py', 'network', [], 'Membrane reference set from the Human Protein Atlas list, mapped to UniProt'),
    (P1, 'membrane_control/step2_fetch_seqs.py', 'network', [], 'Sequences of the membrane reference set from UniProt'),
    (P1, 'membrane_control/step3_tntome_from_ridao.py', 'run', ['01_protein_table/ridao_manual/MDP_MODE'], 'PPIDR of the TNTome by three predictors from the RIDAO output'),
    (P1, 'membrane_control/step4_iupred_score.py membrane_control/tntome_accs.txt membrane_control/tntome_iupred_api.tsv', 'network', [],
     'IUPred2A scores from the IUPred server, as a cross-check of the RIDAO values'),
    (P1, 'membrane_control/step5_final.py', 'run', ['01_protein_table/membrane_control/membrane_control_ridao/MDP-MODE'],
     'TNTome against the membrane reference set: classes, chi-square tests, figure'),
    (P1, 'membrane_control/step6_vsl2_paper_scheme.py', 'run', ['01_protein_table/membrane_control/membrane_control_ridao/MDP-MODE'],
     'TNTome, membrane reference set and whole proteome on the PONDR VSL2 scheme of the whole-proteome study (Figure 2A)'),
    # ---- part 2: controls, statistics, networks, final figures and Supplementary Data 1, in run order
    (P2, 'scripts/01_u2os_control_fetch.py', 'network', ['external_data/beck_2011_u2os_proteome/extracted/msb201182-s2.xls'],
     'U2OS control set (Beck et al. 2011 proteins not in the TNTome) and its sequences from UniProt'),
    (P2, 'scripts/02_build_protein_table.py', 'run', ['01_protein_table/ridao_manual/MDP_MODE'], 'Per-protein table with every score, location and abundance'),
    (P2, 'scripts/03_make_server_inputs.py', 'run', [], 'Sequence files for FuzDrop and RIDAO (the stored record is kept)'),
    (P2, 'scripts/04_parse_ridao_jobs.py', 'run', ['02_analyses/RIDAO'], 'Parses the RIDAO jobs of the U2OS control and of the repeat run'),
    (P2, 'scripts/05_controls.py', 'run', [], 'TNT against vesicle fraction; variants of the membrane reference set'),
    (P2, 'scripts/06_u2os_control_analysis.py', 'run', [], 'TNTome against the rest of the U2OS proteome, unmatched and matched (Table 2)'),
    (P2, 'scripts/07_fuzdrop_control.py make', 'run', [], 'Stratified sample of the U2OS control for FuzDrop'),
    (P2, 'scripts/07_fuzdrop_control.py analyse', 'run', [], 'Driver fractions of TNTome and control, unmatched and matched (Table 5)'),
    (P2, 'scripts/08_llps_and_distribution.py', 'run', [], 'pLLPS by disorder class, sensitivity analyses, correlations'),
    (P2, 'scripts/09_glycine_check.py make', 'run', [], 'Sequences for the test of the appended glycine'),
    (P2, 'scripts/09_glycine_check.py analyse', 'run', [], 'Effect of one appended glycine on the FuzDrop score'),
    (P2, 'scripts/10_coiled_coil.py', 'network', [], 'Coiled-coil annotation from UniProt and its effect on the classes'),
    (P2, 'scripts/11_string_api.py', 'network', [], 'STRING networks and enrichment at the fixed version 12.0'),
    (P2, 'scripts/12_network.py', 'run', [], 'Network thresholds, random and rewired controls, communities (STRING 12.0; Table S2)'),
    (P2, 'scripts/12_network.py current', 'run', [], 'The same network analysis on the later STRING version (side check)'),
    (P2, 'scripts/13_compartments_enrichment.py', 'run', [], 'Compartment tables, location-stratified disorder, GO enrichment against the TNTome (Table S3)'),
    (P2, 'scripts/14_all_drivers.py', 'run', [], 'Repeats the driver analyses for all 330 predicted drivers'),
    (P2, 'scripts/15_concordance_and_checks.py', 'run', [], 'Agreement between classification schemes (Table 3); abundance checks'),
    (P2, 'scripts/16_rbp_fraction_checks.py', 'run', [], 'Where the RNA-binding proteins and the network hubs sit'),
    (P2, 'scripts/17_motifs.py', 'run', ['01_protein_table/ridao_manual/MDP_MODE', 'external_data/elm_class_definitions/elms_index.tsv'],
     'Motif density, overlaps, ELM filters and the shuffled-sequence control (Table S1)'),
    (P2, 'scripts/18_u2os_expression.py', 'run', [], 'Expression of TNTome genes in U2OS and other cell lines'),
    (P2, 'scripts/19_fetch_control_locations.py', 'network', [], 'Subcellular location of the control proteins from UniProt'),
    (P2, 'scripts/20_location_role_table.py', 'run', [], 'Disorder, phase separation and hubs by location and role (Table 6)'),
    (P2, 'scripts/21_fetch_keywords.py', 'network', [], 'UniProt keywords of the TNTome and control proteins'),
    (P2, 'scripts/22_tntome_membership.py', 'run', [], 'Which U2OS proteins are found in the TNTome, at equal abundance'),
    (P2, 'scripts/23_extreme_lists.py', 'run', [], 'The two lists of Table 4 and the nearest proteins outside them'),
    (P2, 'scripts/24_render_alphafold_figures.py prepare', 'run', [], 'Orients the AlphaFold models and writes the ChimeraX script'),
    (P2, 'scripts/24_render_alphafold_figures.py compose', 'run', [], 'Assembles Figures 7 and 8 from the rendered panels'),
    (P2, 'scripts/24b_alphafold_galleries.py', 'run', [], 'Figures S4 and S5: AlphaFold models of all proteins of the two lists of Table 4'),
    (P2, 'scripts/24c_render_figure_9.py prepare', 'run', ['01_protein_table/AFflecto_HMGB2', '01_protein_table/AFflecto'],
     'Orients the AFflecto ensembles of HMGB2 and CD81 and writes the VMD script (Figure 9)'),
    (P2, 'scripts/24c_render_figure_9.py compose', 'run', [], 'Assembles Figure 9 from the two rendered pictures'),
    (P2, 'scripts/24d_afflecto_cleaved_segments.py fetch', 'network', [], 'UniProt signal peptides, transit peptides and propeptides of the most ordered proteins'),
    (P2, 'scripts/24d_afflecto_cleaved_segments.py analyse', 'run', ['01_protein_table/AFflecto'],
     'Flexibility of the AFflecto ensembles without the segments cut off in the mature proteins (Section 3.3)'),
    (P2, 'scripts/25_network_figure.py', 'run', [], 'Figure S6: network of the whole TNTome'),
    (P2, 'scripts/26_compartment_figure.py', 'run', [], 'Figure 15: compartments of the drivers against the other proteins'),
    (P2, 'scripts/27_figure_S2.py', 'run', [], 'Figure S2: pLLPS against sequence length'),
    (P2, 'scripts/27b_figure_2.py', 'run', [], 'Figure 2: disorder classes of the TNTome, the whole proteome and the membrane reference set'),
    (P2, 'scripts/28_export_figures.py', 'run', [], 'Final figure files under the figure numbers of the paper'),
    (P2, 'scripts/29_build_supplementary_data.py', 'run', [], 'Supplementary Data 1: workbook and tab-separated tables'),
]
# files a script is expected to create that are not stored (they hold paths of the machine they were written on)
EXPECTED_NEW = {'02_analyses/figures/alphafold_panels/render_panels.py', '02_analyses/figures/ensemble_panels/render.tcl'}
NUM = re.compile(r'[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?')


def same_numbers(a, b, tol=1e-9):
    """True when two texts are equal once numbers that agree to 9 significant digits are treated as equal."""
    if NUM.sub('#', a) != NUM.sub('#', b):
        return False
    for x, y in zip(NUM.findall(a), NUM.findall(b)):
        if x != y:
            fx, fy = float(x), float(y)
            if abs(fx - fy) > tol * max(abs(fx), abs(fy)):
                return False
    return True


def compare(new, old):
    """'identical', 'same content' or a short description of the difference between a written file and the stored one."""
    a, b = new.read_bytes(), old.read_bytes()
    if a == b:
        return 'identical'
    ext = new.suffix.lower()
    try:
        if ext == '.xlsx':
            from openpyxl import load_workbook
            wa, wb = load_workbook(io.BytesIO(a)), load_workbook(io.BytesIO(b))
            cells = lambda w: {s: [[c.value for c in r] for r in w[s].iter_rows()] for s in w.sheetnames}
            return 'same content' if cells(wa) == cells(wb) else 'cells differ'
        if ext == '.png':
            import numpy as np
            from PIL import Image
            Image.MAX_IMAGE_PIXELS = None
            pa, pb = (np.asarray(Image.open(io.BytesIO(x)).convert('RGBA')) for x in (a, b))
            return 'same content' if pa.shape == pb.shape and (pa == pb).all() else 'picture differs'
        if ext == '.pdf':
            # compare object by object, leaving out the date and the embedded font programs (their bytes depend on
            # the version of the font library, not on the figure)
            objs = lambda x: [re.sub(rb'/(CreationDate|ModDate) ?\([^)]*\)', b'', o) for o in re.findall(rb'\d+ 0 obj(.*?)endobj', x, flags=re.S)
                              if b'/Length1' not in o[:300]]
            return 'same content' if objs(a) == objs(b) else 'PDF differs'
        ta, tb = a.decode('utf-8'), b.decode('utf-8')
        if same_numbers(ta, tb):
            return 'same content'
        if sorted(ta.splitlines()) == sorted(tb.splitlines()):
            return 'same lines in a different order'
        return 'text differs'
    except Exception as e:                                   # unreadable as the expected type: report, do not guess
        return f'differs ({type(e).__name__})'


def snapshot(top):
    out = {}
    for dp, dn, fn in os.walk(top):
        dn[:] = [d for d in dn if d != '__pycache__' and not os.path.islink(os.path.join(dp, d))]
        for f in fn:
            p = os.path.join(dp, f)
            st = os.stat(p)
            out[os.path.relpath(p, top)] = (st.st_size, st.st_mtime_ns)
    return out


def make_copy():
    work = Path(tempfile.mkdtemp(prefix='tntome_check_'))
    raw = [Path(d) for d in RAW_DIRS]
    for top in ('01_protein_table', '02_analyses', 'external_data'):
        skip = lambda d, names, top=top: [n for n in names if n == '__pycache__' or Path(d).relative_to(ROOT) / n in raw]
        shutil.copytree(ROOT / top, work / top, ignore=skip)
    for d in raw:
        if (ROOT / d).exists():
            os.symlink(ROOT / d, work / d, target_is_directory=True)
    return work


def main():
    args = sys.argv[1:]
    keep = '--keep' in args
    only = [a for a in args if not a.startswith('--')]
    chosen = [s for s in SCRIPTS if not only or any(o in s[1] for o in only)]
    if '--list' in args:
        for folder, cmd, kind, needs, what in chosen:
            need = {'run': 'runs offline', 'network': 'contacts a public server', 'browser': 'contacts a public server through Google Chrome'}[kind]
            if needs:
                need += '; needs ' + ', '.join(needs)
            print(f'{folder}/  python3 {cmd}\n      {what}\n      {need}')
        return 0
    work = make_copy()
    print(f'Working copy: {work}\n')
    env = dict(os.environ, MPLBACKEND='Agg', PYTHONDONTWRITEBYTECODE='1')
    count = {'identical': 0, 'same content': 0, 'DIFFERENT': 0, 'FAILED': 0, 'skipped': 0, 'not run': 0}
    problems = []
    for folder, cmd, kind, needs, what in chosen:
        label = f'{folder}/{cmd}'
        if kind != 'run':
            count['not run'] += 1
            continue
        missing = [n for n in needs if not (ROOT / n).exists()]
        if missing:
            count['skipped'] += 1
            print(f'skipped       {label}')
            for m in missing:
                where = f'in the {RAW}' if any(m.startswith(d) for d in RAW_DIRS) else 'a separate download, see DATA_SOURCES.md'
                print(f'              missing {m} ({where})')
            continue
        before = snapshot(work)
        t0 = time.time()
        p = subprocess.run([sys.executable, *cmd.split()], cwd=work / folder, capture_output=True, text=True, env=env)
        after = snapshot(work)
        changed = sorted(k for k in after if before.get(k) != after[k])
        notes, worst = [], 'identical'
        for k in changed:
            if k in EXPECTED_NEW:                            # holds the paths of this run: nothing to compare with
                continue
            if not (ROOT / k).exists():
                notes.append(f'{k}: new file, not among the stored results'); worst = 'DIFFERENT'
                continue
            c = compare(work / k, ROOT / k)
            if c == 'same content' and worst == 'identical':
                worst = 'same content'
            elif c not in ('identical', 'same content'):
                notes.append(f'{k}: {c}'); worst = 'DIFFERENT'
        if p.returncode != 0:
            worst = 'FAILED'
            notes = [(p.stderr.strip().splitlines() or p.stdout.strip().splitlines() or ['no message'])[-1][:300]] + notes
        count[worst] += 1
        print(f'{worst:13s} {label}   ({len(changed)} files written, {time.time() - t0:.0f} s)')
        for n in notes:
            print(f'              {n}')
        if worst in ('DIFFERENT', 'FAILED'):
            problems.append(label)
        for k in changed:                                    # reset the working copy for the next script
            if (ROOT / k).exists():
                shutil.copy2(ROOT / k, work / k)
            else:
                os.remove(work / k)
    print('\n' + ' | '.join(f'{k}: {v}' for k, v in count.items()))
    if count['not run']:
        print('not run = scripts that contact a server (python3 check_reproduction.py --list)')
    if keep:
        print(f'Working copy kept: {work}')
    else:
        shutil.rmtree(work, ignore_errors=True)
    return 1 if problems else 0


if __name__ == '__main__':
    sys.exit(main())
