"""Draws Figures 7 and 8 of the paper (AlphaFold models at the disorder extremes) from the stored
AlphaFold Database models, in one style and one palette.

Three steps:
  python3 scripts/24_render_alphafold_figures.py prepare
      writes each model turned onto its principal axes (widest face towards the viewer) and a ChimeraX script
  <ChimeraX> --notools --script figures/alphafold_panels/render_panels.py
      renders one image per protein (ChimeraX cannot draw without its window)
  python3 scripts/24_render_alphafold_figures.py compose
      crops the eight images and assembles the two figures with the protein names and mean pLDDT

The mean pLDDT is the mean over residues (one value per C-alpha atom), as reported by the AlphaFold Database.
"""
import sys
import numpy as np
from common import PART1, PART2, RES

FIG = PART2 / 'figures'
PAN = FIG / 'alphafold_panels'
PAN.mkdir(parents=True, exist_ok=True)

DIS, ORD = PART1 / 'alphafold_structures', PART1 / 'alphafold_ordered'
FIGURES = {
    'alphafold_disordered': [('PTMA', DIS / 'P06454_alphafold.pdb'), ('MARCKSL1', DIS / 'P49006_alphafold.pdb'),
                                      ('AKAP12', DIS / 'Q02952_alphafold.pdb'), ('HMGB2', DIS / 'P26583_alphafold.pdb')],
    'alphafold_ordered': [('CD81', ORD / 'P60033_ordered_alphafold.pdb'), ('ACAT1', ORD / 'P24752_ordered_alphafold.pdb'),
                                   ('PRDX5', ORD / 'P30044_ordered_alphafold.pdb'), ('GGH', ORD / 'Q92820_ordered_alphafold.pdb')],
}
# AlphaFold Database confidence bands
BANDS = [('Very high (pLDDT ≥ 90)', '#0053D6', '@@bfactor>=90'),
         ('High (70–90)', '#65CBF3', '@@bfactor>=70 & @@bfactor<90'),
         ('Low (50–70)', '#FFDB13', '@@bfactor>=50 & @@bfactor<70'),
         ('Very low (< 50)', '#FF7D45', '@@bfactor<50')]


def read_model(path):
    lines = open(path).read().split('\n')
    atoms = [l for l in lines if l.startswith('ATOM')]
    xyz = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in atoms])
    ca = np.array([l[12:16].strip() == 'CA' for l in atoms])
    plddt = np.array([float(l[60:66]) for l in atoms])
    return lines, xyz, ca, plddt


def prepare():
    rows, panels = [], []
    for fig, members in FIGURES.items():
        for gene, path in members:
            lines, xyz, ca, plddt = read_model(path)
            c = xyz[ca].mean(0)
            _, _, vt = np.linalg.svd(xyz[ca] - c, full_matrices=False)       # principal axes of the C-alpha trace
            if np.linalg.det(vt) < 0:
                vt[2] *= -1                                                  # keep a proper rotation (no mirror image)
            new = (xyz - c) @ vt.T                                           # longest axis on x, second on y, shortest towards the viewer
            assert np.allclose(np.linalg.norm(new[1:] - new[:-1], axis=1), np.linalg.norm(xyz[1:] - xyz[:-1], axis=1), atol=1e-6)
            out, k = [], 0
            for l in lines:
                if l.startswith('ATOM'):
                    l = l[:30] + '%8.3f%8.3f%8.3f' % tuple(new[k]) + l[54:]
                    k += 1
                if l.startswith(('ATOM', 'TER', 'END')):
                    out.append(l)
            oriented = PAN / f'{gene}_oriented.pdb'
            oriented.write_text('\n'.join(out) + '\n')
            extent = np.ptp(new[ca], axis=0)
            f = float(np.clip(extent[0] / 110.0, 1.0, 3.5))                  # thicker cartoon for the large extended models
            panels.append((gene, str(oriented), str(PAN / f'{gene}.png'), round(2.0 * f, 2), round(0.4 * f, 2)))
            rows.append((fig, gene, path.name, int(ca.sum()), plddt[ca].mean(), extent))
            print(f'{gene:9s} {path.name:32s} residues {int(ca.sum()):5d} | mean pLDDT {plddt[ca].mean():6.2f} | extent (A) '
                  f'{extent[0]:6.1f} x {extent[1]:6.1f} x {extent[2]:6.1f} | cartoon scale {f:.2f}')
    with open(RES / 'alphafold_figure_models.tsv', 'w') as fh:
        fh.write('figure\tgene\tmodel_file\tresidues\tmean_pLDDT\n')
        for fig, gene, name, n, mp, _ in rows:
            fh.write(f'{fig}\t{gene}\t{name}\t{n}\t{mp:.2f}\n')
    script = f'''# written by 24_render_alphafold_figures.py; run inside ChimeraX
from chimerax.core.commands import run
import traceback
PANELS = {panels!r}
BANDS = {[(b[2], b[1]) for b in BANDS]!r}
log = open({str(PAN / 'render_log.txt')!r}, 'w')
def attempt(cmd):
    try:
        run(session, cmd); log.write('ok      ' + cmd + '\\n')
    except Exception as e:
        log.write('FAILED  ' + cmd + ' | ' + str(e) + '\\n')
    log.flush()
try:
    for cmd in ('set bgColor white', 'windowsize 1200 900', 'camera ortho', 'lighting soft', 'graphics silhouettes true width 2'):
        attempt(cmd)
    for gene, pdb, png, width, thickness in PANELS:
        attempt('open "' + pdb + '"')
        attempt('hide atoms'); attempt('show cartoons')
        attempt('cartoon style width %s thickness %s' % (width, thickness))
        for spec, color in BANDS:
            attempt('color ' + spec + ' ' + color)
        attempt('view')
        attempt('save "' + png + '" width 2400 supersample 3 transparentBackground false')
        attempt('close')
    log.write('DONE\\n')
except Exception:
    log.write(traceback.format_exc())
finally:
    log.close()
    run(session, 'exit')
'''
    (PAN / 'render_panels.py').write_text(script)
    print('wrote', PAN / 'render_panels.py')


def crop(path, margin=12):
    from PIL import Image
    im = np.asarray(Image.open(path).convert('RGB'))
    ink = (im < 247).any(axis=2)
    ys, xs = np.where(ink.any(axis=1))[0], np.where(ink.any(axis=0))[0]
    y0, y1, x0, x1 = max(ys[0] - margin, 0), min(ys[-1] + margin, im.shape[0]), max(xs[0] - margin, 0), min(xs[-1] + margin, im.shape[1])
    return im[y0:y1, x0:x1]


def compose():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    plt.rcParams['font.family'] = 'Arial'
    W, GAP, SIDE, MAXH, LABEL, KEY, TOP = 6.5, 0.25, 0.10, 2.75, 0.50, 0.38, 0.08      # inches
    cell = (W - 2 * SIDE - GAP) / 2
    for fig_name, members in FIGURES.items():
        items = []
        for gene, path in members:
            _, _, ca, plddt = read_model(path)
            im = crop(PAN / f'{gene}.png')
            s = min(cell / im.shape[1], MAXH / im.shape[0])                  # inches per pixel
            items.append((gene, plddt[ca].mean(), im, im.shape[1] * s, im.shape[0] * s))
        rows = [items[0:2], items[2:4]]
        row_h = [max(it[4] for it in r) for r in rows]
        H = TOP + sum(row_h) + 2 * LABEL + KEY
        fig = plt.figure(figsize=(W, H))
        y = H - TOP
        for r, hr in zip(rows, row_h):
            for c, (gene, mp, im, w, h) in enumerate(r):
                x_cell = SIDE + c * (cell + GAP)
                ax = fig.add_axes([(x_cell + (cell - w) / 2) / W, (y - hr + (hr - h) / 2) / H, w / W, h / H])
                ax.imshow(im, interpolation='lanczos'); ax.set_axis_off()
                xc = (x_cell + cell / 2) / W
                fig.text(xc, (y - hr - 0.19) / H, gene, ha='center', va='center', fontsize=10.5, fontweight='bold')
                fig.text(xc, (y - hr - 0.37) / H, f'mean pLDDT {mp:.1f}', ha='center', va='center', fontsize=9.5)
            y -= hr + LABEL
        kx = fig.add_axes([0, 0, 1, KEY / H]); kx.set_axis_off(); kx.set_xlim(0, W); kx.set_ylim(0, KEY)
        widths = [1.72, 1.15, 1.12, 1.18]
        x = (W - sum(widths)) / 2
        for (label, color, _), wd in zip(BANDS, widths):
            kx.add_patch(Rectangle((x, 0.12), 0.15, 0.15, facecolor=color, edgecolor='none'))
            kx.text(x + 0.21, 0.195, label, ha='left', va='center', fontsize=8.5)
            x += wd
        for dpi, suffix in ((600, ''), (300, '_300dpi')):
            out = FIG / f'{fig_name}{suffix}.png'
            fig.savefig(out, dpi=dpi, facecolor='white')
            print('wrote', out, f'| {W} x {H:.2f} in at {dpi} dpi')
        plt.close(fig)


if __name__ == '__main__':
    {'prepare': prepare, 'compose': compose}[sys.argv[1]]()
