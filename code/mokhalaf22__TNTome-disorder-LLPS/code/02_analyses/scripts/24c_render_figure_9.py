"""Draws Figure 9 of the paper: AFflecto conformational ensembles of HMGB2 (A) and CD81 (B), as overlays of conformers in
cartoon representation colored by secondary structure.

Three steps:
  python3 scripts/24c_render_figure_9.py prepare
      writes the conformers of each ensemble after one rigid rotation of the whole ensemble (so their relative positions
      are unchanged) and a VMD script
  <vmd> -dispdev text -e figures/ensemble_panels/render.tcl ; <tachyon> <panel>.dat -format TARGA -res 3400 3400 -aasamples 8 -o <panel>.tga
      VMD (NewCartoon, colored by secondary structure, STRIDE) writes one Tachyon scene per panel, which Tachyon ray-traces;
      the two command lines are printed by the prepare step
  python3 scripts/24c_render_figure_9.py compose
      crops the two images and assembles the figure

Ensembles:
  A  HMGB2 (P26583): ../01_protein_table/AFflecto_HMGB2/ (AFflecto, default settings, 20 conformers requested, 28 returned); all 28 are drawn
  B  CD81 (P60033):  ../01_protein_table/AFflecto/P60033_AFflecto_results/ (the ensemble of Figure 10; 108 conformers); every fourth is drawn (27)
HMGB2: the widest spread of the ensemble is horizontal. CD81: the helix bundle is vertical and the flexible loop (residues 39-56, the residues with a Cα RMSF above 1 Å) points to the right.
"""
import sys, glob, os
import numpy as np
from common import PART1, PART2

PAN = PART2 / 'figures' / 'ensemble_panels'
PANELS = [('A_HMGB2', PART1 / 'AFflecto_HMGB2' / 'P26583_AFflecto_results' / 'P26583PDBs', 'spread', 1, None, 1.27),
          ('B_CD81', PART1 / 'AFflecto' / 'P60033_AFflecto_results' / 'P60033PDBs', 'bundle', 4, (39, 56), 1.6)]


def prepare():
    PAN.mkdir(parents=True, exist_ok=True)
    tcl = ['color Display Background white', 'display projection Orthographic', 'display depthcue off', 'axes location Off']
    for name, src, mode, step, flex, zoom in PANELS:
        files = sorted(glob.glob(str(src / '*.pdb')))[::step]
        out = PAN / name
        out.mkdir(exist_ok=True)
        for f in out.glob('*.pdb'):
            f.unlink()
        models = []
        for f in files:
            lines = [l for l in open(f) if l.startswith('ATOM')]
            xyz = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in lines])
            ca = np.array([l[12:16].strip() == 'CA' for l in lines]); res = np.array([int(l[22:26]) for l in lines])
            models.append((lines, xyz, ca, res))
        if mode == 'spread':
            allca = np.vstack([m[1][m[2]] for m in models]); cen = allca.mean(axis=0)
            w, v = np.linalg.eigh(np.cov((allca - cen).T)); v = v[:, ::-1]
            R = np.vstack([v[:, 0], v[:, 1], np.cross(v[:, 0], v[:, 1])])
        else:
            l0, x0, c0, r0 = models[0]
            p = x0[c0 & ~((r0 >= flex[0]) & (r0 <= flex[1]))]; cen = p.mean(axis=0)
            w, v = np.linalg.eigh(np.cov((p - cen).T)); ax = v[:, -1]
            fl = np.vstack([m[1][m[2] & (m[3] >= flex[0]) & (m[3] <= flex[1])] for m in models]).mean(axis=0) - cen
            if fl @ ax < 0:
                ax = -ax
            side = fl - (fl @ ax) * ax; side /= np.linalg.norm(side)
            R = np.vstack([side, ax, np.cross(side, ax)])
        assert abs(np.linalg.det(R) - 1) < 1e-6
        for i, (lines, xyz, ca, res) in enumerate(models):
            new = (xyz - cen) @ R.T
            with open(out / f'm{i:03d}.pdb', 'w') as fh:
                for l, (x, y, z) in zip(lines, new):
                    fh.write(f'{l[:30]}{x:8.3f}{y:8.3f}{z:8.3f}{l[54:]}')
                fh.write('END\n')
        print(f'{name}: {len(models)} of {len(glob.glob(str(src / "*.pdb")))} conformers written to {out}')
        tcl += [f'foreach f [lsort [glob {out}/m*.pdb]] {{', '  set id [mol new $f type pdb waitfor all]', '  mol delrep 0 $id',
                '  mol representation NewCartoon 0.3 20 4.1 0', '  mol color Structure', '  mol selection all', '  mol material Opaque', '  mol addrep $id', '}',
                'display resetview', f'scale by {zoom}', f'render Tachyon {PAN}/{name}.dat', 'mol delete all']
    (PAN / 'render.tcl').write_text('\n'.join(tcl + ['quit']) + '\n')
    print(f'\nnext:\n  vmd -dispdev text -e {PAN}/render.tcl')
    for name, *_ in PANELS:
        print(f'  tachyon {PAN}/{name}.dat -format TARGA -res 3400 3400 -aasamples 8 -o {PAN}/{name}.tga')


def compose(H=2300, gap=160, lab=150, pad=40):
    from PIL import Image, ImageChops, ImageDraw, ImageFont
    ims = []
    for name, *_ in PANELS:
        src = PAN / f'{name}.tga' if (PAN / f'{name}.tga').exists() else PAN / f'{name}.png'   # Tachyon writes .tga; the archive holds lossless .png copies
        im = Image.open(src).convert('RGB')
        bb = ImageChops.difference(im, Image.new('RGB', im.size, 'white')).getbbox()
        assert bb[0] > 0 and bb[1] > 0 and bb[2] < im.size[0] and bb[3] < im.size[1], f'{name}: the drawing touches the edge of the image'
        c = im.crop(bb); box = Image.new('RGB', (c.width + 2 * pad, c.height + 2 * pad), 'white'); box.paste(c, (pad, pad))
        ims.append(box.resize((round(box.width * H / box.height), H), Image.LANCZOS))
    fig = Image.new('RGB', (sum(i.width for i in ims) + 2 * lab + gap, H), 'white')
    d = ImageDraw.Draw(fig)
    font = next((ImageFont.truetype(f, 120) for f in ('/System/Library/Fonts/Supplemental/Arial Bold.ttf', 'arialbd.ttf', 'DejaVuSans-Bold.ttf') if os.path.exists(f) or '/' not in f), None)
    x = 0
    for letter, im in zip('AB', ims):
        d.text((x + 30, 30), letter, fill='black', font=font)
        fig.paste(im, (x + lab, 0)); x += lab + im.width + gap
    out = PART2 / 'figures' / 'afflecto_HMGB2_CD81.png'
    fig.save(out, dpi=(600, 600)); print('wrote', out, fig.size, f'({fig.size[0] / 600 * 25.4:.0f} x {fig.size[1] / 600 * 25.4:.0f} mm at 600 dpi)')


if __name__ == '__main__':
    {'prepare': prepare, 'compose': compose}[sys.argv[1]]()
