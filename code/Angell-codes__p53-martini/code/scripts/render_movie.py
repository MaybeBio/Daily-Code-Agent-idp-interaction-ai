#!/usr/bin/env python3
"""render_movie.py - make a PyMOL-style animated GIF of a p53 Martini trajectory.

PyMOL draws every frame (tube through the backbone, beads, labels, black background),
then the frames are joined into a GIF with a title, the time and a colour legend.

Usage:
  python render_movie.py p53_protein.gro p53_movie.xtc WT_run1.gif "WT run 1"
Options:
  --step 5      use every 5th saved frame (5 = one picture every 0.5 ns)
  --size 640    picture size in pixels
  --zoom 80     space (in Angstrom) shown around the DNA-binding domain; bigger = zoomed out
  --fps 12      playback speed
Needs: pymol-open-source (conda install -c conda-forge pymol-open-source) and Pillow.
"""
import argparse
import os
import shutil
import tempfile

from PIL import Image, ImageDraw, ImageFont
from pymol2 import PyMOL

p = argparse.ArgumentParser()
p.add_argument("gro"); p.add_argument("xtc"); p.add_argument("out"); p.add_argument("title")
p.add_argument("--step", type=int, default=5)
p.add_argument("--size", type=int, default=640)
p.add_argument("--zoom", type=float, default=80)
p.add_argument("--fps", type=int, default=12)
p.add_argument("--ps-per-frame", type=float, default=100.0, help="time between saved frames in the xtc")
a = p.parse_args()

print("render_movie.py version 4 (no smoothing, with gap check)")
pm = PyMOL(); pm.start(); cmd = pm.cmd

# ---- load: the .gro gives the bead names, the .xtc gives the frames ----
cmd.load(a.gro, "p53")
cmd.load_traj(a.xtc, "p53", state=1, interval=a.step)   # replaces state 1 with the trajectory
n_states = cmd.count_states("p53")

# ---- style (same as in PyMOL by hand) ----
cmd.hide("everything")
cmd.remove("name CA")                           # delete the water-bias virtual sites (also called CA);
                                                # they are not bonded, so -pbc mol can leave them a box away
cmd.alter("all", "vdw=2.4")
cmd.alter("name BB", 'name="CA"')                # PyMOL draws tubes through atoms called CA
cmd.set("ribbon_trace_atoms", 1)
cmd.set("ribbon_width", 6)
cmd.show("ribbon", "name CA")
cmd.show("spheres", "name CA")
cmd.set("sphere_scale", 0.45)
cmd.color("orange", "name CA")
cmd.color("marine", "name CA and resi 94-292")
cmd.color("green", "name CA and resi 325-356")
cmd.color("red", "name CA and resi 120")
cmd.set("sphere_scale", 1.4, "name CA and resi 120")
# No PyMOL "smooth": with a long protein in a periodic box it can shift beads by a whole box length.
cmd.bg_color("black")
cmd.set("orthoscopic", 1)                      # no perspective: tail pieces near the camera are not blown up into streaks
cmd.set("ray_opaque_background", 1)
cmd.set("ray_shadows", 0)
cmd.set("antialias", 1)

# ---- labels that move with the protein ----
cmd.set("label_size", 16)
cmd.set("label_color", "white")
cmd.set("float_labels", 1)
cmd.set("label_position", (0, 3, 15))
for resi, text in [(1, "N-term"), (393, "C-term"), (190, "DNA-binding domain"),
                   (330, "Tetramerization"), (120, "K120")]:
    cmd.label(f"name CA and resi {resi}", f'"{text}"')

# ---- self-check: neighbouring backbone beads must be close in every frame ----
import numpy as np
worst = 0.0
for st in range(1, n_states + 1):
    xyz = cmd.get_coords("name CA", state=st)
    worst = max(worst, float(np.linalg.norm(np.diff(xyz, axis=0), axis=1).max()))
print(f"check: {n_states} frames, {cmd.count_atoms('name CA')} backbone beads, largest gap between neighbours = {worst:.1f} A (should be under 5)")
if worst > 10:
    print("WARNING: some neighbouring beads are far apart; the movie will show long lines.")

# ---- camera: centred on the DNA-binding domain, same scale for every run ----
cmd.orient("name CA and resi 94-292", state=1)
cmd.zoom("name CA and resi 94-292", a.zoom, state=1)
cmd.clip("slab", 400)

# ---- draw every frame with PyMOL, then add title/time/legend and join into a GIF ----
tmp = tempfile.mkdtemp()
try:
    font_paths = ["/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
                  "/usr/share/fonts/dejavu/DejaVuSans-Bold.ttf"]
    fp = next((f for f in font_paths if os.path.exists(f)), None)
    big = ImageFont.truetype(fp, 22) if fp else ImageFont.load_default()
    small = ImageFont.truetype(fp, 15) if fp else ImageFont.load_default()
    legend = [("DNA-binding domain", (60, 90, 230)), ("Tetramerization", (40, 200, 40)),
              ("Disordered regions", (255, 150, 0)), ("K120", (230, 30, 30))]
    frames = []
    for s in range(1, n_states + 1):
        cmd.frame(s)
        f = os.path.join(tmp, f"f{s:04d}.png")
        cmd.png(f, width=a.size, height=a.size, ray=1, quiet=1)
        im = Image.open(f).convert("RGB")
        d = ImageDraw.Draw(im)
        t_ns = (s - 1) * a.step * a.ps_per_frame / 1000.0
        d.text((14, 10), a.title, fill="white", font=big)
        d.text((a.size - 120, 10), f"{t_ns:5.1f} ns", fill="white", font=big)
        y = a.size - 48
        x = 14
        for name, rgb in legend:
            w = 17 + int(d.textlength(name, font=small)) + 18
            if x + w > a.size:          # wrap the legend onto a second line
                x, y = 14, y + 22
            d.rectangle([x, y + 3, x + 12, y + 15], fill=rgb)
            d.text((x + 17, y), name, fill="white", font=small)
            x += w
        frames.append(im.quantize(colors=128))
        if s % 25 == 0 or s == n_states:
            print(f"  drawn {s}/{n_states} frames")
    frames[0].save(a.out, save_all=True, append_images=frames[1:],
                   duration=int(1000 / a.fps), loop=0, optimize=True)
    print(f"Saved {a.out} ({n_states} frames, {os.path.getsize(a.out) / 1e6:.1f} MB)")
finally:
    shutil.rmtree(tmp)
    pm.stop()
