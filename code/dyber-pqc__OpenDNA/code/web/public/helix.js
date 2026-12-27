/* An interactive double helix of a real protein.
 *
 * The sequence is human ubiquitin, 76 residues -- the one `opendna selftest`
 * runs, so it is the project's own test subject rather than a decorative
 * string. Residue i sits on strand A at angle i*TWIST and on strand B half a
 * turn away, and the whole thing is projected with a single perspective
 * divide and drawn back to front so the near strand occludes the far one.
 *
 * Every colour mode is a published per-residue constant -- Kyte-Doolittle
 * hydropathy, formal charge at pH 7, side-chain class. Nothing here is a
 * model output, and the caption in the page says so. A site for a project
 * whose whole argument is "the number carries its origin" does not get to
 * put a made-up prediction in its hero.
 */
(() => {
  'use strict';

  const SEQ = 'MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG';

  // name, Kyte-Doolittle (1982), formal charge at pH 7, class.
  // The hydropathy column is the same table as
  // crates/opendna-analysis/src/properties.rs.
  const AA = {
    A: ['Ala', 1.8, 0, 'hydrophobic'], R: ['Arg', -4.5, 1, 'basic'],
    N: ['Asn', -3.5, 0, 'polar'],      D: ['Asp', -3.5, -1, 'acidic'],
    C: ['Cys', 2.5, 0, 'special'],     Q: ['Gln', -3.5, 0, 'polar'],
    E: ['Glu', -3.5, -1, 'acidic'],    G: ['Gly', -0.4, 0, 'special'],
    H: ['His', -3.2, 0, 'basic'],      I: ['Ile', 4.5, 0, 'hydrophobic'],
    L: ['Leu', 3.8, 0, 'hydrophobic'], K: ['Lys', -3.9, 1, 'basic'],
    M: ['Met', 1.9, 0, 'hydrophobic'], F: ['Phe', 2.8, 0, 'hydrophobic'],
    P: ['Pro', -1.6, 0, 'special'],    S: ['Ser', -0.8, 0, 'polar'],
    T: ['Thr', -0.7, 0, 'polar'],      W: ['Trp', -0.9, 0, 'hydrophobic'],
    Y: ['Tyr', -1.3, 0, 'polar'],      V: ['Val', 4.2, 0, 'hydrophobic'],
  };

  const CLASS_COLOUR = {
    hydrophobic: [224, 138, 46], polar: [78, 160, 150],
    basic: [74, 128, 199], acidic: [198, 85, 72], special: [140, 128, 160],
  };

  const canvas = document.getElementById('helix');
  if (!canvas || !canvas.getContext) return;
  const ctx = canvas.getContext('2d');
  const readout = document.getElementById('readout');
  // Buttons only. The #legend wrapper also carries data-mode, and when it was
  // caught by this selector the click bubbling to it ran a second handler
  // that unpressed every button again.
  const modes = document.querySelectorAll('#legend button[data-mode]');

  // Three turns over 76 residues. Seven, which is what a B-DNA twist gives
  // at this length, packs the rungs so tightly that the thing reads as noise
  // rather than as a helix -- this is a diagram, not a crystal structure.
  const TURNS = 3;
  const TWIST = (TURNS * 2 * Math.PI) / (SEQ.length - 1);
  const RISE = 5.6;       // vertical units per residue
  const RADIUS = 72;      // helix radius
  const FOCAL = 520;      // perspective focal length

  let mode = 'hydropathy';
  let rot = 0;
  let spin = 0.0032;
  let dragging = false, lastX = 0, velocity = 0;
  let hover = -1, pinned = -1;
  let pointer = null;
  let w = 0, h = 0, dpr = 1;
  const reduce = window.matchMedia('(prefers-reduced-motion: reduce)').matches;

  function resize() {
    const r = canvas.getBoundingClientRect();
    dpr = Math.min(window.devicePixelRatio || 1, 2);
    w = r.width; h = r.height;
    canvas.width = Math.round(w * dpr);
    canvas.height = Math.round(h * dpr);
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  }

  function lerp(a, b, t) { return a + (b - a) * t; }

  function mix(c1, c2, t) {
    return [Math.round(lerp(c1[0], c2[0], t)),
            Math.round(lerp(c1[1], c2[1], t)),
            Math.round(lerp(c1[2], c2[2], t))];
  }

  /** Colour for residue `ch` under the current mode. */
  function colourOf(ch) {
    const d = AA[ch];
    if (!d) return [140, 140, 140];
    if (mode === 'hydropathy') {
      // -4.5 .. +4.5, diverging: water-loving teal to oil-loving amber.
      const t = (d[1] + 4.5) / 9;
      return t < 0.5
        ? mix([54, 128, 168], [176, 176, 176], t * 2)
        : mix([176, 176, 176], [224, 138, 46], (t - 0.5) * 2);
    }
    if (mode === 'charge') {
      if (d[2] > 0) return [74, 128, 199];
      if (d[2] < 0) return [198, 85, 72];
      return [158, 158, 158];
    }
    return CLASS_COLOUR[d[3]];
  }

  /** Project every residue of both strands for the current rotation. */
  function project() {
    const pts = [];
    const span = (SEQ.length - 1) * RISE;
    for (let i = 0; i < SEQ.length; i++) {
      const y = i * RISE - span / 2;
      for (let s = 0; s < 2; s++) {
        const a = i * TWIST + rot + s * Math.PI;
        const z = Math.sin(a) * RADIUS;
        const scale = FOCAL / (FOCAL + z);
        pts.push({
          i, strand: s, z,
          x: w / 2 + Math.cos(a) * RADIUS * scale,
          y: h / 2 + y * scale,
          scale,
          ch: SEQ[i],
        });
      }
    }
    return pts;
  }

  function draw() {
    ctx.clearRect(0, 0, w, h);
    const pts = project();
    const byRes = new Map();
    for (const p of pts) {
      if (!byRes.has(p.i)) byRes.set(p.i, []);
      byRes.get(p.i).push(p);
    }

    // One flat list of primitives, sorted once by depth, so the near strand
    // occludes the far one instead of whichever happened to be drawn last.
    const items = [];

    for (const [i, pair] of byRes) {
      if (pair.length < 2) continue;
      const [a, b] = pair;
      items.push({ kind: 'rung', z: (a.z + b.z) / 2, a, b, i, ch: a.ch });
    }

    // Backbone: consecutive residues on the same strand. Without it there is
    // no helix, only a cloud of dots.
    for (let s = 0; s < 2; s++) {
      for (let i = 0; i < SEQ.length - 1; i++) {
        const a = byRes.get(i)[s];
        const b = byRes.get(i + 1)[s];
        items.push({ kind: 'bone', z: (a.z + b.z) / 2, a, b, i, ch: a.ch });
      }
    }

    for (const p of pts) items.push({ kind: 'node', z: p.z, p, i: p.i, ch: p.ch });

    items.sort((m, n) => n.z - m.z);

    const inkRaw = getComputedStyle(document.body).getPropertyValue('--ink').trim();
    for (const it of items) {
      const active = it.i === hover || it.i === pinned;
      const c = colourOf(it.ch);
      const rgb = `rgb(${c[0]},${c[1]},${c[2]})`;

      if (it.kind === 'bone') {
        const depth = (it.a.scale + it.b.scale) / 2;
        ctx.globalAlpha = active ? 1 : 0.30 + (depth - 0.86) * 2.2;
        ctx.strokeStyle = rgb;
        ctx.lineWidth = (active ? 3.4 : 2.5) * depth;
        ctx.lineCap = 'round';
        ctx.beginPath();
        ctx.moveTo(it.a.x, it.a.y);
        ctx.lineTo(it.b.x, it.b.y);
        ctx.stroke();
      } else if (it.kind === 'rung') {
        const depth = (it.a.scale + it.b.scale) / 2;
        ctx.globalAlpha = active ? 0.9 : 0.10 + (depth - 0.86) * 0.9;
        ctx.strokeStyle = rgb;
        ctx.lineWidth = (active ? 2.2 : 1.0) * depth;
        ctx.lineCap = 'butt';
        ctx.beginPath();
        ctx.moveTo(it.a.x, it.a.y);
        ctx.lineTo(it.b.x, it.b.y);
        ctx.stroke();
      } else {
        const p = it.p;
        const r = (active ? 5.6 : 3.1) * p.scale;
        ctx.globalAlpha = active ? 1 : 0.42 + (p.scale - 0.86) * 2.2;
        ctx.fillStyle = rgb;
        ctx.beginPath();
        ctx.arc(p.x, p.y, r, 0, Math.PI * 2);
        ctx.fill();
        if (active) {
          ctx.globalAlpha = 1;
          ctx.strokeStyle = inkRaw || '#000';
          ctx.lineWidth = 1.4;
          ctx.stroke();
        }
      }
    }
    ctx.globalAlpha = 1;

    if (pointer && !dragging) {
      let best = -1, bestD = 20 * 20;
      for (const p of pts) {
        const dx = p.x - pointer.x, dy = p.y - pointer.y;
        const d = dx * dx + dy * dy;
        if (d < bestD) { bestD = d; best = p.i; }
      }
      if (best !== hover) { hover = best; describe(); }
      canvas.style.cursor = best >= 0 ? 'pointer' : 'grab';
    }
  }

  function describe() {
    if (!readout) return;
    const i = pinned >= 0 ? pinned : hover;
    if (i < 0) {
      readout.innerHTML =
        '<span class="ro-hint">Drag to turn it. Hover a residue to read it; click to keep it.</span>';
      return;
    }
    const ch = SEQ[i], d = AA[ch];
    const c = colourOf(ch);
    readout.innerHTML =
      `<span class="ro-dot" style="background:rgb(${c[0]},${c[1]},${c[2]})"></span>` +
      `<span class="ro-pos">${i + 1}</span>` +
      `<span class="ro-aa">${d[0]} <b>${ch}</b></span>` +
      `<span class="ro-val">KD ${d[1] > 0 ? '+' : ''}${d[1].toFixed(1)}</span>` +
      `<span class="ro-val">charge ${d[2] > 0 ? '+' : ''}${d[2]}</span>` +
      `<span class="ro-val">${d[3]}</span>`;
  }

  function tick() {
    if (!dragging) {
      if (Math.abs(velocity) > 0.0001) {
        rot += velocity;
        velocity *= 0.95;
      } else if (!reduce) {
        rot += spin;
      }
    }
    draw();
    requestAnimationFrame(tick);
  }

  // --- interaction ---
  canvas.addEventListener('pointerdown', (e) => {
    dragging = true; lastX = e.clientX; velocity = 0;
    canvas.setPointerCapture(e.pointerId);
    canvas.style.cursor = 'grabbing';
  });
  canvas.addEventListener('pointermove', (e) => {
    const r = canvas.getBoundingClientRect();
    pointer = { x: e.clientX - r.left, y: e.clientY - r.top };
    if (dragging) {
      const dx = e.clientX - lastX;
      lastX = e.clientX;
      rot += dx * 0.012;
      velocity = dx * 0.012;
    }
  });
  function endDrag(e) {
    if (!dragging) return;
    dragging = false;
    canvas.style.cursor = 'grab';
    if (e && canvas.hasPointerCapture && canvas.hasPointerCapture(e.pointerId)) {
      canvas.releasePointerCapture(e.pointerId);
    }
  }
  canvas.addEventListener('pointerup', endDrag);
  canvas.addEventListener('pointercancel', endDrag);
  canvas.addEventListener('pointerleave', () => {
    pointer = null;
    if (hover !== -1) { hover = -1; describe(); }
  });
  canvas.addEventListener('click', () => {
    pinned = (hover >= 0 && hover === pinned) ? -1 : hover;
    describe();
  });

  for (const b of modes) {
    b.addEventListener('click', () => {
      mode = b.dataset.mode;
      for (const o of modes) o.setAttribute('aria-pressed', String(o === b));
      const legend = document.getElementById('legend');
      if (legend) legend.dataset.mode = mode;
      describe();
    });
  }

  // Keyboard: the helix is a control, so it answers arrow keys too.
  canvas.setAttribute('tabindex', '0');
  canvas.addEventListener('keydown', (e) => {
    if (e.key === 'ArrowLeft') { rot -= 0.12; e.preventDefault(); }
    if (e.key === 'ArrowRight') { rot += 0.12; e.preventDefault(); }
    if (e.key === 'ArrowDown' || e.key === 'ArrowUp') {
      const step = e.key === 'ArrowDown' ? 1 : -1;
      pinned = Math.max(0, Math.min(SEQ.length - 1, (pinned < 0 ? 0 : pinned) + step));
      describe(); e.preventDefault();
    }
  });

  window.addEventListener('resize', resize);
  resize();
  describe();
  tick();
})();
