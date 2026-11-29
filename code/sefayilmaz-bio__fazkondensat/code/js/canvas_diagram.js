// js/canvas_diagram.js — Synchronized 2-Panel HiDPI Analytical Canvas
// Left Panel: Exact Das–Pappu Phase Diagram (f- vs f+ triangle with R1–R5 regions + WT→Mutant vector)
// Right Panel: Sliding-Window (w=9) Charge (NCPR) & Aromatic Sticker Density Profile (clickable!)

export class AnalyticalDiagram {
  constructor(canvas, i18n, callbacks = {}) {
    this.canvas = canvas;
    this.ctx = canvas.getContext("2d");
    this.i18n = i18n;
    this.onSelectResidue = callbacks.onSelectResidue || (() => {});

    this.width = 960;
    this.height = 360;
    this.dpr = Math.min(window.devicePixelRatio || 1, 2);

    this.current = null;
    this.baseline = null;
    this.selectedIndex = -1;
    this.hoverInfo = null; // { panel: 'dp'|'prof', x, y, text, resIdx }

    this.layout = null;
    this._bindEvents();
    this.resize();
  }

  _bindEvents() {
    this._onResize = () => {
      this.resize();
      this.render();
    };
    window.addEventListener("resize", this._onResize);

    const getPos = (e) => {
      const rect = this.canvas.getBoundingClientRect();
      return { x: e.clientX - rect.left, y: e.clientY - rect.top };
    };

    this.canvas.addEventListener("pointermove", (e) => {
      const p = getPos(e);
      this._handleHover(p.x, p.y);
    });

    this.canvas.addEventListener("pointerleave", () => {
      this.hoverInfo = null;
      this.canvas.style.cursor = "default";
      this.render();
    });

    this.canvas.addEventListener("click", (e) => {
      const p = getPos(e);
      const resIdx = this._hitTestProfile(p.x, p.y);
      if (resIdx >= 0) {
        this.selectedIndex = resIdx;
        this.onSelectResidue(resIdx);
        this.render();
      }
    });
  }

  resize() {
    const rect = this.canvas.parentElement?.getBoundingClientRect();
    const w = Math.max(320, Math.floor(rect ? rect.width : 920));
    const stacked = w < 720;
    const h = stacked ? 620 : 340;
    this.width = w;
    this.height = h;
    this.stacked = stacked;
    this.dpr = Math.min(window.devicePixelRatio || 1, 2);
    this.canvas.width = Math.floor(w * this.dpr);
    this.canvas.height = Math.floor(h * this.dpr);
    this.canvas.style.width = `${w}px`;
    this.canvas.style.height = `${h}px`;
    this._computeLayout();
  }

  _computeLayout() {
    const w = this.width;
    const h = this.height;
    if (this.stacked) {
      const dpSide = Math.min(w - 92, 230);
      const dpLeft = Math.floor((w - dpSide) / 2) + 12;
      this.layout = {
        dp: { x: dpLeft, y: 36, size: dpSide },
        prof: { x: 54, y: 342, w: w - 76, h: 218 },
      };
    } else {
      const dpSide = Math.min(238, Math.floor(w * 0.28));
      const dpX = 56;
      const dpY = Math.floor((h - dpSide) / 2) - 4;
      const profX = dpX + dpSide + 72;
      const profW = Math.max(220, w - profX - 24);
      this.layout = {
        dp: { x: dpX, y: dpY, size: dpSide },
        prof: { x: profX, y: 42, w: profW, h: h - 94 },
      };
    }
  }

  setData(currentAnalysis, baselineAnalysis, selectedIndex = -1) {
    this.current = currentAnalysis;
    this.baseline = baselineAnalysis;
    this.selectedIndex = selectedIndex;
    this.render();
  }

  setSelectedResidue(idx) {
    this.selectedIndex = idx;
    this.render();
  }

  _dpToCanvas(fm, fp) {
    const { x, y, size } = this.layout.dp;
    return {
      cx: x + fm * size,
      cy: y + (1 - fp) * size,
    };
  }

  _hitTestProfile(mx, my) {
    if (!this.current || !this.layout) return -1;
    const { x, y, w, h } = this.layout.prof;
    if (mx < x || mx > x + w || my < y - 16 || my > y + h + 10) return -1;
    const n = this.current.profile.length;
    if (n <= 1) return 0;
    const ratio = Math.max(0, Math.min(1, (mx - x) / w));
    return Math.round(ratio * (n - 1));
  }

  _handleHover(mx, my) {
    if (!this.current || !this.layout) return;
    // Check Profile hit first
    const resIdx = this._hitTestProfile(mx, my);
    if (resIdx >= 0) {
      const pt = this.current.profile[resIdx];
      this.canvas.style.cursor = "pointer";
      this.hoverInfo = {
        panel: "prof",
        x: mx,
        y: my,
        resIdx,
        text: this.i18n.t("profTooltip", pt.pos, pt.aa, pt.ncpr, pt.aroDensity),
      };
      this.render();
      return;
    }

    // Check Das–Pappu triangle hit
    const { x, y, size } = this.layout.dp;
    if (mx >= x && mx <= x + size && my >= y && my <= y + size) {
      const fm = (mx - x) / size;
      const fp = 1 - (my - y) / size;
      if (fm >= 0 && fp >= 0 && fm + fp <= 1.01) {
        let reg = "R3";
        if (fm + fp < 0.25) reg = "R1";
        else if (fm + fp <= 0.35) reg = "R2";
        else if (fm - fp > 0.35) reg = "R4";
        else if (fp - fm > 0.35) reg = "R5";
        this.canvas.style.cursor = "crosshair";
        this.hoverInfo = {
          panel: "dp",
          x: mx,
          y: my,
          text: `${this.i18n.t(`region_${reg}_short`)} (f₋=${fm.toFixed(2)}, f₊=${fp.toFixed(2)})`,
        };
        this.render();
        return;
      }
    }

    if (this.hoverInfo) {
      this.hoverInfo = null;
      this.canvas.style.cursor = "default";
      this.render();
    }
  }

  render() {
    if (!this.current || !this.layout) return;
    const ctx = this.ctx;
    const w = this.width;
    const h = this.height;

    ctx.save();
    ctx.scale(this.dpr, this.dpr);

    // Clean crisp paper surface
    ctx.fillStyle = "#FFFFFF";
    ctx.fillRect(0, 0, w, h);

    // Subtle vertical/horizontal divider between the 2 panels
    ctx.strokeStyle = "#ECE8F6";
    ctx.lineWidth = 1;
    if (this.stacked) {
      ctx.beginPath();
      ctx.moveTo(16, 304);
      ctx.lineTo(w - 16, 304);
      ctx.stroke();
    } else {
      const divX = this.layout.dp.x + this.layout.dp.size + 32;
      ctx.beginPath();
      ctx.moveTo(divX, 16);
      ctx.lineTo(divX, h - 16);
      ctx.stroke();
    }

    this._renderDasPappu(ctx);
    this._renderProfile(ctx);
    this._renderTooltip(ctx);

    ctx.restore();
  }

  _renderDasPappu(ctx) {
    const { x, y, size } = this.layout.dp;
    const pt = (fm, fp) => this._dpToCanvas(fm, fp);

    // Helper to fill polygon in (f-, f+) coordinates
    const fillPoly = (coords, fillStyle) => {
      ctx.fillStyle = fillStyle;
      ctx.beginPath();
      coords.forEach(([fm, fp], idx) => {
        const p = pt(fm, fp);
        if (idx === 0) ctx.moveTo(p.cx, p.cy);
        else ctx.lineTo(p.cx, p.cy);
      });
      ctx.closePath();
      ctx.fill();
    };

    // Exact 5 Das–Pappu Phase Regions inside triangle f- + f+ <= 1
    // R1: f- + f+ < 0.25
    fillPoly(
      [
        [0, 0],
        [0.25, 0],
        [0, 0.25],
      ],
      "rgba(14, 165, 233, 0.13)"
    );
    // R2: 0.25 <= f- + f+ <= 0.35 (Janus boundary)
    fillPoly(
      [
        [0.25, 0],
        [0.35, 0],
        [0, 0.35],
        [0, 0.25],
      ],
      "rgba(245, 158, 11, 0.15)"
    );
    // R3: Strong Polyampholytes (FCR > 0.35 and |f+ - f-| <= 0.35)
    fillPoly(
      [
        [0.35, 0],
        [0.675, 0.325],
        [0.325, 0.675],
        [0, 0.35],
      ],
      "rgba(124, 58, 237, 0.14)"
    );
    // R4: Negative Strong Polyelectrolytes (f- - f+ > 0.35)
    fillPoly(
      [
        [0.35, 0],
        [1, 0],
        [0.675, 0.325],
      ],
      "rgba(225, 29, 72, 0.12)"
    );
    // R5: Positive Strong Polyelectrolytes (f+ - f- > 0.35)
    fillPoly(
      [
        [0, 0.35],
        [0.325, 0.675],
        [0, 1],
      ],
      "rgba(37, 99, 235, 0.12)"
    );

    // Subtle interior tick grid clipped to triangle
    ctx.save();
    ctx.beginPath();
    const o0 = pt(0, 0);
    const oX = pt(1, 0);
    const oY = pt(0, 1);
    ctx.moveTo(o0.cx, o0.cy);
    ctx.lineTo(oX.cx, oX.cy);
    ctx.lineTo(oY.cx, oY.cy);
    ctx.closePath();
    ctx.clip();

    ctx.strokeStyle = "rgba(88, 82, 109, 0.10)";
    ctx.lineWidth = 1;
    for (let v = 0.2; v < 1; v += 0.2) {
      const gx = pt(v, 0);
      const gxTop = pt(v, 1);
      ctx.beginPath();
      ctx.moveTo(gx.cx, gx.cy);
      ctx.lineTo(gxTop.cx, gxTop.cy);
      ctx.stroke();

      const gy = pt(0, v);
      const gyRight = pt(1, v);
      ctx.beginPath();
      ctx.moveTo(gy.cx, gy.cy);
      ctx.lineTo(gyRight.cx, gyRight.cy);
      ctx.stroke();
    }
    ctx.restore();

    // Exact Region Boundary Lines
    const drawSeg = (a, b, dashed = true) => {
      const p1 = pt(a[0], a[1]);
      const p2 = pt(b[0], b[1]);
      ctx.save();
      ctx.strokeStyle = "rgba(76, 29, 149, 0.42)";
      ctx.lineWidth = 1.1;
      if (dashed) ctx.setLineDash([4, 3]);
      ctx.beginPath();
      ctx.moveTo(p1.cx, p1.cy);
      ctx.lineTo(p2.cx, p2.cy);
      ctx.stroke();
      ctx.restore();
    };
    drawSeg([0.25, 0], [0, 0.25], true);
    drawSeg([0.35, 0], [0, 0.35], true);
    drawSeg([0.35, 0], [0.675, 0.325], true);
    drawSeg([0, 0.35], [0.325, 0.675], true);

    // Main outer triangle axes
    ctx.strokeStyle = "#3B3452";
    ctx.lineWidth = 1.5;
    ctx.beginPath();
    ctx.moveTo(o0.cx, o0.cy);
    ctx.lineTo(oX.cx, oX.cy);
    ctx.lineTo(oY.cx, oY.cy);
    ctx.closePath();
    ctx.stroke();

    // Region labels inside triangle
    ctx.font = '700 11px "Space Grotesk", sans-serif';
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    const labels = [
      ["R1", 0.085, 0.085, "#0369A1"],
      ["R2", 0.15, 0.15, "#B45309"],
      ["R3", 0.34, 0.34, "#5B21B6"],
      ["R4 (−)", 0.67, 0.11, "#BE123C"],
      ["R5 (+)", 0.12, 0.67, "#1D4ED8"],
    ];
    for (const [txt, fm, fp, col] of labels) {
      const p = pt(fm, fp);
      ctx.fillStyle = col;
      ctx.fillText(txt, p.cx, p.cy);
    }

    // Axis ticks & labels
    ctx.fillStyle = "#58526D";
    ctx.font = '500 10px "JetBrains Mono", monospace';
    ctx.textBaseline = "top";
    ctx.textAlign = "center";
    for (const v of [0, 0.25, 0.5, 0.75, 1]) {
      const p = pt(v, 0);
      ctx.fillText(v.toFixed(2).replace(/\.00$/, ""), p.cx, p.cy + 6);
    }
    ctx.textAlign = "right";
    ctx.textBaseline = "middle";
    for (const v of [0.25, 0.5, 0.75, 1]) {
      const p = pt(0, v);
      ctx.fillText(v.toFixed(2).replace(/\.00$/, ""), p.cx - 6, p.cy);
    }

    // Axis titles
    ctx.fillStyle = "#2E2842";
    ctx.font = '600 11px "IBM Plex Sans", sans-serif';
    ctx.textAlign = "center";
    ctx.textBaseline = "top";
    ctx.fillText(this.i18n.t("dpAxisX"), x + size / 2, y + size + 24);

    ctx.save();
    ctx.translate(x - 38, y + size / 2);
    ctx.rotate(-Math.PI / 2);
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    ctx.fillText(this.i18n.t("dpAxisY"), 0, 0);
    ctx.restore();

    // Baseline ghost dot & trajectory arrow if mutated
    const curP = pt(this.current.fMinus, this.current.fPlus);
    if (this.baseline) {
      const baseP = pt(this.baseline.fMinus, this.baseline.fPlus);
      const moved = Math.hypot(curP.cx - baseP.cx, curP.cy - baseP.cy) > 3;
      if (moved) {
        ctx.save();
        ctx.strokeStyle = "rgba(91, 33, 182, 0.55)";
        ctx.lineWidth = 1.5;
        ctx.setLineDash([3, 3]);
        ctx.beginPath();
        ctx.moveTo(baseP.cx, baseP.cy);
        ctx.lineTo(curP.cx, curP.cy);
        ctx.stroke();
        ctx.restore();

        // Ghost WT ring
        ctx.fillStyle = "rgba(255,255,255,0.9)";
        ctx.strokeStyle = "#64748B";
        ctx.lineWidth = 1.6;
        ctx.beginPath();
        ctx.arc(baseP.cx, baseP.cy, 5, 0, Math.PI * 2);
        ctx.fill();
        ctx.stroke();
      }
    }

    // Current sequence glowing marker
    const stateColor =
      this.current.materialState === "soluble"
        ? "#0EA5E9"
        : this.current.materialState === "gel_amyloid"
        ? "#D97706"
        : "#5B21B6";

    ctx.fillStyle =
      this.current.materialState === "soluble"
        ? "rgba(14, 165, 233, 0.24)"
        : this.current.materialState === "gel_amyloid"
        ? "rgba(217, 119, 6, 0.26)"
        : "rgba(91, 33, 182, 0.24)";
    ctx.beginPath();
    ctx.arc(curP.cx, curP.cy, 12, 0, Math.PI * 2);
    ctx.fill();

    ctx.fillStyle = stateColor;
    ctx.strokeStyle = "#FFFFFF";
    ctx.lineWidth = 2;
    ctx.beginPath();
    ctx.arc(curP.cx, curP.cy, 6, 0, Math.PI * 2);
    ctx.fill();
    ctx.stroke();

    // Mini legend top-right of triangle box
    const legX = x + size - 4;
    const legY = y + 8;
    ctx.font = '600 10px "IBM Plex Sans", sans-serif';
    ctx.textAlign = "right";
    ctx.textBaseline = "middle";
    ctx.fillStyle = stateColor;
    ctx.fillText(`● ${this.i18n.t("dpCurrent")}`, legX, legY);
    ctx.fillStyle = "#64748B";
    ctx.fillText(`○ ${this.i18n.t("dpBaseline")}`, legX, legY + 15);
  }

  _renderProfile(ctx) {
    const { x, y, w, h } = this.layout.prof;
    const prof = this.current.profile;
    const n = prof.length;
    if (n === 0) return;

    const xOf = (i) => (n === 1 ? x + w / 2 : x + (i / (n - 1)) * w);
    const midY = y + h * 0.56;
    const ncprAmp = h * 0.4; // NCPR in [-1, 1] -> maps to [midY - ncprAmp, midY + ncprAmp]
    const yNcpr = (val) => midY - Math.max(-1, Math.min(1, val)) * ncprAmp;
    const yAro = (val) => y + h - Math.min(1, val * 1.45) * (h * 0.85);

    // Header title + mini legend above profile chart
    ctx.font = '600 12px "Space Grotesk", sans-serif';
    ctx.fillStyle = "#13111C";
    ctx.textAlign = "left";
    ctx.textBaseline = "bottom";
    ctx.fillText(this.i18n.t("profTitle"), x, y - 16);

    // Mini legend top-right
    ctx.font = '500 10.5px "IBM Plex Sans", sans-serif';
    ctx.textAlign = "right";
    ctx.fillStyle = "#5B21B6";
    ctx.fillText(`━ ${this.i18n.t("profAro")}`, x + w, y - 16);
    ctx.fillStyle = "#0284C7";
    ctx.fillText(`■ ${this.i18n.t("profNcpr")}`, x + w - 122, y - 16);

    // Background chart box
    ctx.fillStyle = "#FAF9FE";
    ctx.fillRect(x, y, w, h);
    ctx.strokeStyle = "#E6E2F2";
    ctx.lineWidth = 1;
    ctx.strokeRect(x, y, w, h);

    // Horizontal grid lines (+0.5, 0, -0.5)
    ctx.strokeStyle = "rgba(88, 82, 109, 0.14)";
    ctx.setLineDash([3, 3]);
    for (const v of [0.5, -0.5]) {
      const gy = yNcpr(v);
      ctx.beginPath();
      ctx.moveTo(x, gy);
      ctx.lineTo(x + w, gy);
      ctx.stroke();
    }
    ctx.setLineDash([]);

    // Zero NCPR baseline
    ctx.strokeStyle = "rgba(59, 52, 82, 0.35)";
    ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.moveTo(x, midY);
    ctx.lineTo(x + w, midY);
    ctx.stroke();

    // Positive NCPR fill (above midY)
    ctx.save();
    ctx.beginPath();
    ctx.rect(x, y, w, midY - y);
    ctx.clip();
    ctx.beginPath();
    ctx.moveTo(xOf(0), midY);
    for (let i = 0; i < n; i++) ctx.lineTo(xOf(i), yNcpr(prof[i].ncpr));
    ctx.lineTo(xOf(n - 1), midY);
    ctx.closePath();
    ctx.fillStyle = "rgba(14, 165, 233, 0.24)";
    ctx.fill();
    ctx.restore();

    // Negative NCPR fill (below midY)
    ctx.save();
    ctx.beginPath();
    ctx.rect(x, midY, w, y + h - midY);
    ctx.clip();
    ctx.beginPath();
    ctx.moveTo(xOf(0), midY);
    for (let i = 0; i < n; i++) ctx.lineTo(xOf(i), yNcpr(prof[i].ncpr));
    ctx.lineTo(xOf(n - 1), midY);
    ctx.closePath();
    ctx.fillStyle = "rgba(225, 29, 72, 0.22)";
    ctx.fill();
    ctx.restore();

    // NCPR crisp stroke
    ctx.strokeStyle = "#0369A1";
    ctx.lineWidth = 1.6;
    ctx.beginPath();
    for (let i = 0; i < n; i++) {
      const px = xOf(i);
      const py = yNcpr(prof[i].ncpr);
      if (i === 0) ctx.moveTo(px, py);
      else ctx.lineTo(px, py);
    }
    ctx.stroke();

    // Aromatic density area & violet line
    ctx.beginPath();
    ctx.moveTo(xOf(0), y + h);
    for (let i = 0; i < n; i++) ctx.lineTo(xOf(i), yAro(prof[i].aroDensity));
    ctx.lineTo(xOf(n - 1), y + h);
    ctx.closePath();
    ctx.fillStyle = "rgba(124, 58, 237, 0.13)";
    ctx.fill();

    ctx.strokeStyle = "#6D28D9";
    ctx.lineWidth = 2.0;
    ctx.beginPath();
    for (let i = 0; i < n; i++) {
      const px = xOf(i);
      const py = yAro(prof[i].aroDensity);
      if (i === 0) ctx.moveTo(px, py);
      else ctx.lineTo(px, py);
    }
    ctx.stroke();

    // Top sticker rug ticks (Y/F/W violet ticks & R blue ticks)
    for (let i = 0; i < n; i++) {
      const px = xOf(i);
      if (prof[i].isAromatic) {
        ctx.fillStyle = "#5B21B6";
        ctx.fillRect(px - 1.5, y + 2, 3, 9);
      } else if (prof[i].isArg) {
        ctx.fillStyle = "#0284C7";
        ctx.fillRect(px - 1, y + 2, 2, 7);
      }
    }

    // Selected residue vertical indicator
    if (this.selectedIndex >= 0 && this.selectedIndex < n) {
      const sx = xOf(this.selectedIndex);
      ctx.save();
      ctx.strokeStyle = "#D97706";
      ctx.lineWidth = 1.8;
      ctx.beginPath();
      ctx.moveTo(sx, y);
      ctx.lineTo(sx, y + h);
      ctx.stroke();
      ctx.fillStyle = "#D97706";
      ctx.beginPath();
      ctx.arc(sx, yNcpr(prof[this.selectedIndex].ncpr), 4, 0, Math.PI * 2);
      ctx.fill();
      ctx.restore();
    }

    // Hover crosshair
    if (this.hoverInfo && this.hoverInfo.panel === "prof") {
      const hx = xOf(this.hoverInfo.resIdx);
      ctx.save();
      ctx.strokeStyle = "rgba(91, 33, 182, 0.45)";
      ctx.setLineDash([2, 2]);
      ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.moveTo(hx, y);
      ctx.lineTo(hx, y + h);
      ctx.stroke();
      ctx.restore();
    }

    // Y-axis ticks (NCPR)
    ctx.fillStyle = "#58526D";
    ctx.font = '500 10px "JetBrains Mono", monospace';
    ctx.textAlign = "right";
    ctx.textBaseline = "middle";
    ctx.fillText("+0.5", x - 6, yNcpr(0.5));
    ctx.fillText("0.0", x - 6, midY);
    ctx.fillText("−0.5", x - 6, yNcpr(-0.5));

    // X-axis residue position ticks
    ctx.textAlign = "center";
    ctx.textBaseline = "top";
    const step = n <= 60 ? 10 : n <= 150 ? 20 : 50;
    ctx.fillText("1", xOf(0), y + h + 6);
    for (let pos = step; pos < n; pos += step) {
      ctx.fillText(String(pos), xOf(pos - 1), y + h + 6);
    }
    ctx.fillText(String(n), xOf(n - 1), y + h + 6);

    // Subtle click hint
    ctx.fillStyle = "#7C7493";
    ctx.font = '500 10.5px "IBM Plex Sans", sans-serif';
    ctx.textAlign = "right";
    ctx.fillText(this.i18n.t("profClickHint"), x + w, y + h + 22);
  }

  _renderTooltip(ctx) {
    if (!this.hoverInfo) return;
    const { x, y, text } = this.hoverInfo;
    ctx.save();
    ctx.font = '500 11px "JetBrains Mono", monospace';
    const padX = 10;
    const boxW = ctx.measureText(text).width + padX * 2;
    const boxH = 26;
    let tx = x + 12;
    let ty = y - boxH - 10;
    if (tx + boxW > this.width - 8) tx = x - boxW - 12;
    if (tx < 8) tx = 8;
    if (ty < 8) ty = y + 14;

    ctx.fillStyle = "rgba(19, 17, 28, 0.94)";
    ctx.beginPath();
    ctx.roundRect(tx, ty, boxW, boxH, 6);
    ctx.fill();

    ctx.fillStyle = "#F8F7FC";
    ctx.textAlign = "left";
    ctx.textBaseline = "middle";
    ctx.fillText(text, tx + padX, ty + boxH / 2);
    ctx.restore();
  }
}
