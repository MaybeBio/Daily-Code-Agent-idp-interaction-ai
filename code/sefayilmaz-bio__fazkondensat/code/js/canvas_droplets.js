// js/canvas_droplets.js — 60 FPS dark fluorescence microscopy Brownian condensate simulation
// Simulates ~140 IDP polymer chains/oligomers with sticker-driven attraction, liquid droplet
// coalescence (surface tension / Ostwald ripening), and viscoelastic gel/amyloid arrest.

const PARTICLE_COUNT = 144;

export class DropletSimulation {
  constructor(canvas, callbacks = {}) {
    this.canvas = canvas;
    this.ctx = canvas.getContext("2d");
    this.onTelemetry = callbacks.onTelemetry || (() => {});
    this.onHoverStatus = callbacks.onHoverStatus || (() => {});

    this.width = 640;
    this.height = 420;
    this.dpr = Math.min(window.devicePixelRatio || 1, 2);

    this.running = true;
    this.rafId = null;
    this.time = 0;
    this.frameCount = 0;

    // Biophysical state synced from biophysics.js
    this.state = {
      materialState: "llps", // "soluble" | "llps" | "gel_amyloid"
      supersaturation: 3.0,
      maturationRisk: 30,
      tempC: 25,
      saltMm: 150,
      concUm: 25,
      denseEnrichment: 24,
      frapRecoveryPct: 78,
    };

    // Particles
    this.particles = [];
    this.clusters = [];
    this.gelBonds = [];

    // Micro-pipette pointer interaction
    this.pointer = { x: -999, y: -999, down: false, vx: 0, vy: 0, active: false };

    this._bindEvents();
    this.resize();
    this.resetParticles(true);
    this.start();
  }

  _bindEvents() {
    this._onResize = () => this.resize();
    window.addEventListener("resize", this._onResize);

    const getLocal = (e) => {
      const rect = this.canvas.getBoundingClientRect();
      return {
        x: e.clientX - rect.left,
        y: e.clientY - rect.top,
      };
    };

    this.canvas.addEventListener("pointermove", (e) => {
      const p = getLocal(e);
      if (this.pointer.active) {
        this.pointer.vx = (p.x - this.pointer.x) * 0.45;
        this.pointer.vy = (p.y - this.pointer.y) * 0.45;
      }
      this.pointer.x = p.x;
      this.pointer.y = p.y;
      this.pointer.active = true;
      this._updateHoverReadout();
    });

    this.canvas.addEventListener("pointerdown", (e) => {
      const p = getLocal(e);
      this.pointer.x = p.x;
      this.pointer.y = p.y;
      this.pointer.down = true;
      this.pointer.active = true;
      // Radial micro-pipette impulse on click
      this._applyStirImpulse(p.x, p.y, 1.0);
    });

    window.addEventListener("pointerup", () => {
      this.pointer.down = false;
    });

    this.canvas.addEventListener("pointerleave", () => {
      this.pointer.active = false;
      this.pointer.down = false;
      this.onHoverStatus(null);
    });
  }

  resize() {
    const rect = this.canvas.parentElement?.getBoundingClientRect();
    const w = Math.max(300, Math.floor(rect ? rect.width : 640));
    const h = Math.max(320, Math.min(440, Math.floor(w * 0.62)));
    this.width = w;
    this.height = h;
    this.dpr = Math.min(window.devicePixelRatio || 1, 2);
    this.canvas.width = Math.floor(w * this.dpr);
    this.canvas.height = Math.floor(h * this.dpr);
    this.canvas.style.width = `${w}px`;
    this.canvas.style.height = `${h}px`;

    // Clamp existing particles cleanly inside new bounds
    for (const pt of this.particles) {
      pt.x = Math.max(16, Math.min(w - 16, pt.x));
      pt.y = Math.max(16, Math.min(h - 16, pt.y));
    }
  }

  updateBiophysics(analysis) {
    const prevState = this.state.materialState;
    this.state = {
      materialState: analysis.materialState,
      supersaturation: analysis.supersaturation,
      maturationRisk: analysis.maturationRisk,
      tempC: analysis.env.tempC,
      saltMm: analysis.env.saltMm,
      concUm: analysis.env.concUm,
      denseEnrichment: analysis.denseEnrichment,
      frapRecoveryPct: analysis.frapRecoveryPct,
    };

    // If transitioning out of gel/amyloid, clear rigid cross-links
    if (prevState === "gel_amyloid" && this.state.materialState !== "gel_amyloid") {
      this.gelBonds = [];
    }
    // Give a gentle thermal kick when dissolving to soluble
    if (prevState !== "soluble" && this.state.materialState === "soluble") {
      for (const p of this.particles) {
        const ang = Math.random() * Math.PI * 2;
        p.vx += Math.cos(ang) * 1.6;
        p.vy += Math.sin(ang) * 1.6;
      }
    }
  }

  resetParticles(preSeed = false) {
    this.particles = [];
    this.gelBonds = [];
    const pad = 26;
    const w = this.width - pad * 2;
    const h = this.height - pad * 2;

    // Optional soft pre-seeding near 3 nuclei on initial load so LLPS looks alive quickly
    const seedNuclei =
      preSeed && this.state.materialState !== "soluble"
        ? [
            { x: this.width * 0.3, y: this.height * 0.45 },
            { x: this.width * 0.66, y: this.height * 0.38 },
            { x: this.width * 0.52, y: this.height * 0.68 },
          ]
        : null;

    for (let i = 0; i < PARTICLE_COUNT; i++) {
      let x = pad + Math.random() * w;
      let y = pad + Math.random() * h;
      if (seedNuclei && Math.random() < 0.58) {
        const nuc = seedNuclei[i % seedNuclei.length];
        const r = 10 + Math.random() * 44;
        const a = Math.random() * Math.PI * 2;
        x = Math.max(pad, Math.min(this.width - pad, nuc.x + Math.cos(a) * r));
        y = Math.max(pad, Math.min(this.height - pad, nuc.y + Math.sin(a) * r));
      }
      this.particles.push({
        x,
        y,
        vx: (Math.random() - 0.5) * 1.4,
        vy: (Math.random() - 0.5) * 1.4,
        radius: 3.1 + Math.random() * 1.3,
        phase: Math.random() * Math.PI * 2,
        neighbors: 0,
        clusterId: -1,
      });
    }
    this.time = 0;
  }

  setRunning(val) {
    this.running = Boolean(val);
    if (this.running && !this.rafId) {
      this.start();
    }
  }

  toggleRunning() {
    this.setRunning(!this.running);
    return this.running;
  }

  start() {
    if (this.rafId) return;
    const tick = () => {
      if (this.running) {
        this._stepPhysics();
        this.time += 0.016;
        this.frameCount++;
      }
      this._render();
      if (this.frameCount % 12 === 0) {
        this._emitTelemetry();
      }
      this.rafId = requestAnimationFrame(tick);
    };
    this.rafId = requestAnimationFrame(tick);
  }

  destroy() {
    if (this.rafId) cancelAnimationFrame(this.rafId);
    window.removeEventListener("resize", this._onResize);
  }

  _applyStirImpulse(px, py, strength = 1.0) {
    const isGel = this.state.materialState === "gel_amyloid";
    const radius = 85;
    const factor = (isGel ? 0.28 : 2.1) * strength;
    for (const p of this.particles) {
      const dx = p.x - px;
      const dy = p.y - py;
      const d = Math.hypot(dx, dy);
      if (d > 1 && d < radius) {
        const push = ((radius - d) / radius) * factor;
        // Swirl + gentle radial displacement
        p.vx += ((dx / d) * 0.7 - (dy / d) * 0.6) * push;
        p.vy += ((dy / d) * 0.7 + (dx / d) * 0.6) * push;
      }
    }
  }

  _stepPhysics() {
    const { materialState, supersaturation, tempC, maturationRisk } = this.state;
    const n = this.particles.length;
    const w = this.width;
    const h = this.height;
    const pad = 16;

    const isSoluble = materialState === "soluble";
    const isGel = materialState === "gel_amyloid";

    // Thermal agitation scaled by temperature
    const thermalBase = 0.24 + ((tempC - 10) / 45) * 0.34;
    const thermal = isSoluble ? thermalBase * 1.45 : isGel ? thermalBase * 0.16 : thermalBase * 0.62;

    // Pairwise sticker interaction parameters
    const satBoost = Math.min(2.4, Math.max(0.5, Math.log1p(supersaturation) * 0.95));
    const attractRange = isSoluble ? 24 : isGel ? 52 : 66 + satBoost * 8;
    const attractStrength = isSoluble ? -0.025 : isGel ? 0.145 * satBoost : 0.125 * satBoost;
    const coreDist = isGel ? 11.2 : 12.2;
    const damping = isSoluble ? 0.94 : isGel ? 0.74 : 0.89;

    // Reset neighbor counters
    for (let i = 0; i < n; i++) {
      this.particles[i].neighbors = 0;
    }

    // O(N^2) pairwise forces — N=144 is ~10,300 pairs (<0.4 ms/frame!)
    const newGelBonds = [];
    for (let i = 0; i < n; i++) {
      const a = this.particles[i];
      for (let j = i + 1; j < n; j++) {
        const b = this.particles[j];
        const dx = b.x - a.x;
        const dy = b.y - a.y;
        const distSq = dx * dx + dy * dy;
        if (distSq > attractRange * attractRange || distSq < 0.01) continue;

        const dist = Math.sqrt(distSq);
        const nx = dx / dist;
        const ny = dy / dist;

        if (dist < coreDist) {
          // Soft excluded-volume core repulsion
          const rep = ((coreDist - dist) / coreDist) * (isGel ? 0.55 : 0.42);
          a.vx -= nx * rep;
          a.vy -= ny * rep;
          b.vx += nx * rep;
          b.vy += ny * rep;
        } else if (!isSoluble) {
          // Sticker-driven Lennard-Jones-like attraction + surface-tension pull
          const u = (dist - coreDist) / (attractRange - coreDist);
          const pull = attractStrength * (1 - u) * (1 - u * 0.45);
          a.vx += nx * pull;
          a.vy += ny * pull;
          b.vx -= nx * pull;
          b.vy -= ny * pull;

          // Liquid viscosity / momentum coupling inside dense droplets
          if (dist < 24) {
            const visc = isGel ? 0.08 : 0.022;
            const dvx = (b.vx - a.vx) * visc;
            const dvy = (b.vy - a.vy) * visc;
            a.vx += dvx;
            a.vy += dvy;
            b.vx -= dvx;
            b.vy -= dvy;
          }
        } else {
          // Soluble regime: mild repulsive osmotic dispersion
          const rep = ((attractRange - dist) / attractRange) * 0.04;
          a.vx -= nx * rep;
          a.vy -= ny * rep;
          b.vx += nx * rep;
          b.vy += ny * rep;
        }

        if (dist < 23) {
          a.neighbors++;
          b.neighbors++;
          if (isGel && dist < 19.5 && newGelBonds.length < 360) {
            // Elastic cross-beta / fibril spring lock
            const rest = 13.5;
            const spring = (dist - rest) * 0.032;
            a.vx += nx * spring;
            a.vy += ny * spring;
            b.vx -= nx * spring;
            b.vy -= ny * spring;
            newGelBonds.push([i, j, dist]);
          }
        }
      }
    }
    this.gelBonds = isGel ? newGelBonds : [];

    // Gentle Ostwald coarsening bias in LLPS so small droplets gradually merge when nearby
    if (!isSoluble && !isGel && this.clusters.length > 1) {
      for (let c1 = 0; c1 < this.clusters.length; c1++) {
        const clA = this.clusters[c1];
        if (clA.members.length < 4) continue;
        for (let c2 = c1 + 1; c2 < this.clusters.length; c2++) {
          const clB = this.clusters[c2];
          if (clB.members.length < 4) continue;
          const dx = clB.cx - clA.cx;
          const dy = clB.cy - clA.cy;
          const dist = Math.hypot(dx, dy);
          if (dist > 15 && dist < 135) {
            const f = 0.0045 * satBoost;
            const nx = (dx / dist) * f;
            const ny = (dy / dist) * f;
            for (const idx of clA.members) {
              this.particles[idx].vx += nx;
              this.particles[idx].vy += ny;
            }
            for (const idx of clB.members) {
              this.particles[idx].vx -= nx;
              this.particles[idx].vy -= ny;
            }
          }
        }
      }
    }

    // Pointer micro-pipette shear when dragging
    if (this.pointer.down && this.pointer.active) {
      const shearRadius = 68;
      const response = isGel ? 0.06 : 0.34;
      for (const p of this.particles) {
        const dx = p.x - this.pointer.x;
        const dy = p.y - this.pointer.y;
        const d = Math.hypot(dx, dy);
        if (d < shearRadius) {
          const wgt = (1 - d / shearRadius) * response;
          p.vx += this.pointer.vx * wgt;
          p.vy += this.pointer.vy * wgt;
        }
      }
    }

    // Integrate positions with Brownian kicks and soft wall reflection
    const maxSpeed = isGel ? 1.0 : isSoluble ? 3.2 : 2.3;
    for (let i = 0; i < n; i++) {
      const p = this.particles[i];
      // Dense-phase particles have slightly slower local diffusion (Stokes-Einstein viscosity)
      const localMob = p.neighbors >= 4 ? (isGel ? 0.25 : 0.58) : 1.0;
      p.vx = (p.vx + (Math.random() - 0.5) * thermal * localMob) * damping;
      p.vy = (p.vy + (Math.random() - 0.5) * thermal * localMob) * damping;

      // Subtle thermal buoyancy / drift so droplets gently roam
      const speed = Math.hypot(p.vx, p.vy);
      if (speed > maxSpeed) {
        p.vx = (p.vx / speed) * maxSpeed;
        p.vy = (p.vy / speed) * maxSpeed;
      }

      p.x += p.vx;
      p.y += p.vy;

      if (p.x < pad) {
        p.x = pad;
        p.vx = Math.abs(p.vx) * 0.7;
      } else if (p.x > w - pad) {
        p.x = w - pad;
        p.vx = -Math.abs(p.vx) * 0.7;
      }
      if (p.y < pad) {
        p.y = pad;
        p.vy = Math.abs(p.vy) * 0.7;
      } else if (p.y > h - pad) {
        p.y = h - pad;
        p.vy = -Math.abs(p.vy) * 0.7;
      }
    }

    // Periodic cluster analysis (every 4 frames) for rendering glowing droplet envelopes & telemetry
    if (this.frameCount % 4 === 0) {
      this._detectClusters();
    }
  }

  _detectClusters() {
    const n = this.particles.length;
    const visited = new Uint8Array(n);
    const linkDistSq = 25 * 25;
    const clusters = [];

    for (let i = 0; i < n; i++) {
      this.particles[i].clusterId = -1;
    }

    for (let i = 0; i < n; i++) {
      if (visited[i]) continue;
      if (this.particles[i].neighbors < 2) {
        visited[i] = 1;
        continue;
      }
      const queue = [i];
      visited[i] = 1;
      const members = [];
      while (queue.length > 0) {
        const cur = queue.pop();
        members.push(cur);
        const a = this.particles[cur];
        for (let j = 0; j < n; j++) {
          if (visited[j]) continue;
          const b = this.particles[j];
          const dx = b.x - a.x;
          const dy = b.y - a.y;
          if (dx * dx + dy * dy <= linkDistSq) {
            visited[j] = 1;
            queue.push(j);
          }
        }
      }
      if (members.length >= 5) {
        let sx = 0;
        let sy = 0;
        for (const idx of members) {
          sx += this.particles[idx].x;
          sy += this.particles[idx].y;
        }
        const cx = sx / members.length;
        const cy = sy / members.length;
        let maxR = 0;
        let sumR = 0;
        for (const idx of members) {
          const d = Math.hypot(this.particles[idx].x - cx, this.particles[idx].y - cy);
          if (d > maxR) maxR = d;
          sumR += d;
        }
        const cid = clusters.length;
        for (const idx of members) this.particles[idx].clusterId = cid;
        clusters.push({
          id: cid,
          members,
          cx,
          cy,
          radius: Math.max(15, maxR + 8),
          meanR: sumR / members.length,
        });
      }
    }
    this.clusters = clusters;
  }

  _emitTelemetry() {
    const isSoluble = this.state.materialState === "soluble";
    const dropletCount = isSoluble ? 0 : this.clusters.length;
    let avgRadiusUm = 0;
    if (dropletCount > 0) {
      const avgPx = this.clusters.reduce((acc, c) => acc + c.radius, 0) / dropletCount;
      avgRadiusUm = (avgPx / 42) * 3.2; // scale bar calibration: 42 px ≈ 3.2 µm
    }
    const denseMembers = this.clusters.reduce((acc, c) => acc + c.members.length, 0);
    const liveEnrichment =
      dropletCount === 0
        ? 1.0
        : Math.max(4, this.state.denseEnrichment * (0.75 + 0.5 * (denseMembers / PARTICLE_COUNT)));

    this.onTelemetry({
      dropletCount,
      avgRadiusUm,
      denseEnrichment: liveEnrichment,
      frapRecoveryPct: this.state.frapRecoveryPct,
    });
  }

  _updateHoverReadout() {
    if (!this.pointer.active) {
      this.onHoverStatus(null);
      return;
    }
    const { x, y } = this.pointer;
    for (const cl of this.clusters) {
      if (Math.hypot(x - cl.cx, y - cl.cy) <= cl.radius + 6) {
        this.onHoverStatus(this.state.materialState === "gel_amyloid" ? "gel" : "droplet");
        return;
      }
    }
    this.onHoverStatus("soluble");
  }

  _render() {
    const ctx = this.ctx;
    const w = this.width;
    const h = this.height;
    const { materialState } = this.state;
    const isSoluble = materialState === "soluble";
    const isGel = materialState === "gel_amyloid";

    ctx.save();
    ctx.scale(this.dpr, this.dpr);

    // 1. Deep microscopy chamber obsidian backdrop (#0B0F1A) with subtle fluorescence vignette
    const bgGrad = ctx.createRadialGradient(w * 0.5, h * 0.48, 20, w * 0.5, h * 0.5, Math.max(w, h) * 0.72);
    bgGrad.addColorStop(0, isGel ? "#16111A" : isSoluble ? "#0C1524" : "#121126");
    bgGrad.addColorStop(1, "#0B0F1A");
    ctx.fillStyle = bgGrad;
    ctx.fillRect(0, 0, w, h);

    // Subtle microscopy micrometer reticle grid
    ctx.strokeStyle = "rgba(148, 163, 184, 0.055)";
    ctx.lineWidth = 1;
    const gridStep = 40;
    ctx.beginPath();
    for (let gx = gridStep; gx < w; gx += gridStep) {
      ctx.moveTo(gx + 0.5, 0);
      ctx.lineTo(gx + 0.5, h);
    }
    for (let gy = gridStep; gy < h; gy += gridStep) {
      ctx.moveTo(0, gy + 0.5);
      ctx.lineTo(w, gy + 0.5);
    }
    ctx.stroke();

    // 2. Render condensate droplet envelopes (LLPS) OR fibrous arrested networks (Gel/Amyloid)
    if (!isSoluble && !isGel) {
      // Soft glowing liquid droplet halos & shimmering phase boundary
      for (const cl of this.clusters) {
        const pulse = 1 + Math.sin(this.time * 2.4 + cl.id * 1.7) * 0.025;
        const r = cl.radius * pulse;

        // Outer fluorescent halo
        const halo = ctx.createRadialGradient(cl.cx, cl.cy, r * 0.15, cl.cx, cl.cy, r * 1.38);
        halo.addColorStop(0, "rgba(139, 92, 246, 0.44)");
        halo.addColorStop(0.62, "rgba(91, 33, 182, 0.28)");
        halo.addColorStop(0.84, "rgba(167, 139, 250, 0.18)");
        halo.addColorStop(1, "rgba(91, 33, 182, 0.0)");
        ctx.fillStyle = halo;
        ctx.beginPath();
        ctx.arc(cl.cx, cl.cy, r * 1.38, 0, Math.PI * 2);
        ctx.fill();

        // Crisp liquid surface-tension rim
        ctx.strokeStyle = "rgba(196, 181, 253, 0.52)";
        ctx.lineWidth = 1.4;
        ctx.beginPath();
        ctx.arc(cl.cx, cl.cy, r * 0.96, 0, Math.PI * 2);
        ctx.stroke();

        // Specular optical microscopy glint
        ctx.fillStyle = "rgba(237, 233, 254, 0.18)";
        ctx.beginPath();
        ctx.ellipse(cl.cx - r * 0.3, cl.cy - r * 0.3, r * 0.26, r * 0.14, -Math.PI / 4, 0, Math.PI * 2);
        ctx.fill();
      }
    } else if (isGel) {
      // Arrested Gel / Amyloid fibrous background glow + rigid cross-linked filaments
      for (const cl of this.clusters) {
        const glow = ctx.createRadialGradient(cl.cx, cl.cy, 4, cl.cx, cl.cy, cl.radius * 1.35);
        glow.addColorStop(0, "rgba(217, 119, 6, 0.28)");
        glow.addColorStop(0.6, "rgba(220, 38, 38, 0.14)");
        glow.addColorStop(1, "rgba(220, 38, 38, 0.0)");
        ctx.fillStyle = glow;
        ctx.beginPath();
        ctx.arc(cl.cx, cl.cy, cl.radius * 1.35, 0, Math.PI * 2);
        ctx.fill();
      }

      // Draw rigid cross-beta / fibril filaments between locked gel nodes
      ctx.lineWidth = 1.35;
      for (const [i, j, dist] of this.gelBonds) {
        const a = this.particles[i];
        const b = this.particles[j];
        const alpha = Math.max(0.15, (1 - dist / 20) * 0.78);
        ctx.strokeStyle = `rgba(245, 158, 11, ${alpha.toFixed(2)})`;
        ctx.beginPath();
        ctx.moveTo(a.x, a.y);
        ctx.lineTo(b.x, b.y);
        ctx.stroke();
      }
    }

    // 3. Draw individual fluorescent IDP molecules / oligomers
    for (let i = 0; i < this.particles.length; i++) {
      const p = this.particles[i];
      const inDense = p.clusterId >= 0 && !isSoluble;
      const shimmer = 0.72 + 0.28 * Math.sin(this.time * 4.2 + p.phase);

      let fill;
      let glowColor;
      if (isSoluble) {
        fill = `rgba(56, 189, 248, ${(0.72 * shimmer + 0.2).toFixed(2)})`;
        glowColor = "rgba(14, 165, 233, 0.28)";
      } else if (isGel) {
        fill = inDense
          ? `rgba(251, 146, 60, ${(0.85 * shimmer + 0.15).toFixed(2)})`
          : `rgba(248, 113, 113, 0.65)`;
        glowColor = inDense ? "rgba(220, 38, 38, 0.32)" : "rgba(217, 119, 6, 0.22)";
      } else {
        fill = inDense
          ? `rgba(216, 180, 254, ${(0.78 * shimmer + 0.22).toFixed(2)})`
          : `rgba(56, 189, 248, 0.66)`;
        glowColor = inDense ? "rgba(139, 92, 246, 0.38)" : "rgba(56, 189, 248, 0.22)";
      }

      // Soft fluorescence PSF halo
      ctx.fillStyle = glowColor;
      ctx.beginPath();
      ctx.arc(p.x, p.y, p.radius * 2.1, 0, Math.PI * 2);
      ctx.fill();

      // Core fluorophore dot (slightly angular diamond for arrested amyloid nodes)
      ctx.fillStyle = fill;
      if (isGel && inDense) {
        const r = p.radius * 1.15;
        ctx.beginPath();
        ctx.moveTo(p.x, p.y - r);
        ctx.lineTo(p.x + r, p.y);
        ctx.lineTo(p.x, p.y + r);
        ctx.lineTo(p.x - r, p.y);
        ctx.closePath();
        ctx.fill();
      } else {
        ctx.beginPath();
        ctx.arc(p.x, p.y, p.radius, 0, Math.PI * 2);
        ctx.fill();
      }
    }

    // 4. Micro-pipette cursor halo when hovering/dragging
    if (this.pointer.active) {
      ctx.strokeStyle = this.pointer.down
        ? "rgba(233, 213, 255, 0.65)"
        : "rgba(148, 163, 184, 0.30)";
      ctx.lineWidth = this.pointer.down ? 1.6 : 1;
      ctx.setLineDash([4, 4]);
      ctx.beginPath();
      ctx.arc(this.pointer.x, this.pointer.y, this.pointer.down ? 36 : 22, 0, Math.PI * 2);
      ctx.stroke();
      ctx.setLineDash([]);
    }

    // 5. Fluorescence microscopy scale bar (10 µm) in bottom-right corner
    const barPx = 66;
    const bx = w - barPx - 18;
    const by = h - 18;
    ctx.fillStyle = "rgba(241, 245, 249, 0.85)";
    ctx.fillRect(bx, by, barPx, 2.5);
    ctx.font = '600 11px "JetBrains Mono", monospace';
    ctx.textAlign = "right";
    ctx.fillText("5.0 µm", w - 18, by - 5);

    // Top-left live microscopy mode tag
    ctx.textAlign = "left";
    ctx.fillStyle = "rgba(226, 232, 240, 0.72)";
    ctx.font = '500 11px "JetBrains Mono", monospace';
    ctx.fillText(
      `c=${this.state.concUm} µM · [NaCl]=${this.state.saltMm} mM · T=${this.state.tempC}°C`,
      14,
      20
    );

    ctx.restore();
  }
}
