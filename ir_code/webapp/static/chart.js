// Draws spectra on chart paper: hover to read values, drag to zoom.
const NS = "http://www.w3.org/2000/svg";
const M = {left: 58, right: 14, top: 46, bottom: 46};

export function el(tag, props = {}, ...children) {
  const node = document.createElement(tag);
  for (const [key, value] of Object.entries(props)) {
    if (value === null || value === undefined || value === false) continue;
    if (key.startsWith("on")) node.addEventListener(key.slice(2), value);
    else if (key === "class") node.className = value;
    else node.setAttribute(key, value === true ? "" : value);
  }
  node.append(...children.filter(c => c !== null && c !== undefined && c !== false));
  return node;
}

function s(tag, attrs, text) {
  const node = document.createElementNS(NS, tag);
  for (const [key, value] of Object.entries(attrs)) node.setAttribute(key, value);
  if (text !== undefined) node.textContent = text;
  return node;
}

function lowerIndex(x, value) {
  let low = 0, high = x.length;
  while (low < high) {
    const middle = (low + high) >> 1;
    if (x[middle] < value) low = middle + 1; else high = middle;
  }
  return low;
}

function valueAt({x, y}, at) {
  if (!x.length || at < x[0] || at > x[x.length - 1]) return null;
  const i = lowerIndex(x, at);
  if (i === 0) return y[0];
  const t = (at - x[i - 1]) / (x[i] - x[i - 1] || 1);
  return y[i - 1] + t * (y[i] - y[i - 1]);
}

function ticks(low, high, count) {
  const rough = (high - low) / Math.max(1, count);
  const power = 10 ** Math.floor(Math.log10(rough));
  const step = [1, 2, 5, 10].map(n => n * power).find(n => n >= rough);
  const list = [];
  for (let v = Math.ceil(low / step) * step; v <= high + step * 1e-6; v += step) list.push(+v.toPrecision(10));
  return list;
}

// Absorption peaks are dips in transmittance that stand clear on both sides.
export function findPeaks({x, y}, low, high) {
  const from = lowerIndex(x, low), to = lowerIndex(x, high);
  let min = Infinity, max = -Infinity;
  for (let i = from; i < to; i++) { min = Math.min(min, y[i]); max = Math.max(max, y[i]); }
  const needed = (max - min) * 0.08, peaks = [];
  let start = from, falling = true, lowAt = from, highBefore = -Infinity;
  for (let i = from; i < to; i++) {
    if (falling) {
      if (y[i] < y[lowAt]) lowAt = i;
      if (y[i] - y[lowAt] > needed) {
        if (highBefore - y[lowAt] > needed) peaks.push(lowAt);
        falling = false; highBefore = y[i]; start = i;
      } else if (i <= lowAt) highBefore = Math.max(highBefore, y[i]);
    } else if (y[i] > highBefore) { highBefore = y[i]; start = i; }
    else if (highBefore - y[i] > needed) { falling = true; lowAt = i; }
  }
  return peaks.sort((p, q) => y[p] - y[q]).map(i => ({x: x[i], y: y[i]}));
}

export class Chart {
  constructor(host, options = {}) {
    this.host = host;
    this.options = {reverse: true, domain: [400, 4000], xName: "Wavenumber (cm⁻¹)", yName: "Transmittance", bands: [], stems: false, tools: true, height: null, ...options};
    this.series = [];
    this.zoom = null;
    this.showBands = true;
    this.showPeaks = true;
    this.bar = el("div", {class: "chartbar"});
    this.tip = el("div", {class: "tip", hidden: true});
    host.replaceChildren();
    if (this.options.tools) host.before(this.bar);
    host.append(this.tip);
    this.observer = new ResizeObserver(() => { if (host.clientWidth !== this.width) this.draw(); });
    this.observer.observe(host);
  }

  destroy() { this.observer.disconnect(); this.bar.remove(); }

  set(series) {
    this.series = series;
    const {domain, stems} = this.options;
    if (series.length && !stems) {
      this.full = [Math.min(...series.map(d => d.x[0])), Math.max(...series.map(d => d.x[d.x.length - 1]))];
    } else if (stems && series.length) {
      this.full = [0, Math.min(150, Math.max(...series.map(d => d.x[d.x.length - 1])))];
    } else this.full = domain;
    this.zoom = null;
    this.draw();
  }

  toolbar() {
    if (!this.options.tools) return;
    const toggle = (label, key) => el("label", {class: "inline"}, el("input", {type: "checkbox", checked: this[key], onchange: e => { this[key] = e.target.checked; this.draw(); }}), label);
    this.bar.replaceChildren(
      ...this.series.map(d => el("span", {class: "key " + d.pen}, el("i"), d.name)),
      el("span", {class: "spacer"}),
      ...(this.series.length && !this.options.stems ? [toggle("Name bond regions", "showBands"), toggle("Label peaks", "showPeaks")] : []),
      ...(this.zoom ? [el("button", {type: "button", onclick: () => { this.zoom = null; this.draw(); }}, "Show full range")] :
        this.series.length ? [el("span", {class: "hint"}, "Drag across the chart to zoom")] : []));
  }

  draw() {
    const width = this.width = this.host.clientWidth;
    if (!width) return;
    const {reverse, stems, bands, xName, yName} = this.options;
    const height = this.options.height || Math.max(340, Math.min(520, innerHeight * 0.52));
    const top = bands.length ? M.top : 14;
    const [x0, x1] = this.zoom || this.full || this.options.domain;
    const px = v => { const t = (v - x0) / (x1 - x0); return M.left + (reverse ? 1 - t : t) * (width - M.left - M.right); };
    let yMin = stems ? 0 : this.showPeaks && this.series.length ? -0.1 : -0.02, yMax = 1.04;
    if (stems) {
      yMax = 0;
      for (const d of this.series) d.x.forEach((v, i) => { if (v >= x0 && v <= x1) yMax = Math.max(yMax, d.y[i]); });
      yMax = yMax * 1.06 || 1;
    }
    const py = v => top + (1 - (v - yMin) / (yMax - yMin)) * (height - top - M.bottom);
    this.px = px; this.py = py;
    this.toValue = p => { const t = Math.max(0, Math.min(1, (p - M.left) / (width - M.left - M.right))); return x0 + (reverse ? 1 - t : t) * (x1 - x0); };

    const names = this.series.map(d => d.name).join(" and ");
    const svg = s("svg", {viewBox: `0 0 ${width} ${height}`, height, role: "img", "aria-label": names ? `${yName} chart of ${names}` : `Empty ${yName.toLowerCase()} chart`});
    const bottom = height - M.bottom;
    const clip = "c" + Math.random().toString(36).slice(2);
    const defs = s("defs", {}); const cp = s("clipPath", {id: clip});
    cp.append(s("rect", {x: M.left, y: top, width: Math.max(0, width - M.left - M.right), height: bottom - top})); defs.append(cp); svg.append(defs);

    if (this.showBands) {
      const rows = [Infinity, Infinity];
      for (const band of [...bands].sort((a, b) => reverse ? b.high - a.high : a.low - b.low)) {
        const high = Math.min(band.high, x1), low = Math.max(band.low, x0);
        if (high <= low) continue;
        const left = Math.min(px(high), px(low)), w = Math.abs(px(high) - px(low));
        svg.append(s("rect", {class: "band", x: left, y: top, width: w, height: bottom - top}));
        const length = band.name.length * 6.5 + 8;
        const row = rows.findIndex(end => end === Infinity || left >= end);
        if (row < 0 || left + length > width) continue;
        rows[row] = left + length;
        svg.append(s("text", {x: left + 2, y: 16 + row * 18}, band.name));
      }
    }
    const every = Math.max(3, Math.floor((width - 60) / (width < 600 ? 60 : 90)));
    const xt = ticks(x0, x1, every), step = xt[1] - xt[0];
    for (let v = xt[0] - step; v <= x1; v += step / 5) if (v >= x0) svg.append(s("line", {class: "grid", x1: px(v), x2: px(v), y1: top, y2: bottom}));
    for (const v of xt) {
      svg.append(s("line", {class: "grid strong", x1: px(v), x2: px(v), y1: top, y2: bottom}));
      svg.append(s("text", {x: px(v), y: bottom + 18, "text-anchor": "middle"}, v));
    }
    const yt = stems ? ticks(yMin, yMax, 4) : [0, .2, .4, .6, .8, 1];
    for (const v of yt) {
      svg.append(s("line", {class: "grid strong", x1: M.left, x2: width - M.right, y1: py(v), y2: py(v)}));
      svg.append(s("text", {x: M.left - 8, y: py(v) + 4, "text-anchor": "end"}, v));
    }
    svg.append(s("text", {x: (width + M.left) / 2, y: height - 6, "text-anchor": "middle"}, xName));
    svg.append(s("text", {transform: `translate(12 ${(top + bottom) / 2}) rotate(-90)`, "text-anchor": "middle"}, yName));

    const plot = s("g", {"clip-path": `url(#${clip})`}); svg.append(plot);
    this.series.forEach((d, n) => {
      let path = "";
      if (stems) {
        const shift = this.series.length > 1 ? (n ? 1.5 : -1.5) : 0;
        d.x.forEach((v, i) => { if (v > 0 && v >= x0 && v <= x1) path += `M${(px(v) + shift).toFixed(1)} ${py(0).toFixed(1)}V${py(d.y[i]).toFixed(1)}`; });
      } else {
        const from = Math.max(0, lowerIndex(d.x, x0) - 1), to = Math.min(d.x.length, lowerIndex(d.x, x1) + 2);
        for (let i = from; i < to; i++) path += (i === from ? "M" : "L") + px(d.x[i]).toFixed(1) + " " + py(d.y[i]).toFixed(1);
      }
      plot.append(s("path", {class: "trace " + d.pen, d: path}));
    });
    if (this.showPeaks && !stems && this.series.length) {
      const used = [];
      for (const peak of findPeaks(this.series[0], x0, x1).slice(0, 14)) {
        const p = px(peak.x);
        if (p < M.left + 14 || p > width - M.right - 14 || used.some(u => Math.abs(u - p) < 38)) continue;
        used.push(p);
        svg.append(s("text", {class: "peak", x: p, y: py(peak.y) + 16, "text-anchor": "middle"}, Math.round(peak.x)));
      }
    }
    this.layer = s("g", {}); svg.append(this.layer);
    this.host.querySelector("svg")?.remove();
    this.host.prepend(svg);
    this.toolbar();
    this.tip.hidden = true;
    if (this.series.length) this.listen(svg, top, bottom, width);
  }

  listen(svg, top, bottom, width) {
    let start = null;
    const at = e => e.clientX - svg.getBoundingClientRect().left;
    const move = e => {
      const p = Math.max(M.left, Math.min(width - M.right, at(e)));
      let value = this.toValue(p);
      if (this.options.stems) value = Math.max(1, Math.round(value));
      const x = this.px(value);
      this.layer.replaceChildren(s("line", {class: "cross", x1: x, x2: x, y1: top, y2: bottom}));
      if (start !== null) this.layer.append(s("rect", {class: "select", x: Math.min(start, p), width: Math.abs(p - start), y: top, height: bottom - top}));
      this.tip.replaceChildren(el("b", {}, this.options.stems ? `Frequency index ${value}` : `${value.toFixed(1)} cm⁻¹`));
      for (const d of this.series) {
        const y = valueAt(d, value);
        if (y === null) continue;
        if (!this.options.stems) this.layer.append(s("circle", {class: "dot " + d.pen, cx: x, cy: this.py(y), r: 5}));
        this.tip.append(el("div", {}, `${d.name}: ${this.options.stems ? y.toPrecision(3) : y.toFixed(3)}`));
      }
      this.tip.hidden = false;
      const w = this.tip.offsetWidth;
      this.tip.style.left = Math.max(0, x + 14 + w > width ? x - w - 14 : x + 14) + "px";
    };
    const clear = () => { this.layer.replaceChildren(); this.tip.hidden = true; };
    svg.addEventListener("pointerdown", e => { if (e.button === 0) { start = Math.max(M.left, Math.min(width - M.right, at(e))); svg.setPointerCapture(e.pointerId); move(e); } });
    svg.addEventListener("pointermove", move);
    svg.addEventListener("pointerleave", () => { if (start === null) clear(); });
    svg.addEventListener("pointercancel", () => { start = null; clear(); });
    svg.addEventListener("pointerup", e => {
      if (start === null) return;
      const p = Math.max(M.left, Math.min(width - M.right, at(e))), from = start;
      start = null;
      if (Math.abs(p - from) < 8) return;
      const a = this.toValue(from), b = this.toValue(p);
      const next = [Math.min(a, b), Math.max(a, b)];
      if (next[1] - next[0] < (this.options.stems ? 4 : 10)) return;
      this.zoom = next; this.draw();
    });
  }
}
