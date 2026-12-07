// @modlit/dose: dose-response curve fitting in WebAssembly, the engine behind https://modlit.io/dose/
// No dependencies. Works in browsers and in Node 18+.

/** Parameter names, in the engine's order. */
export const PARAMS = ['bottom', 'top', 'logEC50', 'hill', 's'];
const NP = PARAMS.length;
const S = 4;

async function bytesOf(source) {
  if (source instanceof WebAssembly.Module || source instanceof ArrayBuffer || ArrayBuffer.isView(source)) return source;
  if (typeof Response !== 'undefined' && source instanceof Response) return source.arrayBuffer();
  const url = source instanceof URL ? source : new URL(String(source), import.meta.url);
  if (url.protocol === 'file:') {
    const { readFile } = await import('node:fs/promises');
    return readFile(url);
  }
  return (await fetch(url)).arrayBuffer();
}

/**
 * Load the engine. By default it fetches dose.wasm from next to this file; pass a URL, a Response,
 * the bytes or a compiled WebAssembly.Module if your bundler puts it somewhere else.
 */
export async function load(source = new URL('./dose.wasm', import.meta.url)) {
  const b = await bytesOf(source);
  const instance = b instanceof WebAssembly.Module
    ? await WebAssembly.instantiate(b)
    : (await WebAssembly.instantiate(b)).instance;
  return new Dose(instance.exports);
}

export class Dose {
  #w; #cap = 0; #bx; #by; #bg; #bf;
  constructor(exports) { this.#w = exports; this.#bf = exports.alloc(NP); }

  // Buffers from alloc() are never freed, so grow them by doubling rather than once per call.
  #reserve(n) {
    if (n <= this.#cap) return;
    this.#cap = Math.max(n, 2 * this.#cap, 64);
    this.#bx = this.#w.alloc(this.#cap); this.#by = this.#w.alloc(this.#cap); this.#bg = this.#w.alloc(this.#cap);
  }

  /**
   * Fit one curve per group by least squares.
   * @param {{x: ArrayLike<number>, y: ArrayLike<number>, group?: ArrayLike<number>}} data
   *   doses, responses, and the curve (0, 1, ...) each point belongs to; group defaults to all 0
   * @param {{model?: 4|5, fixed?: {bottom?: number, top?: number, hill?: number, s?: number},
   *          shared?: string[], points?: number}} [options]
   *   model 4 holds s at 1; fixed holds parameters at values; shared parameters are common to all
   *   curves; points is how many points each confidence band has (default 100)
   * @returns the fit, or null if there are no more points than free parameters
   */
  fit(data, options = {}) {
    const { x, y } = data, n = x.length;
    const group = data.group ?? new Array(n).fill(0);
    if (y.length !== n || group.length !== n) throw new RangeError('x, y and group must be the same length');
    const { model = 4, fixed = {}, shared = [], points = 100 } = options;
    if (model !== 4 && model !== 5) throw new RangeError('model must be 4 or 5');
    if (!(points >= 2)) throw new RangeError('points must be at least 2');
    let ngroups = 0;
    for (const g of group) {
      if (!Number.isInteger(g) || g < 0) throw new RangeError('group must hold integers from 0');
      ngroups = Math.max(ngroups, g + 1);
    }
    let fix = 0, share = 0;
    const fv = [0, 0, 0, 0, 1];
    for (const [k, v] of Object.entries(fixed)) {
      const j = PARAMS.indexOf(k);
      if (j < 0) throw new RangeError(`unknown parameter ${k}`);
      fix |= 1 << j; fv[j] = v;
    }
    if (model === 4) fix |= 1 << S;
    for (const k of shared) {
      const j = PARAMS.indexOf(k);
      if (j < 0) throw new RangeError(`unknown parameter ${k}`);
      share |= 1 << j;
    }
    this.#reserve(n);
    const w = this.#w;
    let m = new Float64Array(w.memory.buffer);
    for (let i = 0; i < n; i++) { m[this.#bx / 8 + i] = x[i]; m[this.#by / 8 + i] = y[i]; m[this.#bg / 8 + i] = group[i]; }
    fv.forEach((v, j) => { m[this.#bf / 8 + j] = v; });
    const np = w.fit_curves(this.#bx, this.#by, this.#bg, n, ngroups, fix, this.#bf, share, points);
    if (!np) return null;
    m = new Float64Array(w.memory.buffer); // the fit may have grown memory
    const r = m.subarray(w.result() / 8), per = 4 * NP + 3;
    const b = m.subarray(w.band() / 8);
    const curves = [];
    for (let g = 0; g < ngroups; g++) {
      const o = g * per, params = {};
      PARAMS.forEach((k, j) => {
        const q = o + 4 * j;
        params[k] = { value: r[q], se: r[q + 1], lower: r[q + 2], upper: r[q + 3] };
      });
      const band = [];
      for (let k = 0; k < points; k++) {
        const q = (g * points + k) * 4;
        band.push({ logDose: b[q], fit: b[q + 1], lower: b[q + 2], upper: b[q + 3] });
      }
      curves.push({ params, rss: r[o + 20], n: r[o + 21], r2: r[o + 22], band });
    }
    const q = ngroups * per;
    return { curves, rss: r[q], df: r[q + 1], converged: r[q + 2] === 1, t: r[q + 3], freeParameters: np };
  }

  /** The curve at dose x for the given parameters (s defaults to 1). */
  curve(x, { bottom, top, logEC50, hill, s = 1 }) { return this.#w.curve_at(x, bottom, top, logEC50, hill, s); }

  /**
   * Extra-sum-of-squares F test of a reduced fit (fewer free parameters, for example with shared
   * parameters) against a full one. Returns null if the reduced fit is not nested in the full one.
   */
  compare(full, reduced) {
    if (!full || !reduced || reduced.df <= full.df || full.df <= 0) return null;
    const d1 = reduced.df - full.df, d2 = full.df;
    const F = Math.max(((reduced.rss - full.rss) / d1) / (full.rss / d2), 0);
    return { F, d1, d2, p: this.#w.f_pvalue(F, d1, d2) };
  }

  /** Quantile of Student's t distribution with df degrees of freedom. */
  tQuantile(p, df) { return this.#w.t_q(p, df); }
}
