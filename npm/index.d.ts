export type Param = 'bottom' | 'top' | 'logEC50' | 'hill' | 's';
export const PARAMS: readonly Param[];

export interface Estimate { value: number; se: number; lower: number; upper: number }
export interface BandPoint { logDose: number; fit: number; lower: number; upper: number }
export interface Curve { params: Record<Param, Estimate>; rss: number; n: number; r2: number; band: BandPoint[] }
export interface Fit { curves: Curve[]; rss: number; df: number; converged: boolean; t: number; freeParameters: number }

export interface FitData { x: ArrayLike<number>; y: ArrayLike<number>; group?: ArrayLike<number> }
export interface FitOptions {
  /** 4 holds s at 1 (the default); 5 fits it. */
  model?: 4 | 5;
  fixed?: Partial<Record<Param, number>>;
  /** Parameters common to all curves. */
  shared?: Param[];
  /** Points in each confidence band (default 100). */
  points?: number;
}

export class Dose {
  private constructor();
  fit(data: FitData, options?: FitOptions): Fit | null;
  curve(x: number, params: { bottom: number; top: number; logEC50: number; hill: number; s?: number }): number;
  compare(full: Fit | null, reduced: Fit | null): { F: number; d1: number; d2: number; p: number } | null;
  tQuantile(p: number, df: number): number;
}

export function load(source?: string | URL | Response | ArrayBuffer | ArrayBufferView | WebAssembly.Module): Promise<Dose>;
