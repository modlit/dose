//! Dose-response curve fitting: four- and five-parameter logistic models fitted by least squares
//! (Levenberg-Marquardt), with standard errors, confidence intervals and bands, parameters shared
//! across curves, and the t and F distributions needed to test whether curves differ.
//!
//! The model, in the form most lab biologists know from GraphPad Prism, with dose x:
//!
//!   y = bottom + (top - bottom) / (1 + 10^((logXb - log10 x) * hill))^s
//!   logXb = logEC50 + log10(2^(1/s) - 1) / hill
//!
//! so that logEC50 is always the dose giving a response halfway between bottom and top. With s = 1
//! this is the four-parameter logistic (drc's LL.4 with b = -hill, c = bottom, d = top, e = EC50).
//! A dose of zero is allowed: it gives the plateau the curve approaches at low dose.

#[cfg(test)]
mod testdata;

pub const BOTTOM: usize = 0;
pub const TOP: usize = 1;
pub const LOGEC50: usize = 2;
pub const HILL: usize = 3;
pub const ASYM: usize = 4;
pub const NP: usize = 5;
pub const NAMES: [&str; NP] = ["bottom", "top", "logEC50", "hill", "s"];

/// ln(1 + e^z) without overflow
fn softplus(z: f64) -> f64 {
    if z > 30.0 { z + (-z).exp() } else if z < -30.0 { z.exp() } else { z.exp().ln_1p() }
}

/// The curve at dose x for parameters p = [bottom, top, logEC50, hill, s].
pub fn curve(x: f64, p: &[f64; NP]) -> f64 {
    let (b, t, l, h, s) = (p[0], p[1], p[2], p[3], p[4]);
    if x <= 0.0 {
        // log10(0) = -inf: the low-dose plateau
        return if h > 0.0 { b } else if h < 0.0 { t } else { b + (t - b) * 2f64.powf(-s) };
    }
    if h == 0.0 { return b + (t - b) * 2f64.powf(-s); }
    let lxb = l + ((2f64.powf(1.0 / s) - 1.0).log10()) / h;
    let z = (lxb - x.log10()) * h * std::f64::consts::LN_10;
    b + (t - b) * (-s * softplus(z)).exp()
}

// ---------------- least squares ----------------

pub struct Lm {
    pub theta: Vec<f64>,
    pub rss: f64,
    pub jac: Vec<f64>, // n x p, row major, at the solution
    pub iters: usize,
    pub converged: bool,
}

/// Solve A x = b by Gaussian elimination with partial pivoting; None if singular.
fn solve(mut a: Vec<f64>, mut b: Vec<f64>, n: usize) -> Option<Vec<f64>> {
    for c in 0..n {
        let piv = (c..n).max_by(|&i, &j| a[i * n + c].abs().partial_cmp(&a[j * n + c].abs()).unwrap())?;
        if a[piv * n + c].abs() < 1e-300 { return None; }
        if piv != c {
            for k in 0..n { a.swap(c * n + k, piv * n + k); }
            b.swap(c, piv);
        }
        for r in c + 1..n {
            let f = a[r * n + c] / a[c * n + c];
            if f == 0.0 { continue; }
            for k in c..n { a[r * n + k] -= f * a[c * n + k]; }
            b[r] -= f * b[c];
        }
    }
    let mut x = vec![0.0; n];
    for r in (0..n).rev() {
        let mut s = b[r];
        for k in r + 1..n { s -= a[r * n + k] * x[k]; }
        x[r] = s / a[r * n + r];
    }
    Some(x)
}

/// Inverse of a symmetric positive definite matrix (by solving for each column).
pub fn invert(a: &[f64], n: usize) -> Option<Vec<f64>> {
    let mut inv = vec![0.0; n * n];
    for c in 0..n {
        let mut e = vec![0.0; n];
        e[c] = 1.0;
        let col = solve(a.to_vec(), e, n)?;
        for r in 0..n { inv[r * n + c] = col[r]; }
    }
    Some(inv)
}

/// Central-difference Jacobian of the residuals.
fn jacobian(theta: &[f64], n: usize, resid: &dyn Fn(&[f64], &mut [f64]), jac: &mut [f64]) {
    let p = theta.len();
    let mut t = theta.to_vec();
    let mut r1 = vec![0.0; n];
    let mut r2 = vec![0.0; n];
    for j in 0..p {
        let h = 1e-6 * (1.0 + theta[j].abs());
        t[j] = theta[j] + h; resid(&t, &mut r1);
        t[j] = theta[j] - h; resid(&t, &mut r2);
        t[j] = theta[j];
        for i in 0..n { jac[i * p + j] = (r1[i] - r2[i]) / (2.0 * h); }
    }
}

/// Levenberg-Marquardt with Marquardt's diagonal scaling.
pub fn levenberg_marquardt(theta0: &[f64], n: usize, resid: &dyn Fn(&[f64], &mut [f64])) -> Lm {
    let p = theta0.len();
    let mut theta = theta0.to_vec();
    let mut r = vec![0.0; n];
    resid(&theta, &mut r);
    let ss = |r: &[f64]| r.iter().map(|v| v * v).sum::<f64>();
    let mut rss = ss(&r);
    let mut jac = vec![0.0; n * p];
    let mut lambda = 1e-3;
    let mut converged = false;
    let mut iters = 0;
    let mut trial = vec![0.0; n];
    while iters < 1000 {
        iters += 1;
        jacobian(&theta, n, resid, &mut jac);
        let mut a = vec![0.0; p * p];
        let mut g = vec![0.0; p];
        for i in 0..n {
            for j in 0..p {
                let jij = jac[i * p + j];
                g[j] -= jij * r[i];
                for k in j..p { a[j * p + k] += jij * jac[i * p + k]; }
            }
        }
        for j in 0..p { for k in 0..j { a[j * p + k] = a[k * p + j]; } }
        let mut improved = false;
        for _ in 0..30 {
            let mut m = a.clone();
            for j in 0..p { m[j * p + j] += lambda * a[j * p + j].max(1e-12); }
            let Some(d) = solve(m, g.clone(), p) else { lambda *= 10.0; continue };
            let cand: Vec<f64> = theta.iter().zip(&d).map(|(t, d)| t + d).collect();
            resid(&cand, &mut trial);
            let new = ss(&trial);
            if new.is_finite() && new <= rss {
                let small_step = d.iter().zip(&theta).all(|(d, t)| d.abs() <= 1e-10 * (t.abs() + 1e-10));
                let small_gain = rss - new <= 1e-15 * rss.max(1e-300);
                theta = cand;
                r.copy_from_slice(&trial);
                rss = new;
                lambda = (lambda / 3.0).max(1e-15);
                improved = true;
                if small_step || small_gain { converged = true; }
                break;
            }
            lambda *= 4.0;
        }
        if !improved || converged { converged = converged || !improved && lambda > 1e10; break; }
    }
    jacobian(&theta, n, resid, &mut jac);
    Lm { theta, rss, jac, iters, converged }
}

// ---------------- the dose-response problem ----------------

#[derive(Clone)]
pub struct Spec {
    pub ngroups: usize,
    /// Some(value) holds a parameter fixed (for every curve)
    pub fixed: [Option<f64>; NP],
    /// shared across all curves
    pub shared: [bool; NP],
}

impl Spec {
    pub fn four(ngroups: usize) -> Spec { Spec { ngroups, fixed: [None, None, None, None, Some(1.0)], shared: [false; NP] } }

    /// Index of each curve's parameter in the free vector, or None if fixed.
    pub fn layout(&self) -> (Vec<[Option<usize>; NP]>, usize) {
        let mut idx = vec![[None; NP]; self.ngroups];
        let mut k = 0;
        for j in 0..NP {
            if self.fixed[j].is_some() { continue; }
            if self.shared[j] {
                for g in 0..self.ngroups { idx[g][j] = Some(k); }
                k += 1;
            } else {
                for g in 0..self.ngroups { idx[g][j] = Some(k); k += 1; }
            }
        }
        (idx, k)
    }

    pub fn params(&self, idx: &[[Option<usize>; NP]], theta: &[f64], g: usize) -> [f64; NP] {
        let mut p = [0.0; NP];
        for j in 0..NP { p[j] = match idx[g][j] { Some(k) => theta[k], None => self.fixed[j].unwrap() }; }
        p
    }
}

pub struct Fit {
    pub spec: Spec,
    pub params: Vec<[f64; NP]>,
    pub se: Vec<[f64; NP]>,
    pub cov: Vec<f64>, // over the free parameters
    pub idx: Vec<[Option<usize>; NP]>,
    pub theta: Vec<f64>,
    pub rss: f64,
    pub df: usize,
    pub converged: bool,
}

/// Rough starting values for one curve.
fn start(x: &[f64], y: &[f64]) -> [f64; NP] {
    // mean response at each dose
    let mut doses: Vec<f64> = x.to_vec();
    doses.sort_by(|a, b| a.partial_cmp(b).unwrap());
    doses.dedup();
    let means: Vec<f64> = doses.iter().map(|d| {
        let v: Vec<f64> = x.iter().zip(y).filter(|(a, _)| *a == d).map(|(_, b)| *b).collect();
        v.iter().sum::<f64>() / v.len() as f64
    }).collect();
    let lo = means.iter().cloned().fold(f64::INFINITY, f64::min);
    let hi = means.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let rising = means.last().unwrap_or(&0.0) >= means.first().unwrap_or(&0.0);
    // where the means cross halfway
    let mid = 0.5 * (lo + hi);
    let pos: Vec<(f64, f64)> = doses.iter().zip(&means).filter(|(d, _)| **d > 0.0).map(|(d, m)| (d.log10(), *m)).collect();
    let mut l = if pos.is_empty() { 0.0 } else { pos[pos.len() / 2].0 };
    for w in pos.windows(2) {
        let ((x0, y0), (x1, y1)) = (w[0], w[1]);
        if (y0 - mid) * (y1 - mid) <= 0.0 && y1 != y0 { l = x0 + (mid - y0) / (y1 - y0) * (x1 - x0); break; }
    }
    [lo, hi, l, if rising { 1.0 } else { -1.0 }, 1.0]
}

pub fn fit(x: &[f64], y: &[f64], grp: &[usize], spec: &Spec) -> Fit {
    let n = x.len();
    let (idx, np) = spec.layout();
    // starting values: per curve, then averaged for shared parameters
    let starts: Vec<[f64; NP]> = (0..spec.ngroups).map(|g| {
        let xs: Vec<f64> = (0..n).filter(|&i| grp[i] == g).map(|i| x[i]).collect();
        let ys: Vec<f64> = (0..n).filter(|&i| grp[i] == g).map(|i| y[i]).collect();
        if xs.is_empty() { [0.0, 1.0, 0.0, 1.0, 1.0] } else { start(&xs, &ys) }
    }).collect();
    let resid = |theta: &[f64], r: &mut [f64]| {
        let ps: Vec<[f64; NP]> = (0..spec.ngroups).map(|g| spec.params(&idx, theta, g)).collect();
        for i in 0..n { r[i] = curve(x[i], &ps[grp[i]]) - y[i]; }
    };
    // try a few slopes and keep the best
    let mut best: Option<Lm> = None;
    for mag in [1.0, 0.5, 2.0, 4.0] {
        let mut theta0 = vec![0.0; np];
        for j in 0..NP {
            for g in 0..spec.ngroups {
                if let Some(k) = idx[g][j] {
                    let v = if j == HILL { starts[g][j] * mag } else { starts[g][j] };
                    if spec.shared[j] { theta0[k] += v / spec.ngroups as f64; } else { theta0[k] = v; }
                }
            }
        }
        let lm = levenberg_marquardt(&theta0, n, &resid);
        if best.as_ref().map_or(true, |b| lm.rss < b.rss) { best = Some(lm); }
    }
    let lm = best.unwrap();
    let df = n.saturating_sub(np);
    let s2 = if df > 0 { lm.rss / df as f64 } else { f64::NAN };
    let mut a = vec![0.0; np * np];
    for i in 0..n { for j in 0..np { for k in 0..np { a[j * np + k] += lm.jac[i * np + j] * lm.jac[i * np + k]; } } }
    let cov: Vec<f64> = invert(&a, np).map(|m| m.iter().map(|v| v * s2).collect()).unwrap_or(vec![f64::NAN; np * np]);
    let params: Vec<[f64; NP]> = (0..spec.ngroups).map(|g| spec.params(&idx, &lm.theta, g)).collect();
    let se: Vec<[f64; NP]> = (0..spec.ngroups).map(|g| {
        let mut s = [0.0; NP];
        for j in 0..NP { if let Some(k) = idx[g][j] { s[j] = cov[k * np + k].max(0.0).sqrt(); } }
        s
    }).collect();
    Fit { spec: spec.clone(), params, se, cov, idx, theta: lm.theta, rss: lm.rss, df, converged: lm.converged }
}

impl Fit {
    /// Fitted value and its standard error (delta method) for curve g at dose x.
    pub fn predict(&self, g: usize, x: f64) -> (f64, f64) {
        let np = self.theta.len();
        let f = curve(x, &self.params[g]);
        let mut grad = vec![0.0; np];
        let mut t = self.theta.clone();
        for k in 0..np {
            if !self.idx[g].iter().any(|i| *i == Some(k)) { continue; }
            let h = 1e-6 * (1.0 + self.theta[k].abs());
            t[k] = self.theta[k] + h;
            let up = curve(x, &self.spec.params(&self.idx, &t, g));
            t[k] = self.theta[k] - h;
            let dn = curve(x, &self.spec.params(&self.idx, &t, g));
            t[k] = self.theta[k];
            grad[k] = (up - dn) / (2.0 * h);
        }
        let mut v = 0.0;
        for i in 0..np { for j in 0..np { v += grad[i] * self.cov[i * np + j] * grad[j]; } }
        (f, v.max(0.0).sqrt())
    }
}

// ---------------- distributions ----------------

pub fn ln_gamma(x: f64) -> f64 {
    // Lanczos approximation, g = 7
    const C: [f64; 9] = [0.999_999_999_999_809_9, 676.520_368_121_885_1, -1_259.139_216_722_402_8,
        771.323_428_777_653_1, -176.615_029_162_140_6, 12.507_343_278_686_905,
        -0.138_571_095_265_720_12, 9.984_369_578_019_572e-6, 1.505_632_735_149_311_6e-7];
    if x < 0.5 { return (std::f64::consts::PI / (std::f64::consts::PI * x).sin()).ln() - ln_gamma(1.0 - x); }
    let x = x - 1.0;
    let mut a = C[0];
    let t = x + 7.5;
    for (i, c) in C.iter().enumerate().skip(1) { a += c / (x + i as f64); }
    0.5 * (2.0 * std::f64::consts::PI).ln() + (x + 0.5) * t.ln() - t + a.ln()
}

/// Regularised incomplete beta function I_x(a, b), by continued fraction.
pub fn beta_inc(a: f64, b: f64, x: f64) -> f64 {
    if x <= 0.0 { return 0.0; }
    if x >= 1.0 { return 1.0; }
    let front = (ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a * x.ln() + b * (1.0 - x).ln()).exp();
    if x > (a + 1.0) / (a + b + 2.0) { return 1.0 - beta_inc(b, a, 1.0 - x); }
    // Lentz's method
    let tiny = 1e-300;
    let (mut c, mut d) = (1.0, 1.0 - (a + b) * x / (a + 1.0));
    if d.abs() < tiny { d = tiny; }
    d = 1.0 / d;
    let mut h = d;
    for m in 1..500 {
        let m = m as f64;
        let num = m * (b - m) * x / ((a + 2.0 * m - 1.0) * (a + 2.0 * m));
        d = 1.0 + num * d; if d.abs() < tiny { d = tiny; } d = 1.0 / d;
        c = 1.0 + num / c; if c.abs() < tiny { c = tiny; }
        h *= d * c;
        let num = -(a + m) * (a + b + m) * x / ((a + 2.0 * m) * (a + 2.0 * m + 1.0));
        d = 1.0 + num * d; if d.abs() < tiny { d = tiny; } d = 1.0 / d;
        c = 1.0 + num / c; if c.abs() < tiny { c = tiny; }
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < 1e-15 { break; }
    }
    front * h / a
}

/// P(T <= t) for Student's t with df degrees of freedom.
pub fn t_cdf(t: f64, df: f64) -> f64 {
    let tail = 0.5 * beta_inc(0.5 * df, 0.5, df / (df + t * t));
    if t >= 0.0 { 1.0 - tail } else { tail }
}

/// Quantile of Student's t (p > 0.5), by bisection.
pub fn t_quantile(p: f64, df: f64) -> f64 {
    let (mut lo, mut hi) = (0.0, 1e4);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if t_cdf(mid, df) < p { lo = mid; } else { hi = mid; }
    }
    0.5 * (lo + hi)
}

/// P(F > f) for the F distribution with (d1, d2) degrees of freedom.
pub fn f_sf(f: f64, d1: f64, d2: f64) -> f64 {
    if f <= 0.0 { return 1.0; }
    beta_inc(0.5 * d2, 0.5 * d1, d2 / (d2 + d1 * f))
}

// ---------------- WebAssembly interface ----------------
//
// The page writes x, y and group into buffers from alloc(), calls fit_curves(), and reads results
// from result() and band().
//
// It is compiled only for wasm32, so a native build of the crate exports no unmangled symbols.
#[cfg(target_arch = "wasm32")]
mod wasm {
use super::*;

struct App { fit: Option<Fit>, out: Vec<f64>, band: Vec<f64> }
static mut APP: App = App { fit: None, out: Vec::new(), band: Vec::new() };
#[allow(static_mut_refs)]
fn app() -> &'static mut App { unsafe { &mut APP } }

#[no_mangle]
pub extern "C" fn alloc(n: usize) -> *mut f64 {
    let mut v = vec![0.0f64; n];
    let p = v.as_mut_ptr();
    std::mem::forget(v);
    p
}

/// Fit. fixmask bit j holds parameter j at fixvals[j]; sharemask bit j shares it across curves.
/// Returns the number of free parameters, or 0 if there is too little data.
#[no_mangle]
pub extern "C" fn fit_curves(px: *const f64, py: *const f64, pg: *const f64, n: usize, ngroups: usize,
                             fixmask: u32, pfix: *const f64, sharemask: u32, npts: usize) -> usize {
    let (x, y, g, fv) = unsafe {
        (std::slice::from_raw_parts(px, n), std::slice::from_raw_parts(py, n),
         std::slice::from_raw_parts(pg, n), std::slice::from_raw_parts(pfix, NP))
    };
    let grp: Vec<usize> = g.iter().map(|v| *v as usize).collect();
    let mut spec = Spec { ngroups, fixed: [None; NP], shared: [false; NP] };
    for j in 0..NP {
        if fixmask & (1 << j) != 0 { spec.fixed[j] = Some(fv[j]); }
        spec.shared[j] = sharemask & (1 << j) != 0;
    }
    let (_, np) = spec.layout();
    if n <= np { app().fit = None; return 0; }
    let f = fit(x, y, &grp, &spec);
    let t = t_quantile(0.975, f.df as f64);
    // per curve: value, se, lower, upper for each parameter; then rss, n, r2
    let a = app();
    a.out.clear();
    for gi in 0..ngroups {
        for j in 0..NP {
            let (v, s) = (f.params[gi][j], f.se[gi][j]);
            a.out.extend([v, s, v - t * s, v + t * s]);
        }
        let ids: Vec<usize> = (0..n).filter(|&i| grp[i] == gi).collect();
        let rss: f64 = ids.iter().map(|&i| (curve(x[i], &f.params[gi]) - y[i]).powi(2)).sum();
        let mean = ids.iter().map(|&i| y[i]).sum::<f64>() / ids.len().max(1) as f64;
        let tss: f64 = ids.iter().map(|&i| (y[i] - mean).powi(2)).sum();
        a.out.extend([rss, ids.len() as f64, 1.0 - rss / tss]);
    }
    a.out.extend([f.rss, f.df as f64, if f.converged { 1.0 } else { 0.0 }, t]);
    // curves with 95% confidence bands, over the dose range on a log scale
    let pos: Vec<f64> = x.iter().cloned().filter(|v| *v > 0.0).collect();
    let lo = pos.iter().cloned().fold(f64::INFINITY, f64::min).log10() - 0.5;
    let hi = pos.iter().cloned().fold(f64::NEG_INFINITY, f64::max).log10() + 0.5;
    a.band.clear();
    for gi in 0..ngroups {
        for k in 0..npts {
            let lx = lo + (hi - lo) * k as f64 / (npts - 1) as f64;
            let (v, s) = f.predict(gi, 10f64.powf(lx));
            a.band.extend([lx, v, v - t * s, v + t * s]);
        }
    }
    a.fit = Some(f);
    np
}
#[no_mangle] pub extern "C" fn result() -> *const f64 { app().out.as_ptr() }
#[no_mangle] pub extern "C" fn band() -> *const f64 { app().band.as_ptr() }
#[no_mangle] pub extern "C" fn rss() -> f64 { app().fit.as_ref().map_or(f64::NAN, |f| f.rss) }
#[no_mangle] pub extern "C" fn df() -> f64 { app().fit.as_ref().map_or(f64::NAN, |f| f.df as f64) }
#[no_mangle] pub extern "C" fn f_pvalue(f: f64, d1: f64, d2: f64) -> f64 { f_sf(f, d1, d2) }
#[no_mangle] pub extern "C" fn t_q(p: f64, d: f64) -> f64 { t_quantile(p, d) }
#[no_mangle] pub extern "C" fn curve_at(x: f64, b: f64, t: f64, l: f64, h: f64, s: f64) -> f64 { curve(x, &[b, t, l, h, s]) }
}

#[cfg(test)]
mod tests {
    use super::*;
    use testdata::*;

    fn close(a: f64, b: f64, rel: f64) -> bool { (a - b).abs() <= rel * b.abs().max(1e-12) }

    #[test]
    fn ryegrass_matches_reference() {
        // SciPy least squares on the same model; identical to drc's LL.4 (b 2.982, c 0.481, d 7.793, e 3.058)
        let g = vec![0; RYEGRASS_CONC.len()];
        let f = fit(&RYEGRASS_CONC, &RYEGRASS_ROOTL, &g, &Spec::four(1));
        let want = [0.48140994, 7.79296233, 0.48543111, -2.98222865];
        let se = [0.20950605, 0.18973326, 0.02639165, 0.45842883];
        for j in 0..4 {
            assert!(close(f.params[0][j], want[j], 1e-6), "{} {} vs {}", NAMES[j], f.params[0][j], want[j]);
            assert!(close(f.se[0][j], se[j], 1e-4), "se {} {} vs {}", NAMES[j], f.se[0][j], se[j]);
        }
        assert!(close(f.rss, 5.400214627771515, 1e-8));
        assert_eq!(f.df, 20);
        assert!(f.converged);
    }

    #[test]
    fn two_herbicides_fitted_separately_and_with_shared_plateaus() {
        let sep = fit(&SALBA_DOSE, &SALBA_DRY, &SALBA_GROUP, &Spec::four(2));
        let benta = [0.6817503844006306, 3.8062837784027463, 1.4663458017032096, -5.125359371885699];
        let glyph = [0.89183252, 3.87586774, 1.7927281, -2.71614318];
        for j in 0..4 {
            assert!(close(sep.params[0][j], benta[j], 1e-5), "bentazone {}", NAMES[j]);
            assert!(close(sep.params[1][j], glyph[j], 1e-5), "glyphosate {}", NAMES[j]);
        }
        assert!(close(sep.rss, 3.810498238119365 + 4.537435672669468, 1e-8));
        // drc's documented model: bottom and top shared
        let mut spec = Spec::four(2);
        spec.shared[BOTTOM] = true;
        spec.shared[TOP] = true;
        let sh = fit(&SALBA_DOSE, &SALBA_DRY, &SALBA_GROUP, &spec);
        let q = [0.7164517414858618, 3.8543751749600075, 1.4569485332979952, -5.058356607037784, 1.8256405702780703, -2.3854461359165366];
        let qse = [0.08671225352363726, 0.07600822814257119, 0.03108701059978132, 1.0163654002480917, 0.03886837495196356, 0.43710808826693814];
        let got = [sh.params[0][0], sh.params[0][1], sh.params[0][2], sh.params[0][3], sh.params[1][2], sh.params[1][3]];
        let gse = [sh.se[0][0], sh.se[0][1], sh.se[0][2], sh.se[0][3], sh.se[1][2], sh.se[1][3]];
        for k in 0..6 {
            assert!(close(got[k], q[k], 1e-5), "shared {k}: {} vs {}", got[k], q[k]);
            assert!(close(gse[k], qse[k], 1e-3), "shared se {k}: {} vs {}", gse[k], qse[k]);
        }
        assert_eq!(sh.df, 62);
        // extra sum of squares F test: do the plateaus differ?
        let f = ((sh.rss - sep.rss) / (sh.df - sep.df) as f64) / (sep.rss / sep.df as f64);
        assert!(close(f, 0.5874449420236413, 1e-5), "F {f}");
        assert!(close(f_sf(f, 2.0, 60.0), 0.5589096690666342, 1e-5));
    }

    #[test]
    fn nist_rat43_certified_values() {
        // y = b1 / (1 + exp(b2 - b3 x))^(1/b4): NIST rates this problem "higher difficulty"
        let certified = [6.9964151270E+02, 5.2771253025E+00, 7.5962938329E-01, 1.2792483859E+00];
        let sd = [1.6302297817E+01, 2.0828735829E+00, 1.9566123451E-01, 6.8761936385E-01];
        let resid = |b: &[f64], r: &mut [f64]| {
            for i in 0..RAT43_X.len() { r[i] = b[0] / (1.0 + (b[1] - b[2] * RAT43_X[i]).exp()).powf(1.0 / b[3]) - RAT43_Y[i]; }
        };
        for start in [[100.0, 10.0, 1.0, 1.0], [700.0, 5.0, 0.75, 1.3]] {
            let lm = levenberg_marquardt(&start, RAT43_X.len(), &resid);
            for k in 0..4 { assert!(close(lm.theta[k], certified[k], 1e-6), "start {start:?} b{} = {} vs {}", k + 1, lm.theta[k], certified[k]); }
            assert!(close(lm.rss, 8.7864049080E+03, 1e-9));
            let n = RAT43_X.len();
            let mut a = vec![0.0; 16];
            for i in 0..n { for j in 0..4 { for k in 0..4 { a[j * 4 + k] += lm.jac[i * 4 + j] * lm.jac[i * 4 + k]; } } }
            let inv = invert(&a, 4).unwrap();
            for k in 0..4 { assert!(close((lm.rss / (n - 4) as f64 * inv[k * 4 + k]).sqrt(), sd[k], 1e-4)); }
        }
    }

    #[test]
    fn distributions_match_scipy() {
        for (d, t) in [(1.0, 12.706204736174694), (2.0, 4.302652729749462), (5.0, 2.5705818356363146),
                       (10.0, 2.228138851986274), (20.0, 2.085963447265864), (60.0, 2.0002978220142604)] {
            assert!(close(t_quantile(0.975, d), t, 1e-9), "t {d}");
        }
        for (f, a, b, p) in [(0.5, 1.0, 10.0, 0.4956475043831199), (3.0, 2.0, 20.0, 0.07253815028640571),
                             (10.0, 1.0, 60.0, 0.002455742015073769), (1.0, 4.0, 4.0, 0.5)] {
            assert!(close(f_sf(f, a, b), p, 1e-9), "F {f} {a} {b}: {}", f_sf(f, a, b));
        }
    }

    #[test]
    fn five_parameter_curve_keeps_ec50_at_half_response() {
        for s in [0.3, 1.0, 2.5] {
            let p = [10.0, 110.0, -6.0, 1.3, s];
            let y = curve(1e-6, &p);
            assert!((y - 60.0).abs() < 1e-9, "s {s}: {y}");
        }
        // and a 5PL fit recovers a known asymmetric curve
        let truth = [5.0, 95.0, -7.0, 1.1, 0.4];
        let x: Vec<f64> = (0..12).map(|k| 10f64.powf(-10.0 + 0.5 * k as f64)).collect();
        let y: Vec<f64> = x.iter().map(|v| curve(*v, &truth)).collect();
        let mut spec = Spec::four(1);
        spec.fixed[ASYM] = None;
        let f = fit(&x, &y, &vec![0; x.len()], &spec);
        for j in 0..NP { assert!(close(f.params[0][j], truth[j], 1e-4), "{} {} vs {}", NAMES[j], f.params[0][j], truth[j]); }
    }
}
