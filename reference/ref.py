import json, numpy as np
from scipy.optimize import least_squares
from scipy import stats
D = json.load(open('datasets.json'))
def f4(p, x):  # bottom, top, logEC50, hill  (Prism "log(agonist) vs response, variable slope", x in dose units)
    b, t, l, h = p
    with np.errstate(divide='ignore', over='ignore'):
        lx = np.where(x > 0, np.log10(np.where(x > 0, x, 1)), -np.inf)
        return b + (t - b) / (1 + 10 ** ((l - lx) * h))
def fit(x, y, p0):
    r = least_squares(lambda p: f4(p, x) - y, p0, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=20000)
    J = r.jac; rss = float(np.sum(r.fun**2)); df = len(y) - len(p0)
    cov = rss / df * np.linalg.inv(J.T @ J)
    return r.x, np.sqrt(np.diag(cov)), rss, df
out = {}
x = np.array(D['ryegrass']['conc']); y = np.array(D['ryegrass']['rootl'])
p, se, rss, df = fit(x, y, [0.5, 8, 0.5, -3])
out['ryegrass'] = dict(p=p.tolist(), se=se.tolist(), rss=rss, df=df)
print('ryegrass  bottom top logEC50 hill', p, 'SE', se, 'EC50', 10**p[2], 'RSS', rss)
print('  drc-equivalent b,c,d,e =', -p[3], p[0], p[1], 10**p[2])
sa = D['S.alba']; X = np.array(sa['Dose'], float); Y = np.array(sa['DryMatter']); H = np.array(sa['Herbicide'])
sep = {}
for h in ['Bentazone', 'Glyphosate']:
    m = H == h; p, se, rss, df = fit(X[m], Y[m], [0.5, 4, 1.5, -2]); sep[h] = dict(p=p.tolist(), se=se.tolist(), rss=rss, df=df)
    print(h, p, se, 'EC50', 10**p[2], 'rss', rss)
out['S.alba_separate'] = sep
# shared bottom/top/hill? test: shared logEC50 (others separate) vs all separate
g = (H == 'Glyphosate').astype(int)
def joint(q):  # [b0,t0,h0, b1,t1,h1, logEC50]
    pa = [q[0], q[1], q[6], q[2]]; pb = [q[3], q[4], q[6], q[5]]
    return np.where(g == 0, f4(pa, X), f4(pb, X)) - Y
r = least_squares(joint, [0.5,4,-2, 0.5,4,-2, 1.5], method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=20000)
rss_shared = float(np.sum(r.fun**2)); df_shared = len(Y) - 7
rss_sep = sep['Bentazone']['rss'] + sep['Glyphosate']['rss']; df_sep = len(Y) - 8
F = ((rss_shared - rss_sep) / (df_shared - df_sep)) / (rss_sep / df_sep); pv = stats.f.sf(F, df_shared - df_sep, df_sep)
print('shared logEC50', r.x, 'rss', rss_shared, 'F', F, 'p', pv)
out['S.alba_shared_ec50'] = dict(q=r.x.tolist(), rss=rss_shared, df=df_shared, F=F, p=pv, rss_sep=rss_sep, df_sep=df_sep)
out['t975'] = {str(d): stats.t.ppf(0.975, d) for d in [1, 2, 5, 10, 20, 30, 60]}
out['fsf'] = [[F_, a, b, stats.f.sf(F_, a, b)] for F_, a, b in [(0.5, 1, 10), (3.0, 2, 20), (10.0, 1, 60), (1.0, 4, 4)]]
json.dump(out, open('reference.json', 'w'), indent=1)
# drc's documented S.alba model: shared bottom and top, separate slope and EC50
def joint2(q):  # [bottom, top, l0, h0, l1, h1]
    pa = [q[0], q[1], q[2], q[3]]; pb = [q[0], q[1], q[4], q[5]]
    return np.where(g == 0, f4(pa, X), f4(pb, X)) - Y
r2 = least_squares(joint2, [0.5, 4, 1.5, -2, 1.8, -2], method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=20000)
J = r2.jac; rss2 = float(np.sum(r2.fun**2)); df2 = len(Y) - 6
se2 = np.sqrt(np.diag(rss2 / df2 * np.linalg.inv(J.T @ J)))
F2 = ((rss2 - rss_sep) / (df2 - df_sep)) / (rss_sep / df_sep); p2 = stats.f.sf(F2, df2 - df_sep, df_sep)
print('shared bottom/top', r2.x, se2, 'rss', rss2, 'F vs separate', F2, 'p', p2)
print('  drc-equivalent: b', -r2.x[3], -r2.x[5], 'c', r2.x[0], 'd', r2.x[1], 'e', 10**r2.x[2], 10**r2.x[4])
out['S.alba_shared_bt'] = dict(q=r2.x.tolist(), se=se2.tolist(), rss=rss2, df=df2, F=F2, p=p2)
json.dump(out, open('reference.json', 'w'), indent=1)
