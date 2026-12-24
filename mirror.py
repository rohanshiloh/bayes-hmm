"""mirror.py - bhmm.q in NumPy, draw for draw, on the same random stream.

    python3 mirror.py            every lab; or name some:  python3 mirror.py A1 B2
    q dump.q                     the same from q, compared with bench/expected/*.csv

hmm_mirror.py is hmm-portfolio's mirror.py, unchanged. Chains are run side by side (one Rng each), which changes
the speed and not the numbers. Rounding does not build up along a chain: each sweep's parameters depend on the
last sweep only through a path of whole numbers. Needs numpy only.
"""
import math, os, sys, time
import numpy as np
import hmm_mirror as hm
from hmm_mirror import Rng, YR, N, TIN, qt
HERE = os.path.dirname(os.path.abspath(__file__)); BENCH = os.path.join(HERE, "bench"); STAY = 19

# ---------- exact draws, no rejection ----------
def gam(g, a):
    a = np.asarray(a).ravel(); return -np.add.reduceat(np.log(g.u(int(a.sum()))), np.r_[0, np.cumsum(a)[:-1]])
def chi2(g, v): x = 2 * gam(g, v // 2); z = g.nrm(len(v)); return x + (v % 2) * z * z

def prior(n, K, stay=STAY):
    C = .25 * .25 / 252 * (.3 + .7 * np.eye(n))
    return dict(m=np.full(n, .06 / 252), k=125., nu=n + 11, S=10 * C, al=1 + (stay - 1) * np.eye(K, dtype=int))

# ---------- one sweep, over D chains at once ----------
def loglik(P, r):
    if "nu" in P: return tloglik(P, r)
    n = r.shape[1]; out = np.empty((len(r), len(P["mu"])))
    for k in range(out.shape[1]):
        d = r - P["mu"][k]; Si = np.linalg.inv(P["S"][k])
        out[:, k] = -.5 * (n * math.log(2 * math.pi) + 2 * np.log(np.diag(np.linalg.cholesky(P["S"][k]))).sum() + ((d @ Si) * d).sum(1))
    return out
def forward(pi, A, L):
    """L: T x D x K, A: D x K x K. Returns the filter, and each chain's log-likelihood"""
    mx = L.max(2); B = np.exp(L - mx[:, :, None]); al = np.empty_like(B); c = np.empty(mx.shape)
    a = pi * B[0]; c[0] = a.sum(1); al[0] = a = a / c[0][:, None]
    for t in range(1, len(L)):
        a = (a[:, None, :] @ A)[:, 0] * B[t]; s = a.sum(1); a = a / s[:, None]; al[t] = a; c[t] = s
    return al, np.log(c).sum(0) + mx.sum(0)
def pick(w, u): c = np.cumsum(w, -1); return (c[..., :-1] < (u * c[..., -1])[..., None]).sum(-1)
def paths(gs, pi, A, L):
    T, D, K = L.shape; U = np.array([g.u(T) for g in gs]).T
    if K == 1: return np.zeros((T, D), int)
    al, _ = forward(pi, A, L); J = np.stack([pick(al * A[None, :, :, j], U) for j in range(K)], -1)
    s = np.empty((T, D), int); s[-1] = pick(al[-1], U[-1]); d = np.arange(D)
    for t in range(T - 2, -1, -1): s[t] = J[t, d, s[t + 1]]
    return s
def trans(g, al, s):
    K = len(al); c = np.bincount(K * s[:-1] + s[1:], minlength=K * K).reshape(K, K); x = gam(g, al + c).reshape(K, K)
    return x / x.sum(1)[:, None]
def post(pr, x):
    k = pr["k"] + len(x); m = (pr["k"] * pr["m"] + x.sum(0)) / k
    return dict(m=m, k=k, nu=pr["nu"] + len(x), S=pr["S"] + x.T @ x + pr["k"] * np.outer(pr["m"], pr["m"]) - k * np.outer(m, m))
def niw(g, po):
    n = len(po["m"]); d = np.sqrt(chi2(g, po["nu"] - np.arange(n))); M = np.diag(d); M[np.tril_indices(n, -1)] = g.nrm(n * (n - 1) // 2)
    Z = np.linalg.cholesky(po["S"]) @ np.linalg.inv(M).T; return po["m"] + Z @ g.nrm(n) / math.sqrt(po["k"]), Z @ Z.T
def sweeps(gs, prs, rs, Ps):
    L = np.stack([loglik(P, r) for P, r in zip(Ps, rs)], 1)
    S = paths(gs, Ps[0]["pi"], np.array([P["A"] for P in Ps]), L); out = []
    for d, (g, pr, r, P) in enumerate(zip(gs, prs, rs, Ps)):
        s = S[:, d]; A = trans(g, pr["al"], s); q = [niw(g, post(pr, r[s == k])) for k in range(len(P["pi"]))]
        out.append(dict(pi=P["pi"], A=A, mu=np.array([a for a, _ in q]), S=np.array([b for _, b in q]), s=s))
    return out
def init(r, q):
    a = np.abs(r.mean(1)); srt = np.sort(a); K = 1 + len(q)
    # French's returns have two decimals, so days tie at the cut. q's > treats floats within 2^-43 as equal; NumPy's does not
    g = sum(((a > srt[int(math.floor(z * len(a)))] * (1 + 1e-12)).astype(int) for z in q), np.zeros(len(a), int))
    mu, S = [], []
    for k in range(K):
        x = r[g == k]; mu.append(x.mean(0)); d = x - mu[-1]; S.append(d.T @ d / len(x) + 1e-12 * np.eye(r.shape[1]))
    off = .05 / max(K - 1, 1); A = np.ones((1, 1)) if K == 1 else off + (.95 - off) * np.eye(K)
    return dict(pi=np.full(K, 1 / K), A=A, mu=np.array(mu), S=np.array(S), s=g)
def order(P):
    o = np.argsort([np.trace(S) for S in P["S"]] * (P["nu"] / (P["nu"] - 2) if "nu" in P else np.ones(len(P["pi"]))), kind="stable")
    if "nu" in P: P = dict(P, S=P["S"]); return dict(pi=P["pi"][o], A=P["A"][np.ix_(o, o)], mu=P["mu"][o], S=P["S"][o], nu=P["nu"][o], s=np.argsort(o)[P["s"]])
    return dict(pi=P["pi"][o], A=P["A"][np.ix_(o, o)], mu=P["mu"][o], S=P["S"][o], s=np.argsort(o)[P["s"]])
def run(gs, prs, rs, Ps, n, b, f):
    """n sweeps of every chain; f(draw, sorted) kept after b. Returns one list per chain."""
    out = [[] for _ in gs]
    for i in range(n):
        Ps = sweeps(gs, prs, rs, Ps)
        if i >= b: [o.append(f(order(P))) for o, P in zip(out, Ps)]
    return out
def summ(P):
    w = np.full(P["mu"].shape[1], 1 / P["mu"].shape[1])
    return np.r_[np.diag(P["A"]), np.sqrt(YR * np.array([w @ S @ w for S in P["S"]])), YR * P["mu"] @ w]

# ---------- diagnostics: .mc.ess and .mc.rhatSplit ----------
def ess(x):
    n = len(x); x = x - x.mean(); v = x @ x; t = 0.
    for k in range(1, min(200, n - 1) + 1):
        r = x[k:] @ x[:-k] / v
        if r <= 0: break
        t += r
    return n / (1 + 2 * t)
def rhat(ch):
    h = ch.shape[1] // 2; c = np.r_[ch[:, :h], ch[:, -h:]]; W = c.var(1, ddof=1).mean(); B = h * c.mean(1).var(ddof=1)
    return math.sqrt(((h - 1) / h * W + B / h) / W)

# ---------- Lab A2: two free numbers, sampled ----------
def vrun(g, x, a, sw, v, n):
    d = (x - x.mean()) ** 2; out = []; T = len(x); la = np.array([[[a, 1 - a], [1 - a, a]]])
    for _ in range(n):
        L = -.5 * (math.log(2 * math.pi) + np.log(v) + d[:, None] / v)
        s = paths([g], np.array([.5, .5]), la, L[:, None, :])[:, 0]
        v = (4 * d.mean() + np.array([d[s == k].sum() for k in (0, 1)])) / chi2(g, 4 + np.bincount(s, minlength=2))
        if sw and g.u(1)[0] < .5: v = v[::-1]
        out.append(v)
    return np.array(out)

E = []
def put(k, v, tol=1e-6): E.append((k, float(v) + 0., tol)); print(f"{k:18s} {v:.6g}")
def csv(name, cols, rows):
    with open(os.path.join(BENCH, name + ".csv"), "w") as f:
        f.write(",".join(cols) + "\n"); f.writelines(",".join(x if isinstance(x, str) else repr(float(x)) for x in r) + "\n" for r in rows)

PN = ["a00", "a11", "vol0", "vol1", "mean0", "mean1"]
def truth(): return np.r_[np.diag(hm.TA), [hm.eqw(dict(mu=hm.MU / YR, S=hm.SIG / YR), k)[1] for k in (0, 1)], [hm.eqw(dict(mu=hm.MU / YR, S=hm.SIG / YR), k)[0] for k in (0, 1)]]
def a1(WR, NS=1200, NB=200, NW=20):
    """twenty worlds, 90% intervals against the truth"""
    rs = [r for _, r in WR]; gs = [Rng(500 + w) for w in range(NW)]
    f = lambda P: np.r_[summ(P), np.sqrt(YR * np.array([np.diag(S) for S in P["S"]])).ravel(), YR * P["mu"].ravel(), P["s"].mean()]
    s1 = [np.zeros(TIN) for _ in rs]; S0 = []
    def keep(P, d):
        s1[d] += P["s"]
        if d == 0: S0.append(P["s"])
        return f(P)
    Ps = [init(r, [.8]) for r in rs]; pr = prior(N, 2); X = [[] for _ in rs]
    for i in range(NS):
        Ps = sweeps(gs, [pr] * NW, rs, Ps)
        if i >= NB: [X[d].append(keep(order(P), d)) for d, P in enumerate(Ps)]
    X = np.array(X); M = NS - NB
    tr = np.r_[truth(), np.sqrt(np.array([np.diag(S) for S in hm.SIG])).ravel(), hm.MU.ravel()]
    lo, hi = np.moveaxis(np.array([qt([.05, .95], x[:, :46]) for x in X]), 1, 0); inn = (lo <= tr) & (tr <= hi)
    for j, p in enumerate(PN): put(f"a1.cov.{p}", inn[:, j].mean(), 0)
    put("a1.cov.nameVol0", inn[:, 6:16].mean(), 0); put("a1.cov.nameVol1", inn[:, 16:26].mean(), 0)
    put("a1.cov.nameMean0", inn[:, 26:36].mean(), 0); put("a1.cov.nameMean1", inn[:, 36:46].mean(), 0)
    P0, _ = hm.em(rs[0]); em = np.r_[np.diag(P0["A"]), [hm.eqw(P0, k)[1] for k in (0, 1)], [hm.eqw(P0, k)[0] for k in (0, 1)]]
    for j, p in enumerate(PN):
        put(f"a1.{p}.em", em[j]); put(f"a1.{p}.mean", X[0][:, j].mean()); put(f"a1.{p}.lo", lo[0, j]); put(f"a1.{p}.hi", hi[0, j])
    for j in (0, 1):
        b = qt([.05, .5, .95], 1 / (1 - X[0][:, j])); put(f"a1.dur{j}.em", 1 / (1 - em[j]), 1e-3); [put(f"a1.dur{j}.{t}", v, 1e-3) for t, v in zip(("lo", "med", "hi"), b)]
    acc = [((s1[w] / M > .5) == WR[w][0]).mean() for w in range(NW)]; put("a1.acc", np.mean(acc), 0); put("a1.acc0", acc[0], 0)
    b = qt([.05, .95], X[0][:, 46]); put("a1.share.lo", b[0], 0); put("a1.share.hi", b[1], 0); put("a1.share.true", WR[0][0].mean(), 0)
    csv("a1_worlds", ["world", "param", "truth", "mean", "lo", "hi"], [(str(w), p, tr[j], X[w][:, j].mean(), lo[w, j], hi[w, j]) for w in range(NW) for j, p in enumerate(PN)])
    csv("a1_draws", PN + ["share"], [np.r_[x[:6], x[46]] for x in X[0]])
    st = WR[0][0]; sw = np.where((st[1:] == 1) & (st[:-1] == 0))[0] + 1; ix = np.arange(200) + sw[sw > 300][0] - 60; S0 = np.array(S0)   # a cloud of paths
    csv("a1_paths", ["day", "state", "p"] + [f"d{i}" for i in range(8)], [(i, st[i], S0[:, i].mean(), *S0[125 * np.arange(8), i]) for i in ix])
def a2(WR, n=2000):
    """do the two summits of Lab A4 get visited? Longer samples deepen the pass between them"""
    x = WR[0][1].mean(1); rows = []
    for T in (125, 250, 500, 1000, 2520):
        y = x[:T]; v0 = y.var() * np.array([.5, 1.5])
        for sw in (0, 1):
            V = vrun(Rng(700 + T), y, .98, sw, v0, n); q = np.sqrt(YR * V); top = q[:, 0] > q[:, 1]
            sv = np.sort(q, 1); fl = (np.diff(top.astype(int)) != 0).sum(); tag = f"{T}.{'swap' if sw else 'plain'}"
            put(f"a2.flips.{tag}", fl, 0); put(f"a2.top.{tag}", top.mean(), 0); put(f"a2.m0.{tag}", q[:, 0].mean()); put(f"a2.m1.{tag}", q[:, 1].mean())
            put(f"a2.lo.{tag}", sv[:, 0].mean()); put(f"a2.hi.{tag}", sv[:, 1].mean()); rows += [(str(T), str(sw), i, *z) for i, z in enumerate(q)]
        vb = np.array([y.std()]); k = qt([.5], np.sqrt(np.sort(V, 1)))[0]
        put(f"a2.gap.{T}", hm.ll2(y, .98, k[:1], k[1:])[0] - hm.ll2(y, .98, vb, vb)[0], 1e-5)
    csv("a2_draws", ["days", "swap", "draw", "s0", "s1"], rows)
def a3(WR, NS=2000, NB=500):
    """four chains from four starts; then the prior's stickiness"""
    r = WR[0][1]; X = np.array(run([Rng(900 + c) for c in range(4)], [prior(N, 2)] * 4, [r] * 4, [init(r, [q]) for q in (.5, .7, .8, .95)], NS, NB, summ))
    for j, p in enumerate(PN): put(f"a3.ess.{p}", sum(ess(c) for c in X[:, :, j]), 1e-2); put(f"a3.rhat.{p}", rhat(X[:, :, j]))
    csv("a3_chains", ["chain", "draw"] + PN, [(str(c), i, *X[c, i]) for c in range(4) for i in range(0, NS - NB, 5)])
    ST = (1, 19, 199, 1999); Y = np.array(run([Rng(950 + c) for c in range(4)], [prior(N, 2, s) for s in ST], [r] * 4, [init(r, [.8])] * 4, NS, NB, summ)); rows = []
    for c, s in enumerate(ST):
        for j in (0, 1):
            b = qt([.05, .5, .95], 1 / (1 - Y[c][:, j])); e = ess(Y[c][:, j]); rows.append((str(s), str(j), *b, e))
            put(f"a3.dur{j}.{s}", b[1], 1e-3); put(f"a3.durlo{j}.{s}", b[0], 1e-3); put(f"a3.durhi{j}.{s}", b[2], 1e-3); put(f"a3.essA{j}.{s}", e, 1e-2)
    csv("a3_sticky", ["stay", "regime", "lo", "med", "hi", "ess"], rows)

# ---------- real returns: Ken French's daily files, value-weighted, less the T-bill rate ----------
RAW = os.path.join(HERE, "data", "raw")
def ffile(z):
    """the first table of a file: dates (yyyymmdd), names, values as decimals; -99.99 and -999 become nan"""
    import io, zipfile
    with zipfile.ZipFile(os.path.join(RAW, z + "_CSV.zip")) as f: t = f.read(f.namelist()[0]).decode("latin1").splitlines()
    h = next(i for i, x in enumerate(t) if x.startswith(",")); e = h + 1
    while e < len(t) and t[e][:8].strip().isdigit(): e += 1
    X = np.loadtxt(io.StringIO("\n".join(t[h + 1:e])), delimiter=","); v = X[:, 1:]; v[v <= -99] = np.nan
    return X[:, 0].astype(int), [x.strip() for x in t[h].split(",")[1:]], v / 100
FILES = {10: "10_Industry_Portfolios_daily", 49: "49_Industry_Portfolios_daily", 100: "100_Portfolios_10x10_Daily"}
def returns(n, first=19951201):
    """excess returns from `first` on; a name with a missing day in that span is dropped, never filled"""
    d, nm, v = ffile(FILES[n]); df, _, f = ffile("F-F_Research_Data_Factors_daily"); assert (d == df).all()
    k = d >= first; x = v[k] - f[k, 3:4]; ok = ~np.isnan(x).any(0); return d[k], [a for a, b in zip(nm, ok) if b], x[:, ok]
FOLDS = [2006, 2010, 2014, 2018, 2022]                            # each scored on its four years (the last runs to the end)
def folds(d):
    """(train, test) row ranges: the 2,520 days before the fold, then the fold"""
    c = [int(np.searchsorted(d, y * 10000)) for y in FOLDS] + [len(d)]; return [(a - TIN, a, b) for a, b in zip(c, c[1:])]

# ---------- a factor covariance inside a regime: r = mu + B f + e, f ~ N(0, I), e ~ N(0, diag d) ----------
def fprior(n, K, m, stay=STAY):
    return dict(prior(n, K, stay), fm=m, fnu=10, fs=10 * .3 * .25 * .25 / 252)
def finit(P, m):
    """a start: the first m columns of each covariance's Cholesky factor, and what they leave"""
    B = np.array([np.linalg.cholesky(S)[:, :m] for S in P["S"]]); dg = np.array([np.diag(S) for S in P["S"]])
    return dict(P, B=B, d=np.maximum(.1 * dg, dg - (B * B).sum(2)))
def fdraw(g, pr, x, mu, B, d):
    """the factor returns given (mu, B, d), then (d, mu, B) given the factor returns: one regression per name"""
    T, n = x.shape; m = pr["fm"]; Bd = B / d[:, None]; G = np.linalg.inv(np.eye(m) + B.T @ Bd)
    f = (x - mu) @ Bd @ G + g.nrm(T * m).reshape(T, m) @ np.linalg.cholesky(G).T
    X = np.c_[np.ones(T), f]; L0 = np.r_[pr["k"], np.ones(m)]; V = np.linalg.inv(np.diag(L0) + X.T @ X)
    h = X.T @ x; h[0] += pr["k"] * pr["m"]; M = V @ h
    ss = pr["fs"] + (x * x).sum(0) + pr["k"] * pr["m"] ** 2 - (M * h).sum(0)
    d = ss / chi2(g, np.full(n, pr["fnu"] + T)); C = M + np.linalg.cholesky(V) @ g.nrm((m + 1) * n).reshape(m + 1, n) * np.sqrt(d)
    return C[0], C[1:].T, d
def fsweeps(gs, prs, rs, Ps):
    L = np.stack([loglik(P, r) for P, r in zip(Ps, rs)], 1); S = paths(gs, Ps[0]["pi"], np.array([P["A"] for P in Ps]), L); out = []
    for i, (g, pr, r, P) in enumerate(zip(gs, prs, rs, Ps)):
        s = S[:, i]; A = trans(g, pr["al"], s); q = [fdraw(g, pr, r[s == k], P["mu"][k], P["B"][k], P["d"][k]) for k in range(len(P["pi"]))]
        out.append(dict(pi=P["pi"], A=A, mu=np.array([a[0] for a in q]), B=np.array([a[1] for a in q]), d=np.array([a[2] for a in q]),
                        S=np.array([b @ b.T + np.diag(d) for _, b, d in q]), s=s))
    return out

# ---------- Student-t regimes: a scale for every day, a tail weight for every regime ----------
NU = np.array([3, 4, 5, 6, 8, 10, 14, 20, 30, 50])
def lgam(x):
    """.mc.lgam: Stirling's series, shifted up to x >= 7"""
    if x < 7: return lgam(x + 1) - math.log(x)
    return (x - .5) * math.log(x) - (x - (.5 * math.log(2 * math.pi) + (1 / (12 * x) - (1 / (360 * x ** 3) - 1 / (1260 * x ** 5)))))
def tcon(n, v): return lgam(.5 * (v + n)) - (lgam(.5 * v) + .5 * n * math.log(math.pi * v))
def maha(r, m, S): d = r - m; return ((d @ np.linalg.inv(S)) * d).sum(1)
def tloglik(P, r):
    n = r.shape[1]; return np.stack([tcon(n, v) - (np.log(np.diag(np.linalg.cholesky(S))).sum() + .5 * (v + n) * np.log(1 + maha(r, m, S) / v)) for m, S, v in zip(P["mu"], P["S"], P["nu"])], 1)
def tpost(pr, x, w):
    k = pr["k"] + w.sum(); m = (pr["k"] * pr["m"] + w @ x) / k
    return dict(m=m, k=k, nu=pr["nu"] + len(x), S=pr["S"] + (x * w[:, None]).T @ x + pr["k"] * np.outer(pr["m"], pr["m"]) - k * np.outer(m, m))
def tdraw(g, pr, x, mu, S):
    """nu with the scales integrated out, then the scales, then (mu, S) from the weighted days"""
    T, n = x.shape; q = maha(x, mu, S); l = np.array([T * tcon(n, v) - .5 * (v + n) * np.log(1 + q / v).sum() for v in NU])
    v = NU[pick(np.exp(l - l.max())[None], g.u(1))[0]]; w = chi2(g, np.full(T, v + n)) / (v + q) if T else np.zeros(0)
    return (*niw(g, tpost(pr, x, w)), v)
def tsweeps(gs, prs, rs, Ps):
    L = np.stack([loglik(P, r) for P, r in zip(Ps, rs)], 1); S = paths(gs, Ps[0]["pi"], np.array([P["A"] for P in Ps]), L); out = []
    for i, (g, pr, r, P) in enumerate(zip(gs, prs, rs, Ps)):
        s = S[:, i]; A = trans(g, pr["al"], s); q = [tdraw(g, pr, r[s == k], P["mu"][k], P["S"][k]) for k in range(len(P["pi"]))]
        out.append(dict(pi=P["pi"], A=A, mu=np.array([a[0] for a in q]), S=np.array([a[1] for a in q]), nu=np.array([a[2] for a in q]), s=s))
    return out
def tinit(P): return dict(P, nu=np.full(len(P["pi"]), 10))
def tcov(P): return dict(P, S=P["S"] * (P["nu"] / (P["nu"] - 2))[:, None, None]) if "nu" in P else P

# ---------- the score: tomorrow's density, averaged over the draws, one day at a time ----------
QS = {1: [], 2: [.8], 3: [.6, .9], 4: [.5, .8, .95], 5: [.4, .7, .85, .95], 6: [.35, .6, .75, .87, .95]}
def chain(gs, prs, rs, Ps, n, b, thin):
    """draws kept every `thin` sweeps after b; the factor sweep where the prior has factors"""
    sw = fsweeps if "fm" in prs[0] else tsweeps if "t" in prs[0] else sweeps; out = [[] for _ in gs]
    for i in range(n):
        Ps = sw(gs, prs, rs, Ps)
        if i >= b and (i - b + 1) % thin == 0: [o.append(order(P)) for o, P in zip(out, Ps)]
    return out
def fdens(Ds, r, T0):
    """log p(r_t | r before t) from day T0 on, one row a day, one column a draw. Parameters stay at their draws"""
    L = np.stack([loglik(P, r) for P in Ds], 1); A = np.array([P["A"] for P in Ds]); pi = Ds[0]["pi"]
    mx = L.max(2); B = np.exp(L - mx[:, :, None]); a = pi * B[0]; a = a / a.sum(1)[:, None]; out = np.empty((len(r), len(Ds)))
    for t in range(1, len(r)): a = (a[:, None, :] @ A)[:, 0] * B[t]; c = a.sum(1); a = a / c[:, None]; out[t] = np.log(c) + mx[t]
    return out[T0:]
def lme(X): m = X.max(1); return m + np.log(np.exp(X - m[:, None]).mean(1))

KS = (1, 2, 3, 4, 5, 6)
def b1():
    """how many regimes? five folds, ten years to fit, the next four to score"""
    d, nm, r = returns(10); fo = folds(d); rows = []; day = []; put("b1.days", len(d), 0); SC = {}
    for K in KS:
        X = chain([Rng(1000 + 10 * K + i) for i in range(5)], [prior(10, K)] * 5, [r[a:b] for a, b, _ in fo], [init(r[a:b], QS[K]) for a, b, _ in fo], 1000, 200, 8)
        for i, (a, b, c) in enumerate(fo):
            F = fdens(X[i], r[b - 252:c], 252); l = lme(F); one = F.sum(0); SC[K, i] = l
            rows.append((str(K), str(FOLDS[i]), l.sum(), one.mean(), l.mean())); put(f"b1.ll.{K}.{FOLDS[i]}", l.sum(), 1e-3)
        q = [np.mean([summ(P) for P in x], 0) for x in X]
        for j in range(K): put(f"b1.vol.{K}.{j}", np.mean([z[K + j] for z in q])); put(f"b1.stay.{K}.{j}", np.mean([z[j] for z in q])); put(f"b1.mean.{K}.{j}", np.mean([z[2 * K + j] for z in q]))
        put(f"b1.tot.{K}", sum(SC[K, i].sum() for i in range(5)), 1e-2)
    for K in KS[1:]:
        z = np.concatenate([SC[K, i] - SC[K - 1, i] for i in range(5)]); put(f"b1.d.{K}", z.sum(), 1e-2)
        m = len(z) // 21; put(f"b1.se.{K}", z[:21 * m].reshape(m, 21).sum(1).std(ddof=1) * m ** .5, 1e-2)     # months, since days cluster
        put(f"b1.win.{K}", sum(SC[K, i].sum() > SC[K - 1, i].sum() for i in range(5)), 0)
    csv("b1_folds", ["K", "fold", "ll", "oneDraw", "perDay"], rows)
    dt = d[fo[0][1]:]; cu = {K: np.cumsum(np.concatenate([SC[K, i] - SC[1, i] for i in range(5)])) for K in KS[1:]}
    csv("b1_path", ["date"] + [f"k{K}" for K in KS[1:]], [(str(dt[t]), *[cu[K][t] for K in KS[1:]]) for t in range(0, len(dt), 5)])
K3 = 3                                                            # the number of regimes the later labs use
def b2():
    """the covariance inside a regime: full, or m factors, on 10, 49 and 95 portfolios"""
    rows = []
    for n0, ms in ((10, (0, 1, 3, 5)), (49, (0, 1, 3, 5, 10)), (100, (0, 1, 3, 5, 10))):
        d, nm, r = returns(n0); fo = folds(d); n = r.shape[1]; SC = {}; R = [r[a:b] for a, b, _ in fo]; put(f"b2.n.{n0}", n, 0)
        for m in ms:
            Ps = [init(x, QS[K3]) for x in R]; pr = fprior(n, K3, m) if m else prior(n, K3)
            X = chain([Rng(2000 + 100 * m + n0 * 10 + i) for i in range(5)], [pr] * 5, R, [finit(P, m) for P in Ps] if m else Ps, 500, 100, 8)
            SC[m] = np.concatenate([lme(fdens(X[i], r[b - 252:c], 252)) for i, (a, b, c) in enumerate(fo)]); put(f"b2.tot.{n0}.{m}", SC[m].sum(), .1)
            put(f"b2.par.{n0}.{m}", K3 * (2 * n + n * m - m * (m - 1) / 2 if m else n + n * (n + 1) / 2), 0); print(f"   {n0} {m} {time.strftime('%X')}", flush=True)
        for m in ms[1:]:
            z = SC[m] - SC[0]; w = len(z) // 21; put(f"b2.d.{n0}.{m}", z.sum(), .1); put(f"b2.se.{n0}.{m}", z[:21 * w].reshape(w, 21).sum(1).std(ddof=1) * w ** .5, .1)
        rows += [(str(n), str(m), SC[m].sum(), (SC[m] - SC[0]).mean() / n) for m in ms]
    csv("b2_scores", ["names", "factors", "ll", "gain"], rows)

def b4():
    """Student-t regimes: first on a known truth, then one to six of them against as many normal ones, two chains each"""
    g = Rng(100); st, x = hm.sim(g, 5040); st, x = st[:TIN], x[:TIN]; m = hm.MU[st] / YR; vt = np.array([5, 10]); g = Rng(6000)
    y = m + (x - m) * np.sqrt((vt[st] - 2) / chi2(g, vt[st]))[:, None]; pr = dict(prior(N, 2), t=1)       # the same covariances, t tails
    X = chain([Rng(6001), Rng(6002)], [pr] * 2, [y, x], [tinit(init(z, [.8])) for z in (y, x)], 1200, 200, 1)
    for D, tag in zip(X, ("t", "n")):
        V = np.array([P["nu"] for P in D])
        for j in (0, 1): b_ = qt([.05, .5, .95], V[:, j]); [put(f"b4.nu{j}.{q}.{tag}", z, 0) for q, z in zip(("lo", "med", "hi"), b_)]
        Q = np.array([summ(tcov(P)) for P in D]); b_ = qt([.05, .95], Q); [put(f"b4.vol{j}.{q}.{tag}", b_[i, 2 + j]) for j in (0, 1) for i, q in enumerate(("lo", "hi"))]
    d, nm, r = returns(10); fo = folds(d); R = [r[a:b] for a, b, _ in fo]; SC = {}; rows = []
    for K in KS:
        for kd in ("n", "t"):
            p_ = prior(10, K); p_ = dict(p_, t=1) if kd == "t" else p_; Ps = [init(z, QS[K]) for z in R]; Ps = [tinit(P) for P in Ps] if kd == "t" else Ps; F = []; Q = []
            for c in (0, 1):
                X = chain([Rng(6100 + 1000 * c + 100 * (kd == "t") + 10 * K + i) for i in range(5)], [p_] * 5, R, Ps, 1000, 200, 8); Q += X
                F.append([fdens(X[i], r[b - 252:e], 252) for i, (_, b, e) in enumerate(fo)])
            one = [sum(lme(f).sum() for f in Fc) for Fc in F]; z = [lme(np.c_[F[0][i], F[1][i]]) for i in range(5)]; SC[kd, K] = z; tot = sum(a.sum() for a in z)
            put(f"b4.tot.{kd}.{K}", tot, 1e-2); put(f"b4.gap.{kd}.{K}", abs(one[0] - one[1]), 1e-2); rows.append((kd, str(K), tot, *one))
            if kd == "t": W = np.array([np.r_[P["nu"], summ(tcov(P))] for D in Q for P in D]); [(put(f"b4.nu.{K}.{j}", qt([.5], W[:, j])[0], 0), put(f"b4.stay.{K}.{j}", W[:, K + j].mean()), put(f"b4.vol.{K}.{j}", W[:, 2 * K + j].mean())) for j in range(K)]
        print(f"   {K} {time.strftime('%X')}", flush=True)
    def cmp(tag, a, b): z = np.concatenate(SC[a]) - np.concatenate(SC[b]); w = len(z) // 21; put(f"b4.d.{tag}", z.sum(), 1e-2); put(f"b4.se.{tag}", z[:21 * w].reshape(w, 21).sum(1).std(ddof=1) * w ** .5, 1e-2); put(f"b4.win.{tag}", sum(p.sum() > q.sum() for p, q in zip(SC[a], SC[b])), 0)
    for K in KS: cmp(f"tn.{K}", ("t", K), ("n", K))
    for K in KS[1:]: cmp(f"t.{K}", ("t", K), ("t", K - 1)); cmp(f"n.{K}", ("n", K), ("n", K - 1))
    csv("b4_scores", ["kind", "K", "ll", "chain1", "chain2"], rows)

def lastp(Ds, r):
    """each draw's filter on the last day of r, started 252 days earlier; D x K"""
    x = r[-252:]; al, _ = forward(Ds[0]["pi"], np.array([P["A"] for P in Ds]), np.stack([loglik(P, x) for P in Ds], 1)); return al[-1]
def aug(m, S):
    n = m.shape[1]; mu = np.c_[YR * m, np.zeros(len(m))]; Sg = np.zeros((len(m), n + 1, n + 1)); Sg[:, :n, :n] = YR * S; Sg[:, n, n] = hm.CASHV; return mu, Sg
def mixm(p, mu, S):
    """moments of a mixture: weights p (J), means J x n, covariances J x n x n"""
    m = p @ mu; return m, np.einsum("j,jkl->kl", p, S) + (mu * p[:, None]).T @ mu - np.outer(m, m)
DATES = dict(calm=20171229, now=20261030, crash=20200320)
def fit3(r, seed, n=2200, b=200, thin=2): return chain([Rng(seed)], [prior(r.shape[1], K3)], [r], [init(r, QS[K3])], n, b, thin)[0]
def b3():
    """both error bars: the state only, the parameters only, both"""
    d, nm, r = returns(10); rows = []
    for q, (tag, dt) in enumerate(DATES.items()):
        T = int(np.searchsorted(d, dt)) + 1; x = r[T - TIN:T]; X = fit3(x, 3000 + q); D = len(X); g = Rng(3100 + q); u = g.u(D)
        p = np.array([a @ P["A"] for a, P in zip(lastp(X, x), X)]); k = pick(p, u); put(f"b3.day.{tag}", d[T - 1], 0)
        MU, SS, A = [np.array([P[z] for P in X]) for z in ("mu", "S", "A")]; Pm = dict(pi=X[0]["pi"], A=A.mean(0), mu=MU.mean(0), S=SS.mean(0))
        pm = lastp([Pm], x)[0] @ Pm["A"]; km = pick(np.tile(pm, (D, 1)), u); i = np.arange(D)
        both = hm.qp(hm.DEL, *aug(MU[i, k], SS[i, k])); state = hm.qp(hm.DEL, *aug(Pm["mu"][km], Pm["S"][km]))
        q_ = [mixm(p[j], MU[j], SS[j]) for j in range(D)]; par = hm.qp(hm.DEL, *aug(np.array([a for a, _ in q_]), np.array([b for _, b in q_])))
        m, S = mixm((p / D).ravel(), MU.reshape(-1, 10), SS.reshape(-1, 10, 10)); pt = hm.qp(hm.DEL, *aug(m[None], S[None]))[0]
        for j in range(K3): put(f"b3.p{j}.{tag}", p[:, j].mean()); b_ = qt([.05, .95], p[:, j]); put(f"b3.plo{j}.{tag}", b_[0]); put(f"b3.phi{j}.{tag}", b_[1])
        for z, W in (("both", both), ("state", state), ("par", par)):
            b_ = qt([.05, .95], W); put(f"b3.width.{z}.{tag}", (b_[1] - b_[0]).mean(), 1e-5); put(f"b3.cash.{z}.{tag}", W[:, 10].mean(), 1e-5); put(f"b3.allcash.{z}.{tag}", (W[:, 10] > .99).mean(), 0)
            rows += [(tag, z, a, pt[j], W[:, j].mean(), b_[0, j], b_[1, j], (W[:, j] > .001).mean()) for j, a in enumerate(nm + ["CASH"])]
        put(f"b3.ptcash.{tag}", pt[10], 1e-5)
    csv("b3_bands", ["date", "kind", "name", "point", "mean", "lo", "hi", "held"], rows)

def em(r):
    """Baum-Welch for K3 regimes, hmm.q's step from this file's start, states sorted by variance"""
    hm.K = K3; P = init(r, QS[K3]); old = -np.inf
    for it in range(400):
        L = hm.loglik(P, r); al, c, B, ll = hm.forward(P, L); be = hm.backward(P, B, c); G = al * be; G = G / G.sum(1)[:, None]
        Xi = P["A"] * (al[:-1].T @ (B[1:] * be[1:] / c[1:, None])); mu, S = hm.mstep(r, G); P = dict(pi=G[0], A=Xi / Xi.sum(1)[:, None], mu=mu, S=S, s=P["s"])
        if ll - old < 1e-2: break
        old = ll
    hm.K = 2; return dict(order(P), pi=np.full(K3, 1 / K3)), it + 1
C1R = ["one", "em", "bayes", "risk", "equal"]
def c1():
    """walk forward: refit every four weeks, filter daily, trade weekly, pay 20 bp"""
    d, nm, r = returns(10); fo = folds(d); T0 = fo[0][1]; R = np.c_[r, np.zeros(len(r))]; MO = {k: {} for k in C1R[:4]}; pS = {}; its = []; pe = {}
    gs = [Rng(4000 + i) for i in range(5)]; Ps = [None] * 5; pr = prior(10, K3); J = [len(range(b, c, 20)) for _, b, c in fo]
    for i in range(max(J)):
        act = [f for f in range(5) if i < J[f]]; te = [fo[f][1] + 20 * i for f in act]; X = [r[t - TIN:t] for t in te]
        if i == 0: Ps = [init(x, QS[K3]) for x in X]
        n, b = (300, 200) if i == 0 else (120, 20); Dr = chain([gs[f] for f in act], [pr] * len(act), X, [Ps[f] for f in act], n, b, 2)
        for f, t, x, Ds in zip(act, te, X, Dr):
            Ps[f] = Ds[-1]; e = min(t + 20, fo[f][2]); w = r[t - 252:e]; ds = range(t - 1, e - 1, 5); E1, it = em(x); its.append(it)
            for rule, Q in (("bayes", Ds), ("em", [E1])):
                A = np.array([P["A"] for P in Q]); al, _ = forward(Q[0]["pi"], A, np.stack([loglik(P, w) for P in Q], 1)); MU = np.array([P["mu"] for P in Q]).reshape(-1, 10); SS = np.array([P["S"] for P in Q]).reshape(-1, 10, 10)
                for s in ds: p = (al[s - t + 252][:, None, :] @ A)[:, 0]; MO[rule][s] = mixm((p / len(Q)).ravel(), MU, SS); (pS if rule == "bayes" else pe)[s] = p.mean(0)
            po = post(prior(10, 1), x); v = po["S"] / (po["nu"] - 11) * (1 + 1 / po["k"])
            for s in ds: MO["one"][s] = (po["m"], v); MO["risk"][s] = (po["m"], MO["bayes"][s][1])
    ds = sorted(pS); Wt = {}; print(f"   fits done {time.strftime('%X')}", flush=True)
    for k in C1R[:4]:
        w = np.r_[np.zeros(10), 1.]; o = []
        for s in ds: m, S = aug(MO[k][s][0][None], MO[k][s][1][None]); w = hm.plan(m[:, None], S[:, None], w[None], hm.KAP)[0]; o.append(w)
        Wt[k] = np.array(o)
    Wt["equal"] = np.tile(np.r_[np.full(10, .1), 0], (len(ds), 1)); st = np.array(ds) + 1; ln = np.diff(np.r_[st, len(r)]); yrs = (len(r) - T0) / YR; put("c1.fits", sum(J), 0); put("c1.trades", len(ds), 0); put("c1.years", yrs); put("c1.iters", np.mean(its), .5)
    x = {}
    for k in C1R:
        g = (np.repeat(Wt[k], ln, 0) * R[T0:]).sum(1); tr = np.abs(np.diff(Wt[k][:, :10], axis=0)).sum(1); c = np.zeros(len(g)); c[st[1:] - T0] = hm.BPS * tr; x[k] = g - c
        for a, v in (("gross", hm.sharpe(g)), ("net", hm.sharpe(x[k])), ("ret", YR * x[k].mean()), ("vol", YR ** .5 * x[k].std(ddof=1)), ("dd", hm.maxdd(x[k])), ("to", tr.sum() / yrs), ("cash", Wt[k][:, 10].mean())): put(f"c1.{a}.{k}", v, 1e-4)
        for f, (_, a, b) in enumerate(fo): put(f"c1.net.{k}.{FOLDS[f]}", hm.sharpe(x[k][a - T0:b - T0]), 1e-4)
    for a, b in (("em", "one"), ("bayes", "one"), ("bayes", "em"), ("bayes", "equal"), ("risk", "one"), ("risk", "bayes"), ("risk", "equal")):
        z = x[a] - x[b]; w = len(z) // 21; put(f"c1.d.{a}.{b}", YR * z.mean(), 1e-5); put(f"c1.se.{a}.{b}", YR / 21 * z[:21 * w].reshape(w, 21).sum(1).std(ddof=1) / w ** .5, 1e-5)
    wl = {k: np.cumprod(1 + x[k]) for k in C1R}; P3 = np.array([pS[s] for s in ds]); P3e = np.array([pe[s] for s in ds]); put("c1.gapP", np.abs(P3 - P3e).sum(1).mean() / 2, 1e-5)
    csv("c1_path", ["date"] + C1R + ["p0", "p1", "p2", "cash"], [(str(d[s]), *[wl[k][min(s + l, len(r) - 1) - T0] for k in C1R], *P3[i], Wt["bayes"][i, 10]) for i, (s, l) in enumerate(zip(ds, ln))])

def prep(Ds):
    """everything a one-bar update needs, laid out so that one matrix product does all D x K densities"""
    D, K, n = len(Ds), len(Ds[0]["pi"]), Ds[0]["mu"].shape[1]; Li = np.array([[np.linalg.inv(np.linalg.cholesky(S)) for S in P["S"]] for P in Ds])
    return dict(M=Li.reshape(-1, n), o=np.concatenate([(Li[a, k] @ Ds[a]["mu"][k]) for a in range(D) for k in range(K)]), c=np.log(np.array([[np.diag(l) for l in q] for q in Li])).sum(2) - n / 2 * math.log(2 * math.pi), A=np.array([P["A"] for P in Ds]), sh=(D, K, n))
def updall(C, p, x):
    """one bar: every draw's filter, and tomorrow's density averaged over the draws"""
    z = C["M"] @ x - C["o"]; l = C["c"] - .5 * (z * z).reshape(C["sh"]).sum(2); mx = l.max(); a = (p[:, None, :] @ C["A"])[:, 0] * np.exp(l - mx); s = a.sum(1); return a / s[:, None], mx + math.log(s.mean())
def c2():
    """one bar at a time: 100 draws at once against the batch filter"""
    d, nm, r = returns(10); T = len(r); x = r[T - TIN - 252:T - 252]; X = fit3(x, 5000, 1000, 200, 8); w = r[T - 504:]; C = prep(X); p = lastp(X, x); A = C["A"]
    al, _ = forward(X[0]["pi"], A, np.stack([loglik(P, w) for P in X], 1)); f = lme(fdens(X, w, 252)); on, sc = [], []; t0 = time.perf_counter()
    for y in w[252:]: p, l = updall(C, p, y); on.append(p); sc.append(l)
    us = 1e6 * (time.perf_counter() - t0) / 252; put("c2.draws", len(X), 0); put("c2.maxp", np.abs(np.array(on) - al[252:]).max(), 1e-10); put("c2.maxl", np.abs(np.array(sc) - f).max(), 1e-9); put("c2.ll", sum(sc), 1e-4); put("c2.us", us, None)
LABS = dict(A1=lambda: a1(worlds()), A2=lambda: a2(worlds()), A3=lambda: a3(worlds()), B1=b1, B2=b2, B3=b3, B4=b4, C1=c1, C2=c2)
def worlds():
    W = [hm.sim(Rng(100 + w), 5040) for w in range(20)]; return [(s[:TIN], r[:TIN]) for s, r in W]
def main():
    for p in ("", "expected", "numbers"): os.makedirs(os.path.join(BENCH, p), exist_ok=True)
    for k in sys.argv[1:] or LABS:
        E.clear(); t = time.time(); LABS[k](); print(f"-- {k}: {time.time() - t:.0f}s", flush=True)
        csv(f"expected/{k}", ["name", "val", "tol"], [x for x in E if x[2] is not None]); csv(f"numbers/{k}", ["name", "val"], [x[:2] for x in E])
        with open(os.path.join(BENCH, "numbers", k + ".engine"), "w") as f: f.write(f"mirror.py (NumPy {np.__version__})\n")
if __name__ == "__main__": main()
