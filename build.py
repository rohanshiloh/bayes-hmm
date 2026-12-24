"""build.py - bench/*.csv + doc/*.html -> index.html. Standard library only.

    cd ~/Code/bayes-hmm && python3 build.py

doc/body.html holds the text. {{name fmt}} is a number from bench/numbers.csv; <!--FIG x--> a chart drawn here;
<!--FN ...--> a footnote, numbered through the paper and set at the foot of its page. After q dump.q has
rewritten the CSVs, this redraws every chart and number from q's run."""
import csv, html, json, math, os, re
os.chdir(os.path.dirname(os.path.abspath(__file__)))
def rd(n):
    def v(x):
        try: return float(x)
        except ValueError: return x
    with open(f"bench/{n}.csv") as f: return [{k: v(x) for k, x in r.items()} for r in csv.DictReader(f)]
import glob
LABS = ["A1", "A2", "A3", "B1", "B2", "B3", "B4", "C1", "C2"]
EXP = [r for l in LABS for r in rd(f"expected/{l}")]; NUM = {r["name"]: r["val"] for r in EXP}
for l in LABS: NUM.update({r["name"]: r["val"] for r in rd(f"numbers/{l}")})
ENG = {}
for l in LABS: ENG.setdefault(open(f"bench/numbers/{l}.engine").read().strip(), []).append(l)
ENGINE = "; ".join(e + (" for " + ", ".join(v) if len(ENG) > 1 else "") for e, v in ENG.items())
_p = rd("c1_path"); _w = [(r["cash"] > .5, r["equal"] / (q["equal"] if q else 1) - 1) for r, q in zip(_p, [None] + _p)]
for _t, _n in ((True, "In"), (False, "Out")): _x = [v for a, v in _w if a == _t]; NUM[f"c1.wk{_n}"] = len(_x); NUM[f"c1.mk{_n}"] = 252 / 5 * sum(_x) / len(_x)
NUM["b3.durbl"] = next(r["held"] for r in rd("b3_bands") if (r["date"], r["kind"], r["name"]) == ("calm", "both", "Durbl")); NUM["b4.tie"] = NUM["b4.tot.t.2"] - NUM["b4.tot.n.6"]; NUM["b4.past3"] = NUM["b4.tot.t.6"] - NUM["b4.tot.t.3"]; NUM["b4.one2"] = NUM["b4.tot.t.1"] - NUM["b4.tot.n.2"]; NUM["b4.maxgap"] = max(NUM[f"b4.gap.t.{k}"] for k in (3, 4, 5, 6)); NUM["b4.mingap"] = min(NUM[f"b4.gap.t.{k}"] for k in (3, 4, 5, 6))
for _s in "01": NUM["b4.spt" + _s] = 1 / (1 - NUM["b4.stay.2." + _s]); NUM["b4.spn" + _s] = 1 / (1 - NUM["b1.stay.2." + _s])
NUM["b1.past3"] = NUM["b1.tot.6"] - NUM["b1.tot.3"]; NUM["b1.gain3"] = NUM["b1.tot.3"] - NUM["b1.tot.1"]; NUM["c1.lag"] = -NUM["c1.d.risk.one"]
NUM["b1.part"] = (NUM["b1.tot.3"] - NUM["b1.tot.1"]) / (NUM["b1.tot.6"] - NUM["b1.tot.1"])
minus = lambda s: "0" + s[2:] if re.fullmatch(r"-0(\.0+)?", s) else s.replace("-", "−")
def fmt(v, f):
    if f == "d": return f"{v:.0f}"
    if f == "c0": return minus(f"{v:,.0f}")
    if f == "x0": return f"{100 * (v - 1):.0f}"
    if f == "p1x": return f"{v:.1f}"
    if f == "e":
        if v == 0: return "the last digit"
        e = math.floor(math.log10(v)); return f"{v / 10 ** e:.0f} × 10<sup>{minus(str(e))}</sup>"
    if f[0] in "pP": return minus(f"{100 * v:.{f[1]}f}")
    return minus(f"{v:.{f[1]}f}")

# ---------- a small SVG kit: colours are the page's variables, so both themes work -----------
class Svg:
    def __init__(s, w, h, label): s.w, s.h, s.o, s.l = w, h, [], label
    def line(s, x1, y1, x2, y2, c="line", w=1, d="", o=1): s.o.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="var(--{c})" stroke-width="{w}"{f" stroke-dasharray={chr(34)}{d}{chr(34)}" if d else ""} opacity="{o}" stroke-linecap="round"/>')
    def text(s, x, y, t, a="start", k=""): s.o.append(f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{a}"{f" class={chr(34)}{k}{chr(34)}" if k else ""}>{t}</text>')
    def path(s, p, c="s0", w=2, d="", o=1): s.o.append('<path d="M' + "L".join(f"{x:.1f} {y:.1f}" for x, y in p) + f'" fill="none" stroke="var(--{c})" stroke-width="{w}" stroke-linejoin="round"{f" stroke-dasharray={chr(34)}{d}{chr(34)}" if d else ""} opacity="{o}"/>')
    def area(s, p, c="s0", o=.15): s.o.append('<path d="M' + "L".join(f"{x:.1f} {y:.1f}" for x, y in p) + f'Z" fill="var(--{c})" opacity="{o}"/>')
    def rect(s, x, y, w, h, c="s0", o=1, r=0, t="", st=""): s.o.append(f'<rect class="hit" x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="{r}" fill="var(--{c})" opacity="{o}"{f" stroke={chr(34)}var(--{st}){chr(34)}" if st else ""}>{f"<title>{t}</title>" if t else ""}</rect>')
    def dot(s, x, y, r=4.5, c="s0", t="", o=1, hollow=False):
        f = f'fill="var(--sheet)" stroke="var(--{c})" stroke-width="2"' if hollow else f'fill="var(--{c})" stroke="var(--sheet)" stroke-width="{2 if r > 3 else 0}"'
        s.o.append(f'<circle class="{"hit" if t else ""}" cx="{x:.1f}" cy="{y:.1f}" r="{r}" {f} opacity="{o}">{f"<title>{t}</title>" if t else ""}</circle>')
    def out(s): return f'<svg viewBox="0 0 {s.w} {s.h}" role="img" aria-label="{html.escape(s.l)}">' + "".join(s.o) + "</svg>"
def sc(a, b, c, d, log=False):
    if log: a, b = math.log(a), math.log(b)
    return lambda v: c + ((math.log(v) if log else v) - a) / (b - a) * (d - c)
def yax(g, y, ticks, x0, x1, f): [(g.line(x0, y(t), x1, y(t)), g.text(x0 - 8, y(t) + 4, f(t), "end")) for t in ticks]
def xax(g, x, ticks, y0, f): [g.text(x(t), y0 + 18, f(t), "middle") for t in ticks]
pct = lambda t: minus(f"{100 * t:.0f}%")
F = {}; cap = {}

def stress_bands(g, x, rows, key, y0, y1, day="day"):
    """shade the days a column marks as stress"""
    run = None
    for i, r in enumerate(rows + [None]):
        on = r is not None and r[key] >= .5
        if on and run is None: run = r[day]
        if not on and run is not None:
            end = rows[i - 1][day] + 1; g.rect(x(run), y0, max(x(end) - x(run), 1), y1 - y0, "sig", .13); run = None
_bf = rd("b1_folds")
for _k in (3, 6): NUM[f"b1.avg.{_k}"] = sum(r["ll"] - r["oneDraw"] for r in _bf if r["K"] == _k)
def flow():
    g = Svg(960, 172, "Flow: one Gibbs sweep draws the path, then the transition matrix, then each regime's mean and covariance; many sweeps give many draws; each is filtered every bar and the mixture goes to OSQP")
    def box(x, y, w, h, a, b, c="s0"): g.rect(x, y, w, h, "s1-bg" if c == "s1" else "s0-bg", 1, 4, "", c); g.text(x + w / 2, y + h / 2 - 3, a, "middle", "h"); g.text(x + w / 2, y + h / 2 + 15, b, "middle")
    def arr(x1, y1, x2, y2):
        g.line(x1, y1, x2, y2, "muted", 1.5); a = math.atan2(y2 - y1, x2 - x1)
        for s_ in (.45, -.45): g.line(x2, y2, x2 - 8 * math.cos(a + s_), y2 - 8 * math.sin(a + s_), "muted", 1.5)
    box(4, 10, 150, 62, "The path", "FFBS, 2,520 days"); box(196, 10, 150, 62, "A", "Dirichlet rows"); box(388, 10, 150, 62, "μₖ, Σₖ", "each regime's days")
    arr(156, 41, 192, 41); arr(348, 41, 384, 41); g.path([(463, 74), (463, 92), (79, 92), (79, 78)], "muted", 1.5); arr(79, 84, 79, 75); g.text(271, 112, "one sweep; repeat a thousand times", "middle")
    box(600, 10, 150, 62, "Draws", "sorted"); arr(540, 41, 596, 41); box(600, 100, 150, 62, "Filters", "one per draw"); arr(675, 74, 675, 96)
    box(800, 100, 156, 62, "OSQP", "mixture moments", "s1"); arr(752, 131, 796, 131)
    return g.out()
def cloud():
    R = rd("a1_paths"); d0 = R[0]["day"]; g = Svg(960, 330, "Eight sampled regime paths around a switch into stress, with the true regime above and the share of draws in stress below"); x = sc(d0, R[-1]["day"] + 1, 110, 930)
    def row(k, y, h, c, o):
        run = None
        for i, r in enumerate(R + [None]):
            on = r is not None and r[k] >= .5
            if on and run is None: run = r["day"]
            if not on and run is not None: g.rect(x(run), y, max(x(R[i - 1]["day"] + 1) - x(run), 1), h, c, o); run = None
    g.text(100, 30, "truth", "end", "f"); g.rect(110, 18, 820, 16, "line", .6); row("state", 18, 16, "sig", .9)
    for j in range(8): y = 48 + 17 * j; g.text(100, y + 11, f"draw {j + 1}", "end"); g.rect(110, y, 820, 12, "line", .6); row(f"d{j}", y, 12, "s0", .85)
    y = sc(0, 1, 290, 205); yax(g, y, [0, .5, 1], 110, 930, pct); g.path([(x(r["day"] + .5), y(r["p"])) for r in R], "s0", 2); xax(g, x, [d0 + 25 * i for i in range(8)], 290, lambda v: f"{v:.0f}"); g.text(520, 326, "day of world 0; the line is the share of draws in stress", "middle")
    return g.out()
def a1():
    R = rd("a1_worlds"); g = Svg(960, 330, "Ninety percent intervals over twenty worlds for the stress regime's stay probability, volatility and mean, with the truth")
    for q, (p, t, lo, hi, f) in enumerate((("a11", "Stress: stay probability", .86, 1, lambda v: f"{v:.2f}"), ("vol1", "Stress: volatility, a year", .16, .25, pct), ("mean1", "Stress: mean, a year", -.8, .5, pct))):
        L = 60 + q * 310; x = sc(0, 19, L, L + 225); y = sc(lo, hi, 290, 40); rr = [r for r in R if r["param"] == p]; g.text(L - 10, 20, t, k="h"); yax(g, y, ([.88, .91, .94, .97, 1], [.16, .18, .2, .22, .24], [-.8, -.4, 0, .4])[q], L - 8, L + 235, f)
        for r in rr:
            hit = r["lo"] <= r["truth"] <= r["hi"]; c = "s0" if hit else "sig"; X = x(r["world"]); tt = f"world {r['world']:.0f}: {r['lo']:.3f} to {r['hi']:.3f}, truth {r['truth']:.3f}"
            g.line(X, y(max(r["lo"], lo)), X, y(min(r["hi"], hi)), c, 3, o=.75); g.dot(X, y(r["mean"]), 3, c, tt)
        g.line(L - 8, y(rr[0]["truth"]), L + 235, y(rr[0]["truth"]), "ok", 1.6, "5 3"); g.text(L + 112, 312, "twenty worlds", "middle")
    return g.out()
def a2():
    R = rd("a2_draws"); g = Svg(960, 330, "Draws of the first state's volatility against sweep number: at 250 days it crosses often, at ten years never, and with a coin flip each sweep it crosses always")
    for q, (T, sw, t) in enumerate(((250, 0, "250 days"), (2520, 0, "Ten years"), (2520, 1, "Ten years, names swapped by a coin"))):
        L = 60 + q * 310; rr = [r for r in R if r["days"] == T and r["swap"] == sw][:600]; x = sc(0, 600, L, L + 235); y = sc(.08, .22, 280, 40); g.text(L - 10, 20, t, k="h"); yax(g, y, [.1, .14, .18, .22], L - 8, L + 238, pct)
        for r in rr: g.dot(x(r["draw"]), y(min(r["s1"], .22)), 1.4, "sig", o=.55); g.dot(x(r["draw"]), y(min(r["s0"], .22)), 1.4, "s0", o=.8)
        xax(g, x, [0, 300, 600], 280, lambda v: f"{v:.0f}"); g.text(L + 118, 316, "sweep", "middle")
    return g.out()
def a3():
    R = rd("a3_sticky"); g = Svg(960, 300, "Median and ninety percent interval of the average spell length in each regime, by the prior's stickiness"); x = sc(-.5, 3.5, 90, 900); y = sc(10, 800, 240, 30, True); yax(g, y, [10, 20, 50, 100, 200, 500], 90, 900, lambda v: f"{v:.0f}"); g.text(90, 16, "Average spell, days (log scale)", k="h")
    for r in R:
        i = [1, 19, 199, 1999].index(int(r["stay"])); X = x(i) + (-16 if r["regime"] == 0 else 16); c = "s0" if r["regime"] == 0 else "sig"; g.line(X, y(r["lo"]), X, y(r["hi"]), c, 6, o=.35); g.dot(X, y(r["med"]), 5, c, f"{r['med']:.0f} days, {r['lo']:.0f} to {r['hi']:.0f}")
    for i, s in enumerate(("1", "19", "199", "1,999")): g.text(x(i), 262, s, "middle", "h")
    g.text(495, 290, "prior weight on staying (1 on leaving)", "middle"); g.line(90, y(100), 900, y(100), "s0", 1.3, "5 3", .8); g.line(90, y(25), 900, y(25), "sig", 1.3, "5 3", .8); g.text(908, y(100) + 4, "true"); g.text(908, y(25) + 4, "true")
    return g.out()
def yr(d): d = int(d); return d // 10000 + ((d // 100 % 100 - 1) * 30.4 + d % 100) / 365.25
def b1():
    R = rd("b1_path"); g = Svg(960, 340, "Cumulative predictive log-likelihood of two to six regimes over one regime, 2006 to 2026"); x = sc(2006, 2027, 80, 830); y = sc(0, 13500, 290, 30); yax(g, y, [0, 3000, 6000, 9000, 12000], 80, 830, lambda v: f"{v:,.0f}"); xax(g, x, range(2006, 2027, 4), 290, str); g.text(80, 16, "Log-likelihood gained over one regime", k="h")
    for f in (2010, 2014, 2018, 2022): g.line(x(f), 30, x(f), 290, "line", 1, "3 3")
    for k, c, w in ((2, "faint", 2), (3, "s0", 2.6), (4, "s1", 1.6), (5, "ok", 1.6), (6, "sig", 1.8)): g.path([(x(yr(r["date"])), y(r[f"k{k}"])) for r in R], c, w)
    last = 1e9
    for k in range(2, 7): yy = min(y(R[-1][f"k{k}"]) + 4, last - 15); last = yy; g.text(838, yy, f"{k} regimes", k="f")
    return g.out()
def b2():
    R = rd("b2_scores"); g = Svg(960, 320, "Predictive gain of a factor covariance over a full one, per name and day, on 10, 49 and 95 portfolios"); y = sc(-.05, .085, 265, 40); g.text(70, 18, "Gain over a full covariance, log-likelihood a name a day", k="h")
    yax(g, y, [-.04, -.02, 0, .02, .04, .06, .08], 70, 940, lambda v: minus(f"{v:.2f}")); g.line(70, y(0), 940, y(0), "muted", 1.2)
    for q, n in enumerate((10, 49, 95)):
        rr = [r for r in R if r["names"] == n and r["factors"]]; L = 100 + q * 290
        for i, r in enumerate(rr):
            X = L + 60 * i; v = r["gain"]; a, b = sorted((y(0), y(v))); g.rect(X, a, 38, max(b - a, 1.5), "s0" if v > 0 else "sig", .8, 2, f"{n} portfolios, {r['factors']:.0f} factors: {v:+.4f}"); g.text(X + 19, 284, f"{r['factors']:.0f}", "middle")
        g.text(L + 30 * len(rr) - 11, 308, f"{n} portfolios", "middle", "h")
    g.text(62, 284, "factors", "end"); return g.out()
def b3():
    R = rd("b3_bands"); D = {(r["date"], r["kind"], r["name"]): r for r in R}; nm = list(dict.fromkeys(r["name"] for r in R)); g = Svg(960, 500, "Ninety percent bands of each weight on three dates, from the state alone, the parameters alone, and both")
    for q, (d, t) in enumerate((("calm", "29 Dec 2017, calm"), ("now", "30 Oct 2026, middle regime"), ("crash", "20 Mar 2020, crash"))):
        L = 80 + 300 * q; x = sc(0, 1, L, L + 250); g.text(L, 18, t, k="h")
        for v in (0, .5, 1): g.line(x(v), 30, x(v), 452, "line"); g.text(x(v), 470, pct(v), "middle")
        for i, n in enumerate(nm):
            y = 46 + 38 * i
            if q == 0: g.text(70, y + 4, "cash" if n == "CASH" else n, "end", "h" if n == "CASH" else "f")
            for k, dy, c in (("state", -9, "faint"), ("par", 0, "s1"), ("both", 9, "s0")):
                r = D[d, k, n]; g.rect(x(r["lo"]), y + dy - 3.5, max(x(r["hi"]) - x(r["lo"]), 2.5), 7, c, .75, 3, f"{n}, {k}: {pct(r['lo'])} to {pct(r['hi'])}")
            g.dot(x(D[d, "both", n]["point"]), y, 3.6, "fg")
    for X, c, t in ((230, "faint", "state only"), (370, "s1", "parameters only"), (550, "s0", "both")): g.rect(X, 484, 24, 8, c, .75, 3); g.text(X + 31, 493, t)
    g.dot(650, 488, 3.6, "fg"); g.text(661, 493, "the averaged book"); return g.out()
def b4():
    R = rd("b4_scores"); g = Svg(960, 330, "Predictive log-likelihood against the number of regimes, for normal and Student-t regimes, two chains each"); x = sc(.7, 6.3, 90, 800); y = sc(179500, 184000, 280, 30); base = NUM["b4.tot.n.1"]
    yax(g, y, range(180000, 184001, 1000), 90, 800, lambda v: f"{v:,.0f}"); xax(g, x, range(1, 7), 280, str); g.text(445, 318, "number of regimes", "middle"); g.text(90, 16, "Log-likelihood, 2006 to 2026", k="h"); D = {(r["kind"], int(r["K"])): r for r in R}
    v6 = D["n", 6]["ll"]; g.line(90, y(v6), 800, y(v6), "muted", 1, "3 3")
    for kd, c, t in (("n", "sig", "normal regimes"), ("t", "s0", "Student-t regimes")):
        p = [(x(k), y(D[kd, k]["ll"])) for k in range(1, 7) if D[kd, k]["ll"] > 179500]; ks = [k for k in range(1, 7) if D[kd, k]["ll"] > 179500]; g.path(p, c, 2.2)
        for k, (X, Y) in zip(ks, p):
            for q in ("chain1", "chain2"): g.dot(X, y(D[kd, k][q]), 2.6, c, f"{t}, {k}: one chain {D[kd, k][q]:,.0f}", .6)
            g.dot(X, Y, 5, c, f"{t}, {k}: {D[kd, k]['ll']:,.0f}")
        g.text(808, p[-1][1] + 4, t, k="f")
    g.text(x(1) + 10, 272, f"one normal: {base:,.0f}, off the chart"); return g.out()
RL = dict(one="One normal", em="Baum–Welch, 3 regimes", bayes="Bayesian, 3 regimes", risk="Regime Σ, one mean", equal="Equal weight")
def c1():
    R = rd("c1_path"); g = Svg(960, 400, "Growth of one dollar of excess return under five rules, 2006 to 2026, after costs, with the probability of the most volatile regime below"); x = sc(2006, 2027, 60, 800); hi = max(r[k] for r in R for k in RL); lo = min(r[k] for r in R for k in RL); y = sc(lo * .95, hi * 1.05, 280, 30, True)
    yax(g, y, [v for v in (.5, .75, 1, 1.5, 2, 3, 4, 6, 8, 10) if lo * .95 < v < hi * 1.05], 60, 800, lambda v: f"{v:g}"); g.text(60, 16, "Growth of 1, excess of cash, after 20 bp (log scale)", k="h")
    for k, c, w, d in (("equal", "faint", 2, ""), ("one", "fg", 1.8, ""), ("em", "s1", 1.6, ""), ("risk", "ok", 1.8, ""), ("bayes", "s0", 2.4, "")): g.path([(x(yr(r["date"])), y(r[k])) for r in R], c, w, d)
    last = -99
    for yy, k in sorted((y(R[-1][k]), k) for k in RL): yy = max(yy, last + 15); last = yy; g.text(808, yy + 4, RL[k].split(", 3")[0], k="f")
    z = sc(0, 1, 365, 310); yax(g, z, [0, 1], 60, 800, pct); g.area([(x(2006), 365)] + [(x(yr(r["date"])), z(r["p2"])) for r in R] + [(x(yr(R[-1]["date"])), 365)], "sig", .7); g.text(808, 342, "P(top regime)"); xax(g, x, range(2006, 2027, 4), 365, str)
    return g.out()
CAP = dict(
 flow="<b>The procedure.</b> Left: one Gibbs sweep, each block drawn given the last. Right: what the draws are for.",
 cloud="<b>Measured · Lab A1.</b> World 0, two hundred days around its first switch into stress after day 300. Orange is the truth. Blue: eight of the thousand sampled paths. They agree inside a spell and differ at its edges. Data: <code>a1_paths.csv</code>.",
 a1="<b>Measured · Lab A1.</b> One interval a world, 5% to 95%, dot at the posterior mean. Green, dashed: the truth. Orange intervals miss it. Data: <code>a1_worlds.csv</code>.",
 a2="<b>Measured · Lab A2.</b> The first 600 sweeps, two free volatilities, names never sorted. Blue is state 0, orange state 1. When the colours trade places, the sampler has crossed from one summit to the other. Data: <code>a2_draws.csv</code>.",
 a3="<b>Measured · Lab A3.</b> The same ten years of world 0 under four priors. Blue: calm. Orange: stress. Bars are 90% intervals, on a log scale. Data: <code>a3_sticky.csv</code>.",
 b1="<b>Measured · Lab B1.</b> Ten industries. Each stretch between dashed lines is scored by a model fitted on the 2,520 days before it. Data: <code>b1_path.csv</code>.",
 b2="<b>Measured · Lab B2.</b> Three regimes, five folds, 2006 to 2026. Zero is a full covariance in every regime. Data: <code>b2_scores.csv</code>.",
 b3="<b>Measured · Lab B3.</b> 1,000 draws, one solve each. Grey: the state is drawn and the parameters held at their posterior means. Purple: the parameters are drawn and the state averaged over. Blue: both drawn. Data: <code>b3_bands.csv</code>.",
 b4="<b>Measured · Lab B4.</b> The same industries, folds and scoring as Lab B1, with two chains a fold. Large dots pool both chains; small dots are the chains alone. The dashed line is six normal regimes. Data: <code>b4_scores.csv</code>.",
 c1="<b>Measured · Lab C1.</b> Refitted every four weeks, traded weekly. Below: the averaged probability that tomorrow is in the most volatile regime. Data: <code>c1_path.csv</code>.")
figs = dict(flow=flow, cloud=cloud, a1=a1, a2=a2, a3=a3, b1=b1, b2=b2, b3=b3, b4=b4, c1=c1)
def tbl(h, rows): return '<div class="scroll"><table class="num"><thead><tr>' + "".join(f"<th>{x}</th>" for x in h) + "</tr></thead><tbody>" + "".join("<tr>" + "".join(f"<td>{x}</td>" for x in r) + "</tr>" for r in rows) + "</tbody></table></div>"
N = lambda k, f: fmt(NUM[k], f)
def a1t():
    rows = []
    for p, t, f, u in (("a00", "Stay calm, a day", "f4", ".9900"), ("a11", "Stay stressed, a day", "f4", ".9600"), ("vol0", "Calm volatility, %", "p1", None), ("vol1", "Stress volatility, %", "p1", None), ("mean0", "Calm mean, %", "p1", None), ("mean1", "Stress mean, %", "p1", None)):
        tr = next(r["truth"] for r in rd("a1_worlds") if r["param"] == p); rows.append([t, fmt(tr, f), N(f"a1.{p}.em", f), N(f"a1.{p}.mean", f), N(f"a1.{p}.lo", f) + " to " + N(f"a1.{p}.hi", f), N(f"a1.cov.{p}", "p0") + "%"])
    return tbl(["World 0", "True", "Baum–Welch", "Posterior mean", "90% interval", "Coverage, 20 worlds"], rows)
def a3t(): return tbl(["", "Stay, calm", "Stay, stress", "Vol, calm", "Vol, stress", "Mean, calm", "Mean, stress"], [[t] + [N(f"a3.{m}.{p}", f) for p in ("a00", "a11", "vol0", "vol1", "mean0", "mean1")] for t, m, f in (("Effective draws of 6,000", "ess", "c0"), ("Split R-hat", "rhat", "f4"))])
def b1t(): return tbl(["Regimes", "Log-likelihood, 2006–2026", "Over one fewer", "± s.e.", "Folds won of 5"], [[str(k), N(f"b1.tot.{k}", "c0")] + ([N(f"b1.d.{k}", "c0"), N(f"b1.se.{k}", "c0"), N(f"b1.win.{k}", "d")] if k > 1 else ["", "", ""]) for k in range(1, 7)])
def b1r(): return tbl(["Three regimes, mean over folds", "Stay, a day", "Volatility, %", "Mean, % a year"], [[t, N(f"b1.stay.3.{j}", "f3"), N(f"b1.vol.3.{j}", "p1"), N(f"b1.mean.3.{j}", "p1")] for j, t in enumerate(("Calm", "Middle", "Crash"))])
def b2t(): return tbl(["Covariance", "10: free numbers", "gain ± s.e.", "49: free numbers", "gain ± s.e.", "95: free numbers", "gain ± s.e."],
    [["Full" if m == 0 else f"{m} factor" + "s" * (m > 1)] + [z for n in (10, 49, 100) for z in (([N(f"b2.par.{n}.{m}", "c0"), "0" if m == 0 else N(f"b2.d.{n}.{m}", "c0") + " ± " + N(f"b2.se.{n}.{m}", "c0")]) if f"b2.par.{n}.{m}" in NUM else ["", ""])] for m in (0, 1, 3, 5, 10)])
def b4t(): return tbl(["Regimes", "Normal", "Student-t", "t over normal ± s.e.", "t: over one fewer ± s.e.", "t: gap between chains"], [[str(k), N(f"b4.tot.n.{k}", "c0"), N(f"b4.tot.t.{k}", "c0"), N(f"b4.d.tn.{k}", "c0") + " ± " + N(f"b4.se.tn.{k}", "c0"), N(f"b4.d.t.{k}", "c0") + " ± " + N(f"b4.se.t.{k}", "c0") if k > 1 else "", N(f"b4.gap.t.{k}", "c0")] for k in range(1, 7)])
def b4r(): return tbl(["Two regimes, mean over folds", "Average spell, days", "Volatility, %", "ν, median"], [["Student-t, calm", N("b4.spt0", "f0"), N("b4.vol.2.0", "p1"), N("b4.nu.2.0", "d")], ["Student-t, volatile", N("b4.spt1", "f0"), N("b4.vol.2.1", "p1"), N("b4.nu.2.1", "d")], ["Normal, calm", N("b4.spn0", "f0"), N("b1.vol.2.0", "p1"), ""], ["Normal, volatile", N("b4.spn1", "f0"), N("b1.vol.2.1", "p1"), ""]])
def c1t(): return tbl(["Rule", "Return, % a year", "Volatility, %", "Sharpe, gross", "Sharpe, net", "Worst drawdown, %", "Turnover a year", "Cash, %"], [[RL[k], N(f"c1.ret.{k}", "p1"), N(f"c1.vol.{k}", "p1"), N(f"c1.gross.{k}", "f2"), N(f"c1.net.{k}", "f2"), N(f"c1.dd.{k}", "p0"), N(f"c1.to.{k}", "f1"), N(f"c1.cash.{k}", "p0")] for k in RL])
def c1f(): return tbl(["Net Sharpe by fold"] + ["2006–09", "2010–13", "2014–17", "2018–21", "2022–26"], [[RL[k]] + [N(f"c1.net.{k}.{y}", "f2") for y in (2006, 2010, 2014, 2018, 2022)] for k in RL])
tables = dict(a1=a1t, a3=a3t, b1=b1t, b1r=b1r, b2=b2t, b4=b4t, b4r=b4r, c1=c1t, c1f=c1f)
SRC = [("bhmm.q", "the library", ""), ("dump.q", "every lab, and the comparison", ""), ("mirror.py", "the same in NumPy", "py")]
WJ = "{\u2060{"
def main():
    b = open("doc/body.html").read(); no = [0]; fig = [0]
    def f(m): fig[0] += 1; return f'<figure id="fig-{m[1]}"><div class="fig">{figs[m[1]]()}</div><figcaption>{CAP[m[1]].replace("<b>", f"<b>Fig. {fig[0]}. ", 1)}</figcaption></figure>'
    b = re.sub(r"<!--FIG (\w+)-->", f, b); b = re.sub(r"<!--TABLE (\w+)-->", lambda m: tables[m[1]](), b)
    b = b.replace("<!--SRC-->", "<div>" + "".join(f'<details class="srcfile" id="src-{n.split(".")[0]}"><summary>{n}<span>{r}</span></summary><div class="code"><pre{" data-lang=" + chr(34) + l + chr(34) if l else ""}>{html.escape(open(n).read().replace("{{", WJ))}</pre></div></details>' for n, r, l in SRC) + "</div>")
    b = re.sub(r"<!--R (\w+)\|(.*?)-->", lambda m: (no.__setitem__(0, no[0] + 1), f'<div class="refitem"><span class="rtag">[{no[0]}] {m[1]}</span><div>{m[2]}</div></div>')[1], b)
    used = set()
    def num(m): used.add(m[1]); return fmt(NUM[m[1]], m[2])
    b = re.sub(r"\{\{([\w.]+) (\w+)\}\}", num, b).replace("{{engine}}", ENGINE).replace("{{nchecks}}", f"{len(EXP):,}")
    k = [0]; out = []
    for i, pg in enumerate(re.split(r'<!--PAGE id="([\w-]+)"-->', b)[1:]):
        if i % 2 == 0: pid = pg; continue
        notes = []
        def fn(m): k[0] += 1; notes.append((k[0], m[1])); return f'<sup class="fn" id="fr{k[0]}"><a href="#fn{k[0]}">{k[0]}</a></sup>'
        pg = re.sub(r"<!--FN (.*?)-->", fn, pg, flags=re.S)
        foot = '<div class="foot" role="note">' + "".join(f'<p id="fn{a}"><sup>{a}</sup>{t} <a href="#fr{a}" aria-label="back to the text">↩</a></p>' for a, t in notes) + "</div>" if notes else ""
        out.append(f'<section class="page" id="{pid}">{pg.strip()}\n{foot}<div class="pn">{i // 2 + 1}</div></section>')
    s = open("doc/head.html").read() + "\n".join(out) + '\n<a class="totop" href="#contents">↑ Contents</a>\n' + open("doc/tail.html").read() + "</body></html>\n"
    assert "{{" not in s.replace("{\u2060{", ""), re.findall(r"\{\{.{0,40}", s)[:3]
    s = s.replace("{\u2060{", "{{"); ids = re.findall(r'\bid="([^"]+)"', s); bad = [h for h in re.findall(r'href="#([^"]+)"', s) if h not in ids]
    assert not bad, bad; assert len(ids) == len(set(ids)), [i for i in ids if ids.count(i) > 1]
    open("index.html", "w").write(s); print(f"index.html: {len(s) // 1024} KB, {len(out)} pages, {k[0]} footnotes, {fig[0]} figures, {len(used)} numbers filled")
if __name__ == "__main__": main()
