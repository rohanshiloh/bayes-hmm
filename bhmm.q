/ bhmm.q — a Bayesian hidden Markov model for portfolios  (.bh namespace)
/ Weights with a Hidden State fitted one set of parameters by Baum–Welch. This file draws them instead: a whole
/ regime path by forward filtering and backward sampling, then the transition matrix given the path, then each
/ regime's mean and covariance given its days. That is one Gibbs sweep.
/ Load: q bhmm.q      Needs hmm.q (the filter, the simulator, the random stream, the optimiser), copied here
/ unchanged from hmm-portfolio, with mcmc.q and qp.q beside it.
/ Every draw comes from hmm.q's stream .hm.u, so mirror.py follows the chain draw for draw. Nothing here rejects.
/ Defined from the root with explicit .bh. names, for KDB-X, like qp.q.

if[not `hm in key `; system"l hmm.q"];

/ ── exact draws, with no rejection step ────────────────────────────────────────
/ gamma(a;1) for a vector of whole numbers a>0: the sum of a exponentials, all cut from one run of uniforms
.bh.gam:{[a] a:`long$a; neg sum each (0,-1_sums a) cut log .hm.u sum a};
/ chi-square for a vector of whole degrees of freedom v>1: twice a gamma, plus a squared normal where v is odd
.bh.chi2:{[v] g:2*.bh.gam v div 2; z:.hm.nrm count v; g+(v mod 2)*z*z};

/ ── priors: the same for every regime, so the names of the regimes mean nothing ─
/ mu | Sigma ~ N(m; Sigma/k), Sigma ~ IW(nu; S): Weights with Error Bars' prior: 6% a year worth 125 days,
/ 25% volatility and correlation 0.3 worth 10. Each row of A ~ Dirichlet: stay on the diagonal, 1 beside it.
.bh.STAY:19;
.bh.prior:{[n;K;stay] C:((0.25*0.25)%252)*0.3+0.7*.mc.eye n;
  `m`k`nu`S`al!(n#0.06%252;125f;n+11;10*C;1+(stay-1)*`long$.mc.eye K)};

/ ── one sweep ──────────────────────────────────────────────────────────────────
/ the path. Filter forward; draw the last state; walk back. J[j] is every day's draw supposing the next day's
/ state is j, so the walk back is a chain of look-ups.
.bh.pick:{[w;u] `long$sum (-1_c)<\:u*last c:sums w};            / w: K weights a day, K x T;  u: one uniform a day
.bh.path:{[P;L] u:.hm.u count L; K:count P`pi; if[K=1; :count[L]#0];
  w:flip .hm.fwd[P;L]`al; J:flip {[w;A;u;j] .bh.pick[w*A[;j];u]}[w;P`A;u] each til K;
  sT:first .bh.pick[enlist each w[;-1+count u];-1#u];
  reverse sT,{y x}\[sT;reverse -1_J]};
/ the transition matrix, from the path's counts
.bh.cnt:{[K;s] K cut @[(K*K)#0;(K*-1_s)+1_s;+;1]};
.bh.trans:{[al;s] K:count al; g:K cut .bh.gam raze al+.bh.cnt[K;s]; g%sum each g};
/ one regime: the normal-inverse-Wishart posterior from its days x, written with sums so that no days gives the
/ prior; then Bartlett's draw, Sigma = Z Z', Z = chol[S] inv[A]', and the mean m + Z z / sqrt k
.bh.post:{[pr;x] n:count pr`m; T:count x; k:T+pr`k; m:((pr[`k]*pr`m)+$[T;sum x;n#0f])%k;
  S:(pr`S)+$[T;flip[x] mmu x;(n;n)#0f]+(pr[`k]*(pr`m)*\:pr`m)-k*m*\:m;
  `m`k`nu`S!(m;k;T+pr`nu;S)};
.bh.niw:{[po] n:count po`m; d:sqrt .bh.chi2 po[`nu]-til n; l:.hm.nrm (n*n-1) div 2;
  ix:(where raze (til n)>\:til n),(n+1)*til n;
  Z:(.mc.chol po`S) mmu flip inv n cut @[(n*n)#0f;ix;:;l,d];
  (po[`m]+(Z mmu .hm.nrm n)%sqrt po`k; Z mmu flip Z)};
/ P -> P: path, then A, then each regime in turn. The path is kept in P`s. A prior with `fm runs the factor sweep,
/ one with `t the Student-t sweep.
.bh.sweep:{[pr;r;P] s:.bh.path[P;.bh.ll[P;r]]; K:count P`pi; A:.bh.trans[pr`al;s];
  if[`fm in key pr;
    g:{[pr;r;s;P;k] .bh.fdraw[pr;r where s=k;P[`mu]k;P[`B]k;P[`d]k]}[pr;r;s;P] each til K;
    :`pi`A`mu`S`s`B`d!(P`pi;A;g[;0];{(x[1] mmu flip x 1)+x[2]*.mc.eye count x 2} each g;s;g[;1];g[;2])];
  if[`t in key pr;
    g:{[pr;r;s;P;k] .bh.tdraw[pr;r where s=k;P[`mu]k;P[`S]k]}[pr;r;s;P] each til K;
    :`pi`A`mu`S`s`nu!(P`pi;A;g[;0];g[;1];s;g[;2])];
  g:{[pr;r;s;k] .bh.niw .bh.post[pr;r where s=k]}[pr;r;s] each til K;
  `pi`A`mu`S`s!(P`pi;A;g[;0];g[;1];s)};

/ ── a factor covariance inside a regime ────────────────────────────────────────
/ r = mu + B f + e, f ~ N(0;I) with m factors, e ~ N(0;diag d). Given the days of a regime: draw f, then every
/ name is one regression on (1,f), all sharing the same inverse V. Only B B' + diag d is ever read off, so the
/ rotation of the factors does not matter. Each regime needs at least one day.
.bh.fprior:{[n;K;m;stay] .bh.prior[n;K;stay],`fm`fnu`fs!(m;10;10*0.3*(0.25*0.25)%252)};
.bh.finit:{[P;m] L:.mc.chol each P`S; B:{[m;l] m#'l}[m] each L; dg:.hm.dg each P`S;
  P,`B`d!(B;{[g;b] (0.1*g)|g-sum each b*b}'[dg;B])};
.bh.fdraw:{[pr;x;mu;B;d] T:count x; n:count d; m:pr`fm; Bd:B%d; G:inv .mc.eye[m]+flip[B] mmu Bd;
  f:(((x-\:mu) mmu Bd) mmu G)+((T;m)#.hm.nrm T*m) mmu flip .mc.chol G;
  X:1f,'f; V:inv (.mc.eye[m+1]*pr[`k],m#1f)+flip[X] mmu X;
  h:@[flip[X] mmu x;0;+;pr[`k]*pr`m]; M:V mmu h;
  sq:pr[`fs]+(sum x*x)+(pr[`k]*(pr`m)*pr`m)-sum M*h;
  d:sq%.bh.chi2 n#T+pr`fnu; C:M+(.mc.chol[V] mmu (m+1;n)#.hm.nrm n*m+1)*\:sqrt d;
  (C 0;flip 1_C;d)};

/ ── Student-t regimes ──────────────────────────────────────────────────────────
/ r | s=k ~ t with nu degrees of freedom: normal given a scale for the day, r | w ~ N(mu;S%w), w ~ gamma(nu%2)%nu%2.
/ nu is whole and on a grid, so that w is a chi-square with whole degrees of freedom. The covariance is S*nu%nu-2.
.bh.NU:3 4 5 6 8 10 14 20 30 50;
.bh.tprior:{[n;K;stay] .bh.prior[n;K;stay],enlist[`t]!enlist 1b};
.bh.tinit:{[P] P,enlist[`nu]!enlist (count P`pi)#10};
.bh.tcov:{[P] P[`S]:P[`S]*P[`nu]%-2+P`nu; P};
.bh.tcon:{[n;v] (.mc.lgam 0.5*v+n)-(.mc.lgam 0.5*v)+0.5*n*log .mc.pi*v};
.bh.maha:{[r;m;S] d:r-\:m; sum each d*d mmu inv S};
.bh.tll:{[P;r] n:count first r;
  flip {[r;n;m;S;v] .bh.tcon[n;v]-(sum log .hm.dg .mc.chol S)+0.5*(v+n)*log 1+.bh.maha[r;m;S]%v}[r;n]'[P`mu;P`S;P`nu]};
.bh.ll:{[P;r] $[`nu in key P;.bh.tll[P;r];.hm.ll[P;r]]};
/ .bh.post with a weight w for every day
.bh.tpost:{[pr;x;w] n:count pr`m; T:count x; k:(pr`k)+sum w; m:((pr[`k]*pr`m)+$[T;sum x*w;n#0f])%k;
  S:(pr`S)+$[T;flip[x*w] mmu x;(n;n)#0f]+(pr[`k]*(pr`m)*\:pr`m)-k*m*\:m;
  `m`k`nu`S!(m;k;T+pr`nu;S)};
/ nu from its grid with the scales integrated out, then the scales given nu, then (mu;S) from the weighted days
.bh.tdraw:{[pr;x;mu;S] T:count x; n:count mu; q:$[T;.bh.maha[x;mu;S];0#0f];
  l:{[q;T;n;v] (T*.bh.tcon[n;v])-0.5*(v+n)*sum log 1+q%v}[q;T;n] each .bh.NU;
  v:.bh.NU first .bh.pick[enlist each exp l-max l;.hm.u 1]; w:$[T;(.bh.chi2 T#v+n)%v+q;0#0f];
  .bh.niw[.bh.tpost[pr;x;w]],v};

/ ── a chain ────────────────────────────────────────────────────────────────────
/ a start that knows nothing: days cut by the size of the average move, at the quantiles q
.bh.init:{[r;q] a:abs avg each r; c:(asc a) floor q*count a; g:`long$$[count q;sum a>/:c;count[a]#0]; K:1+count q;
  m:.hm.mstep[r;flip `float$g=/:til K];
  `pi`A`mu`S`s!(K#1%K;$[K=1;1 1#1f;(0.05%K-1)+(0.95-0.05%K-1)*.mc.eye K];m[;0];m[;1];g)};
/ the calmest regime first. The prior treats all regimes alike, so sorting each draw afterwards gives exactly the
/ posterior under the constraint vol_0 < vol_1 < ...: the ordering and the relabelling are one method.
.bh.ord:{[P] o:iasc ({sum .hm.dg x} each P`S)*$[`nu in key P;(P`nu)%-2+P`nu;1f]; if[o~til count o; :P];
  k:key[P] except `A`s; P[k]:P[k]@\:o; P[`A]:P[`A][o;o]; if[`s in key P; P[`s]:(iasc o) P`s]; P};
/ n sweeps from P, the first b dropped, each draw sorted. A table: one row a draw, columns pi A mu S s.
.bh.run:{[pr;r;P;n;b] .bh.ord each b _ .bh.sweep[pr;r]\[n;P] 1+til n};
/ the same, keeping every th-th draw after b
.bh.chain:{[pr;r;P;n;b;th] .bh.ord each (.bh.sweep[pr;r]\[n;P]) b+th*1+til (n-b) div th};
.bh.QS:1 2 3 4 5 6!(0#0f;enlist 0.8;0.6 0.9;0.5 0.8 0.95;0.4 0.7 0.85 0.95;0.35 0.6 0.75 0.87 0.95);   / starts
/ what the labs read off a draw: stay probabilities, then the equal-weighted book's volatility and mean, a year
.bh.sum:{[P] w:n#1%n:count first P`mu;
  (.hm.dg P`A),(sqrt .hm.YR*{[w;S] w wsum S mmu w}[w] each P`S),.hm.YR*P[`mu] mmu w};

/ ── Lab A2: Weights with a Hidden State's two free numbers, sampled ─────────────
/ One series, both means at its average, both states kept with probability a. Free: the two variances.
/ v ~ scaled inverse chi-square, 4 degrees of freedom at the sample's variance. sw=1b: a fair coin swaps the names.
.bh.vsweep:{[x;a;sw;v] s:.bh.path[P;.hm.ll[P:.hm.P2[x;a;sqrt v];enlist each x]]; d:{x*x} x-avg x;
  v:((4*avg d)+{[d;s;k] sum d where s=k}[d;s] each 0 1)%.bh.chi2 4+sum each s=/:0 1;
  $[sw;$[0.5>first .hm.u 1;reverse v;v];v]};
.bh.vrun:{[x;a;sw;v;n] 1_.bh.vsweep[x;a;sw]\[n;v]};

/ ── real returns: Ken French's daily files ──────────────────────────────────────
/ data/raw holds the zips as downloaded. The first table of each is value-weighted returns in percent; -99.99 is
/ missing. Returns (dates as yyyymmdd; names; excess returns, one row a day). A name with a missing day in the
/ span is dropped, never filled.
.bh.RAW:"data/raw/"; .bh.TIN:2520;
.bh.FILES:10 49 100!("10_Industry_Portfolios_daily";"49_Industry_Portfolios_daily";"100_Portfolios_10x10_Daily");
.bh.file:{[z] t:system"unzip -p ",.bh.RAW,z,"_CSV.zip"; h:first where t like ",*"; l:(h+1)_t;
  l:(first where not l like "[12][0-9]*")#l; hd:(t h) except "\r"; if["\r"=last first l; l:-1_'l];
  nm:`$trim each 1_"," vs hd; X:(("J",count[nm]#"F");",") 0: l;
  (X 0;nm;{?[x<=-99;0n;x]%100} each 1_X)};
.bh.returns:{[n] a:.bh.file .bh.FILES n; f:.bh.file "F-F_Research_Data_Factors_daily"; if[not a[0]~f 0; '"dates differ"];
  k:where 19951201<=a 0; x:(a[2][;k])-\:f[2;3] k; ok:where not any each null x; ((a 0) k;a[1] ok;flip x ok)};
/ five folds: fit on the 2,520 days before, score the next four years. Rows (first; split; end)
.bh.FOLDS:2006 2010 2014 2018 2022;
.bh.folds:{[d] c:(d binr 10000*.bh.FOLDS),count d; flip (-1_c-.bh.TIN;-1_c;1_c)};

/ ── the score: tomorrow's density, averaged over the draws, a day at a time ───────
/ a draw's filter over r, and log p(r_t | the days before): one number a day
.bh.day:{[P;r] L:.bh.ll[P;r]; f:.hm.fwd[P;L]; (f`al;(log f`c)+max each L)};
.bh.dens:{[Ds;r;T0] {[r;T0;P] T0 _ .bh.day[P;r] 1}[r;T0] each Ds};  / D x days
.bh.lme:{[X] m:max X; m+log avg exp X-\:m};                         / log of the mean of the densities, a day
.bh.lastp:{[Ds;r] {[x;P] last .bh.day[P;x] 0}[-252#r] each Ds};     / each draw's filter on the last day of r

/ ── weights ─────────────────────────────────────────────────────────────────────
/ mean and covariance of a mixture: weights p, one mean and one covariance per component
.bh.mixm:{[p;mu;S] m:p mmu mu; (m;(sum p*S)+((flip mu*p) mmu mu)-m*\:m)};
.bh.book:{[o;x] .hm.solve[o;.hm.DEL] . .hm.aug . x};               / x: (daily mean; daily covariance)
/ Baum–Welch for any number of regimes: hmm.q's step, this file's start, stopped at a gain below 0.01
.bh.go:{[x] ll:x`ll; $[2>count ll;1b;(400>count ll)&1e-2<=(last ll)-ll -2+count ll]};
.bh.em:{[r;q] x:.bh.go .hm.step[r]/`P`ll!(`pi`A`mu`S#.bh.init[r;q];`float$()); P:.bh.ord x`P; k:count P`pi;
  P[`pi]:k#1%k; (P;count x`ll)};

/ ── every draw's filter, one bar at a time ──────────────────────────────────────
/ .bh.prep lays D draws of K regimes out once, so that one matrix product gives all D x K densities.
/ The state is p, K rows of D: P(regime | the bars so far) under each draw.
.bh.prep:{[Ds] K:count first Ds`pi; n:count first first Ds`mu; k:til K;
  Li:{inv .mc.chol x} each raze Ds`S; o:Li mmu' raze Ds`mu; A:Ds`A;
  c:({sum log .hm.dg x} each Li)-0.5*n*log 2*.mc.pi;
  `M`o`c`A`K`n`J!(raze flip Li;raze flip o;flip K cut c;{[A;K;i] {[A;i;j] A[;i;j]}[A;i] each til K}[A;K] each k;K;n;count Li)};
/ (the new p; log of tomorrow's density averaged over the draws, at the bar x)
.bh.updall:{[C;p;x] z:(C[`M] mmu x)-C`o; l:C[`c]-0.5*flip C[`K] cut sum (C`n`J)#z*z; m:max max l;
  a:(exp l-m)*{[p;A;j] sum p*A[;j]}[p;C`A] each til C`K; s:sum a; (a%\:s;m+log avg s)};
/ tomorrow's moments from p, for the optimiser: mixture over draws and regimes
.bh.tomorrow:{[Ds;C;p] q:{[p;A;j] sum p*A[;j]}[p;C`A] each til C`K; .bh.mixm[(raze flip q)%count Ds;raze Ds`mu;raze Ds`S]};
