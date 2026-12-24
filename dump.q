/ dump.q — the labs, on the shared random stream.   Run from the repo root:
/   q dump.q            every lab, one after another
/   q dump.q B1 B2      only these. Labs do not depend on each other, so each can have its own process
/   q dump.q check      no lab: gather every lab's log into bhmmData.txt and count the passes
/ Each lab writes bench/*.csv, bench/numbers/LAB.csv and LAB.log: every number beside the mirror's, PASS or FAIL.
/ bench/expected/LAB.csv is the mirror's answer and is only read here. A lab that fails prints its error and the
/ rest still run.

system"l bhmm.q"; system"P 0"; system"mkdir -p bench/numbers";

.d.E:(); .d.err:();
.d.put:{[k;v] .d.E,:enlist (`$k;`float$v);};
.d.csv:{[f;c;v] (hsym `$"bench/",f,".csv") 0: csv 0: flip c!v;};
.d.se:{[z] w:count[z] div 21; (sqrt w)*sdev sum each 21 cut (21*w)#z};   / of a sum over days: by months, since days cluster
TIN:.hm.TIN; PN:("a00";"a11";"vol0";"vol1";"mean0";"mean1"); q3:.mc.qt[0.05 0.5 0.95]; q2:.mc.qt[0.05 0.95];
.d.worlds:{[] WR::{[w] .hm.s:100+w; x:.hm.sim 5040; (TIN#x`s;TIN#x`r)} each til 20; r0::WR[0;1];};
K3:3;                                                            / the number of regimes B2 to C2 use

/ ── A1: twenty worlds, 90% intervals against the truth ─────────────────────────
.d.a1:{[] .d.worlds[]; pr:.bh.prior[10;2;.bh.STAY];
  f:{[P] .bh.sum[P],(sqrt .hm.YR*raze .hm.dg each P`S),(.hm.YR*raze P`mu),avg P`s};
  one:{[pr;f;w] .hm.s:500+w; r:WR[w;1]; D:.bh.run[pr;r;.bh.init[r;enlist 0.8];1200;200];
    if[w=0; st:WR[0;0]; sw:1+where (1=1_st)&0=-1_st; ix:(-60+first sw where sw>300)+til 200; S:D`s;    / a cloud of paths
      .d.csv["a1_paths";`day`state`p,`$"d",/:string til 8;(ix;st ix;(avg S) ix),S[125*til 8;ix]]];
    (f each D;avg WR[w;0]=0.5<avg D`s)}[pr;f];
  Z:one each til 20; X:Z[;0];
  mt:.hm.MU%.hm.YR; St:.hm.SIG%.hm.YR; e:{[m;S;k] .hm.eqw[m;S;k]}[mt;St] each 0 1;
  tr:(.hm.dg .hm.TA),e[;1],e[;0],(sqrt raze .hm.dg each .hm.SIG),raze .hm.MU;
  b:{[x] flip q2 each flip 46#'x} each X; lo:b[;0]; hi:b[;1]; in1:{[t;l;h] (l<=t)&t<=h}[tr]'[lo;hi];
  .d.put'["a1.cov.",/:PN;avg each flip 6#'in1];
  .d.put'[("a1.cov.nameVol0";"a1.cov.nameVol1";"a1.cov.nameMean0";"a1.cov.nameMean1");{[z;i] avg raze z[;i+til 10]}[in1] each 6 16 26 36];
  P:first .hm.em r0; eb:.hm.eqw[P`mu;P`S] each 0 1; em:(.hm.dg P`A),eb[;1],eb[;0];
  x0:flip X 0;
  {[em;x0;lo;hi;j] .d.put'[("a1.",PN j),/:(".em";".mean";".lo";".hi");(em j;avg x0 j;lo[0;j];hi[0;j])]}[em;x0;lo;hi] each til 6;
  {[em;x0;j] .d.put'[("a1.dur",string j),/:(".em";".lo";".med";".hi");(1%1-em j),q3 1%1-x0 j]}[em;x0] each 0 1;
  .d.put'[("a1.acc";"a1.acc0");(avg Z[;1];Z[0;1])];
  .d.put'[("a1.share.lo";"a1.share.hi";"a1.share.true");(q2 x0 46),avg WR[0;0]];
  wj2:(til 20) cross til 6; g:{[M;wj2] M ./: wj2}[;wj2];
  .d.csv["a1_worlds";`world`param`truth`mean`lo`hi;(wj2[;0];`$PN wj2[;1];tr wj2[;1];g {avg x} each X;g lo;g hi)];
  .d.csv["a1_draws";(`$PN),`share;x0 (til 6),46];};

/ ── A2: the two summits, sampled ───────────────────────────────────────────────
.d.a2:{[] .d.worlds[]; x:avg each r0; R:();
  one:{[x;T;sw] y:T#x; .hm.s:700+T; V:.bh.vrun[y;0.98;sw;(0.5 1.5)*var y;2000]; q:sqrt .hm.YR*V;
    top:q[;0]>q[;1]; so:asc each q; tag:".",string[T],".",$[sw;"swap";"plain"];
    .d.put'[("a2.flips";"a2.top";"a2.m0";"a2.m1";"a2.lo";"a2.hi"),\:tag;
      (sum 1_differ top;avg top;avg q[;0];avg q[;1];avg so[;0];avg so[;1])];
    if[sw; k:first each .mc.qt[enlist 0.5] each flip sqrt asc each V;
      l:.hm.ll2[y;0.98;k[0],dev y;k[1],dev y]; .d.put["a2.gap.",string T;l[0]-l 1]];
    (2000#T;2000#`long$sw;til 2000;q[;0];q[;1])}[x];
  R:raze {[one;T] a:one[T;0b]; b:one[T;1b]; (a;b)}[one] each 125 250 500 1000 2520;
  .d.csv["a2_draws";`days`swap`draw`s0`s1;(,'/) R];};

/ ── A3: four chains from four starts; then the prior's stickiness ──────────────
.d.a3:{[] .d.worlds[]; go:{[stay;q;sd] .hm.s:sd; .bh.sum each .bh.run[.bh.prior[10;2;stay];r0;.bh.init[r0;enlist q];2000;500]};
  X:go[19]'[0.5 0.7 0.8 0.95;900+til 4];
  {[X;j] c:X[;;j]; .d.put["a3.ess.",PN j;sum .mc.ess each c]; .d.put["a3.rhat.",PN j;.mc.rhatSplit c]}[X] each til 6;
  ix:5*til 300;
  .d.csv["a3_chains";(`chain`draw,`$PN);(raze 300#'til 4;raze 4#enlist ix),flip raze X[;ix]];
  ST:1 19 199 1999; Y:go[;0.8;]'[ST;950+til 4];
  rw:raze {[Y;ST;c] {[Y;ST;c;j] x:Y[c][;j]; b:q3 1%1-x; e:.mc.ess x; t:string[j],".",string ST c;
    .d.put'[("a3.dur";"a3.durlo";"a3.durhi";"a3.essA"),\:t;(b 1;b 0;b 2;e)]; (ST c;j),b,e}[Y;ST;c] each 0 1}[Y;ST] each til 4;
  .d.csv["a3_sticky";`stay`regime`lo`med`hi`ess;flip rw];};

/ ── B1: how many regimes? ten years to fit, the next four to score, five times ─────
.d.b1:{[] a:.bh.returns 10; d:a 0; r:a 2; fo:.bh.folds d; .d.put["b1.days";count d]; KS:1+til 6;
  one:{[r;K;i;f] .hm.s:(1000+10*K)+i; x:r f[0]+til TIN; Ds:.bh.chain[.bh.prior[10;K;.bh.STAY];x;.bh.init[x;.bh.QS K];1000;200;8];
    F:.bh.dens[Ds;r (f[1]-252)+til 252+f[2]-f 1;252]; (.bh.lme F;avg sum each F;avg .bh.sum each Ds)};
  Z:KS!{[one;r;fo;K] one[r;K]'[til 5;fo]}[one;r;fo] each KS;
  {[Z;K] z:Z K; k:string K; {[k;y;l] .d.put["b1.ll.",k,".",string y;sum l]}[k]'[.bh.FOLDS;z[;0]];
    q:avg each flip z[;2]; {[k;K;q;j] t:k,".",string j; .d.put'[("b1.stay.";"b1.vol.";"b1.mean."),\:t;q j+0,K,2*K]}[k;K;q] each til K;
    .d.put["b1.tot.",k;sum sum each z[;0]]}[Z] each KS;
  {[Z;K] k:string K; u:Z[K][;0]; v:Z[K-1][;0]; z:raze u-v;
    .d.put'[("b1.d.";"b1.se.";"b1.win."),\:k;(sum z;.d.se z;sum (sum each u)>sum each v)]}[Z] each 1_KS;
  ki:KS cross til 5; g:{[Z;x] y:Z[x 0;x 1]; (sum y 0;y 1;avg y 0)}[Z] each ki;
  .d.csv["b1_folds";`K`fold`ll`oneDraw`perDay;(ki[;0];.bh.FOLDS ki[;1]),flip g];
  ix:5*til ceiling (count[d]-fo[0;1])%5; cu:{[Z;ix;K] (sums raze Z[K][;0]-Z[1][;0]) ix}[Z;ix] each 1_KS;
  .d.csv["b1_path";`date,`$"k",/:string 1_KS;(enlist d fo[0;1]+ix),cu];};

/ ── B2: the covariance inside a regime, on 10, 49 and 95 portfolios ───────────────
.d.b2:{[] one:{[n0;m] a:.bh.returns n0; r:a 2; n:count first r; fo:.bh.folds a 0;
    raze {[n0;m;r;n;i;f] .hm.s:2000+(100*m)+(10*n0)+i; x:r f[0]+til TIN; P:.bh.init[x;.bh.QS K3];
      pr:$[m;.bh.fprior[n;K3;m;.bh.STAY];.bh.prior[n;K3;.bh.STAY]];
      Ds:.bh.chain[pr;x;$[m;.bh.finit[P;m];P];500;100;8];
      .bh.lme .bh.dens[Ds;r (f[1]-252)+til 252+f[2]-f 1;252]}[n0;m;r;n]'[til 5;fo]};
  rw:raze {[one;n0;ms] n:count .bh.returns[n0] 1; .d.put["b2.n.",string n0;n]; S:one[n0] each ms;
    {[n0;n;S0;m;z] t:string[n0],".",string m; .d.put["b2.tot.",t;sum z];
      .d.put["b2.par.",t;K3*$[m;(2*n)+(n*m)-(m*m-1)%2;n+(n*n+1)%2]];
      if[m; .d.put["b2.d.",t;sum z-S0]; .d.put["b2.se.",t;.d.se z-S0]]; (n;m;sum z;(avg z-S0)%n)}[n0;n;S 0]'[ms;S]
    }[one]'[10 49 100;(0 1 3 5;0 1 3 5 10;0 1 3 5 10)];
  .d.csv["b2_scores";`names`factors`ll`gain;flip rw];};

/ ── B3: weights with both error bars ──────────────────────────────────────────────
.d.fit3:{[r;seed;n;b;th] .hm.s:seed; .bh.chain[.bh.prior[10;K3;.bh.STAY];r;.bh.init[r;.bh.QS K3];n;b;th]};
.d.b3:{[] o:.hm.open 11; a:.bh.returns 10; d:a 0; r:a 2; nm:a[1],`CASH;
  sol:{[o;m;S] .bh.book[o;(m;S)]}[o];
  one:{[sol;d;r;nm;j;tag;dt] T:1+d bin dt; x:r (T-TIN)+til TIN; Ds:.d.fit3[x;3000+j;2200;200;2]; D:count Ds; .hm.s:3100+j; u:.hm.u D;
    p:(.bh.lastp[Ds;x]) mmu' Ds`A; k:.bh.pick[flip p;u]; .d.put["b3.day.",tag;d T-1];
    Pm:`pi`A`mu`S!(K3#1%K3;(sum Ds`A)%D;(sum Ds`mu)%D;(sum Ds`S)%D); pm:(first .bh.lastp[enlist Pm;x]) mmu Pm`A; km:.bh.pick[D#'pm;u];
    MU:Ds`mu; SS:Ds`S;
    W:`both`state`par!(sol'[MU@'k;SS@'k];sol'[Pm[`mu] km;Pm[`S] km];sol .' .bh.mixm'[p;MU;SS]);
    pt:sol . .bh.mixm[(raze p)%D;raze MU;raze SS];
    {[tag;p;i] .d.put'[("b3.p";"b3.plo";"b3.phi"),\:string[i],".",tag;(enlist avg p i),q2 p i]}[tag;flip p] each til K3;
    rw:raze {[tag;nm;pt;z;w] b:q2 each flip w; t:string[z],".",tag;
      .d.put'[("b3.width.";"b3.cash.";"b3.allcash."),\:t;(avg b[;1]-b[;0];avg w[;10];avg w[;10]>0.99)];
      flip (11#`$tag;11#z;nm;pt;avg w;b[;0];b[;1];avg each flip w>0.001)}[tag;nm;pt]'[key W;value W];
    .d.put["b3.ptcash.",tag;pt 10]; rw}[sol;d;r;nm];
  .d.csv["b3_bands";`date`kind`name`point`mean`lo`hi`held;flip raze one'[til 3;("calm";"now";"crash");20171229 20261030 20200320]];};

/ ── B4: Student-t regimes: a known truth, then one to six of them against as many normal ones ──
.d.b4:{[] .hm.s:100; w:.hm.sim 5040; st:TIN#w`s; x:TIN#w`r; vt:5 10 st; m:.hm.MU[st]%.hm.YR; .hm.s:6000;
  y:m+(x-m)*sqrt (vt-2)%.bh.chi2 vt; pr:.bh.tprior[10;2;.bh.STAY];                / the same covariances, t tails
  {[pr;z;sd;tag] .hm.s:sd; D:.bh.chain[pr;z;.bh.tinit .bh.init[z;enlist 0.8];1200;200;1]; V:D`nu; Q:.bh.sum each .bh.tcov each D;
    {[V;Q;tag;j] n:string j; .d.put'[("b4.nu",n),/:(".lo.";".med.";".hi."),\:tag;q3 V[;j]];
      .d.put'[("b4.vol",n),/:(".lo.";".hi."),\:tag;q2 Q[;2+j]]}[V;Q;tag] each 0 1}[pr]'[(y;x);6001 6002;(enlist "t";enlist "n")];
  a:.bh.returns 10; r:a 2; fo:.bh.folds a 0; KS:1+til 6;
  one:{[r;fo;kd;K] pr:($[kd="t";.bh.tprior;.bh.prior])[10;K;.bh.STAY];
    G:{[r;kd;K;pr;c;i;f] .hm.s:6100+(1000*c)+(100*kd="t")+(10*K)+i; x:r f[0]+til TIN; P:.bh.init[x;.bh.QS K];
      Ds:.bh.chain[pr;x;$[kd="t";.bh.tinit P;P];1000;200;8]; F:.bh.dens[Ds;r (f[1]-252)+til 252+f[2]-f 1;252];
      (F;sum .bh.lme F;$[kd="t";(`float$Ds`nu),'.bh.sum each .bh.tcov each Ds;()])}[r;kd;K;pr];
    A:G[0]'[til 5;fo]; B:G[1]'[til 5;fo]; z:{.bh.lme x,y}'[A[;0];B[;0]]; k:kd,".",string K;      / both chains' draws, pooled
    ct:(sum A[;1];sum B[;1]); .d.put'[("b4.tot.";"b4.gap."),\:k;(sum sum each z;abs ct[0]-ct 1)];
    if[kd="t"; W:raze A[;2],B[;2]; {[W;K;j] n:string[K],".",string j;
      .d.put'[("b4.nu.";"b4.stay.";"b4.vol."),\:n;(first .mc.qt[enlist 0.5;W[;j]];avg W[;K+j];avg W[;j+2*K])]}[W;K] each til K];
    (z;ct)}[r;fo];
  N:KS!one["n"] each KS; S:KS!one["t"] each KS;
  cmp:{[tag;u;v] z:raze u-v; .d.put'[("b4.d.";"b4.se.";"b4.win."),\:tag;(sum z;.d.se z;sum (sum each u)>sum each v)]};
  {[cmp;N;S;K] cmp["tn.",string K;S[K]0;N[K]0]}[cmp;N;S] each KS;
  {[cmp;N;S;K] cmp["t.",string K;S[K]0;S[K-1]0]; cmp["n.",string K;N[K]0;N[K-1]0]}[cmp;N;S] each 1_KS;
  g:{[M;K] (sum sum each M[K]0),M[K]1}; v:raze {[g;N;S;K] (g[N;K];g[S;K])}[g;N;S] each KS;
  .d.csv["b4_scores";`kind`K`ll`chain1`chain2;(12#`n`t;raze 2#'KS),flip v];};

/ ── C1: walk forward: refit every four weeks, filter daily, trade weekly, pay 20 bp ──
/ a model's moments for each decision day: weights p over its draws and regimes
.d.mom:{[Q;w;ix] A:Q`A; al:{[w;ix;P] .bh.day[P;w][0] ix}[w;ix] each Q; q:al mmu' A;     / draws x days x regimes
  ({[Q;q;j] .bh.mixm[(raze q[;j])%count q;raze Q`mu;raze Q`S]}[Q;q] each til count ix;(sum q)%count q)};
/ one refit: x holds the last draw; the rest is what this block of four weeks needs
.d.refit:{[r;f;x;i] t:f[1]+20*i; X:r (t-TIN)+til TIN; e:(t+20)&f 2; w:r (t-252)+til 252+e-t; ix:251+5*til ceiling (e-t)%5;
  nb:$[i;120 20;300 200]; Ds:.bh.chain[.bh.prior[10;K3;.bh.STAY];X;$[i;x 0;.bh.init[X;.bh.QS K3]];nb 0;nb 1;2]; E1:.bh.em[X;.bh.QS K3];
  po:.bh.post[.bh.prior[10;1;.bh.STAY];X]; v:(1+1%po`k)*(po`S)%po[`nu]-11; b:.d.mom[Ds;w;ix]; m:.d.mom[enlist E1 0;w;ix];
  (last Ds;(t-252)+ix;count[ix]#enlist (po`m;v);m 0;b 0;b 1;m 1;E1 1)};
.d.c1:{[] a:.bh.returns 10; d:a 0; r:a 2; fo:.bh.folds d; T0:fo[0;1]; n:count r; R:T0 _ r,'0f;
  B:raze {[r;i;f] .hm.s:4000+i; .d.refit[r;f]\[();til ceiling (f[2]-f 1)%20]}[r]'[til 5;fo];
  ds:raze B[;1]; o:.hm.popen[11;1]; pB:raze B[;5]; pE:raze B[;6];
  bk:{[o;M] {[o;w;x] y:.hm.aug . x; .hm.plan[o;enlist y 0;enlist y 1;w]}[o]\[(10#0f),1f;M]}[o];
  m1:raze B[;2]; mb:raze B[;4];
  W:`one`em`bayes`risk`equal!(bk m1;bk raze B[;3];bk mb;bk flip (m1[;0];mb[;1]);count[ds]#enlist (10#0.1),0f);
  st:1+ds; ln:1_deltas st,n; yr:(n-T0)%.hm.YR; .d.put'[("c1.fits";"c1.trades";"c1.years";"c1.iters");(count B;count ds;yr;avg B[;7])];
  x:{[R;T0;st;ln;yr;fo;k;w] g:sum each R*w where ln; tr:sum each abs 10#/:1_deltas w; h:g-@[count[g]#0f;(1_st)-T0;:;.hm.BPS*tr]; s:string k;
    .d.put'[("c1.gross.";"c1.net.";"c1.ret.";"c1.vol.";"c1.dd.";"c1.to.";"c1.cash."),\:s;
      (.hm.sr g;.hm.sr h;.hm.YR*avg h;(sqrt .hm.YR)*sdev h;.hm.dd h;(sum tr)%yr;avg w[;10])];
    {[h;T0;s;y;f] .d.put["c1.net.",s,".",string y;.hm.sr h (f[1]-T0)+til f[2]-f 1]}[h;T0;s]'[.bh.FOLDS;fo]; h}[R;T0;st;ln;yr;fo]'[key W;value W];
  x:key[W]!x;
  {[x;a;b] z:x[a]-x b; t:string[a],".",string b; w:21*count[z] div 21; .d.put'[("c1.d.";"c1.se."),\:t;(.hm.YR*avg z;.hm.YR*(.d.se z)%w)]}[x]'[`em`bayes`bayes`bayes`risk`risk`risk;`one`one`em`equal`one`bayes`equal];
  .d.put["c1.gapP";0.5*avg sum each abs pB-pE]; ix:((ds+ln)&n-1)-T0; P3:flip pB;
  .d.csv["c1_path";`date`one`em`bayes`risk`equal`p0`p1`p2`cash;(enlist d ds),({[ix;h] (prds 1+h) ix}[ix] each value x),P3,enlist W[`bayes][;10]];
  .qp.free o`h;};

/ ── C2: every draw's filter, one bar at a time ─────────────────────────────────────
.d.c2:{[] r:.bh.returns[10] 2; x:r (count[r]-252+TIN)+til TIN; Ds:.d.fit3[x;5000;1000;200;8]; w:-504#r; C:.bh.prep Ds;
  p0:flip .bh.lastp[Ds;x]; f:.bh.lme .bh.dens[Ds;w;252]; al:{[w;P] 252 _ .bh.day[P;w] 0}[w] each Ds;   / D x days x K
  t0:.z.p; z:{[C;x;y] .bh.updall[C;x 0;y]}[C]\[(p0;0f);252 _ w]; dt:.z.p-t0;
  .d.put'[("c2.draws";"c2.maxp";"c2.maxl";"c2.ll";"c2.us");
    (count Ds;max {max raze abs x} each (flip each z[;0])-flip al;max abs z[;1]-f;sum z[;1];1e-3*(`long$dt)%252)];};

/ ── run, and compare with the mirror ───────────────────────────────────────────────
.d.fmt:{("FAIL";"PASS")[x`ok],"  ",(22$string x`name),"  q ",(22$.Q.s1 x`got),"  mirror ",(22$.Q.s1 x`val),"  tol ",string x`tol};
/ a lab's numbers from its CSV, beside the mirror's: one line each
.d.cmp:{[k] T:("SF";enlist csv) 0: hsym `$"bench/numbers/",k,".csv"; X:("SFF";enlist csv) 0: hsym `$"bench/expected/",k,".csv";
  X:update got:(T[`name]!T`val) name from X; .d.fmt each update ok:(not null got)&(abs val-got)<=tol+1e-9 from X};
.d.run:{[k] .d.E:(); .d.err:(); t0:.z.p; f:`$".d.",lower k; n:"bench/numbers/",k; l:();
  @[value f;::;{[k;e] .d.err,:enlist "FAIL  ",k," '",e;}[k]];
  if[count .d.E; (hsym `$n,".csv") 0: csv 0: ([] name:.d.E[;0]; val:.d.E[;1]); l:.d.cmp k];
  l:l,.d.err; (hsym `$n,".log") 0: l; if[not count .d.err; (hsym `$n,".engine") 0: enlist "dump.q (KDB-X / kdb+ ",string[.z.K],", OSQP ",.qp.ver[::],")"];
  b:l where l like "FAIL*"; if[count b; -1 b];
  -1 k," · ",string[sum l like "PASS*"]," pass, ",string[count b]," fail · ",string[`long$1e-9*`long$.z.p-t0]," s";
  count b};
.d.LABS:("A1";"A2";"A3";"B1";"B2";"B3";"B4";"C1";"C2");
/ compares the CSVs afresh, so a new bench/expected needs no lab run again. The log says which labs q has run, and any error
.d.check:{[] l:raze {[k] f:hsym `$"bench/numbers/",k,".log"; if[()~key f; :enlist "FAIL  ",k," has not been run"];
    e:read0 f; .d.cmp[k],e where e like "FAIL  ",k," '*"} each .d.LABS;
  s:string[sum l like "PASS*"]," pass, ",string[sum l like "FAIL*"]," fail"; `:bhmmData.txt 0: (enlist string .z.P),l,enlist s;
  if[any l like "FAIL*"; -1 l where l like "FAIL*"]; -1 s,"; the full log is bhmmData.txt";};
.d.todo:$[count .z.x;.z.x except enlist "check";.d.LABS];
.d.bad:sum 0,.d.run each .d.todo;
if[(0=count .z.x)|any "check"~/:.z.x; .d.check[]];
exit `int$0<.d.bad;
