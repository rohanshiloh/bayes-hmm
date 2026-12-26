# Bayesian Weights with a Hidden State

**Gibbs Sampling and FFBS for Regime Portfolios in q/KDB+**, Part IV of the Weights Quartet.
Labs B1 to C2 run on real daily returns, 1995 to 2026, from [Kenneth French's data library](https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/data_library.html).

**Read it:** <https://rohanshiloh.github.io/bayes-hmm/>

## The Weights Quartet

Four papers on portfolios in q/KDB+. This repo is Part IV.

| | Paper | What it adds | Repo |
|---|---|---|---|
| I | [Weights in Motion](https://rohanshiloh.github.io/port-opt-stack/) | intraday optimisation on OSQP, re-solved as fills arrive | [port-opt-stack](https://github.com/rohanshiloh/port-opt-stack) |
| II | [Weights with Error Bars](https://rohanshiloh.github.io/bayes-portfolio/) | Bayesian estimates of returns and covariance, and error bars on the weights | [bayes-portfolio](https://github.com/rohanshiloh/bayes-portfolio) |
| III | [Weights with a Hidden State](https://rohanshiloh.github.io/hmm-portfolio/) | regime-switching portfolios with hidden Markov models | [hmm-portfolio](https://github.com/rohanshiloh/hmm-portfolio) |
| IV | [Bayesian Weights with a Hidden State](https://rohanshiloh.github.io/bayes-hmm/) | a Bayesian HMM sampled by Gibbs and FFBS, on Ken French's daily returns | [bayes-hmm](https://github.com/rohanshiloh/bayes-hmm) |

## Data

[Kenneth French's](https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/data_library.html) daily portfolios (10 and 49 industries, 100 on size and book-to-market) and the T-bill rate.
They are not in the repo, because his site does not allow the data to be redistributed: download your own copy with the command below, and keep it out of any fork. The published numbers use the 202610 files.

```
cd ~/Code/bayes-hmm && mkdir -p data/raw && cd data/raw && for f in 10_Industry_Portfolios_daily 49_Industry_Portfolios_daily 100_Portfolios_10x10_Daily F-F_Research_Data_Factors_daily; do curl -fLO https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/ftp/${f}_CSV.zip; done
```

## Run

```
cd ~/Code/bayes-hmm && q dump.q            # every lab in q, checked against bench/expected
cd ~/Code/bayes-hmm && q dump.q B1 B2      # only some; labs are independent, so each can have its own process
cd ~/Code/bayes-hmm && q dump.q check      # gather the logs into bhmmData.txt and count the passes
cd ~/Code/bayes-hmm && python3 mirror.py   # the NumPy answer: bench/*.csv and bench/expected (about 20 minutes)
cd ~/Code/bayes-hmm && python3 build.py    # redraw index.html from the CSVs
```

`hmm.q` loads the OSQP shim from `~/Code/port-opt-stack/c/qosqp.so`. Set `QOSQP=/path/to/qosqp` to use another.

| File | What it is |
|---|---|
| `bhmm.q` | The library, `.bh`: FFBS, the sweep, factor covariances, Student-t regimes, French's files, the score, the one-bar update |
| `dump.q` | The labs in q, with PASS or FAIL against the mirror |
| `mirror.py` | `bhmm.q` and the labs in NumPy, on the same random stream |
| `build.py`, `doc/` | The page |
| `hmm.q`, `hmm_mirror.py`, `qp.q`, `mcmc.q`, `hdb.q` | From the companion papers, unchanged |

| Lab | Question |
|---|---|
| A1 | Does the sampler recover a known truth, with honest intervals? |
| A2 | Does it walk between the twin summits? |
| A3 | Does it mix, and what does a sticky prior do? |
| B1 | How many regimes, by predictive log-likelihood on real returns? |
| B2 | A factor covariance inside each regime, on 10, 49 and 95 portfolios |
| B3 | Weights with both error bars |
| B4 | Student-t regimes: how many of the extra regimes were only fat tails? |
| C1 | Walk forward from 2006: refit every four weeks, filter daily, pay costs |
| C2 | Every draw's filter, one bar at a time |

rohanshiloh@outlook.com
