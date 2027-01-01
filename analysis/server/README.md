# Running the models on Artemis (Sussex HPC)

> **Cluster-level instructions live in the lab HPC hub**:
> <https://github.com/RealityBending/Lab/tree/main/hpc> (start at `hpc/README.md`;
> on Dom's machines: `~/Dropbox/RealityBendingLab/Lab/hpc/`).
> Prefer a local clone of `RealityBending/Lab` if there is one — it also holds
> your gitignored `hpc/private/` notes. The hub covers access, storage,
> partitions and quotas, the R/Stan toolchain, job conventions, troubleshooting
> and housekeeping, and **wins over anything here that contradicts it**; this
> file should only hold what is specific to this project.

Model fitting is too heavy for a laptop, so it runs as SLURM array jobs on
**Artemis**. The `./hpc` script in this folder wraps the whole loop — push
code, submit, watch, pull results — over SSH.

**One job fits one model.** `models.R` is the registry of what a model *is*;
`./hpc fit <model>` submits an array for it, each array task writing one shard;
`./hpc combine <model>` merges that model's shards into a single fit;
`./hpc predict <model>` turns that fit into the few MB of results that
`2_modelcomparison.qmd` plots.

## The cluster, and one-time setup

Access (VPN, Open OnDemand, SSH), storage, partitions and quotas:
[hub `artemis.md`](https://github.com/RealityBending/Lab/blob/main/hpc/artemis.md). Setting up a machine (SSH key,
`artemis` alias) or a new account (R library, CmdStan, precompiled header):
[hub `setup.md`](https://github.com/RealityBending/Lab/blob/main/hpc/setup.md).

This project's directories on the cluster:

| path | use |
| --- | --- |
| `/mnt/lustre/users/<group>/<user>/IGComputational/` | code, `models/` (shards), `models/combined/`, `models/predictions/` |
| `/mnt/lustre/scratch/<group>/<user>/IGComputational/` | job logs (`fit_<model>_<job>_<task>.out`) |

Once per account, for this project:

```bash
cd analysis/server
./hpc check && ./hpc setup && ./hpc install && ./hpc precompile
```

## Every session

The **GlobalProtect VPN must be connected** before anything below works.

```bash
cd analysis/server
./hpc check                # confirms VPN + SSH are good
./hpc push                 # copy *.R and *.slurm to the cluster (CRLF -> LF)
./hpc models               # what can be fitted
./hpc fit gam_lnr_mullerlyer          # submit one array job for one model
./hpc queue                # what's running
./hpc log gam_lnr_mullerlyer          # tail that model's newest .out/.err
./hpc ls                   # fitted .rds on the cluster
./hpc combine gam_lnr_mullerlyer      # merge its shards and add loo (shards are kept)
./hpc pull                 # bring combined fits into analysis/models/
./hpc predict gam_lnr_mullerlyer      # posterior predictions of the combined fit
./hpc pull predictions     # -> analysis/models/predictions/
```

**Fitting in stanli** (since 2026-10-31, AGENT.md 6.9-6.10): put
`IGC_BACKEND=stanli` in front of every command for that model. The fit then
uses stanli 0.47.0 instead of cmdstanr (since 2026-12-31, `AGENT.md` §6.20),
its shards, combined fit and predictions go to `models_stanli/`, and its jobs
are named `igc_<step>_<model>_stanli`. `./hpc install-stanli` builds that
version, once per account. To add a shard to a fit made with 0.25.0 or 0.31.0,
set `IGC_STANLI_LIB` and `IGC_STANLI_RUNTIME` to that version's:

```bash
IGC_BACKEND=stanli ./hpc fit gam_rdm_ebbinghaus --partition=long \
  --constraint=amd_zen5 --mem=64G --time=8-00:00:00
IGC_BACKEND=stanli ./hpc combine gam_rdm_ebbinghaus
IGC_BACKEND=stanli ./hpc predict gam_rdm_ebbinghaus --dependency=afterok:<combine job id>
IGC_BACKEND=stanli ./hpc pull predictions
```

`push` **mirrors** rather than merges: a top-level `*.R` / `*.slurm` on the
cluster that no longer exists locally is deleted, so a renamed script can never
be submitted by accident. `models/`, `tests/` and the logs are untouched.

### How to check job status, cheaply

Report status the hub's way ([`jobs.md#status-reports`](https://github.com/RealityBending/Lab/blob/main/hpc/jobs.md#status-reports)):
running since when, a per-shard table of each chain's iterations, an ETA
against that model's warmup + samples, and a warning if a shard risks the
wall:

```bash
./hpc queue                          # one line per array task: STATE, TIME, TIME_LEFT, reason if PENDING
./hpc progress gam_lnr_mullerlyer               # per shard: each chain's iterations, ETA; after warmup, step size and lp__
./hpc progress gam_lnr_mullerlyer,gam_lnr6_mullerlyer      # several at once, one SSH connection
```

`progress` reads the `.out` logs for the iteration counts (cmdstanr prints one
line per chain every 100 iterations) and, once a chain is past warmup, its
CmdStan CSV in `models/stan_csv/`, which holds the adapted step size and every
draw so far. That shows the two failures of `AGENT.md` §4.10 well before the
shard ends: a frozen chain has a step size orders of magnitude below its
siblings', and chains in separate modes have `lp__` levels hundreds apart
where chains in one mode differ by a fraction of their own sd. The ETA is
elapsed time scaled by the slowest chain's iterations, so it is rough: a
warmup iteration costs 0.75-1.5x a sampling one (§4.11).

The `REPORT ...` line is printed once at the end of a shard (see `AGENT.md`
§6.1 for what to expect in it). Seeing only `Iteration: 1 / 2500` for hours is
normal here: at 100 iterations per line and 40-230 s per iteration, a line
comes every 1-6 h. Trust `TIME` in `./hpc queue` over the absence of a fresh
line.

Extra arguments to `fit` and `combine` are passed to `sbatch`, so a smoke test
is:

```bash
IGC_MODELS_DIR=/mnt/lustre/users/psych/dmm56/IGComputational/smoke \
IGC_NPARTICIPANTS=30 IGC_WARMUP=300 IGC_SAMPLES=100 \
  ./hpc fit gam_lnr_mullerlyer --array=1-2 --partition=short --cpus-per-task=8 --mem=16G
```

`--partition=short` is the only wall-clock setting needed: with no `--time`,
the task gets that partition's maximum (2 h), which is all a smoke test can
use anyway.

Always give a test run its **own `IGC_MODELS_DIR`**. Shards are named
`<model>_<illusion>_<shard>.rds` and `file_refit = "never"` means a shard that
already exists is kept — a 30-participant test shard left in the production
directory would be adopted by the production run. Since 2026-10-13 a shard is
reused only if it has the run's cogmod (at least the floor) and its warmup and
draw count. Any other shard stops the task with "is from another run", so a
mismatch fails loudly instead of slipping through. A test shard made with the
production settings would still pass.

## Starting a new generation of fits: `./hpc archive`

Before refitting models that already have shards (a new cogmod, new data, a new
run length), move the old generation aside:

```bash
./hpc archive              # -> models/old_<YYYYMMDD>/ (today); or ./hpc archive <label>
```

It moves every shard, `combined/`, `predictions/`, `priors/` and any leftover
`stan_csv/` into `models/old_<label>/` and recreates the empty directories.
Nothing is deleted. Every script reads `models/` non-recursively, so the old
fits are out of reach of `fit`, `combine`, `predict`, `priors`, `ls` and
`pull`, and they cannot be reused or overwritten. It refuses while any `igc_`
job is queued or running (an old fit finishing afterwards would land in the new
generation), and if the target exists. To get an old fit back, `./hpc sh` a
`cp`. To pull one, `./hpc pull 'old_20261013/combined/<name>.rds'`.

Done on `dmm56` on 2026-10-13: `models/old_20261013/` holds the 68 shards,
22 combined fits, 19 prediction and 20 priors files of the pre-refit
generation (25 GB). It also holds `laptop_only/`, four superseded fits that
existed only on the laptop (md5-verified), uploaded before the laptop copies
were deleted.

## The production runs

Settings below are the ones measured in `AGENT.md` §4. Full data, cold starts,
`long` partition, one job per model:

```bash
./hpc push
./hpc install cogmod      # only if cogmod moved
./hpc precompile          # only after a toolchain change
./hpc fit gam_lnr_mullerlyer
./hpc fit gam_lnr6_mullerlyer
./hpc fit gam_ddm4_mullerlyer
```

The defaults in `fit.slurm` are that production configuration: `--array=1-4`,
`--cpus-per-task=16`, `--mem=32G`, `--partition=long` and no `--time` (so each
task gets `long`'s 8-day maximum), with `IGC_NPARTICIPANTS=all`,
`IGC_WARMUP=1500`, `IGC_SAMPLES=1000` and `IGC_CHAINS=2`. That is 4 shards x 2
chains x 1,000 = **8,000 draws per model**. The draws were 500 until
2026-10-09 (fits made before then have 4,000) and the warmup 1,000 until
2026-10-13; `AGENT.md` §4.11 has the measured cost per model. Push a change to
the run length only when no array has pending tasks: a task reads the default
when it starts. `combine_model.R` refuses shards of different lengths.

Three models is 12 tasks against `long`'s 140-CPU per-user cap, which allows
`140 / 16 = 8` at a time, so the last four start as earlier ones finish. That
costs nothing: `--time` is per task, not per array, and pending time does not
count against it.

When they are done:

```bash
./hpc combine gam_lnr_mullerlyer
./hpc combine gam_lnr6_mullerlyer
./hpc combine gam_ddm4_mullerlyer
./hpc pull                # combined/*.rds -> analysis/models/
```

`combine` is one job, not an array, and its constraint is memory rather than
CPU: `--mem=320G` on `general`. `add_criterion()` holds several
draws x 323,981 matrices at once, 9.7 GiB each at 4,000 draws. Four-shard
combines peaked at 100-106 GiB, and `gam_lnr6` peaked at 122 GiB: it was
OOM-killed at the old 128G on 2026-09-29 (AGENT.md §4.8). At 8,000 draws
(since 2026-10-09) that doubles, hence 320G. Combining an older 4,000-draw fit
needs only `./hpc combine <model> --mem=192G`, which dispatches sooner.

Since 2026-09-20 it adds **`loo` over every draw** and **keeps the shards**.
Both were measured rather than assumed: `loo` over all 3,000 draws of the
3-shard `gam_lnr` took 9.5 minutes against an 8 h wall, and costs only 1.9x
what 500 draws cost, so subsampling trades real precision for almost no time.
`cores` does not help (6% at 16 CPUs). AGENT.md §4.8 has the table.

**At 8,000 draws `loo` is computed in blocks of draws** (since 2026-10-19).
`log_lik()` over every draw needs one dense draws x rows matrix, and Matrix
cannot allocate one over 2^31 cells: 8,000 x 321,113 failed with `Cholmod
error 'problem too large'`. `combine_model.R` then computes `log_lik()` in
equal blocks under that limit (two of 4,000 at these row counts), runs PSIS
row by row through loo's function interface (`loo.matrix()` segfaults over
2^31 cells in R 4.3.2), and stores the same `loo` that `add_criterion()`
would. `waic` and a subsampled
criterion are not split, so they stop with a message above the limit instead.
`IGC_LOO_BLOCK=<draws>` caps the block size, for testing.

Override per run when a model actually overruns — not pre-emptively:

```bash
IGC_CRITERION=waic ./hpc combine gam_ddm7_mullerlyer          # cheaper criterion
IGC_CRITERION_NDRAWS=1500 ./hpc combine gam_ddm7_mullerlyer   # or fewer draws
IGC_CRITERION=none ./hpc combine gam_ddm7_mullerlyer          # merge only
```

Keeping shards reopens the trap that deleting them used to close: `file_refit =
"never"` means a shard on disk is silently reused even when the formula or the
data changed. **A changed parametrisation needs its own `IGC_MODELS_DIR`, or
`IGC_FILE_REFIT=always`.**

It strips each shard's `$file` slot before merging. A shard is written by
`brm(file = ...)` and so remembers its own path; `combine_models()` keeps the
first shard's, and `add_criterion()` writes the fit back to whatever `$file`
says — which silently saved the *combined* fit over shard 1, after which the
mini merged that with shard 2 and came out larger than the full fit. Found on
2026-09-18 by running `combine` against real shards for the first time.

### A shard that sampled but failed to save: `./hpc rebuild`

If a fit job FAILs with `saveRDS failed: error writing to connection` after
`Both chains finished`, its draws are not lost. Lustre was briefly
unwritable (AGENT.md 5.3.1), and `fit_model.R` kept the Stan CSVs in
`models/stan_csv/<model>_<Illusion>_<shard>_<jobid>/`. Rebuild the shard from
them; do not sample it again:

```bash
./hpc rebuild gam_rdm5r_mullerlyer 2 11698290   # <model> <shard> <array job id that sampled it>
```

It is one short job on `general` (2 CPUs, 32G, 2 h; extra args go to
`sbatch`), named `igc_rebuild_<model>`, with its log in
`rebuild_<model>_<job>_<shard>.out`. It builds the brmsfit the way `brm()`
does after sampling. It checks the result against a sibling shard (Stan code,
data, Stan data, parameters, run length, cogmod) and saves nothing if they
differ. The CSVs are kept; delete them once the model is combined.

## Predictions for the model comparison

Everything in `2_modelcomparison.qmd` that needs a fitted model — sampling
efficiency, `loo`, the posterior predictive check, the parameter curves and
the heatmaps — is computed by `predictions.R`, which the qmd and the cluster
share. On the cluster:

```bash
./hpc push                                  # predictions.R is shared with the qmd: push after editing it
./hpc predict gam_lnr_mullerlyer                       # one job per model, reads combined/<model>_<illusion>.rds
./hpc predict gam_lnr_mullerlyer --dependency=afterok:<combine job id>   # or queue it behind its combine
./hpc pull predictions                      # predictions/*.rds -> analysis/models/predictions/
./hpc pull 'predictions/gam_rdm_*.rds'      # just some: still lands in predictions/, never next to the fit
IGC_BACKEND=stanli ./hpc pull predictions   # the stanli fits' -> analysis/models_stanli/predictions/
```

The qmd reads the stanli prediction files too. Its first section compares
each stanli fit with its cmdstanr twin. Everywhere else a model is its cmdstanr
fit, and the stanli one stands in only while there is none.

Each writes `models/predictions/<model>_<illusion>.rds`, ~20 MB (almost all of
it `loo`'s pointwise matrix, which `loo_compare()` needs), and the qmd
reads only those: it never loads a fit, so it no longer slows down or runs out
of memory as models and illusions are added. A model with no prediction file
but a fit in `analysis/models/` has its predictions computed locally, as a
fallback, **only if the local brms is the one that fitted it** (2.21.0 for
every fit so far) — otherwise `run_predictions()` stops, because a newer brms
predicts these fits wrongly (see below).

The job is `general`, 8 CPUs, 64G: no pointwise log-likelihood as in
`combine`, just the fit plus predictions over 10k trials and small grids, with
the components and the parameters forked over the cores. It takes **about
30 seconds** per model (`gam_rdm`, 2026-09-28), and 0.8-0.9 min at 23-25 GB
for the 8,000-draw DDM-4 fits (2026-10-19). Since 2026-11-16 the curves
simulate 32,000 responses per grid point at 9 difficulty levels (4 per
posterior draw, for a smooth median RT), which takes the DDM-5 jobs to
1.7-5.2 min.

### Three traps, found 2026-09-28

Until then no prediction job had ever finished on the cluster; the first two
(`gam_rdm`, `gam_rdm5`) ran over an hour at 100% CPU before being cancelled,
and every prediction file up to then had been made on a laptop. The test
scripts are in `tests/predict_speed/` on the cluster.

- **BLAS threads deadlock forked workers.** The module's OpenBLAS runs `%*%`
  on an OpenMP thread pool that a `fork()`ed child does not inherit. The curves
  component does a large matrix product (`estimate_prediction()`) and then
  forks one worker per parameter; each worker's first `%*%` then spins in
  `sched_yield()` for ever (seen in `gdb`). Heatmaps fork before any BLAS
  call, which is why they finished. `predict.slurm` now sets
  `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1`: the parallelism is the forking,
  so nothing is lost. Any new `.slurm` that forks R after linear algebra needs
  the same.
- **`insight` 1.5.4 invents a `sigma`.** `insight::find_auxiliary()` from CRAN
  adds `"sigma"` to every cogmod family, which has none, and
  `estimate_relation()` then fails on it (fixed in insight's development
  version, 1.5.4.1). `predict_parameters()` now takes the parameters from brms
  (`brmsterms()$dpars`) instead, so it no longer depends on insight for this.
- **brms 2.23.1 mispredicts fits made with 2.21.0.** Same draws, and still a
  different `mu` on the training rows (correlation 0.67 with 2.21.0's, on
  `gam_rdm`). Its error-rate curves come out roughly inverted along illusion
  difference, correlating 0.26–0.30 with the observed error rates against 0.98
  for the cluster's. The same fit under brms 2.21.0 on the same laptop matches
  the cluster to 1e-15. Nothing errors, so `run_predictions()` now refuses a
  brms other than `m$version$brms` and records it in `$meta$fit_brms`.
  `igc_predictions_version` went to 2, which retires every file made before
  (all of them laptop-made with 2.23.1, and wrong). **Predict on the cluster.**
  *Corrected 2026-10-02:* this said "same smooth design matrices, so it is
  brms, not R, mgcv or the BLAS", and that was wrong. On its way into every
  prediction, brms 2.23's `restructure()` replaces an older fit's stored smooth
  bases with ones rebuilt by the local mgcv. On the laptop's LAPACK the
  rebuilt `t2()` bases have sign-flipped columns. `log_lik()` is wrong the
  same way, so this is not only about predictions. The check missed it because
  `standata(m)` returns the stored bases. The mechanism, what it affects, and
  a verified local workaround (`keep_stored_basis.R`) are in
  `AGENT.md` §3.9.

**Re-run `predict` whenever its input changes** — a model re-combined, or
anything in `predictions.R` that changes the output (`plot_ranges`, the grid
sizes, the settings). The qmd warns when a prediction file was made from a fit
of another size than the one it has locally, or over another `plot_ranges`,
and refuses a file whose format version (`igc_predictions_version`) is not its
own. To recompute one, re-run `./hpc predict` and `./hpc pull predictions`.

The settings (draws, trials, grid sizes, seed) are `igc_prediction_settings()`
in `predictions.R`, and are stored in each file's `$meta`. Override one per run
by its name in capitals:

```bash
IGC_PRED_CURVES_ITERATIONS=2000 IGC_PRED_PPC_NDRAWS=1000 ./hpc predict gam_lnr_mullerlyer
```

The grid is `plot_ranges`, each illusion's **reliable subrange** (the paper's
"reliable predictor space"; since 2026-11-25: at each end of each predictor,
the values holding less than 5% of the trials left out; `AGENT.md` §6.16), not
the full range the Study 1 models are fitted on. The qmds crop a file made over
a wider range to it, and say so when a file does not cover all of it. The
three ranges of the predictors (full, reliable, and Study 2's linear subrange)
are in `AGENT.md` §6.17.

The job needs `modelbased`, which `install_pkgs.R` has installed only since
predictions moved to the cluster (2026-09-25): run `./hpc install` once. If
`modelbased` refuses to load because an older `insight` / `datawizard` /
`bayestestR` is already in the library, force those too:
`./hpc install insight datawizard bayestestR parameters modelbased`.

## Priors against posteriors, for `1_models.qmd`

```
./hpc priors                 # one short job over every combined fit; skips those already done
./hpc pull priors            # -> analysis/models/priors/
```

For each population-level parameter: the prior brms resolved for it, the
posterior median and 90% interval, where that median falls in the prior (its
CDF), and the contraction. Flags: *conflict* beyond the prior's 1st/99th
percentile, *tail* beyond the 5th/95th, *weak data* contraction below 0.1.
The resolved priors are checked against the `lprior` Stan stored (up to a
constant; see the header of `priors.R`). Re-run after any combine: a fit whose
size changed is redone, `IGC_PRIORS_FORCE=1` redoes them all.

## Models

`models.R` is the only place a model is defined. It holds two lists:

- `igc_formulas`: one brms formula per model family, keyed by the family name
  below (`gam_lnr`, `gam_lba`, ...).
- `igc_models`: the registry, with one entry per family and illusion, named
  `<family>_<illusion in lower case>`: `gam_lnr_mullerlyer`,
  `gam_lnr_verticalhorizontal`, `gam_lnr_ebbinghaus`. Each entry gives the
  illusion and points at its family's formula.

`fit_model.R` fits the entry named by `IGC_MODEL`, `combine_model.R` merges the
same one, and `./hpc` reads the *names* straight out of the file (which is why
the declaration lines must stay in the form `  <name> = list(`). `./hpc models`
lists all of them (26 on 2026-11-24).

**Renamed on 2026-10-13.** The MullerLyer models used to be the bare family
name (`gam_lnr`, `gam_lba`, ...). They now carry `_mullerlyer` like every
other illusion. Older notes and job logs here, and the fits in
`models/old_20261013/`, use the old names: the old `gam_lnr_MullerLyer.rds` is
the new `gam_lnr_mullerlyer_MullerLyer.rds`. The formulas did not change
(checked entry by entry against the old registry).

| family | cogmod family | distributional parameters with a 2-D smooth | fixed | |
| --- | --- | --- | --- | --- |
| `gam_lnr` | `cogmod_lnr()` | drift, `nuone`, `sigmazero`, `sigmaone`, `ndt` | `sigmabias = 0` |
| `gam_lnr6` | `cogmod_lnr()` | as LNR plus `sigmabias` | — | VerticalHorizontal **converged on the 2026-10-13 refit** (8 chains in one mode), after the pre-refit fit split. ⚠ MullerLyer split before the refit, and its refit has 3 of 4 shards. Ebbinghaus fails to adapt (§4.10 C) (`AGENT.md` §4.10, §6.5) |
| `gam_ddm4` | `cogmod_ddm()` | drift, `boundary`, `bias`, `ndt` | `sigmadrift`/`sigmabias`/`sigmandt` = 0 |
| `gam_ddm5` | `cogmod_ddm()` | as DDM-4 plus `sigmadrift` | `sigmabias`/`sigmandt` = 0 |
| `gam_ddm6ndt` | `cogmod_ddm()` | as DDM-5 plus `sigmandt` | `sigmabias` = 0 | added 2026-12-31, cogmod >= 0.3.7; `ndt` is then the **lower bound** of the non-decision time (`AGENT.md` §6.20) |
| `gam_ddm6bias` | `cogmod_ddm()` | as DDM-5 plus `sigmabias` | `sigmandt` = 0 | added 2026-12-31, cogmod >= 0.3.7 (`AGENT.md` §6.20) |
| `gam_ddm7` | `cogmod_ddm()` | all seven: as DDM-5 plus `sigmabias`, `sigmandt` | — | ⚠ **not viable at full data — subsample only** (costs measured before cogmod 0.3.7) |
| `gam_rdm` | `cogmod_rdm()` | drift, `driftone`, `boundary`, `ndt` | `sigmabias = 0` |
| `gam_rdm5` | `cogmod_rdm()` | all five: as RDM plus `sigmabias` | — | ⚠ **MullerLyer and VerticalHorizontal not converged, on the 2026-10-13 refit too: each has 2 of 8 chains in a separate `sigmabias` mode** (`AGENT.md` §4.10, §6.5) |
| `gam_rdm5r` | `cogmod_rdm()` | as RDM; `sigmabias` free but `1 + (1 \| Participant)`, no smooth | — | the `gam_rdm5` fix of `AGENT.md` §4.10 B (option 1), first fitted 2026-11-15 (§6.11) |
| `gam_lba` | `cogmod_lba2()` | drift, `driftone`, `sigmaone`, `sigmabias`, `boundary`, `ndt` | `sigmazero = 1` | ⚠ **not converged: two modes, max Rhat 13.8, so no predictions. The 0.3.4 re-run (2026-10-07) replicated the split, and VerticalHorizontal splits too. The 0.3.5 refit (2026-11-17) splits on all three illusions, Ebbinghaus included** (`AGENT.md` §4.9, §4.10, §6.5, `cogmod_lba_modes_issue.md`) |

Every smooth is `t2(Illusion_DifferenceZ, Illusion_StrengthZ, k = c(5, 5), bs =
c("cr", "cr")) + (1 | Participant)`; `poutlier` is `1 + (1 | Participant)`.

**Study 2's linear models** (`lin_*`, from 2026-11-24) are specified in
`analysis/3_linearmodels.qmd`. `lin_ddm5` is DDM-5 with `Difference * Strength
+ Strength:Effect + Difference:Strength:Effect + poly(ISI, 2, raw = TRUE) +
(1 + Difference * Strength + Strength:Effect + Difference:Strength:Effect |
Participant) + (1 | Study)` on its five parameters, and `poly(ISI, 2, raw =
TRUE) + (1 | Participant) + (1 | Study)` on `poutlier`. `Effect` only enters
multiplied by `Strength`, so the two sides of the illusion each have a slope
and meet at zero strength (since 2026-11-25, `AGENT.md` §6.15). Its registry
entries carry a `linear` field (the range of stimuli and the transformations),
from which `igc_linear_data()` in `models.R` makes the predictors: strength in
absolute value, `Effect` its side (+0.5 conflicting, -0.5 facilitating, 0
none), and the ISI centred on its study's window. The range is the illusion's
**linear subrange**, `igc_linear_ranges` in `models.R`. It is still to be
refined, and for now it is the whole reliable subrange (`AGENT.md` §6.17).
So far one untransformed entry per illusion (`lin_ddm5_mullerlyer`,
`lin_ddm5_verticalhorizontal`, `lin_ddm5_ebbinghaus`) and one Müller-Lyer
variant with √|strength| (`lin_ddm5sqrt_mullerlyer`) are defined, each tested
on 50 participants (`AGENT.md` §6.14–6.15).
Two modelling choices in that table are worth knowing about before reading any
output:

- **`gam_lba` is `cogmod_lba2`, not `lba1`.** `lba1` has a single drift and no
  second accumulator, so it cannot model the choice that `dec(Error)` carries.
- **`sigmazero = 1` in `gam_lba` is a scaling constraint, not a simplification.**
  The LBA is identified only up to a scale — multiply every drift, the
  start-point range and the boundary by one constant and the likelihood does
  not move — so one parameter must be pinned, and cogmod's own convention is
  the first accumulator's drift SD. `sigmaone` stays free, which is what lets
  the accumulators differ. Freeing `sigmazero` without substituting another
  constraint leaves a ridge for the chains to wander along.

`gam_rdm` fixes `sigmabias = 0`, the plain racing diffusion with both
accumulators starting from the same point; `gam_rdm5` frees it, and stands to
`gam_rdm` as `gam_lnr6` does to `gam_lnr`. Unlike the LBA the RDM needs no
scaling constraint — its diffusion coefficient is fixed internally — so freeing
`sigmabias` there does not open the ridge that freeing `sigmazero` would in
`gam_lba`.

### `gam_ddm7`: do not submit it at full data

> Measured on cogmod 0.3.5. Since 0.3.7 the two extra parameters no longer go
> through Stan's quadrature: one of them costs a few times a DDM-5 gradient, and
> both 15 to 25 times (it was 250). That is what makes `gam_ddm6ndt` and
> `gam_ddm6bias` possible at full data (`AGENT.md` §6.20). Fit those first: this
> model is only worth its cost if one of them beats the DDM-5.

Smoke-tested on 2026-09-18 and **not viable at full data**. At 30 participants
it did not reach iteration 100 in 50 minutes, where every other model in the
registry finished all 400 in 6-11 minutes — upwards of 25x the per-iteration
cost on 1/74th of the production data, which scales to roughly a fortnight per
chain at full data, past `long`'s 8-day ceiling.

The cause was measured later the same day and it is **not** the geometry
problem this section first guessed at. `cogmod_ddm_decision_lpdf()` routes on an
exact-zero test, and estimating `sigmabias` or `sigmandt` — as opposed to fixing
either at `0` in `bf()` — leaves the analytic Wiener density for Stan's adaptive
numerical quadrature, at 18x (one freed) or 55x (both) the cost of the path
`gam_ddm5` takes. `sigmadrift` is analytic and costs 2.8x, which is why
`gam_ddm5` is cheap.

What follows from that, before anyone spends a run rediscovering it:

- **Tighter priors do not help.** Driving both to `1e-5` still costs 26x, and
  that is a floor — the fast path tests for *exact* zero.
- **The smooths are not the problem.** The cost is per observation, so making
  the variabilities intercept-only changes nothing.
- **A warm start does not help either**, at full data: it buys back warmup,
  and the retained draws alone are ~18 days.
- **Subsampling does.** `gam_ddm7` is ~2.7-4.7 days per chain at 200
  participants with 1 chain x 16 threads, which is the way to get a look at it.
  Give it its own `IGC_MODELS_DIR`.

`gam_ddm4` and `gam_ddm5` are unaffected. Full numbers and the proposed cogmod
fix in `AGENT.md` §4.7.1.

Adding a model is one entry in `models.R` and nothing else. Which account is
fitting what is deliberately not recorded here — it changes, and `./hpc queue`
answers it live.

## Running models on other illusions

Every family except DDM-7 has an entry for each of the three illusions (DDM-7
only for MullerLyer). An entry points at its family's formula instead of
copying it, so the illusions cannot drift apart:

```r
  gam_lnr_verticalhorizontal = list(
    illusion = "VerticalHorizontal",
    formula = igc_formulas$gam_lnr
  ),
```

A new family is one formula in `igc_formulas` plus one such entry per
illusion; a new illusion is one entry per family. Commit it before anyone
submits it. Write each entry out in full: generating them in a loop would hide
them from `./hpc`, which reads model names straight out of the file.

Nothing else changes, because the three illusions are the same size. Rows
and participants of the data since 2026-10-12 (block exclusion on
facilitating-trial errors), with the fits before it in brackets:

| illusion | rows | participants | `restore_units()` bounds (difference, strength) |
| --- | --- | --- | --- |
| MullerLyer | 324,580 (323,981) | 2,217 (2,215) | 0.04-0.46, ±49 |
| VerticalHorizontal | 321,113 (319,760) | 2,202 (2,200) | 0.03-0.30, ±66.5 |
| Ebbinghaus | 316,487 (320,144) | 2,181 (2,204) | 0.05-0.70, ±2.03 |

- **Settings and timings carry over.** Each model's production defaults apply
  as they are, and so does what it was measured to cost on MullerLyer (e.g.
  42.7-44 h per `gam_lnr` shard).
- **So do the warnings.** The cost is per observation, so `gam_ddm7` is no
  more viable at full data on another illusion than on MullerLyer.
- **The notebooks already handle all three.** The bounds above are the ones
  `restore_units()` in the `.qmd` files uses, and they match the data.
- **Files cannot collide.** Shard and fit names add the illusion to the model
  name, `gam_lnr_verticalhorizontal_VerticalHorizontal_<n>.rds` and
  `gam_lnr_mullerlyer_MullerLyer_<n>.rds`, so no two models share a file
  name. The old bare-name files (`gam_lnr_MullerLyer_<n>.rds`, before
  2026-10-13) cannot be confused with the new ones either.

### Fitting one

Set `MODEL` to the entry you are fitting. The steps are the same for any of
them.

**On a second account, first make sure it can compile a model at all.** The
fresh accounts set up on 2026-09-21 and 2026-10-26 failed on every model
within a minute: the module's brms is too old for their CmdStan
([hub `toolchain.md#the-brms-trap`](https://github.com/RealityBending/Lab/blob/main/hpc/toolchain.md#the-brms-trap)).
Since 2026-10-26 every job sets the brms library itself (`AGENT.md` §3.8),
which should prevent it. The smoke test in step 1 is the check. It runs on
`short`, its log should print `brms 2.21.0 from /research/cisc2/...`, and a
compile failure shows up in `./hpc log` within the first minute. A cogmod
older than 0.3.3 stops the job in its first second, and `./hpc install cogmod`
fixes that.

```bash
MODEL=gam_lnr_verticalhorizontal
git pull
cd analysis/server
./hpc check && ./hpc push
./hpc models                       # must list $MODEL

# 1. smoke test, in its own directory (never the production one: section 3.6 of AGENT.md)
IGC_MODELS_DIR=/mnt/lustre/users/<group>/<user>/IGComputational/smoke_$MODEL \
IGC_NPARTICIPANTS=30 IGC_WARMUP=300 IGC_SAMPLES=100 \
  ./hpc fit $MODEL --array=1 --partition=short --cpus-per-task=8 --mem=16G
./hpc log $MODEL                   # want "SUCCESSFUL" and a REPORT line; gam_lnr_mullerlyer took 6-11 min

# 2. production: 4 shards x 2 chains on long, 64 CPUs of the 140-CPU cap
./hpc fit $MODEL

# 3. once all four shards are done (~2 days for the LNR, if they start at once)
./hpc combine $MODEL
./hpc pull                         # -> analysis/models/<MODEL>_<Illusion>.rds, ~600 MB for the LNR
```

If it was fitted on another account, send that file over (see
[Collecting the results](#collecting-the-results)).

## Paths

Nothing is hard-coded to one account. `./hpc` passes the paths to `sbatch`
via `--output/--error/--chdir/--export`, and the scripts read them from
`IGC_USERS_DIR` / `IGC_MODELS_DIR` / `IGC_SCRATCH_DIR`. Defaults:

| variable | default |
| --- | --- |
| `IGC_HPC_USER` | `dmm56` |
| `IGC_HPC_GROUP` | `psych` |
| `IGC_USERS_DIR` | `/mnt/lustre/users/$IGC_HPC_GROUP/$IGC_HPC_USER/IGComputational` |
| `IGC_SCRATCH_DIR` | `/mnt/lustre/scratch/$IGC_HPC_GROUP/$IGC_HPC_USER/IGComputational` |
| `IGC_MODELS_DIR` | `$IGC_USERS_DIR/models` |
| `IGC_LOCAL_MODELS` | `analysis/models` (`analysis/models_stanli` under `IGC_BACKEND=stanli`): where `./hpc pull` puts what it fetches |

A test run pulled back to the laptop goes in a directory of its own too, such
as `analysis/models/test_<name>/`, which the qmds' non-recursive reads of
`models/` do not see. Windows' `scp` needs that path in Windows form when
`MSYS_NO_PATHCONV=1` is set (which a remote path in `IGC_MODELS_DIR` needs):

```bash
MSYS_NO_PATHCONV=1 IGC_MODELS_DIR=/mnt/lustre/users/psych/dmm56/IGComputational/test_<name> \
  IGC_LOCAL_MODELS="$(cygpath -m "$PWD/../models")/test_<name>" ./hpc pull predictions
```

`IGC_HPC_USER` and `IGC_HPC_GROUP` rewrite all four paths at once, which is
what makes a second account cheap — see the next section. Note it changes the
*paths*, not who you log in as: that comes from the `artemis` entry in your own
`~/.ssh/config`. Pointing at someone else's directories while logged in as
yourself gets you permission denied, not their run.

Submitting a `.slurm` file by hand (e.g. from the OOD Jobs Composer) still
works — the scripts then fall back to `$SLURM_SUBMIT_DIR` — but you must set
`IGC_MODEL` yourself, since that is what selects the model.

## Running from a second cluster account

The per-user quota is the binding constraint (`long` allows one user 140 CPUs,
i.e. 8 of our tasks at a time), and it is **per account**. A colleague with
their own Artemis account and a clone of this repo can fit a different subset
of the models at the same time, roughly doubling throughput. The registry
travels in git; only the account is local.

A second account is no longer the *only* way to get a second allowance:
`dmm56` can also use the `sussexneuro` partition, whose quota is independent of
`long`'s (`AGENT.md` §4.2.1; rules in the hub's `artemis.md#sussexneuro`). The
two stack, so the fastest arrangement is a colleague on `long` plus a
`--partition=sussexneuro` job here.

**For the 2026-10-13 refit, `refit_colleagues.md` is the step-by-step to send
a colleague**: update, `./hpc archive`, cogmod 0.3.5, smoke test, submit, and
what to send back. What follows is the one-time setup of a fresh account.
**`onboarding_new_account.md` is that setup written for a newcomer's coding
agent**, from VPN and SSH key to a passing smoke test. **For Study 2's linear
models, `lin_colleagues.md`** is the step-by-step: stanli 0.31.0 in the
account's own `cogmod_stanli/` (`./hpc install-stanli`), a smoke test, the
fit, and what to send back.

Their setup, once:

```bash
bash <Lab>/hpc/scripts/setup-ssh.sh oc236             # their key, their ssh alias (lab hub)
echo 'IGC_HPC_USER=oc236' > analysis/server/hpc.local   # gitignored; no tracked file changes
cd analysis/server
./hpc check
./hpc setup          # create their project dirs
./hpc install        # build their R library -- and CmdStan, ~25 min the first time
./hpc precompile     # their own CmdStan precompiled header
./hpc push
```

`hpc.local` is sourced by `./hpc` before any default is applied and is in
`.gitignore`, so it never reaches a commit. Add `IGC_HPC_GROUP=informatics`
(or whatever) if they are not in the `psych` tree, or set `IGC_USERS_DIR` /
`IGC_SCRATCH_DIR` outright if their layout differs. Everything else — module,
library path, partitions, the `IGC_*` run-shaping variables — is identical.

Then split the models by name. Both sides have the same `models.R`, so the only
thing to agree on is who runs what:

```bash
# one account
./hpc fit gam_lnr_mullerlyer ; ./hpc fit gam_lnr6_mullerlyer ; ./hpc fit gam_ddm4_mullerlyer
# the other
./hpc fit gam_rdm_mullerlyer ; ./hpc fit gam_rdm5_mullerlyer ; ./hpc fit gam_lba_mullerlyer
```

Three jobs x 4 tasks x 16 CPUs is 192 against the 140-CPU cap, so the third
waits for the first to finish. That is fine and costs
nothing (`--time` is per task), but if the wall matters, submit two and hold the
third, drop to `--array=1-2` and take 2,000 draws per model instead of 4,000,
or send the third to `--partition=sussexneuro`, which does not draw on that cap
at all.

Both of those three smoke-tested clean at 30 participants (`AGENT.md` §4.7):
`gam_rdm` is the best-behaved model in the registry, and `gam_lba`'s 6%
divergences at warmup 300 are the one number to check in its production
`REPORT`, where the production warmup is expected to clear them.

A model that only one of you fits still has to be **defined in the shared
`models.R` and committed**, or `./hpc fit` will reject the name. That is the
point: the definition is reviewed and version-controlled, the account is not.

### Collecting the results

No account can read another's directories, so the files are handed over
([hub `jobs.md#sharing-results-between-accounts`](https://github.com/RealityBending/Lab/blob/main/hpc/jobs.md#sharing-results-between-accounts)).
Whoever fitted the model runs:

```bash
./hpc combine <model>   # adds loo; the shards stay put
./hpc pull              # combined/*.rds -> their own analysis/models/
```

and then sends the file. Pull `combined/*.rds`, not raw shards — `combine`
keeps the shards, so `models/` holds both and each shard is ~214 MB. A
combined fit is large: the 3-shard `gam_lnr` was 428 MB, so a 4-shard one with
`loo` attached is ~600 MB.

## Run-shaping variables

`./hpc fit` forwards these to the job when you set them; everything else keeps
the script default.

| variable | default | purpose |
| --- | --- | --- |
| `IGC_NPARTICIPANTS` | `all` | subset size for tests, e.g. `30` (the first N, all from one study) |
| `IGC_PARTICIPANT_SEED` | unset | with `IGC_NPARTICIPANTS`: draw the N at random with this seed, over every study |
| `IGC_SAMPLER` | `nuts` | with `IGC_BACKEND=stanli`: `nutpie` samples with nutpie (stanli >= 0.31.0 and nutpieR, `AGENT.md` §6.14) |
| `IGC_NUTPIE_ADAPTATION` | `low_rank` | nutpie's mass matrix: `low_rank` or `diag` |
| `IGC_WARMUP` | `1500` | warmup iterations (1000 until 2026-10-13) |
| `IGC_SAMPLES` | `1000` | post-warmup draws per chain (500 until 2026-10-09) |
| `IGC_CHAINS` | `2` | chains per array task; threads per chain is `cpus / chains` |
| `IGC_FILE_REFIT` | `never` | `always` forces a clean refit |
| `IGC_CRITERION` | `loo` | `waic` is cheaper; `none` skips it |
| `IGC_CRITERION_NDRAWS` | all | subsample the draws the criterion uses |
| `IGC_DELETE_SHARDS` | unset | set to `1` to drop shards after combining |
| `IGC_LOO_BLOCK` | as many as fit under 2^31 cells | most draws per `log_lik()` block when `loo` is computed in blocks |
| `IGC_COGMOD_REF` | `dev` | which cogmod branch/tag `./hpc install` tracks |

Each fit prints a `REPORT ...` line (wall time, mean leapfrog steps,
treedepth, step size, divergences, max Rhat, min ESS ratio) to its `.out`, so
runs can be compared without pulling the `.rds`.

## Precompile the CmdStan header before a cold array

Run `./hpc precompile` once after any change to the toolchain, the CmdStan
version, or the `stan_model_args` in `fit_model.R`, and keep `precompile.R`'s
`cpp_options` identical to them. Our fits need the
`model_header_threads_nochecks_12_3.hpp.gch` variant (GCC 12.3,
`threading()`, `STAN_NO_RANGE_CHECKS`). Why, and how to recover from the race
(it killed 10 of 12 tasks in job 11366858 on 2026-09-17):
[hub `toolchain.md#precompiled-header`](https://github.com/RealityBending/Lab/blob/main/hpc/toolchain.md#precompiled-header).

## Partitions and resource limits

Quotas and partition rules are in [hub `artemis.md`](https://github.com/RealityBending/Lab/blob/main/hpc/artemis.md). For
this project:

- **Concurrency on `long` is `floor(140 / 16) = 8` tasks** across *all* the
  account's jobs there — which is why production is 4 tasks per model for two
  models rather than 8 for one. Anything beyond sits in
  `PENDING (QOSMaxCpuPerUserLimit)`.
- Memory is not the binding constraint: 8 x 32 GB = 256 GB against `long`'s
  900 GB.
- **`fit.slurm` sets no `--time`**, so each task gets `long`'s 8 days; it
  shipped with `--time=2-00:00:00` and real shards then measured 42.7-44 h
  (`AGENT.md` §3.7).
- **`sussexneuro`** runs a further model alongside the `long` arrays on a
  separate quota (`AGENT.md` §4.2.1), e.g. `./hpc fit gam_rdm_mullerlyer
  --partition=sussexneuro`. Its 256 CPUs are a group pool — look before
  sizing (hub `artemis.md#sussexneuro`).
- Check where you stand: `./hpc sh "squeue --Format=JobID,State,Reason,PriorityLong,Partition -u dmm56"`.

## R environment on the cluster

The jobs load **one module**, `CmdStanR/0.7.1-foss-2023a-R-4.3.2` — the only
Artemis stack shipping `mgcv` (for `t2()`), `brms` and `cmdstanr` together —
plus the account's project library for what it lacks (`datawizard`, `cogmod`,
a newer `cmdstanr`), built by `install_pkgs.R` via `./hpc install`:

```
/mnt/lustre/users/psych/$IGC_HPC_USER/cluster_R_libs/x86_64-pc-linux-gnu-library/4.3
```

The library is shared with every other project on the account (FakeArt
included). brms 2.21.0 is in neither: it comes from another group's
world-readable library, which every job puts on `R_LIBS_USER` (`AGENT.md`
§3.8). Stack, versions, module quirks and the brms trap on fresh accounts:
[hub `toolchain.md`](https://github.com/RealityBending/Lab/blob/main/hpc/toolchain.md).

### Refreshing cogmod

`cogmod` is installed from GitHub, so it needs an explicit reinstall to pick up
new commits. Naming a package on the command line force-reinstalls it:

```bash
./hpc install cogmod     # pull cogmod up to the latest commit on IGC_COGMOD_REF
./hpc install            # only install what is missing (or below the floor)
./hpc install all        # force-reinstall everything
```

**New fits use cogmod 0.3.5 (`dev`), decided 2026-10-12** (0.3.4 from
2026-10-02). It changes the priors of every model: `poutlier`'s everywhere, and
the DDM's `boundary` and `bias` slopes. Install it only when no array has tasks
pending, and only once cogmod's 0.3.5 is pushed to `dev`: push, then install,
then submit. `AGENT.md` §2 has the reasons and the guards. **Installed on
`dmm56` on 2026-10-13** (`eb4c6a3`); a second account installs its own
(`refit_colleagues.md`).

This runs through `srun` on a compute node rather than compiling on the login
node, and prints the resulting versions plus the cogmod ref and commit SHA at
the end.

**The fits require cogmod >= 0.3.5** (`IGC_COGMOD_MIN`, default `0.3.5`; it
was 0.3.3 until 2026-10-02 and 0.3.4 until 2026-10-12). 0.3.3 fixed the LNR's
non-finite tail gradient and the init jitter (`AGENT.md` §4.5), 0.3.4 changed
the smooth priors, and 0.3.5 the outlier and DDM threshold priors
(`AGENT.md` §2). `install_pkgs.R` fails if the installed version is below the
floor, and `fit_model.R` refuses to start. Each new shard records its cogmod as
`m$cogmod`, and `combine_model.R` refuses shards whose versions differ.
`IGC_COGMOD_REF` stays `dev`.

CmdStan itself is already built at `~/.cmdstan/cmdstan-2.39.0` on `dmm56` and
is found automatically by `cmdstanr`. On an account that has none, `./hpc
install` builds one (`install_cmdstan()`, ~15-25 min, once per account) before
going on to the packages.

The module name and both library paths are overridable:

| variable | default |
| --- | --- |
| `IGC_R_MODULE` | `CmdStanR/0.7.1-foss-2023a-R-4.3.2` |
| `IGC_R_LIBS` | `/mnt/lustre/users/psych/$IGC_HPC_USER/cluster_R_libs/x86_64-pc-linux-gnu-library/4.3` |
| `IGC_R_LIBS_USER` | `/research/cisc2/shared/cluster_R_libs/x86_64-pc-linux-gnu-library/4.2/` (brms 2.21.0) |

`./hpc fit` / `./hpc combine` pass all three to the job via `--export`; the `.slurm`
scripts fall back to these same defaults when submitted by hand.

Data is read straight from the GitHub raw URLs in `fit_model.R` — the compute
nodes do have outbound internet, so nothing needs pushing but code.

`.gitattributes` forces LF on `*.slurm` so a CRLF file never reaches the
cluster (which fails with `bad interpreter`). `./hpc push` strips CR as well,
belt and braces.

## Files

| file | role |
| --- | --- |
| `hpc` | the driver — check/setup/push/install/install-stanli/precompile/models/fit/rebuild/combine/predict/priors/archive/progress/queue/log/ls/pull/cancel/sh |
| `install_pkgs.R` | builds the project R library (`./hpc install`) |
| `install_stanli.slurm` | builds and checks stanli in the account's own `cogmod_stanli/` (`./hpc install-stanli`, which fetches and sha256-checks the release first) |
| `precompile.R` | builds the CmdStan precompiled header (`./hpc precompile`) |
| `models.R` | **the model registry** — one entry per model |
| `fit_model.R` | fits the model named by `IGC_MODEL`, one shard per array task |
| `fit.slurm` | array job for the above |
| `combine_model.R` | merges one model's shards, adds `loo`, keeps them |
| `combine.slurm` | job for the above |
| `predictions.R` | everything the model comparison computes from a fit — **shared with `2_modelcomparison.qmd`** |
| `predict_model.R` | runs `predictions.R` on one combined model (`./hpc predict`) |
| `predict.slurm` | job for the above |
| `priors.R` | priors against posteriors of a fit — what `1_models.qmd` shows |
| `prior_check.R` | runs `priors.R` over every combined fit (`./hpc priors`), writing `models/priors/` |
| `priors.slurm` | job for the above (one job, `short`) |
| `lnr_modes/` | per-chain diagnostic of `gam_lnr_ebbinghaus` (2026-10-12): drifting chains, not LBA-style modes |
| `AGENT.md` | the measurements and the traps — read before changing settings |
| `keep_stored_basis.R` | makes the laptop's brms 2.23 predict the cluster's 2.21.0 fits correctly (`AGENT.md` §3.9) |
| `cogmod_lba_modes_issue.md` | why the full-data `gam_lba` split into two modes, and the options |
| `cogmod_lba_priors_inits.md` | the cogmod defaults to fix before re-running `gam_lba` (drift-smooth priors, starting values), with the model written out in full |
| `refit_colleagues.md` | the instructions sent to the two colleagues fitting the slow models of the 2026-10-13 refit on their own accounts |
| `lin_colleagues.md` | the instructions for colleagues fitting Study 2's `lin_ddm5_mullerlyer` / `_verticalhorizontal` on their own accounts, in stanli (2026-11-27) |
| `stanli_unconstrain_issue.md` | the stanli issue on `unconstrain()` refusing a length-1 value for a `vector[1]`, posted as seantalts/stanli#703 (`AGENT.md` §6.19) |
| `cogmod_priors_review.md` | the cogmod default priors to change before the refit, from `1_models.qmd` (2026-10-12) |
| `lba_modes/` | the laptop scripts behind it (they read the combined fit; nothing is refitted) |
| `hpc.local` | **gitignored** — this machine's account settings, e.g. `IGC_HPC_USER=oc236` |
| `server.md` | **gitignored** — local notes on this project's cluster dirs |
