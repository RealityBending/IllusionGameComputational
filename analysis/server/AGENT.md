# AGENT.md — running this project on Artemis

> **Cluster-level instructions live in the lab HPC hub**:
> <https://github.com/RealityBending/Lab/tree/main/hpc> (start at `hpc/README.md`;
> on Dom's machines: `~/Dropbox/RealityBendingLab/Lab/hpc/`).
> Prefer a local clone of `RealityBending/Lab` if there is one — it also holds
> your gitignored `hpc/private/` notes. The hub covers access, storage,
> partitions and quotas, the R/Stan toolchain, job conventions, troubleshooting
> and housekeeping, and **wins over anything here that contradicts it**; this
> file should only hold what is specific to this project.

Operational notes for driving the Sussex Artemis HPC from this repo. Written
2026-09-17 after getting the fits running end to end; restructured 2026-09-18
into one job per model. `README.md` is the command reference; this file is the
*why*, the traps, and what is still open.

Everything here was measured on the cluster, not assumed.

**Renamed on 2026-09-18**, so that older notes and job logs still make sense:
`make_models.R` -> `fit_model.R` (fits *one* model, named by `IGC_MODEL`),
`make.slurm` -> `fit.slurm`, `combine_models.R` -> `combine_model.R`,
`warmup.R` -> `precompile.R` (it builds the CmdStan precompiled header and has
nothing to do with warm starts or with Stan's warmup), `./hpc submit make` ->
`./hpc fit <model>`. `models.R` is new: the registry every one of them reads.
The warm-start machinery was deleted, per the 2026-09-17 decision to run cold.

**Renamed on 2026-10-13: the MullerLyer models carry `_mullerlyer`** like the
other illusions (`gam_lnr` -> `gam_lnr_mullerlyer`, fit file
`gam_lnr_mullerlyer_MullerLyer.rds`). The formulas moved to `igc_formulas` in
`models.R`, keyed by the old bare names, and are unchanged. Everything in this
file written before that date uses the old names: read `gam_lnr` there as
"the LNR on MullerLyer" (or the LNR family, as the context says).

---

## 1. Quick start

```
# once per machine: the lab hub's setup.md (scripts/setup-ssh.sh)
cd analysis/server
./hpc check                         # VPN + SSH
./hpc install                       # once: build the project R library
./hpc precompile                    # once per toolchain change: build the CmdStan PCH
./hpc push
./hpc fit gam_lnr_mullerlyer                   # one array job per model
./hpc queue ; ./hpc log gam_lnr_mullerlyer
```

---

## 2. The toolchain

The cluster stack — module, R, brms, cmdstanr, CmdStan, the project R library
shared by every project on the account — and why each piece is what it is:
[hub `toolchain.md`](https://github.com/RealityBending/Lab/blob/main/hpc/toolchain.md). What is specific to this project:

- The module must be `CmdStanR/0.7.1-foss-2023a-R-4.3.2`: the `t2()` smooths
  need **mgcv**, which `R/4.4.1-gfbf-2023b` does not ship.
- **cogmod 0.3.3** (installed 2026-09-18 and refreshed to `d04c7f8` on
  2026-09-20) fixed the non-finite tail gradient and the init jitter (4.5).
  Every production fit so far was made with it or with something older. It
  was merged into `main` on 2026-09-26.
- **New fits use cogmod 0.3.4** (`dev`, `e8c0555`, 2026-10-02). That is the
  user's decision of 2026-10-02. Once every wanted model is fitted, the user
  will decide whether to refit the ones made with older versions. 0.3.4
  changes the priors of every model with a smooth. In cogmod's `NEWS.md` it:
  - gives `sds` an `exponential(rate)` prior, with the rate set per smooth from
    its own basis, so that the prior is `exponential(1)` in link units;
  - gives the unpenalised `bs_*` columns on a family-named dpar that dpar's
    slope prior, in link units;
  - in the race families, gives `mu`'s participant SD the same
    `exponential(1)` as the other accumulator's;
  - starts smooth SDs at 0.1 link units of wiggle and LBA2's `driftone` at 1;
  - scales the init jitter on `bs_*` blocks by how far their design columns
    reach.

  How that is enforced, from 2026-10-02:
  - `IGC_COGMOD_REF` stays `dev`, so `./hpc install cogmod` installs whatever
    `dev` holds: 0.3.4, then 0.3.5 from 2026-10-12 (next bullet).
  - **The floor is 0.3.5** (0.3.4 from 2026-10-02 to 2026-10-12).
    `install_pkgs.R` and `fit_model.R` refuse anything older.
    `IGC_COGMOD_MIN=0.3.4 ./hpc fit <model>` lets a shard of an older model
    run while the library is still 0.3.4; it cannot bring 0.3.4 back after
    0.3.5 is installed.
  - **Each new shard records its cogmod** as `m$cogmod` (version and commit),
    which `combine_model.R` carries into the combined fit. A fit without
    `$cogmod` predates the stamp, so it is 0.3.3 or older. That is how to list
    the refit candidates later. Fits submitted before 2026-09-20 also predate
    0.3.3's `sds` fix (5.7).
  - **`combine_model.R` refuses shards of mixed cogmod versions**, an
    unstamped shard counting as one version. `brms::combine_models()` does not
    compare priors, so without this check a mixed set would combine silently.

  The library is shared by all of an account's jobs, FakeArt's included.
  Installing a new cogmod while an array still has tasks pending gives those
  shards other priors than their siblings. The combine check now catches that, but it
  costs the shard. The order is:
  1. wait until no array on the account has pending tasks;
  2. `./hpc push`;
  3. `./hpc install cogmod`;
  4. then submit.

  After a push, a pending task of an older array meets the floor and stops in
  its first second. That is the intended failure.

  A `loo` comparison between a 0.3.4 fit and an older one compares models on
  different priors. At 324k rows the likelihood dominates, but smooth `sds`
  and the `bs_*` slopes moved a lot (5.7).
- **New fits use cogmod 0.3.5** (`dev`, user's decision of 2026-10-12),
  which implements part of `cogmod_priors_review.md`. cogmod refitted each
  proposal on its vignettes' data before implementing it
  (`benchmarks/driftone_priors/README.md` in cogmod). In cogmod's `NEWS.md`
  it:
  - centres `poutlier` at 0.25% rather than 0.7%: `normal(-6, 1)` on the
    logit link, `exponential(280)` when `poutlier` is left out of `bf()`.
    Every model's priors change;
  - gives the DDM's `boundary` `normal(1, 1)` on its intercept and
    `normal(0, 0.5)` on its slopes, and the `bias` slopes `normal(0, 0.5)`.
    Both participant SDs get `exponential(1)` instead of brms's
    `student_t(3, 0, 2.5)`, so `fit_model.R`'s blanket `b` prior now reaches
    only `mu`;
  - does **not** re-centre the RDM's and LBA's `driftone` priors (R2-R4 of the
    review). Refitted, those predicted the same error rates and RTs, cost
    9-26% more leapfrog steps per draw on the RDM, and added divergences on
    the LBA2. A `driftone` posterior in its prior's lower tail is expected for
    the error accumulator (cogmod's `?cogmod_priors`), not a flag to act on.

  **The two DDM-6 need 0.3.7** (2026-12-31, 6.20): their registry entries say so
  and `fit_model.R` checks it. Every other model keeps the 0.3.5 floor.

  The order above applies, with one step in front: cogmod's 0.3.5 has to be
  committed and pushed to `dev` before `./hpc install cogmod` can install it.

  **Installed on `dmm56` on 2026-10-13: 0.3.5 at `eb4c6a3`** ("LNR inits",
  the `dev` head that day). Besides the priors above, it carries the LBAs'
  density and gradient fixes and starts the LNR's error accumulator slower
  (`nuone = 0` against `mu = 0.7`). Nothing was pending. The one job running
  on the account, a cogmod `stanli` benchmark that read cogmod from the same
  library, was cancelled first at the user's request. Until then `./hpc
  install` passed a floor of 0.3.4 to `install_pkgs.R` whatever the file
  said, so its final check could not catch a stale 0.3.4. It passes 0.3.5
  now.
- Keep `precompile.R`'s `cpp_options` identical to `stan_model_args` in
  `fit_model.R`, or a different precompiled-header variant is keyed and the
  race comes back ([hub](https://github.com/RealityBending/Lab/blob/main/hpc/toolchain.md#precompiled-header)).

---

## 3. Traps

Only 3.6, 3.9 and the workaround for 3.8 are specific to this project. The rest are cluster facts and moved to
the lab hub on 2026-09-22; the numbers are kept so older references resolve.

| § | trap | now in the hub |
| --- | --- | --- |
| 3.1, 3.2 | compute nodes cannot see the EasyBuild modules; `module` undefined in batch scripts | [`toolchain.md#modules`](https://github.com/RealityBending/Lab/blob/main/hpc/toolchain.md#modules) |
| 3.3 | the CmdStan precompiled header races on a cold array | [`toolchain.md#precompiled-header`](https://github.com/RealityBending/Lab/blob/main/hpc/toolchain.md#precompiled-header) |
| 3.4 | failed tasks reported COMPLETED | [`jobs.md#the-slurm-script`](https://github.com/RealityBending/Lab/blob/main/hpc/jobs.md#the-slurm-script) |
| 3.5 | sshd rate-limits connection bursts | [`troubleshooting.md#ssh-connection-reset`](https://github.com/RealityBending/Lab/blob/main/hpc/troubleshooting.md#ssh-connection-reset) |
| 3.7 | do not set `--time` below the partition's max for a job of uncertain length (this project's 42.7-44 h `gam_lnr` shards against a 2-day `--time`, 2026-09-20, are the example there) | [`jobs.md#wall-time`](https://github.com/RealityBending/Lab/blob/main/hpc/jobs.md#wall-time) |
| 3.8 | a second account's fits fail to compile: `install_pkgs.R` does not reproduce the working brms, which `dmm56` borrows through `R_LIBS_USER` (found 2026-09-21, again on `cc831` 2026-10-26; **worked around 2026-10-26**: every job sets `R_LIBS_USER` itself, see [3.8](#38-the-brms-trap-the-jobs-set-r_libs_user-themselves-2026-10-26) below; pinning brms in `install_pkgs.R` still to do) | [`toolchain.md#the-brms-trap`](https://github.com/RealityBending/Lab/blob/main/hpc/toolchain.md#the-brms-trap) |

### 3.6 `file_refit = "never"` reuses stale fits silently

Needed for resumability (see 5.2), but a shard left on disk is reused even if
the formula or data changed. Mitigations, in order:

- **`fit_model.R` reuses a shard only if it belongs to this run** (since
  2026-10-13). It must have a cogmod stamp at or above the floor, and the
  run's warmup and draw count. Anything else stops the task in its first
  minutes ("is from another run"). It does not refit over the shard, which
  may be the only copy. A different formula or dataset under the same cogmod
  and run length still gets through, so the next point stands.
- **`./hpc archive`** before a new generation of fits moves every shard and
  combined, prediction and priors file into `models/old_<date>/`, out of
  reach of every script (README → "Starting a new generation of fits").
  `dmm56`'s pre-refit generation is in `models/old_20261013/`.
- `IGC_FILE_REFIT=always ./hpc fit <model>` forces a clean refit
- `combine_model.R` no longer deletes shards after combining (since
  2026-09-20, 4.8). `IGC_DELETE_SHARDS=1` brings that back.

Probe and test runs **must** use a separate `IGC_MODELS_DIR` so their output can
never be mistaken for production shards. Since 2026-09-18 `./hpc push` also
mirrors rather than merges, so a renamed script cannot be left behind on the
cluster and submitted by accident — the same class of bug one level up.

### 3.8 The brms trap: the jobs set `R_LIBS_USER` themselves (2026-10-26)

A fresh account cannot compile any model. The module ships brms 2.20.4, which
writes the old array syntax, and CmdStan has rejected it since 2.33:

```
Syntax error in model_<hash>.stan, line 10:
   int[] sequence(int start, int end) {
Ill-formed type. Expected an unsized type in function signature.
```

`cc831` hit it on 2026-10-26: both smoke-test jobs (11625565-6) died after
17 s. The account set up on 2026-09-21 hit it first.

Every fit so far used brms 2.21.0 from
`/research/cisc2/shared/cluster_R_libs/x86_64-pc-linux-gnu-library/4.2/`. That
library belongs to `cr291`, of another research group, and anyone can read it
(`other::r-x` all the way down, checked 2026-10-26). `dmm56` gets it through
`export R_LIBS_USER=...` in `~/.bashrc`, **not `~/.Renviron` as the hub says**.
`./hpc` connects over ssh, which reads `.bashrc`, and `sbatch --export=ALL`
carries the variable into the job. A new account has no such line.

**Since 2026-10-26 the project sets it, not the account.** `./hpc` passes
`IGC_R_LIBS_USER` (default: that path) to every job, and sets `R_LIBS_USER`
for `install` and `precompile`. Each `.slurm` exports it as `R_LIBS_USER`,
with the same default when submitted by hand. Nothing changes for `dmm56`. R
searches `R_LIBS` (the project library) first, then `R_LIBS_USER`, then the
module's `R_LIBS_SITE` (the `CmdStanR` modulefile prepends there, checked). A
brms in an account's own project library would therefore still shadow it.
**Every job's log now has a `brms <version> from <path>` line** before the R
script starts. Anything other than `brms 2.21.0 from /research/cisc2/...` is
this trap.

Still open:

- The brms is borrowed. The library has not changed since 2024-05-14, but we
  do not control it. It was built under R 4.2.1, and the module's R 4.3.2
  loads it.
- The real fix is still to pin brms 2.21.0 in `install_pkgs.R`, with the
  CmdStan version (2.39.0 on `dmm56`). The 2026-09-21 account tried brms
  2.21.0 in its project library, on CmdStan 2.37, and hit a C++ template
  error in brms's `reduce_sum` code (hub). That route needs a smoke test of
  its own.
- Each account's CmdStan is whatever `install_cmdstan()` fetched on the day.
- It is not recorded how `oc236` and `asf25` got past the trap. After their
  next `./hpc push`, their jobs get this library too, and the brms line in
  their logs will show what they load.

### 3.9 The laptop's brms rebuilds a cluster fit's smooths, wrongly (2026-10-02)

**Rule: post-process a fit only with the brms that fitted it, i.e. on the
cluster via `./hpc predict`, or use one of the local workarounds below.** Every
fit so far was made with brms 2.21.0, and the laptop has 2.23.1. Under 2.23.1,
`log_lik()`, `loo()`, `waic()`, `posterior_epred/linpred/predict()`,
`fitted()`, `predict()`, `conditional_effects()`, `pp_check()` and
`modelbased::estimate_*()` all return wrong numbers for these fits. **Nothing
errors and nothing warns.**

`gam_lnr6` (MullerLyer), summed over all 323,981 rows at one draw:

| draw | `lp__` | log-lik behind `lp__` | `log_lik()`, brms 2.23.1 | `log_lik()`, 2.21.0 or patched 2.23.1 |
| --- | --- | --- | --- | --- |
| 1000 (chain 2) | 38,830 | 61,083 | **-198,679** | 61,083 |
| 3500 (chain 7, the stuck one) | -55,604 | -41,083 | **-227,091** | -41,083 |

The "log-lik behind `lp__`" column was computed by hand: `cogmod::dcogmod_lnr()`
on the stored design matrices. Adding the std_normal `z`/`zs` terms (-22.2k and
-14.5k) gives back `lp__` exactly. The 2026-09-28 `gam_rdm` finding (README →
"Three traps": `mu` correlation 0.67, inverted error-rate curves) is the same
bug. Its diagnosis there, "same smooth design matrices, so not mgcv or the
BLAS", was wrong, for the reason given below.

**Mechanism.** Every post-processing function goes through
`prepare_predictions()`, whose first line is `x <- restructure(x)`. brms 2.23.0
added this to `restructure_v2()`:

```r
if (version < "2.23.0") {
  bframe <- brmsframe(x$formula, data = x$data)
  x$basis <- frame_basis(bframe, data = x$data)
}
```

This throws away the bases stored in the fit and rebuilds them from `m$data`
with the local mgcv. brms has stored those bases since 2.20.0 for exactly this
reason, so that predicting on another machine stays correct (brms#1465). 2.23.0
changed the basis format: `levels` became `group_levels`, and the GP part
changed for brms#1739. The rebuild is how old fits get the new format.

A `t2()` basis is not unique. Each `cr` marginal's penalty has a
two-dimensional null space (eigenvalues ~1e-14), and the sign of its basis
vectors is whatever LAPACK returns. Comparing the rebuilt bases with the stored
ones on the laptop gives the same pattern in every dpar (`-` is an exact sign
flip):

| matrix | columns, rebuilt vs stored |
| --- | --- |
| `Xs_<dpar>` (3) | `= - -` |
| `Zs_<dpar>_1_1` (9) | all `=` |
| `Zs_<dpar>_1_2` (6) | `= = = - - -` |
| `Zs_<dpar>_1_3` (6) | all `=` |

The draws are coefficients of the stored basis, so the flipped columns get
their coefficients with the wrong sign. That breaks two of the three
unpenalised (linear) columns and one of the three penalised components of
every smooth, at every point.

`standata(m)` and `standata(m, newdata = ...)` do **not** restructure, so they
return the stored bases. That is why the 2026-09-28 comparison of design
matrices saw nothing. It is also why `lba_modes/` is correct: those scripts
compute by hand from `standata(m)`. And it means `standata()` cannot be used to
check what `posterior_*()` computes.

**Version or platform? Both, in that order.**

- **The brms version decides whether the basis is rebuilt.** brms 2.21.0 on the
  laptop uses the stored bases and is exact (table above; `gam_rdm` matched the
  cluster to 1e-15 on 2026-09-28). Only brms >= 2.23.0 reading a fit made before
  2.23.0 rebuilds. A fit made with >= 2.23.0 is never rebuilt, but that does not
  help with the fits we have.
- **The platform decides what the rebuild gives.** Rebuilding with mgcv alone
  (`smoothCon()` + `smooth2random()`, as brms calls them) on the laptop gives
  the same flips under mgcv 1.9-0, the cluster's version (built from source
  into a scratch library), as under the laptop's 1.9.4. So mgcv's version is
  not the cause; LAPACK/BLAS is. The laptop runs R's reference LAPACK 3.12.1,
  the cluster FlexiBLAS/OpenBLAS with LAPACK 3.11.0. A rebuild on the cluster
  itself would probably reproduce the stored bases. That is untested, and
  nothing should depend on it.

**Restoring the whole stored basis is not enough either.** 2.23 reads group
levels from `basis$group_levels`, but a 2.21 basis calls them `levels`. With
`m$basis <- <stored basis>` the smooths come out right, but a `newdata` that
holds only some participants is matched to them by position. The 4
participants in a 6-row `newdata` got the `r_` of the first 4 levels in
alphabetical order. With every participant in `newdata`, or with
`re_formula = NA`, the result is correct. So the patch swaps back only the
smooths:

```r
b <- m$basis
m <- brms::restructure(m)   # what 2.23 does anyway; it also records the version, so later calls skip it
m$basis$dpars <- b$dpars    # the stored smooths; keep the rebuilt group_levels
```

`keep_stored_basis.R` wraps this as `keep_stored_basis(m)`, with
guards for the cases it does not cover. Apply it to a fit fresh from
`readRDS()`: once 2.23 has restructured a fit, the stored bases are gone.

Verified 2026-10-02 against brms 2.21.0 on the same laptop. For `gam_lnr6`,
`gam_rdm` and `gam_ddm4` (MullerLyer) the patched 2.23.1 is identical, with
max |diff| 0, on every check: each dpar's linear predictor on 500 training rows
with participants, the same on a 40-point grid without participants,
`log_lik()` on those rows, and `estimate_relation(predict = "mu")`. The
unpatched 2.23.1 on `gam_lnr6` is off by up to 9.4 on the link scale
(`sigmabias`), 5.2 (`nuone`) and 2.6 (`mu`); only `poutlier`, which has no
smooth, is unaffected. Its `estimate_relation(mu)` correlates 0.65 with the
right one, and the summed `log_lik()` over the 500 rows is -277 against +110.

The scripts behind these numbers were one-off and are not kept; this section
is the record. The patch covers what these fits contain (`t2()` smooths and one
grouping factor), not `gp()` terms, and only for fits with
`m$version$brms < 2.23.0`.

**What is affected** (audited 2026-10-02):

| where | affected? |
| --- | --- |
| `2_modelcomparison.qmd` | **no.** It reads prediction files only. All 11 in `analysis/models/predictions/` are format 2 and were made on the cluster with brms 2.21.0 (their `$meta$packages`). The local fallback, `run_predictions()`, refuses a brms other than the fit's. |
| `combine_model.R` (`loo`) | **no.** It runs on the cluster under 2.21.0. |
| `4_analysis.qmd` (`3_analysis.qmd` until 2026-11-24; `old.qmd`, untracked, since 2026-11-25, which freed the 4 for `4_reliability.qmd`, 6.18) | **yes:** `estimate_relation()` at ~116 (the density plots) and ~307 (the heatmaps), on whatever fit it loads. It currently reads `models/gam_lnr_muller.rds`, which no longer exists, and nothing has been rendered from it, so no wrong output exists yet. Before reviving it, move its predictions into `predictions.R`, or patch the fit right after `readRDS()`. |
| `server/lba_modes/` | **no.** Computed by hand from `standata(m)` and validated against `lp__` (`lba_decompose.R`). |
| `0_preprocessing.qmd` | **no.** Its `estimate_relation()` calls are on `mgcv::bam` models fitted in the same session. |
| summaries of the draws (`summary()`, `fixef()`, `as_draws_*()`, Rhat, `lp__`) | **no.** No basis is involved. |
| ad hoc calls on the laptop | **yes**, any of the functions listed at the top of this section, plus `conditional_smooths()`, `bayes_R2()`, `insight::get_predicted()` and `marginaleffects`, on a cluster fit under 2.23.1 |

**Safe workflow, in order of preference:**

1. **Predict on the cluster**, with `./hpc predict <model>`. That uses the fit's
   own brms, mgcv and LAPACK. Anything new that needs a fit goes into
   `predictions.R` (AGENTS.md ground rule).
2. **Locally, brms 2.21.0 in a library of its own**, put first on the path
   before brms loads: `.libPaths(c("<lib>", .libPaths()))`. Build it once with
   `install.packages("https://cloud.r-project.org/src/contrib/Archive/brms/brms_2.21.0.tar.gz", repos = NULL, type = "source", lib = "<lib>")`.
   brms is pure R, so this needs no compiler. This is what the
   `run_predictions()` guard asks for.
3. **Locally under 2.23.x, `keep_stored_basis()`**, for exploratory work.
   `run_predictions()` still refuses this, on purpose: the guard compares
   versions and cannot see whether the basis was patched.
4. **Do not upgrade brms on the cluster** while these fits are in use. Pin 2.21.0
   in `install_pkgs.R`, which has been open since 3.8. A rebuild there would
   probably agree with the stored bases, but that is the same untested
   assumption that failed on the laptop.

**A check that catches it, whichever route:** at one draw, compare
`posterior_linpred(m, dpar = <any smoothed dpar>)` on a few training rows (no
`newdata`) with the same predictor computed from `standata(m)` and the draws.
Or sum `log_lik()` over all rows at one draw, add the std_normal `z`/`zs` terms,
and compare with `lp__` (`lba_modes/lba_decompose.R` does that bookkeeping).

Reported upstream on 2026-10-02, with the fix of keeping the stored `$sm`
entries in `restructure_v2()`. It reintroduces brms#1465 for every fit older
than 2.23.0, and it is still in brms master (2.23.2) as of that date.

### 3.10 Jobs in different partitions get the same CPUs (2026-10-26)

**Slurm gives a `sussexneuro` or `verylong` job CPUs that a `long` job
already holds, and both then run on them at once.** `OverSubscribe=NO` holds
only within a partition. The hub says "`PreemptMode=GANG,SUSPEND` ... does not
bite". It is right that nothing is ever suspended: `SuspendTime=None` and
`SecsPreSuspend=0` on every job below. But the overlapping jobs share their
CPUs for as long as both run, and each runs at roughly half speed while they
do. Here is `scontrol -d show job <id> | grep CPU_IDs`, 2026-10-26 ~18:45:

| node | `long` job | its CPUs | also on them |
| --- | --- | --- | --- |
| rtx-01 | 11615774_4 (DDM-4 ML cmdstanr) | 94-103, 116-121 | all 16: eight 2-CPU `verylong` jobs of `ec700` (11614937-11615286) |
| rtx-00 | 11615774_1 (DDM-4 ML cmdstanr) | 8-9, 18-31 | 18-31: our 11612026_4 (RDM-5 ML, `sussexneuro`); 8-9: `ec700` `verylong` 11615209 |
| rtx-02 | 11615774_3 (DDM-4 ML cmdstanr) | 30-31, 64-77 | 64-77: our 11612026_1 (RDM-5 ML, `sussexneuro`) |
| rtx-02 | 11615777_3 (DDM-4 ML stanli) | 28-29, 78-79, 112-117, 122-127 | 78-79: 11612026_1 |
| rtx-02 | `asf25`'s 11601938_1 / _2 (LNR-6 VH) | 4-15 / 0-3, ... | our 11623606_2 (LNR ML stanli, `sussexneuro`): 0-15 |

`sussexneuro` and `verylong` jobs overlapped `long` jobs. No two `long` jobs
overlapped, and no `general` job overlapped a `long` one. rtx-02 had
128/128 CPUs allocated and a load of 142.7.

What it explains:

- **The shards that run slowest are the ones that share.** All three DDM-4
  ML shards still running share CPUs. The shard on rtx-01 was at
  1900-2000 / 2500 after 104 h. stanli's shard 4 had finished all 2500 on the
  same node in 49 h. Both rtx-02 shard 3s, the two projected past the 8-day
  wall (6.8), share CPUs with our own RDM-5 shard 1.
- **Our `sussexneuro` jobs slow our own `long` jobs, and the colleagues'.**
  `asf25`'s four LNR-6 timeouts (6.5) ran on rtx-02 and rtx-00 while our
  `sussexneuro` tests (6.6, 6.7) ran there. Whether they shared CPUs is no
  longer visible: `CPU_IDs` exist only while a job runs.
- **Wall times cannot compare backends or nodes** unless both shards are
  known not to share. That holds for the stanli tests (6.6-6.8) too.

Still open: report it to Artemis support, with the job ids above. Until it is
fixed, a `sussexneuro` job buys quota at the cost of whichever `long` job it
lands on. To check one node for overlaps after a submission:

```bash
./hpc sh 'n=artemis-rtx-02; for j in $(squeue -w $n -h -o %i); do
  echo "$j $(squeue -j $j -h -o "%u %P") $(scontrol -d show job $j | grep -oE "CPU_IDs=[^ ]+" | head -1)"; done'
```

**Possibly fixed (2026-12-12).** `scontrol show partition` now gives
`PreemptMode=OFF` on `long` and `verylong`, both `OverSubscribe=NO` and
`PriorityTier=1`. The hub (`artemis.md`, Scheduling) still says
`GANG,SUSPEND`, and October's overlaps may have come from that gang mode.
A snapshot of every running job on rtx-00/01/02 at 14:12 UTC found no CPU
held by two jobs. That covered ~160 jobs in `general`, `long` and
`verylong`, four of them `verylong` jobs beside `long` ones. One snapshot
is not proof: after placing a job on `verylong` or `sussexneuro` beside
`long` ones, check its `CPU_IDs` with the command above.

---

## 4. Measurements

### 4.1 Dataset

The 2026-10-12 data (block exclusion on facilitating-trial errors), which the
2026-10-13 refit uses; the data of every earlier fit in brackets. The
measurements in this file were made on the earlier data, which is why they
quote 323,981 rows.

| | value |
| --- | --- |
| total rows | 962,180 (963,885) |
| total participants | 2,220 (2,221) |
| MullerLyer rows / participants | 324,580 / 2,217 (323,981 / 2,215) |
| VerticalHorizontal rows / participants (`*_verticalhorizontal` models) | 321,113 / 2,202 (319,760 / 2,200) |
| Ebbinghaus rows / participants | 316,487 / 2,181 (320,144 / 2,204) |

`fit_model.R` defaults to **all** participants since 2026-09-18 (it used to
default to 30, which risked a production submission silently fitting the test
subset). Override with `IGC_NPARTICIPANTS=30` for a smoke test.

### 4.2 Partition quotas → hub

Per-partition caps, the account-wide 550-CPU `normal` cap and the
`sussexneuro` group pool are in [hub `artemis.md#quotas`](https://github.com/RealityBending/Lab/blob/main/hpc/artemis.md#quotas).
What they mean for this project:

**Concurrency on `long` is `floor(140 / cpus-per-task)`** — with
`--cpus-per-task=16` that is **8 tasks**, whatever `--array` says, shared
across everything the account has queued there (FakeArt included: same
user). So the array widths of the jobs running at once should add up to 8.
Production is two models x `--array=1-4`; one model at `--array=1-12` would
waste a third of the throughput running a half-empty second wave.

#### 4.2.1 `sussexneuro` for this project (2026-09-22)

Access verified by bare submission (job 11404314). With the two production
arrays holding 128 CPUs at `long`'s ceiling, a 16-CPU `sussexneuro` job
(11404316) went straight to RUNNING on `artemis-rtx-02`: a further model can be
fitted alongside the `long` arrays at no cost to them, which is what
`gam_ddm5` does as of 2026-09-22 (see 6):

```bash
./hpc fit gam_ddm5_mullerlyer --partition=sussexneuro
```

Its 60-day wall is 8 usable days for us (Artemis's checkpoint request; Stan
cannot checkpoint). It does *not* on its own make full-data `gam_ddm7`
(~a fortnight per chain, 4.7.1) a good idea; the 200-participant subsample is
still the way to look at that model, and `sussexneuro` is a good home for it
because 2.7-4.7 days per chain sits inside 8 days with room to spare.

### 4.3 Memory (1 chain, `save_pars(all = TRUE)` removed)

| participants | MullerLyer rows | MaxRSS |
| --- | --- | --- |
| 30 | 3,841 | 1.69 GB |
| 120 | 15,093 | 1.77 GB |
| 480 | 60,812 | 2.52 GB |

Least-squares fit: **~1.59 GB fixed + ~15 KB/row**, projecting to **~6.5 GB
per chain** at full data. The adapted probes (4.4) give an independent estimate
from different runs — 0.91 GB fixed + 17.6 KB/row, **~6.3 GB per chain** — so
this figure is solid.

Memory is **not** the binding constraint: ~130 chains would fit under the
900 GB cap, well past the 140-CPU ceiling. `--mem=64G` is roughly 5x
over-provisioned for 2 chains, and over-requesting hurts dispatch because TRES
is a priority factor.

Most of the footprint is fixed overhead (R, brms, libraries, the compiled
model), which is why scaling the whole 1.9 GB measured on the toy subset gave a
wildly wrong answer — only the marginal term scales.

### 4.4 Runtime — sublinear; full data is feasible

Measured with **adapted** probes (`warmup=1000` + 100 draws, 2 chains x 8
threads, `gam_lnr` only), which is the production cost regime:

| participants | MullerLyer rows | elapsed | warnings |
| --- | --- | --- | --- |
| 120 | 15,093 | 34:06 | 2% divergences |
| 480 | 60,812 | 1:48:02 | **none** |

Subtracting ~55 s of compile time, 4.03x the rows costs **3.23x** the time —
a scaling exponent of **0.84, i.e. sublinear**. Extrapolated to 323,981 rows
and production's 1300 iterations:

| assumption | per model | all three, sequential |
| --- | --- | --- |
| measured exponent 0.84 | ~8.6 h | **~1.1 days** |
| conservative, linear | ~11.2 h | ~1.4 days |

**Full data fits comfortably inside `long`'s 8-day wall**, under either
assumption, with large margin.

#### The earlier "superlinear" finding was an artifact — do not repeat it

A first pass used `IGC_WARMUP=100` to make probes cheap. Too short for
step-size adaptation, so nearly every transition ran to the max-treedepth
2^10 = 1024 leapfrog steps and the runs measured a far costlier regime:

| run | warmup | max-treedepth hits | divergences | elapsed |
| --- | --- | --- | --- | --- |
| probe 30 | 100 | **100%** | 0 | 2:17 |
| probe 120 | 100 | **98%** | 2% | 6:16 |
| probe 480 (4 chains) | 100 | **75%** | 25% | 2:46:57 |
| adapted 480 (2 chains) | **1000** | **none** | **none** | 1:48:02 |

The unadapted 480 run took **1.5x longer** than the adapted one despite doing
the same 150 vs 1100 iterations — the saturated treedepth dominated everything.
That is what produced a bogus superlinear reading.

**Lesson: shortening warmup is a valid shortcut for measuring memory and a trap
for measuring time.** Always probe runtime at production warmup.

#### 4.4.1 How short can a cold warmup be? (2026-09-17/18, `gam_lnr`, 2 chains x 8 threads, 300 draws)

The trap above is warmup **100**. A separate matrix tested warmup 200-1000,
all cold starts (`cogmod_inits()`, no warm start). One chain per 480-run died
at initialisation (4.5), so those rows are single chains. Times are per chain
from CmdStan's own warmup/sampling split; `s/iter` is the **adapted
sampling-phase** cost; ESS is the median bulk ESS of the population-level
parameters (`b_`, `sd_`, `sds_`), per draw and per 1000 s of total chain time.

| run | participants | warmup | node | warmup s | sampling s | s/iter | leapfrog | ESS/draw | ESS/1000 s |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| S1 | 120 | 1000 | rtx-02 (zen5, quiet) | 858 | 187 | 0.63 | 255 | 0.31 | 88 |
| S5 | 120 | 500 | a40-16 (shared) | 962 | 349 | 1.17 | 257 | 0.30 | 67 |
| S6 | 120 | 300 | a40-16 (shared) | 669 | 291 | 0.97 | 255 | 0.30 | 95 |
| S8 | 120 | 200 (early windows) | a40-01 (loaded) | 721 | 423 | 1.39 | 255 | 0.28 | 71 |
| S7 | 120 | 300 (early windows) | a40-01 (104/128 busy) | 1414 | 781 | 2.51 | 241 | 0.30 | 41 |
| G1 | 480 | 1000 | a40-03 (106/128 busy) | 9329 | 1876 | 6.25 | 255 | 0.23 | 6.2 |
| G5 | 480 | 500 (2 chains) | a40-10 (most loaded) | 10109 / 12813 | 2553 / 2096 | 7.0-8.5 | 254 | 0.23 | 4.9 |
| G6 | 480 | 300 | a40-16 (shared) | 5059 | 4178 | 13.9 | 511 | 0.35 | 11.4 |
| G8 | 480 | 300 (early windows) | general-02 (128/128) | 2543 | 1363 | 4.54 | 370 | 0.18 | 13.8 |

What this says:

- **Warmup length does not change the quality of a draw.** ESS per draw is
  ~0.30 for warmup 200 to 1000; treedepth, step size and divergence rate
  (0-0.5%) are the same. Warmup 300 is enough for this model at these sizes.
- **Warmup cost is dominated by a fixed phase, not by its length.** The first
  ~100-150 iterations run with the identity metric at max treedepth (1023
  leapfrog steps, ~4x the adapted cost); after the first metric window the
  cost drops to the sampling rate. In sampling-iteration units a cold warmup
  costs roughly `130 x (1023/leapfrog - 1) + warmup`, i.e. ~350 + warmup at
  120 participants. Cutting warmup 1000 -> 300 roughly halves total chain time
  at 480 participants (ESS per second doubles) at no quality cost.
- **Node placement is a 2-3x factor on wall time.** Per-gradient cost was
  2.4 ms on an idle zen5 node and 10 ms on a 104/128-loaded zen3 node for the
  same fit (120 participants). Compare runs by CmdStan's warmup/sampling split
  and leapfrog counts, never by `sacct` elapsed alone. At full data the gap
  is ~2-4x, and every slow production shard so far was on a non-zen5 node:
  see `node_history.md` for the per-shard log, and add to it.
- **480 participants, adapted: 4.5-14 s per iteration (8 threads)**, 24-27 ms
  per gradient. Leapfrog per iteration varies 255-511 between chains
  (adaptation noise), which puts a 2x band on any single-chain estimate.
- **Within-chain threading scales.** G7 (4 chains x 4 threads) ran at half
  the per-chain speed of the 8-thread runs, so more chains per task buys no
  throughput; 1 chain x 16 threads would halve wall time per chain (but see
  4.5 -- a lone chain that dies at init loses the task).
- **Mixing is limited by a few participants**, not by the population level.
  Max Rhat 1.3-1.9 and min ESS ratio ~0.005 come from one participant's
  `ndt`/`poutlier` random effects trading off (S22 in the 120 subset); the
  population parameters sit at Rhat <= 1.05-1.18 with ESS ~90 per 300 draws.
  Plan for >= 1500 total draws per model to get ESS >= 400 on population terms.

**Full data (2,215 participants, 324k rows) breaks the pattern.** The
single-task pilot with warmup 300 (job 11373507, `tests/F1_cold300_all`,
`general`, 8 h) was read from its CmdStan CSV on the node before it could hit
the wall (copy in `tests/F1_cold300_all/csv/`):

| | value |
| --- | --- |
| warmup 300 iterations | 3 h 22 m (~58-60 s per iteration, 8 threads) |
| adapted step size | **0.0015** (0.010-0.016 at 480) |
| sampling draws | **treedepth 10 / 1023 leapfrog on every draw**, accept 0.94, ~80 s per draw |
| `lp__` over the first 51 draws | rising monotonically 28,499 -> 32,472 |

The rising `lp__` means the chain had **not reached the typical set after 300
warmup iterations**; adaptation ran on transient draws and produced a metric
and step size fit for nowhere. Per gradient it is ~78 ms (1.8x the 480 rows
gave ~1.4x the cost; roughly linear), so the problem is not the gradient but
the length of the cold-start transient, which grows with the number of
participants: ~130 iterations at 120-480, > 300 at 2,215. At ~80 s per
iteration that transient alone is > 7 h. **No warmup short enough to fit an
8 h partition can adapt this model on the full data from a cold start.**

Consequences: full data goes on `long`; warmup must be long enough to get
through the transient *and then* adapt (1000 is the tested value; nothing
shorter has been shown to work at this size); and the 4.4 extrapolation from
480 participants (8.6-11 h per model) is optimistic because the sampler at
full data spends the transient at 1023 leapfrog steps rather than ~255. A
realistic per-chain estimate for warmup 1000 + 300 draws is 7-11 h of
transient plus 4-8 h adapted, i.e. **~12-20 h per model**, with the first
production run as the measurement (watch its `REPORT` line and CmdStan's
warmup/sampling split).

### 4.5 Initialisation is stochastically fragile at scale

At 480 participants with **1 chain** the job died immediately:

```
Chain 1 Rejecting initial value:
Chain 1   Gradient evaluated at the initial value is not finite.
Error: Fitting failed. Unable to retrieve the metadata.
```

The same size with **4 chains** had zero rejections. So it is stochastic, not a
hard break. (Both runs used the short warmup, but initialisation happens before
any adaptation, so this finding is unaffected.) It is fatal rather than a hiccup because brms passes **explicit**
inits from `cogmod_inits()`, and cmdstanr then uses them verbatim — it does not
retry with fresh random draws as it would with default inits.

Measured rate across the 2026-09-17/18 cold-start tests: **7 of 26 chains
(27%) died at initialisation**, at 120, 480 and 2,215 participants alike. A
chain that dies costs nothing but its share of the task; the task continues
with the survivors.

**Fixed in cogmod 0.3.3 (2026-09-18).** The cause was run down to a single
trial per rejection, and the fix is in cogmod's `NEWS.md` (0.3.3): the `A == 0`
branch of `cogmod_lognormal_acc_ltails()` called Stan's `lognormal_lcdf` /
`lognormal_lccdf`, which are `erfc` alone and underflow ~38 standardized log
units out, giving `-inf` with a `NaN` partial; the outlier mixture kept the
*value* finite, so only the gradient broke. The jittered init only had to put
one trial of ~300k in that region, which is why the rate grew with N. cogmod
0.3.3 routes both through a new `cogmod_log_Phi()` (`erfc` in the body, an
asymptotic tail expansion below `x = -25`) and tiers the init jitter, giving the
`z_*` / `zs_*` / `sd_*` / `sds_*` blocks a fifth of the population jitter and
starting `sds_*` at 0.05 rather than 0.25. The same `NaN` gradient was also
what divergences looked like mid-warmup, so the fix should show up as cleaner
sampling, not only as surviving chains.

**Unverified at production scale** — the first full-data run is the test. Watch
the `.err` files for "Rejecting initial value" and the `REPORT` line's
divergence count. So far 8 of 8 chains at 30 participants (2026-09-18 smoke,
`gam_lnr` + `gam_ddm4`) and 6 of 6 across the three new families (4.7) started
cleanly, against a measured 7% rejection rate at that size under 0.3.2.

Practical consequence while it is unverified: **keep 2 chains per task.** One
chain x 16 threads halves the wall per chain and is the obvious next move once
the fix is confirmed at scale, but a single rejection then loses the whole
task.

### 4.6 Sampler health at production settings

At production warmup the sampler is healthy and **gets better, not worse, with
more data**:

| run | warmup | divergences | treedepth |
| --- | --- | --- | --- |
| 30 ppts (smoke, 3 models) | 1000 | 1% (6/600) | none |
| 120 ppts | 1000 | 2% (3/200) | none |
| 480 ppts | 1000 | **0** | none |

The alarming escalation seen earlier (0% -> 2% -> 25% divergences) was entirely
a short-warmup artifact. There is currently **no evidence of a model-geometry
problem**. Re-check at full data, but expect it to be fine.

### 4.7 The new families, smoke-tested (2026-09-18)

First fits of `cogmod_rdm`, `cogmod_lba2` and the full seven-parameter
`cogmod_ddm`, all at 30 participants / 3,806 rows, warmup 300 + 100 draws,
2 chains x 4 threads on `short`. Same settings for all three, so the columns
are comparable; `gam_lnr` and `gam_ddm4` from the same matrix are included for
scale.

| model | wall | n_leapfrog | stepsize | divergent | max Rhat | params |
| --- | --- | --- | --- | --- | --- | --- |
| `gam_rdm` | 10.9 min | 129 | 0.041 | **0** | 1.119 | 276 |
| `gam_lba` | 9.5 min | 233 | 0.027 | **6%** | 1.199 | 396 |
| `gam_lnr` | 6.0 min | 267 | 0.015 | 1% | 1.321 | 336 |
| `gam_ddm4` | 7.1 min | 128 | 0.033 | 0% | 1.440 | 278 |
| `gam_ddm7` | **did not reach iteration 100 in 50 min** | — | — | — | — | — |

All three new families compile, and `cogmod_priors()` / `cogmod_inits()` handle
the hand-fixed dpars — including `gam_lba`'s `sigmazero = 1`, the only non-zero
constant in the registry. No chain was rejected at initialisation.

**`gam_rdm` is the best-behaved model in the registry**: no divergences, the
largest step size, the lowest Rhat. **`gam_lba`'s 6% divergences** are an order
of magnitude above the others here; warmup 300 is short enough that 4.6 would
predict this to clear at warmup 1000, but it is the number to check first in
its production `REPORT`.

#### `gam_ddm7` is not viable as specified

> Costs of cogmod 0.3.5. 0.3.7 no longer uses Stan's quadrature, and a model
> with one of the two ranges free fits at full data (6.20).

It did not reach iteration 100 in **50 minutes at 30 participants**, where the
other four finished all 400 in 6-11. CmdStan only refreshes every 100
iterations so the exact count is unknown, but netting off compile time that is
**upwards of 25x the per-iteration cost of its siblings, on 1/74th of the
production data**. Scaled against the 12-20 h per chain that 4.4.1 projects for
full data, `gam_ddm7` lands near a fortnight per chain — past `long`'s 8-day
ceiling, let alone the 2-day `--time`.

> **Corrected 2026-09-18, later the same day.** This section originally read
> "a geometry problem, not a compute problem", and guessed that the three
> between-trial variabilities were hard to identify because each carries 25
> tensor coefficients. **That diagnosis was wrong, and it is the expensive kind
> of wrong**: it makes prior tightening and reparameterising the smooths sound
> like they might work, and neither does. The cost is a *branch in the
> likelihood* and the smooths have nothing to do with it. See 4.7.1. The
> paragraph below is kept because the decision it reached still stands.

This is a geometry problem, not a compute problem, so more hours will not fix
it. The suspects are the three between-trial variabilities: `sigmadrift`,
`sigmabias` and `sigmandt` are identified through the *shape* of the RT
distribution rather than its location, weakly so even with flat predictors, and
here each carries 25 tensor coefficients plus a participant intercept. The
confirming diagnostic is `n_leapfrog` pinned at 1023 (treedepth 10), which
would say the sampler is taking maximum-length trajectories and still not
moving.

**Decision 2026-09-18: `gam_ddm7` is out of the production set**, pending a
separate investigation into how to parameterise it. `gam_ddm4` and `gam_ddm5`
are unaffected, and so are the other new families. Leave the entry in
`models.R` — it is the thing that investigation will start from.

#### 4.7.1 Why it is slow: a branch into numerical quadrature, not geometry

Measured 2026-09-18 with a standalone Stan program calling `wiener_lpdf` in
each of its forms, cost normalised by `n_leapfrog__` so the variants are
comparable. cogmod's `NEWS.md` (0.3.3) records the mechanism. The full report,
with the proposed fix and its design constraints, was
`cogmod_ddm_cost_issue.md`; it was removed on 2026-10-02 and is still in git:
`git show 402f9ae:analysis/server/cogmod_ddm_cost_issue.md`. The harness that
produced the table below was never committed and is not recoverable; the
report's §5 specifies one that would re-derive it, unrun.

`cogmod_ddm_decision_lpdf()` routes on an **exact-zero test**:

```stan
if (sw == 0 && sigmandt == 0) { ... analytic fast paths ... }
...
return wiener_lpdf(y | boundary, tau0, w, v, sigmadrift, sw, sigmandt);
```

The 7-parameter form falls back to adaptive numerical quadrature — cogmod's own
comment above that line says so. `sigmadrift` is handled analytically, which is
why `gam_ddm5` is cheap; the other two are not.

| density variant | µs/obs/gradient | x the DDM-5 path |
| --- | --- | --- |
| classic 4-parameter (`gam_ddm4`) | 1.97 | 0.36 |
| 5-parameter, `sigmadrift` free (`gam_ddm5`) | 5.56 | 1.0 |
| one of `sigmabias`/`sigmandt` free (1-D quadrature) | 100.0 | **18.0** |
| both free (2-D quadrature, `gam_ddm7`) | 307.1 | **55.3** |
| both free but driven to `1e-5` | 144.7 | 26.0 |

The benchmark reproduces the 4.7 table it is explaining: it predicts
`gam_ddm4` at 5.2 min against the 7.1 measured, and `gam_ddm7` reaching ~9
iterations in 46 min against the observed "did not reach 100". At full data
with 8 threads the classic path predicts 80 ms per gradient against the 78 ms
4.4.1 measured for `gam_lnr`.

**What this rules out, and what it leaves open:**

- **Tight priors near zero do not work.** 55x → 26x and no further: `1e-3` and
  `1e-5` measure the same, because the fast path tests for *exact* zero and an
  estimated parameter never satisfies it. Note also that "zero" is on the link
  scale — `sigmabias` is logit (η = 0 is *half* the maximum start-point range)
  and `sigmandt` is log (η = 0 is **one second** of non-decision-time range).
  A prior centred at 0 there is pathological, not conservative. cogmod's own
  `normal(-2, 1)` and `normal(-3, 1)` are already the sensible locations.
- **The smooths are innocent.** The cost is per-observation and independent of
  how many coefficients feed the linear predictor, so making the three
  variabilities intercept-only changes nothing. Do not spend a run finding
  this out.
- **A warm start does not close the gap either.** It buys back warmup, not
  per-gradient cost; 500 retained draws alone are ~18 days at full data.
- **Freeing exactly one variability costs 18x, not 55x** — the same either way
  (18.0 against 18.0 to three figures), so which one is a modelling choice,
  not a performance one. If one is ever freed it should be **`sigmabias`**:
  freeing `sigmandt` silently redefines `ndt` as the *lower bound* of a
  between-trial distribution rather than its midpoint (cogmod documents this),
  and `ndt` carries its own 2-D smooth in every model in the registry, so the
  `ndt` surface would stop being comparable across the model set.
- **Subsampling works, and is the only thing here that does.** The cost is per
  row, so per chain at warmup 1000 + 500 draws, 16 threads, 1 chain per task:

  | | full data | fits ~5 days on `long` |
  | --- | --- | --- |
  | `gam_ddm7` as specified | ~54 days | ~240 participants |
  | `gam_ddm7`, the two pinned tight | ~26 days | ~500 participants |
  | a six-parameter DDM | ~18 days | ~700 participants |

  At 200 participants `gam_ddm7` is 2.7 days per chain if leapfrog settles at
  255 and 4.7 at 511, against 8.7 — over the wall — if treedepth stays pinned
  at 10. That last case is itself the finding, so the run is informative
  whether or not it completes. Give it **1 chain x 16 threads** (4.4.1:
  threading scales, more chains per task does not) and **its own
  `IGC_MODELS_DIR`**.
- **The real fix is in cogmod**, not here: replace the delegation to Stan's
  adaptive quadrature with cogmod's own fixed-node Gauss-Legendre rule, the
  pattern already used for the inverse-Gaussian's drift integral
  (`.pwald_sv()` / `.WALD_STAN_PRELUDE` in `R/core_shifted.R`). A 3x3 rule
  projects to ~6x faster, which is what would make a six-parameter DDM routine
  and a seven-parameter one reachable in combination with a warm start.
  The design constraints are §4.1 of the removed report (the `git show`
  above).

### 4.8 Criterion cost — `loo` over every draw is affordable (2026-09-20)

Measured on the 3-shard `gam_lnr` combined fit (6 chains x 500 = **3,000
draws** over **323,981** responses) on `general`, 16 CPUs, 256 GB requested.
Elapsed seconds for `brms::waic()` / `brms::loo()`, the calls `add_criterion()`
makes:

| draws | `waic` | `loo` |
| --- | --- | --- |
| 500 | 169 s | 300 s |
| 1500 | 229 s | 435 s |
| 3000 (all) | 487 s | **569 s** |
| 500, `cores = 16` | — | 328 s |
| 3000, `cores = 16` | — | 535 s |

Reading and merging the three shards is 8 s of that. The log-likelihood matrix
is 3.6 GB at 1500 draws and 7.2 GB at 3000.

**Memory: 320G since 2026-10-09**, because fits now carry 8,000 draws (6). The
peaks below scale linearly with draws, which gives ~210 GiB for the
5-6-parameter models and ~245 GiB for `gam_lnr6` / `gam_lba`. This is a
projection: measure the first 8,000-draw combine. A 4,000-draw combine still
fits in `--mem=192G`. **The first 8,000-draw combine failed before memory
mattered** (2026-10-18, 6.5): `log_lik()` over all draws asks `Matrix` for one
dense draws x rows block, and 8,000 x 321,113 exceeds its 2^31-cell limit.

**Since 2026-10-19 `combine_model.R` computes `loo` in blocks of draws**
when one block would not fit: equal blocks under the limit (two of 4,000 at
8,000 draws), stacked in draw order into one base R matrix, then what
`add_criterion(m, "loo")` does in brms 2.21.0: `r_eff` from the chains,
loo, and the response hash and model name stored with it. It uses two brms
internals for that (`r_eff_log_lik()`, `hash_response()`). Chosen over
`pointwise = TRUE`, which gives the same answer but rebuilds every
parameter's linear predictor one row at a time, twice over for `r_eff`. brms
calls that "usually considerably slower", it was never timed at 321k rows,
and the combine has `general`'s 8 h. The memory pointwise saves is not
needed.

**The 2^31 limit is in loo too.** The first version passed the stacked
matrix to `loo::loo()`. Both DDM-4 combines (11608068-9) got through
`log_lik()` and `r_eff` and then segfaulted after ~40 min ("memory not
mapped") in `loo.matrix()`, which builds a draws x rows matrix of PSIS log
weights through `vapply()`. R 4.3.2 cannot do that above 2^31 cells. Peak
memory was 139-142 GB of the 320G. PSIS-LOO handles each row on its own,
so the matrix now goes through loo's function interface,
`loo::loo(function(data_i, draws) draws[, data_i$i], data, draws)`. That runs
the same per-row `importance_sampling.matrix()` and `pointwise_loo_calcs()`
and never builds the weights matrix.

Tested against `add_criterion()` on two smoke fits
(`tests/loo_blocks_20261019/`), with `IGC_LOO_BLOCK` forcing blocks that cut
across chains: DDM-4 200 draws in 2 blocks, LNR 4 chains x 200 in 6 blocks of
134. Both versions (`loo.matrix()`: 11608046-7; function interface:
11608469-70; `add_criterion()`: 11608051-2) matched it: estimates, pointwise
values, Pareto k, response hash and model name bit-identical, n_eff equal to
2e-15, and `brms::loo_compare()` read both. `waic` and a subsampled
criterion are not split and stop with a message above the limit. A synthetic
8,000 x 270,000 matrix (2.16e9 cells, job 11608468) went through the function
interface in 2.6 min on 4 cores.

**Measured at 8,000 draws** (2026-10-19, `general`, 4 CPUs, 320G): the two
DDM-4 combines took 30.8 min (Ebbinghaus, 316,487 rows, 11608478) and
41.7 min (VerticalHorizontal, 321,113 rows, 11608477) for `log_lik()` and loo,
with a peak of 149 and 138 GB. That is about half the projection above, so a
7-parameter model should also fit in 320G.

**Memory: 192G since 2026-09-29, not 128G.** The 128G was set from the 45 GB of
a `waic`-at-1,500-draws combine. With `loo` over every draw of four shards, the
peak is several times that. It scales with draws x rows: `log_lik()` evaluates
each distributional parameter over all draws x rows, and `loo()` makes several
copies of the log-likelihood matrix, each 9.7 GiB at 4,000 draws x 323,981 rows.
`MaxRSS` (cgroup, sampled every 30 s unless noted):

| combine | shards (draws) | peak |
| --- | --- | --- |
| `gam_ddm4`, `gam_lnr6`, `gam_ddm5` | 2 (2,000) | 53-65 GiB |
| `gam_lnr`, `gam_ddm4`, `gam_ddm5`, `gam_lnr_vh`, `gam_ddm4_vh` | 4 (4,000) | 100-106 GiB |
| `gam_lnr6` (11417254, 128G) | 4 (4,000) | OOM-killed at 17 min, in `log_lik()` |
| `gam_lnr6` (11417275, 192G, 5 s sampling) | 4 (4,000) | **122 GiB**, 18.5 min |

`gam_lnr6` has seven draws x rows parameters (one more than `gam_lnr`), and at
122 GiB resident it sits at 95% of 128 GiB before page cache and the spikes
between samples. Expect the same from `gam_lnr6_*` on the other illusions and
from `gam_lba*`, which also have seven. The 30 s rows understate their true
peaks too, so 128G was never a comfortable margin at four shards. The general
nodes had 300-990 GB free, and the 192G job dispatched within two minutes.
Ignore the 185 GB peak of the probe job: it ran all five cells in one R
session and kept every result.

Three measurements set the defaults:

- **Nothing is near the wall.** The dearest cell is under 10 minutes against
  `general`'s 8 h (4.2). `combine.slurm`'s 128 GB and its original 6 h were
  reasoned from an assumption that the custom family's R-level `log_lik` would
  dominate a serial loop over 324k responses. It does not.
- **Cost is strongly sublinear in draws.** `loo` over all 3,000 draws costs
  **1.9x** what it costs over 500 — for **6x** the draws. Most of the price is
  fixed overhead, not per-draw work, so subsampling buys very little wall clock
  while throwing away precision.
- **`cores` does not help, and can hurt.** It does reach `log_lik()` —
  `add_criterion()` passes `...` to `waic.brmsfit`/`loo.brmsfit` and on to
  `log_lik.brmsfit`, which takes it — but at 3,000 draws `cores = 16` moved
  569 s to 535 s (6% for 16x the CPUs), and at 500 draws it moved 300 s to
  **328 s**, i.e. 9% *slower*: the fork and the copies cost more than the work
  they split. Do not reach for it again, and do not size `combine.slurm` on
  the expectation that it will pay — 4 CPUs is deliberate.

Hence `combine_model.R` defaults to `loo` over every draw. `loo` is also the
criterion the comparison wants on its own merits: PSIS-LOO carries per-observation
Pareto-k diagnostics that say when the estimate is untrustworthy, and WAIC has
none. `waic` is 1.2-1.5x cheaper at equal draws and stays available through
`IGC_CRITERION=waic`, as does a draw count through `IGC_CRITERION_NDRAWS` — for
a model that actually overruns, not pre-emptively.

#### Pass no `ndraws` rather than `ndraws = ndraws(m)`

They are not the same call. Omitting the argument leaves the draws in their
chains, which is what `loo`'s `r_eff` needs in order to discount
autocorrelation; passing a count routes through the subsampling path, which
flattens the chain structure and degrades `r_eff`. Since every draw is the
default, `combine_model.R` omits the argument on that path rather than passing
the total.

#### Shards are kept by default now, and that reopens 3.6

Deleting shards after a successful combine was a guard, not housekeeping:
`file_refit = "never"` means a shard left on disk is silently reused even when
the formula or the data changed (3.6), and deleting kept "the file exists"
equivalent to "this fit is finished and banked".

It is still worth keeping them. A combined fit is ~10 minutes to rebuild from
shards — a different criterion, a re-run after a cogmod change — while each
shard is ~43 h of compute (4.4), against disk that is free. The 2026-09-20
combine would otherwise have destroyed three shards that were about to be
re-combined under `loo`.

So the guard is now manual, and it is the one thing to remember about this
change: **a changed parametrisation or formula needs its own `IGC_MODELS_DIR`,
or `IGC_FILE_REFIT=always`.** `IGC_DELETE_SHARDS=1` restores the old behaviour.

### 4.9 `gam_lba` (MullerLyer) did not converge: two modes (2026-10-01)

Fitted and combined on the second account (4 shards x 2 chains, warmup 1000 +
500, brms 2.21.0, cold starts, the post-5.7 priors with `exponential(1)` on
`sds`). The combined file was uploaded to `models/combined/` on `dmm56`. **It
has no prediction file and is not in `2_modelcomparison.qmd`.** Do not run
`./hpc predict gam_lba` on it as it stands.

The eight chains sit in two modes and none of them crosses between them. lp__
is flat from the first 100 draws to the last in every chain:

| | chains (shard.chain) | lp__ | lprior | `driftone` | `sigmaone` | `sigmabias` | `boundary` | sd(`driftone` \| ppt) | sd(`boundary` \| ppt) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| A | 1.1, 1.2, 2.2, 3.2, 4.2 | ~36,965 | ~ -91 | -4.9 | 2.0 | -0.04 | 0.38 | 1.23 | 0.55 |
| B | 2.1, 3.1, 4.1 | 38,226-38,308 | ~ -143 | -7.0 | 2.6 | -0.45 to -0.78 | 0.57-0.64 | 1.77-1.86 | 0.34 |

The parameter columns are intercepts on the link scale. `driftone` is identity
and the other three are softplus. The `mu`, `ndt` and `poutlier` intercepts
barely differ between the modes.

The investigation is written up in **`cogmod_lba_modes_issue.md`**, and the
scripts are in `lba_modes/`. In short:

- **The modes are real.** Along the straight line between them the
  log-likelihood dips by 4,500-5,700. A is a tight local optimum: its 5 chains
  agree (Rhat 1.03). B fits better by **1,364 log-likelihood units** (lp__ split
  by hand, then checked observation by observation), but its 3 chains disagree
  (Rhat 1.86, on `ndt` / `sigmabias` / `boundary`).
- **B's gain is in correct-response RTs** (+1,433, against -69 on errors),
  mostly in conflicting D2-D4. It is spread across participants, not
  concentrated in a few.
- **cogmod's Stan density is accurate** (to 1e-11 against direct integration,
  with smooth gradients), so the code is not the cause. The geometry is.
  Facilitating trials have 1-3% errors, so the error accumulator sits at
  v/s of -4 to -5.4. There the truncated drift becomes Exponential-like and is
  identified only through |v|/s². The modes place it at drift -7 to -12 and
  -15 to -17 with the same realised drift, and they split threshold against
  start-point range differently across the design.
- **Both modes predict the same behaviour**, and both miss fast errors in the
  easy cells the same way. A longer run would not reveal the "true"
  parameters.
- **The diagnostics show the split:** max Rhat 13.8 on a `sigmabias` smooth
  coefficient, and population SDs at 7-10, against the 1.3-1.9 that
  participant terms give the other models (6.1). 6,342 of 15,690 parameters
  have Rhat > 1.1. There were no divergences, and 492 observations have Pareto
  k > 0.7, which is ordinary here. Divergences and k do not show this problem.
- **Every iteration of every chain hits treedepth 10** (1,023 leapfrogs). Step
  sizes are 0.0017-0.0052. Chains took 48-72 h each (31-50 h of warmup), so a
  shard runs 2.3-3 days.
- **The priors are overwhelmed, not causal.** The `driftone` intercept sits
  3-4 SDs below `normal(1, 2)`, and the smooth SDs are 15-36 against
  `exponential(1)`. The prior difference between the modes (52) is small next
  to the likelihood difference (1,364).
- **The init is worth fixing in cogmod:** LBA2 starts `driftone = mu = 3`, the
  cold-start pattern cogmod already corrected for the RDM. But all 8 chains
  started at the same point and still split, so it is unlikely to be the
  whole story.

More shards of the same model would only add more chains to A or B. A warm
start near mode B would also do, but 5.5 rules it out.

**Plan (user's decision, 2026-10-01):**
1. **First, adjust cogmod's defaults**, listed in
   **`cogmod_lba_priors_inits.md`**: the LBA2 `driftone` start, the `sds` start
   and prior on the drift smooths, and the `mu`/`driftone` prior asymmetry.
   Then the user re-runs `gam_lba` unchanged to see whether the split
   replicates. Give the re-run its own `IGC_MODELS_DIR` (or
   `IGC_FILE_REFIT=always`), and `./hpc install cogmod` first.
   *Status 2026-10-02:* this is done in cogmod 0.3.4 on `dev` (2), apart from
   the warning that B3 of the note proposes; the note's header lists what
   was changed. The next step is the re-run itself, on 0.3.4 like every new
   fit (2).
   *Status 2026-10-09:* **re-run done, and the split replicated.** The
   `gam_lba_MullerLyer.rds` on the laptop is a 0.3.4 fit (`732be30`, sampled
   2026-10-07). It is a new run, not the old one re-saved: the draws differ
   from `gam_lba_MullerLyer_20261001.rds`. It shows the same 5/3 clusters at
   the same lp__ levels (about 37,000 against 38,300), and the
   VerticalHorizontal fit splits too (4.10). That triggers step 2.
2. **Only if it replicates**, change the model:
   **`sigmaone ~ 1 + (1 | Participant)`** (no smooth on `sigmaone`). With the
   error accumulator's drift SD shared across conditions, |v|/s² pins
   `driftone` in every condition. It would be a new `models.R` entry, not an
   edit to `gam_lba`. Further options, in reserve: `sigmabias` treated the same
   way, `sigmaone = 1`, or dropping the LBA in favour of `gam_lnr6`
   (`cogmod_lba_modes_issue.md` §6). Note that `gam_lnr6` has the same
   problem (4.10).

### 4.10 Convergence across the registry: three kinds of failure (2026-10-09)

Every combined fit on the laptop was examined chain by chain, from the draws
only (safe with the laptop's brms, 3.9). That covers MullerLyer and
VerticalHorizontal for all families. Ebbinghaus and `gam_rdm5_verticalhorizontal`
were seen only through the summaries stored in their prediction files. The
checks were: per-chain lp__ by quarter of sampling; Rhat on the first half of
the draws against the second; and the distance between chains, as the RMS over
the population terms of the gap between chain means, in within-chain SDs.
Sampling noise alone gives 0.1-0.3.

**No fit is still moving.** In every fit, each chain's lp__ is flat from the
first quarter of its draws to the last, and Rhat on the first half equals Rhat
on the second. So no group is "almost converged": a longer warmup or more
draws would not change the picture in any of them. What separates the fits is
whether the chains agree.

#### A. Converged at the population level: DDM-4, DDM-5, LNR, RDM

All 8 chains agree (distance 0.1-0.3). The population Rhat is at most 1.04
(1.10 for DDM-4 VerticalHorizontal) and the lp__ Rhat at most 1.02. The
Ebbinghaus DDM-4, DDM-5 and RDM summaries look the same. What remains:

- **Low ESS on a few population terms**, mostly `b_ndt_Intercept` (bulk ESS
  53-310 over 4,000 draws). More draws would fix this; a longer warmup would
  not.
- **3-25 participants per fit (66 in all) that do not mix**, with Rhat 1.1-1.8 on
  their own terms. Each such participant's chains sit in one of two tight
  solutions and never switch. Examples: DDM-4 VerticalHorizontal, Validation
  S42, `ndt` -0.035 in 4 chains and +0.089 in the other 4 (within-chain SD
  0.01). DDM-5 MullerLyer, EEG sub-4, `poutlier` 5.0 against -0.5, i.e.
  whether that participant's trials are treated as contaminants. The parameter
  is always `ndt`, usually traded against `boundary` and/or `poutlier`. Ten
  participants recur across models. RDM has none.
  `mixing_participants.R` writes the list (`poorly_mixing_participants.csv`),
  and `2_modelcomparison.qmd` → Convergence → "Participants That Do Not Mix"
  shows them.

  **Their profile.** Compared participant by participant with the others, they
  are faster (median RT at the 22nd percentile of the others), more consistent
  (RT IQR at the 15th), more error-prone (error rate at the 85th), and their
  errors are no slower than their correct responses (22nd).

  **There is no rule for excluding them a priori.** Every threshold on those
  features removes far more participants who mix well than ones who don't.
  For example, "IQR < 0.12 s and errors > 30%" catches 8 of the 71 flagged
  participant-illusion pairs and 74 others. "Any RT < 0.15 s" catches 8 and
  201. It is the tail of a continuum, not a separate group.

  **Decision (user, 2026-10-09):** no participant is flagged or excluded
  beforehand. The models are refitted with longer runs. Any participants who
  still do not mix are reported as a result in their own right: a response
  profile these models cannot accommodate. The evidence above predicts that
  the longer run will not merge the per-participant solutions. It does give
  each chain more chances to switch, and the refits on 0.3.4 are due anyway
  (6.4). Rerun `mixing_participants.R` on the refits to get the final list.

#### B. Separate stationary modes: every model that frees `sigmabias`

LNR-6, RDM-5 and LBA, on both illusions. Their worst-mixing parameters are
`sigmabias` terms (intercept, smooth, `sds`, participant SD and participant
terms), along with whatever trades off against `sigmabias`: `mu`'s smooth in
the LNR and `driftone` in the LBA. No model with `sigmabias = 0` has this
problem. The chains form clusters. Within a cluster they agree (distance 0.1);
between clusters they are 3-6 SDs apart on average over all the population
terms. No chain crosses between clusters:

| fit | clusters (combined chain index) | lp__ of the other clusters, against the largest |
| --- | --- | --- |
| `gam_lba` ML, 0.3.4 re-run | {1,4,6,7,8} / {2,3,5} | +1,350: the 4.9 split replicated |
| `gam_lba` VH, 0.3.4 | {3,5,6,7} / {2,4,8} / {1} | +1,560 / -70 |
| `gam_rdm5` ML | {1,2,3,4,5,8} / {6} / {7} | **+1,670** / -70 |
| `gam_rdm5` VH (summary only) | 5 chains / 3 chains | -2,300 |
| `gam_lnr6` VH | {1,6,7,8} / {2,3,4,5} | about -80; participant `sigmabias` changes sign between modes |
| `gam_rdm5` VH, 0.3.5 refit (2026-11-06, 6.5) | {2,3,4,5,6,8} / {1,7} | -500 |
| `gam_lnr6` VH, 0.3.5 refit (2026-11-06, 6.5) | all 8 in one cluster | none: converged (`lp__` -6,502 to -6,532) |
| `gam_lnr6` ML | {2,4,5,6,8} / {1} / {3} (+ chain 7 frozen, C) | -1,015 / about 0, 3 SDs away |
| `gam_lnr6` ML, 0.3.5 refit (2026-11-16, 6.5) | {2,3,4,8} / {1,5,6,7} | -47: a ridge, `mu` and `sigmabias` intercepts 7-13 within-chain SDs apart |
| `gam_lba` ML, 0.3.5 refit (2026-11-17, 6.5) | {1,2,4,5,7,8} / {3,6} | -1,370: the 0.3.4 modes (`driftone` -6.4 / -4.1), majority now in the better one |
| `gam_lba` Ebb, 0.3.5 refit (2026-11-17, 6.5) | {1,2,3,4,5,7} / {6,8} | -1,770: `sigmabias` and the `boundary` smooth differ, `driftone` does not |
| `gam_lba` VH, 0.3.5 refit (2026-11-17, 6.5) | {1,3,4} / {2,5} / {6,7} / {8} | about 0 (a `sigmabias` ridge) / -1,670 / -1,680 |
| `gam_rdm5` Ebb, 0.3.5 refit (2026-11-17, 6.5) | all 8 in one cluster | none: converged again (`lp__` -38,184 to -38,196) |

Points worth keeping:

- **The modes are local traps, not one wide posterior.** They differ by
  hundreds to thousands of log-density units, and the cluster with the most
  chains is often not the best one: in `gam_rdm5` ML a single chain out of 8
  found a mode 1,670 units higher. There may be modes no chain has found.
- `gam_lnr6` ML chain 3 is the clearest case of a ridge. It matches the main
  cluster's lp__ but sits 3 SDs away.
- Most of these models hit treedepth 10 on every iteration (1,023 leapfrogs);
  `gam_lnr6` VerticalHorizontal does not. Over 500 draws no chain moved. More
  warmup or more draws will not join the clusters.
- **Their prediction files mix modes.** `gam_lnr6` and `gam_rdm5` are plotted
  in `2_modelcomparison.qmd`, and their curves and `loo` average over every
  cluster. Treat them as unreliable until refitted.
- **Exception: `gam_rdm5_ebbinghaus` (cogmod 0.3.4, combined 2026-10-13)
  converged.** All 8 chains sit within 20 lp__ units of each other (SD ~115),
  with population Rhat 1.010, lp__ Rhat 1.007, minimum bulk ESS 761 and 0.02%
  divergent. Its `loo` is ~3,000 elpd above RDM's on the same illusion. So the
  split is not universal to a free `sigmabias`. Whether that comes from 0.3.4
  (the ML and VH `gam_rdm5` fits are 0.3.3) or from the illusion is open:
  `gam_lnr6_ebbinghaus` (0.3.4) does not answer it: it failed earlier, in
  adaptation, like `gam_lnr_ebbinghaus` (C below). **The 0.3.5 refit answers
  it (2026-11-17):** RDM-5 Ebbinghaus converged again (population Rhat 1.007),
  while RDM-5 MullerLyer and VerticalHorizontal split again. So for RDM-5 it
  is the illusion, not the cogmod version. The LBA splits on Ebbinghaus too,
  so for the LBA it is neither.
- **Another sampler would not join them (2026-11-16).** The question was
  whether nutpie would (`stanli::sample_nutpie()`, stanli issue 535: the same
  NUTS trajectories, with a different mass-matrix adaptation, optionally
  low-rank). On the refit's `gam_lnr6` ML (`lnr_modes/lnr6_ml_ridge.R`), with
  every population term standardised by its pooled within-chain SD, the two
  mode centres are 23 SDs apart. On the axis joining them, chains {1,5,6,7}
  sit at -4.7 (SD 1.2) and {2,3,4,8} at 18.7 (SD 3.2), and no draw of either
  falls between -0.4 and 9.7. The wider mode is elongated towards the other
  (its leading within-mode axis has |cos| 0.88 with the joining axis), and its
  chains move along that ridge freely, with no drift between the two halves
  of the draws, yet stop ~10 SDs short. So the gap is low density, not slow
  mixing. A better metric speeds up mixing within a region. It does not make
  a low-density region more likely. The split is the same in cmdstanr and
  stanli (6.7: the same two `lp__` levels in RDM-5 ML) and in cogmod 0.3.3 to
  0.3.5. It appears in every race model with a smoothed `sigmabias` and in no
  other. All of that points at identifiability, not at the sampler. A
  low-rank metric may still cut the cost of the treedepth-capped models
  (DDM-5 ML, RDM-5, 76% of LNR-6 ML's draws): a question of speed, not of
  convergence.
- **This is a result in itself**, to report in the paper. On this data, with
  trial-level smooths on every parameter, the start-point range cannot be
  identified by any racing family. Freeing it turns a well-behaved model
  (RDM: 0 participants above Rhat 1.05) into a multimodal one.

**Decision (user, 2026-10-13): first refit the full formula as it is**, with
every other model, under the new harness (cogmod 0.3.5, the 2026-10-12 data,
1500 warmup + 1000 draws, 4.11). Only if the split replicates there is a
simplified variant fitted, as a new `models.R` entry, and the failure of the
full formula is then reported in the paper as a finding in its own right
(the Discussion points below). The options for that case (each a new
`models.R` entry, never an edit to an existing model):

1. **A simpler formula: `sigmabias ~ 1 + (1 | Participant)`**, so no smooth on
   the start-point range. Its smooth and participant terms are where the
   clusters disagree most (`sds_sigmabias` at 2, 12 and 22 in the three
   `gam_rdm5` ML clusters). This is the same move already planned for the
   LBA's `sigmaone` (4.9). A further step is `sigmabias ~ 1`, a single range
   for everyone. **This is the preferred option** (2026-10-09), for two
   reasons the paper's Discussion is to make (TODO in
   `paper/manuscript.qmd`):
   - *Theory: a motivation, not a proof.* The start point precedes the
     stimulus, and trials are interleaved. But the DDM's `bias` is smoothed
     too and does vary with the predictors, so this argument alone cannot
     single out `sigmabias`. What separates them: with `dec(Error)`
     (accuracy coding), a pre-stimulus `bias` would average 0.5, so a
     stimulus effect on it is early stimulus-driven processing (e.g. an
     automatic pull of the illusion), and that is directional. (2026-12-29:
     DDM-5's start does not move as a pull would. It runs against the drift,
     and makes up for the drift variability, which would otherwise make the
     errors of congruent trials far too slow:
     `2_modelcomparison.qmd`, "Reading the Comparison".) `sigmabias` in
     the race models is a symmetric range shared by both accumulators, with
     no direction. Their directional early pull lives in `mu` vs `driftone`.
     Its DDM counterpart is start-point *variability*, fixed at 0 in DDM-4 and
     DDM-5. So an effect on `bias` does not predict one on `sigmabias`.
   - *Identifiability, the decisive argument.* The response depends on the
     distance from start point to boundary, and `boundary` already varies
     with the conditions. A condition effect on `sigmabias` is nearly
     interchangeable with one on `boundary`, which is the trade-off that
     separates the modes. The empirical contrast: DDM-4 and DDM-5 converge
     with `bias` smoothed, while every race model with `sigmabias` smoothed
     does not.

   Linear terms (`~ Illusion_StrengthZ + Illusion_DifferenceZ + (1 |
   Participant)`) would shrink that trade-off from about 24 coefficients to 2,
   but not remove it. A single slope on the *signed* strength would also force
   the two sides of the illusion to mirror each other. That variant is worth
   fitting only as an explicit test of selective influence (slopes near 0),
   not as a fix. `(1 | Participant)` is kept because people plausibly differ
   in start-point variability, but its terms also disagree between modes (sign
   flips in `gam_lnr6` VH), so `~ 1` is the fallback if it still splits.
2. **Tighter priors on `sigmabias`.** This is less promising. In the LBA the
   likelihood gap between modes is 25 times the prior gap (4.9), so only a
   prior close to fixing the parameter would choose between them. Note that
   0.3.4's `sds` prior is *looser* than 0.3.3's on these `t2()` smooths
   (5.7). The `gam_lnr6` and `gam_rdm5` fits in the table are 0.3.3, and the
   two `gam_lba` fits are 0.3.4, so cogmod's 0.3.4 defaults did not remove
   the split. The 0.3.4 Ebbinghaus runs of `gam_rdm5` and `gam_lnr6` (6.4)
   will show the same for those two. A tighter-prior variant would set the
   `sds` prior on `sigmabias` explicitly, rather than through cogmod's
   default.
3. **Test either option cheaply first.** The question is whether 8 chains
   still split on a subsample of 200-480 participants with the current
   formula. If they do, the variants can be compared at that size before any
   full-data run.

#### C. Frozen chains

A chain whose step size collapsed during adaptation. Its lp__ barely moves, far
below the others, and its smooth coefficients stay pinned near their start.
This is a sampler failure, not a mode, and a restart of that shard fixes it.

- `gam_lnr6` MullerLyer, combined chain 7 (shard 4, chain 1). Step size 3e-5
  against about 8e-3, lp__ -94,600 below the other chains, lp__ SD 42 against
  about 120.
- `gam_lnr_ebbinghaus` on 0.3.3: step sizes down to 1e-8, and lp__ 40,000-82,000 below
  the others in two chains. Its 0.3.4 refit failed the same way (next item).
- **The 0.3.4 refit of `gam_lnr_ebbinghaus` (11553388) failed in all 8
  chains, and so did `gam_lnr6_ebbinghaus` (11553384)**: adapted step sizes
  1e-4 to 6e-4 (one chain 9e-6), treedepth 10 on every draw, max Rhat 3.0,
  and each chain drifting monotonically through its 500 sampling draws in the
  scale parameters (`lnr_modes/lnr_ebb_chains.R`). That is neither a mode
  split nor a single frozen chain: a warmup that never reached the typical
  set, in both LNR models on this illusion, while `gam_rdm5_ebbinghaus`
  converged on the same data. The 1500-warmup refit (4.11) is the test of
  whether more warmup is enough; if not, reparametrise rather than lengthen
  again.
- **It is not (2026-11-02).** The 0.3.5 refit with 1500 warmup + 1000 draws
  (11626373, `cc831`) failed the same way in all 8 chains: adapted step sizes
  5e-5 to 8e-4, treedepth 10 on 99.4% of draws, max Rhat 3.0 in every shard,
  population Rhat 4.88 and lp__ Rhat 4.37 combined, min bulk ESS 8. One chain
  (combined chain 3, shard 2 chain 1) sits at `lp__` -71,500. The other seven
  are spread over -27,900 to -29,500, not in one mode (6.5). The
  VerticalHorizontal fit of the same family and run converged (6.5), so
  this is still specific to the Ebbinghaus data. Next is a reparametrisation,
  not a longer run. That choice is still open.

Restarting `gam_lnr6` MullerLyer's shard 4 alone is not worth the compute while
the model is in group B. `combine_model.R` now prints one line per chain (step
size, treedepth, divergences, lp__ level and spread). It warns on a frozen
chain, naming the shard, and on a chain whose lp__ is more than 5 within-chain
SDs from the median, which is likely a separate mode. Chains in the same mode
differ by about 0.3 SD. A mode at the same lp__ (`gam_lnr6` ML chain 3, or
`gam_lnr6` VH) shows only in the parameters, so the check cannot see it.
Tested on `gam_lnr6` ML: it finds chain 7 as frozen and chain 1 (8.5 SDs) as
off.

### 4.11 Run length for the refit: 1500 warmup + 1000 draws (2026-10-13)

Every model is refitted on cogmod 0.3.5 and the 2026-10-12 data (blocks
excluded on facilitating-trial errors). The run length was sized from what
the finished shards measured, not from the 4.4.1 projections. Each `.out`
carries CmdStan's own split (`REPORT time per chain`: the `$chains` rows,
below the `$total NA` line that a short grep stops at), so the cost of a
warmup iteration and of a sampling iteration is known separately for every
shard. On zen5 nodes, 2 chains x 8 threads, 1000 + 500, seconds per
iteration, median [slowest chain]:

| model | warmup s/it | sampling s/it | chain wall at 1000 + 500 |
| --- | --- | --- | --- |
| LNR ML / VH / Ebb | 57 / 42 / 90 [77 / 58 / 156] | 54 / 34 / 76 [66 / 42 / 137] | 24 / 17 / 35 h |
| DDM-4 ML / VH / Ebb | 70 / 55 / 53 [87 / 70 / 115] | 83 / 39 / 35 [104 / 55 / 39] | 31 / 21 / 20 h |
| DDM-5 ML / VH / Ebb | 84 / 56 / 61 [93 / 60 / 85] | 59 / 43 / 70 [61 / 59 / 74] | 31 / 22 / 27 h |
| RDM VH / Ebb | 67 / 59 [76 / 80] | 88 / 66 [108 / 96] | 30 / 27 h |
| RDM-5 VH / Ebb | 120 / 129 [156 / 178] | 158 / 174 [181 / 223] | 56 / 61 h |
| LNR-6 ML / VH / Ebb | 180 / 137 / 202 [234 / 156 / 221] | 148 / 100 / 164 [208 / 112 / 175] | 72 / 51 / 79 h |
| LBA (colleague's account, 4.9) | ~144 [180] | ~144 [158] | 60 h |

Three things follow:

- **A warmup iteration costs 0.75-1.5x a sampling one**, so wall time is
  close to proportional to warmup + draws. The 4.4.1 picture of a short,
  expensive transient followed by cheap iterations does not hold at full
  data: most models sit at treedepth 9-10 throughout.
- **The registry splits into a fast family (LNR, DDM-4, DDM-5, RDM: 35-100
  s/it) and a slow one (LNR-6, RDM-5, LBA: 100-235 s/it)**, which are also
  the converged and the mode-splitting models (4.10).
- **Non-zen5 nodes are 2-4x slower** (a40-11 ran DDM-5 at 250-420 s/it), so
  the projections below assume `--constraint=amd_zen5`.

Projected wall per shard in days, median chain and slowest chain seen
(+0.1 day for compile, data and save):

| model | 1000+1000 median | 1000+1000 slowest | **1500+1000 median** | **1500+1000 slowest** | 2000+1000 median | 2000+1000 slowest |
| --- | --- | --- | --- | --- | --- | --- |
| LNR, DDM-4, DDM-5, RDM | 1.0-2.0 | 1.3-3.5 | 1.2-2.5 | 1.6-4.4 | 1.5-3.1 | 1.9-5.3 |
| RDM-5 | 3.3-3.6 | 4.7 | 4.0-4.4 | 5.8 | 4.7-5.1 | 6.8 |
| LNR-6 | 2.8-4.3 | 5.2 | 3.6-5.5 | 6.6 | 4.4-6.7 | 7.9 |
| LBA | 3.4 | 4.0 | 4.3 | 5.1 | 5.1 | 6.1 |

**Decision (user, 2026-10-13): warmup 1500, 1000 draws, for every model.**

- 2000 warmup puts the slowest LNR-6 and RDM-5 chains at 6.8-7.9 days against
  `long`'s 8. A shard that hits the wall is lost outright: there is no
  checkpoint, and `file_refit = "never"` only reuses finished shards. The two
  `gam_lnr6_ebbinghaus` shards still running on 2026-10-13 had taken 95 h for
  1500 iterations. If 2000 is ever wanted, run it on `sussexneuro` (60 days).
- 1500 draws instead of 1000 would need about 480G for the combine (4.8),
  which only the highmem nodes have.
- The whole refit is about 4,000 CPU-days at 1500 + 1000 (3,200 at 1000 +
  1000, 4,750 at 2000 + 1000), the nine slow fits being 63% of it: 28 days of
  wall on `long`'s 140 CPUs alone, roughly 2-3 weeks with `sussexneuro`
  alongside.

What the extra warmup can and cannot do. The converged models were stationary
from their first draw (4.10 A), so for them the gain is the draws. The
mode-split models will not be joined by any run length (4.10 B); the decision
there is to give the full `sigmabias` formula one more go under the new
harness before any simplified variant. The one failure a longer warmup
directly targets is the Ebbinghaus LNR pair (4.10 C): chains that still drift
through the whole sampling phase, i.e. a warmup 1000 that never reached the
typical set. If 1500 does not fix that, the answer is a reparametrisation,
not more hours.

**Candidate if run length comes down: 1500 + 500 (user, 2026-10-26). Not
adopted. The user said to wait.** The trigger was four `asf25` LNR-6 shards
lost at `long`'s 8-day wall, and two DDM-4 shards projected past it (6.5,
6.8). Much of that is CPU sharing (3.10), which no run length fixes. For
anything that does come down, 1500 + 500 is the preferred cut:

- It keeps the 1500 warmup, which is what targets 4.10 C.
- At 0.75-1.5x per warmup iteration, the shard wall is ~0.8x.
- 8 chains x 500 is 4,000 draws, as in the old generation. The combine
  stays under the ~6,600-draw loo ceiling (4.8), and needs less memory than
  8,000 draws.

Considered and set aside the same day: 1200 + 300 over 8 shards. It is
0.6x the wall per shard, but 1.2x the zen5 time and 300 draws a chain. At
LNR MullerLyer's 553 bulk ESS from 8,000 draws, that is ~20 effective draws
per chain on the worst population parameter, too few for the stuck-chain and
mode checks. 1200 warmup would also drop the 4.10 C test. More accounts add
quota, not zen5 CPUs: the project held ~270 of the 384 on 2026-10-26.
`fit_model.R` takes `IGC_SAMPLES=500` per submission, so nothing needs
changing until it is adopted. Adopt it per model, never per shard: rstan's
`sflist2stanfit()`, under `combine_models()`, needs the same iterations in
every chain. A lost shard of a 1500 + 1000 model is rerun at 1500 + 1000.

The per-chain seconds come straight from the `fit_*.out` files in scratch;
one grep over their `$chains` rows reproduces the tables.

---

## 5. Design decisions

### 5.1 One job per model, and `models.R` as the single definition

Until 2026-09-18 one array task fitted all three models in sequence and
`IGC_MODELS` filtered them. Now `models.R` is a registry — one entry per model,
holding its illusion and a function returning its `bf()` — and everything else
reads it: `fit_model.R` fits the one named by `IGC_MODEL`, `combine_model.R`
merges the same one, and `./hpc` greps the names out of the file so a typo
fails at submission rather than eight hours in. Adding a model is one entry and
nothing else.

Why one job per model, beyond tidiness: each model gets its own wall clock, a
straggler cannot take the others down with it, the two models run concurrently
under the CPU cap instead of serially inside one task, and per-model job names
and log names (`igc_fit_gam_lnr`, `fit_gam_lnr_<jobid>_<task>.out`) make
`squeue` and the logs readable.

The one contract to keep: `./hpc` reads the model names with
`sed -n 's/^  \([A-Za-z_][A-Za-z0-9_]*\) = list($/\1/p'`, so the declaration
lines in `models.R` must stay at two-space indent in the form `  <name> = list(`.
`./hpc models` prints what it found, which is the check.

### 5.2 `save_pars(all = TRUE)` removed

It retained every Stan parameter including the latents behind roughly
6 x n_participants group-level coefficients. Only moment-matched `loo` needs
it; this project uses `waic`. Restore it if `loo(moment_match = TRUE)` is ever
wanted.

### 5.3 `file_refit = "never"`

Stan cannot checkpoint mid-chain, but the shard is a good checkpoint: each
array task writes its own `.rds` as it completes. With `"never"`, a resubmitted
array skips shards that finished and resumes. With `"always"` (the old value) a
job killed at the wall restarted from nothing. See 3.6 for the staleness
trade-off. brms also offers `"on_change"`, which refits when the formula,
data or prior change. It is no longer supported here, because since
2026-10-06 `fit_model.R` does the reuse and the save itself (5.3.1).

#### 5.3.1 Saving a shard without losing it (2026-10-06)

On 2026-10-05, five Ebbinghaus shards finished sampling and then died in
`saveRDS` with `error writing to connection`: `gam_rdm_ebbinghaus` 1 and 4,
`gam_ddm5_ebbinghaus` 1-3. Each had run 23-33 h. Each left a truncated `.rds`
(68K to 114M, where a good shard is 166M or 203M) and no draws: `brm(file = )`
wrote straight to the shard's final name, and the Stan CSVs were in the
node's tempdir, deleted with the job. The account was at 68 GB with no quota
set, and `/mnt/lustre` was 93% full (1.4 PB). Shards saved at 13:05 and 21:41
that same day are fine. So this was the shared filesystem failing for a few
hours, not our usage, and tidying our files cannot prevent it.

`fit_model.R` now:
- writes the Stan CSVs to `models/stan_csv/<shard>_<jobid>/` and deletes them
  only once the shard is saved. After a failed save, rebuild the fit from them
  with `./hpc rebuild <model> <shard> <jobid>` instead of sampling again
  (README → "A shard that sampled but failed to save");
- saves to `<shard>.rds.tmp` and renames it, so a failed write leaves no file
  under the shard's name;
- reuses an existing shard only if `readRDS()` can read it, and refits an
  unreadable one, as brms itself did.

There is no automatic retry. If a save fails, the job fails and sends its
FAIL mail, and the CSVs are still there.

**It happened again on 2026-11-24.** `gam_rdm5r_mullerlyer` shard 2
(11698290_2, rtx-00) sampled both chains to the end in 8.8 days. It then failed
at 07:55 with the same "error writing to connection". `/mnt/lustre` was 89%
full, the account had no quota, and two other shards saved 12 and 27 minutes
later. The CSVs were intact: 1,000 draws per chain, 303 MB each.

`fit_model.R` gained a `Rebuild` branch, and `./hpc` a `rebuild` command, to
turn them back into a shard. The branch follows brms 2.21.0's own code path,
read off the cluster: `brm()` builds the object; after sampling,
`.fit_model_cmdstanr()` calls
`read_csv_as_stanfit(output_files, variables = metadata$stan_variables,
model, exclude, algorithm)`; then `brm()` calls `rename_pars()`. The branch
calls `brm()` with the cmdstanr arm's own arguments and `empty = TRUE`, then
reads the CSVs with that same function and renames.

- **Threads:** the threads per chain come from the CSV header, not from the
  rebuild job's 2 CPUs. `threading()` derives the grainsize from them, and
  the grainsize is part of the Stan data.
- **Sibling check:** before saving, the branch compares the result with a
  sibling shard of the same array and refuses on any difference.
- **Toy-model check:** on a toy model on the laptop (brms 2.23.1), a fit
  rebuilt this way was identical to the sampled one in draws, NUTS
  diagnostics, `log_lik()` and Rhat, and `combine_models()` accepted the two
  together.
- **What differs:** only the `CmdStanModel` attribute, which stays empty.
  Nothing but `update()` without recompiling uses it, and `combine_models()`
  drops it anyway.

The shard was rebuilt the same day as job 11803566 (16 min on `general`).
It passed every sibling check against shard 1, and its own `REPORT` (max Rhat
1.07, 0 divergent, step 0.0035 / 0.0034) sits with shards 1 and 4. The CSVs
are still in `stan_csv/`.

### 5.4 The LNR formula must fix `sigmabias`

`cogmod_lnr()` gained a `sigmabias` dpar. Omitting it from the `bf()` does
**not** error — it silently becomes a freely estimated start-point range with a
`lognormal(-0.35, 0.75)` prior. cogmod's own comment: *"0 is the plain LNR."*
The formula therefore sets `sigmabias = 0` explicitly. Watch for this class of
bug whenever cogmod adds a parameter — and note that as of 0.3.3 the
`sigmabias = 0` path is also the cheaper one (the tails are computed singly
rather than as a discarded pair, ~20% less per gradient).

### 5.5 No warm start; the machinery is gone

Decision 2026-09-17, implemented 2026-09-18: production fits are cold starts
from `cogmod_inits()` with Stan's own adaptation. `fit_model.R` no longer reads
`warmstart.csv`, and `IGC_WARMSTART` / `IGC_INIT_BUFFER` / `IGC_WINDOW` /
`IGC_TERM_BUFFER` / `IGC_ADAPT_ENGAGED` are gone with it — they existed to make
a supplied inverse metric survive adaptation, which is meaningless without a
warm start. `cogmod_warmstart()` still exists in cogmod if the decision is ever
revisited; `analysis/warmstart.csv` and the chunk in
`analysis/2_modelcomparison.qmd` that writes it are untouched.

### 5.6 Everything is parameterised by environment variable

No user paths are hard-coded; `./hpc` passes them via `sbatch --export`. The
variables and their defaults are in `README.md` → "Paths" and
"Run-shaping variables" (one list, so it cannot drift).

Every fit prints one `REPORT <model> | wall | n_leapfrog | treedepth | stepsize |
divergent | accept | max Rhat | min neff_ratio` line to the `.out` log, so runs
can be compared without pulling the `.rds`.

### 5.7 The slope prior fills flats only; it does not overwrite cogmod's

`fit_model.R` adds a blanket normal on class `b` because brms leaves slopes flat
(`normal(0, 1)` until 2026-10-12, `normal(0, 2)` since; `cogmod_priors_review.md`).
Until 2026-09-18 it did that **unconditionally**, with `replace = TRUE`, which
overwrote the slope priors cogmod sets for the dpars it knows to be hard to
identify. Measured over the registry, before and after the loop:

| dpar | cogmod sets | the old loop made it |
| --- | --- | --- |
| `mu`, `bias`, `boundary` (DDM) | *flat* | `normal(0, 1)` — correct, keep |
| `ndt` | `normal(0, 0.2)` | `normal(0, 1)` — **5x wider** |
| `sigmadrift`, `sigmabias`, `sigmandt`, `sigmaone`, `boundary` (race) | `normal(0, 0.5)` | `normal(0, 1)` — **2x wider** |
| `driftone` (`gam_rdm`, `gam_rdm5`) | `normal(0, 2)` | `normal(0, 1)` — **2x narrower** |
| `driftone` (`gam_lba`) | `normal(0, 1.5)` | `normal(0, 1)` — **1.5x narrower** |

So it was not a uniform loosening: it loosened the shift and the variability
parameters and **tightened the second accumulator's drift**, which is an effect
of interest rather than a nuisance term. The loop now skips any dpar whose
blanket `b` row cogmod already filled.

**The production runs launched on 2026-09-18 predate this fix** and carry the
old priors. Whether that is worth a restart is a judgement call and not one to
make silently — the variability terms are merely less regularised than
intended, but `driftone` in `gam_rdm` / `gam_rdm5` / `gam_lba` is shrunk
harder than cogmod intends, and those are the models where it matters.

One thing the loop still does **not** touch: `sds`, the smooth wiggliness SD.
Left on brms's `student_t(3, 0, 2.5)` it is the loosest prior in the model — on
a logit or log link a half-t with median ~1.9, enough for the smooth alone to
walk a `sigmabias` across its whole range or move a `sigmandt` by a factor of
seven, undoing the tight intercept the family set on purpose.

**cogmod does set it, as of 0.3.3** — this section previously said it did not,
which was true of 0.3.2 and is not true of what the cluster now runs. The bug
was subtler than a missing prior: brms fills the *blanket* `sds` row itself and
leaves the per-term rows empty, so cogmod's filler never saw a candidate and an
`sds` on a dpar silently kept brms's default while `?cogmod_priors` advertised
`exponential(1)`. 0.3.3 replaces the blanket row instead
(`R/cogmod_priors.R:920-933`; cogmod's `NEWS.md`, 0.3.3, has the detail).

Verified 2026-09-22: the cluster library is cogmod 0.3.3 at commit `d04c7f8`,
built 2026-09-20, and that commit contains the fix. So **fits submitted from
2026-09-20 onwards carry `exponential(1)` on `sds`; anything built before that
does not** — which makes it a property of the library at submission time rather
than of anything in this repo. Worth knowing before comparing smooth surfaces
across models fitted at different times.

cogmod 0.3.4 changes this again (2). The fixed `exponential(1)` becomes a rate
set per smooth from its basis. On these `t2()` smooths one unit of `sds` is
only about 0.1 link units of wiggle, so 0.3.3's `exponential(1)` was tight
there, and 0.3.4's prior is much looser. Fits built after a 0.3.4 install are
a third prior set.

---

## 6. The production configuration

Settled 2026-09-18 from the measurements above. `fit.slurm`'s `#SBATCH`
defaults *are* this configuration, so the production run is two bare commands:

```bash
./hpc push
./hpc fit gam_lnr_mullerlyer
./hpc fit gam_lnr6_mullerlyer
./hpc fit gam_ddm4_mullerlyer
```

| setting | value | why |
| --- | --- | --- |
| partition | `long`, `--time=8-00:00:00` | `long`'s actual max (3.7) — 12-20 h per chain was the projection (4.4.1), but three `gam_lnr` shards measured 42.7-44 h on 2026-09-20, so request the ceiling rather than the guess; `--time` doesn't affect dispatch here (4.2's CPU cap does) |
| participants | `IGC_NPARTICIPANTS=all` (default) | MullerLyer: 2,217 participants, 324,580 rows since 2026-10-12 (2,215 and 323,981 before; 4.1) |
| warmup | `IGC_WARMUP=1500` (1000 until 2026-10-13) | 300 provably does not adapt at full data (4.4.1). 1000 did for every model except the two Ebbinghaus LNR fits, whose chains were still drifting through the sampling phase (4.10 C). The 2026-10-13 refit of everything runs 1500, the most the slowest models afford inside `long`'s 8 days: a warmup iteration costs 0.75-1.5x a sampling one, and 2000 would put the slowest LNR-6 / RDM-5 chains at 6.8-7.9 days (4.11) |
| draws | `IGC_SAMPLES=1000` (500 until 2026-10-09) | 8 chains x 1,000 = 8,000 draws per model. At 500, `b_ndt_Intercept` had a bulk ESS of only 53-310, and the per-participant solutions never switched; the longer run is the test of whether they ever do (4.10). It costs about a third more wall time: a `gam_lnr` shard goes from 43 h to about 57 h, and DDM-5 from a projected 2.5-5.2 days to 3.3-6.9, still inside `long`'s 8 days. It doubles the combine's memory, hence `combine.slurm`'s 320G (4.8). A task reads the default when it starts, so do not push a change to it while an array has pending tasks; `combine_model.R` refuses shards of different lengths |
| array | `--array=1-4` per model | 4 x 16 = 64 CPUs per model against `long`'s 140-CPU per-user cap, so 8 of the 12 production tasks run at once and the rest start as they finish (`--time` is per task, so pending costs nothing) |
| chains | `IGC_CHAINS=2`, 8 threads each | threading scales nearly linearly, so more chains per task buys nothing; one chain per task risks the whole task on one init (4.5) |
| memory | `--mem=32G` | ~6.5 GB per chain at full data (4.3), so ~13 GB used; the rest is headroom against an OOM killing a 20 h job |

`gam_ddm5` was not part of the original final run — it carries one more 2-D
smooth than DDM-4, and at 2.8x DDM-4 per gradient (4.7.1) it projects to
~2.5-5.2 days per shard against `gam_lnr`'s measured 42.7-44 h, which is close
enough to `long`'s 8-day wall to have wanted its own `--time`. **Submitted
2026-09-22 on `sussexneuro` instead** (job 11404322, `--array=1-4`, production
defaults otherwise), where the wall is 60 days and the question does not arise
— and where it runs in parallel with the two `long` arrays rather than behind
them (4.2.1). All four shards started immediately; account total 192 CPUs,
which the 140-CPU `long` cap could not have allowed.

Two things to watch on it, beyond the usual 6.1 checklist: the per-gradient
cost ratio at full data (4.7.1's 2.8x is a standalone density benchmark; the
30-participant end-to-end smoke said only ~1.4x, and open question 3 wants the
real figure), and the fact that its 64 CPUs come out of a **group** pool, so an
overrun inconveniences colleagues rather than only us. If a future DDM-5-sized
job needs bounding for that reason, `--time=8-00:00:00` is the exception to 3.7
worth making — the projection has 1.5-3x headroom inside 8 days.

`gam_ddm7`, `gam_rdm`, `gam_rdm5` and `gam_lba` (added 2026-09-18) are for the
**second account** — the CPU quota is per user, so a colleague fits those three while
`dmm56` fits the LNR pair and DDM-4. See README -> "Running from a second
cluster account". Since 2026-09-22 one of them can also come back to `dmm56` on
`sussexneuro`, whose quota is separate from `long`'s (4.2.1):
`./hpc fit <model> --partition=sussexneuro` runs as a further job alongside the
production arrays. Agree who takes which model either way — the point of
splitting was never the accounts, it was the quotas.

Two things about them that are decisions rather than defaults, and that would
be expensive to discover from the output:

- `gam_lba` uses `cogmod_lba2`. `cogmod_lba1` has one drift and no second
  accumulator, so it cannot model the choice in `dec(Error)`.
- `sigmazero = 1` in `gam_lba` is the LBA's **scaling constraint**, not a
  simplification: the likelihood is invariant to multiplying every drift, the
  start-point range and the boundary by a common constant, so exactly one
  parameter has to be pinned. `sigmaone` stays free. Freeing `sigmazero` too
  puts the chains on a ridge, which will read as poor Rhat rather than as an
  error.

`gam_ddm7` frees all three between-trial variabilities and smooths each. They
are identified through the shape of the RT distribution rather than its
location, weakly so even with flat predictors, and here each carries 25 tensor
coefficients plus a participant intercept. Read Rhat and ESS on `sigmadrift`,
`sigmabias` and `sigmandt` before trusting its `waic`; of everything in the
registry this is the one most likely to need reparameterising rather than more
hours.

`gam_lnr6` (added 2026-09-18) is the LNR with `sigmabias` estimated and
smoothed like the other parameters. It is the one model expected to be *slower*
per gradient than its sibling: cogmod 0.3.3 made the `sigmabias = 0` path ~20%
cheaper by computing a single tail, and the free-`sigmabias` path ~15% dearer
in exchange for a corrected gradient. If anything straggles, expect it to be
this one.

### 6.1 What to watch on the first production run

It doubles as the measurement that closes open question 7.1. In the `.out`:

- `n_leapfrog` on the `REPORT` line **well below 1023**, and a step size around
  0.01. Still at 1023 means warmup 1000 did not clear the cold-start transient
  either, and the answer is better inits or a higher `max_treedepth`, not more
  hours.
- `divergent` near 0. At production warmup the sampler was clean at every size
  tested (4.6), and cogmod 0.3.3 removed the `NaN` gradient that made some of
  the earlier divergences (4.5).
- In the `.err`: no "Rejecting initial value". Any at all means the 0.3.3 fix
  is incomplete at this scale — reopen the init investigation (4.5).
- `max Rhat` and `min neff_ratio` are expected to look bad (1.3-1.9, ~0.005)
  because one or two participants' `ndt`/`poutlier` trade off; check the
  population-level terms rather than the global maximum (4.4.1).

### 6.2 Levers if it is too slow

- **More draws are the cheapest samples available** once warmup is paid. With
  warmup 1000 (77% overhead) 300 -> 1000 draws roughly triples the yield for
  ~1.5x the wall. On `long` lengthen the chain rather than adding tasks.
- **1 chain x 16 threads halves the wall per chain**, and becomes reasonable
  once the 0.3.3 init fix is confirmed at scale (4.5, 6.1).
- **Not** a shorter warmup: at full data the cold-start transient alone exceeds
  300 iterations at ~80 s each (4.4.1).
- **Not** `verylong`: 30 days at half the CPUs is a net loss.
- **Not** many short chains on `general` to exploit its larger CPU allowance —
  warmup is per chain and would multiply. See 6.3, which works the arithmetic.

### 6.3 Many short chains on `general` instead of few long ones — no, not at full data

A recurring and reasonable-sounding proposal: `general` allows 400 CPUs against
`long`'s 140, so if a chain could manage a few hundred iterations inside the 8 h
wall, why not run far more chains of far fewer draws and let `combine_model.R`
pool them? The shards are combined anyway.

It does not work at full data, and the reason is worth writing down because the
idea will come up again.

**Warmup is per chain and cannot be amortised.** For `N` total draws at `d`
draws per chain the cost is

```
N x D  +  (N / d) x W
```

— sampling scales with the number of draws, warmup with the number of *chains*.
Halving `d` doubles the warmup bill. Going from 500 draws per chain to 125
costs **4x the warmup** to buy **2.86x** the CPUs (400 / 140). That is a net
loss before the wall is even considered.

**And the wall is binding anyway.** Measured on the first production run
(job 11385713, 2026-09-18): at full data `gam_lnr` had not printed iteration
100 after 1 h 15 m, i.e. **>40 s per warmup iteration**, matching the ~58 s of
the 4.4.1 pilot. Warmup 1000 alone is therefore **12-17 h** before a single
retained draw. No arrangement of chain counts fits that into 8 h, because every
chain pays it independently. The only mechanism that would amortise adaptation
across chains is carrying a metric and step size over from a pilot — a warm
start, closed by decision (5.5).

**The statistical objection is the more serious one.** 4.4.1 showed `lp__`
still rising monotonically after 300 warmup iterations at full data: those
chains had not reached the typical set. Pooling many such chains does not
average the transient away — it returns 4,000 draws of the same bias, and the
extra draws make the posterior look *tighter* while being wrong. Split-Rhat off
60-draw halves is too noisy to catch it. Whenever warmup dominates the chain
(here ~70% of it), few well-adapted chains beat many short ones.

**Where the idea is right:** below full data. At <= 480 participants a chain
finishes in about 1 h 48 m (4.4), so `general` plus many tasks is the better buy
— 6.6 already says this. It is also the right home for the `gam_ddm7`
reparameterisation experiments, where short exploratory chains are exactly what
is wanted.

**Free throughput that *is* available:** the per-partition quotas are separate.
On 2026-09-18 three `short` jobs started immediately while `gam_ddm4` sat in
`QOSMaxCpuPerUserLimit` against the `long` cap. So work that genuinely fits in
2 h or 8 h can run alongside the full-data jobs at no cost to them. The
constraint is the wall, not the quota.

Since 2026-09-22 there is a **better** version of that, and it has no wall to
work around: `sussexneuro` carries its own 256-CPU group quota and a 60-day
limit, so a full-data model can run there in parallel with the `long` arrays
rather than in the gaps around them (4.2.1). It does not change any of the
arithmetic above — warmup is still per chain, and many short chains are still
the wrong trade — it just means a *fourth* long-running job is free.

**The lever that does convert CPUs into a shorter wall** is threads per chain,
not more chains: 4.4.1 found within-chain threading scales nearly linearly,
while 4 chains x 4 threads bought no throughput over 2 x 8. That shortens a
chain instead of multiplying warmup. It still does not reach 8 h at full data
(halving ~19 h leaves ~10 h), and 1 chain per task stakes the task on one
chain's survival — defensible now that 0.3.3 has fixed the init failures (4.5),
but unproven at scale.

### 6.4 Ebbinghaus queue (2026-10-04)

cogmod 0.3.4 (`e01f8de`) was installed on 2026-10-04 with nothing pending on
the account, and the Ebbinghaus models still unfitted went out on it. The
`gam_lba*` models are left to the colleague who is fitting them. Two or three
models at a time is what `long` takes in practice (one `long` array is 64 CPUs
against the 140-CPU cap, and `long` is shared with other groups), so the
queue is limited to that, with the rest to be submitted as slots free up:

| model | state |
| --- | --- |
| `gam_ddm5_ebbinghaus` | done: 11423966 (task 4) + refit 11430275 (tasks 1-3, failed saves), combined and predicted 2026-10-09 |
| `gam_ddm4_ebbinghaus` | done: 11423962, combined and predicted 2026-10-07 (second combine, 11462276; the first failed at save) |
| `gam_rdm_ebbinghaus` | done: 11423963 + refit 11430274 (tasks 1 and 4, failed saves), combined and predicted 2026-10-09 |
| `gam_rdm5_ebbinghaus` | fitted: 11553382 (all 4 shards done 2026-10-12, 2-3.3 days each); combined (11595462, `--mem=192G`, 500 draws a chain, 30 min) and predicted (11595463) 2026-10-13. **Converged** (4.10) |
| `gam_lnr6_ebbinghaus` | 11553384 on `long` (zen5): all 4 shards done 2026-10-13 (3.4-3.9 days). **Not converged**: the `gam_lnr_ebbinghaus` adaptation failure (4.10 C), step sizes 1e-4 to 9e-6, Rhat 3.05, one chain frozen (shard 4 chain 2, lp__ SD 3.9). Combined anyway (11596092, 320G, 18 min), predicted (11596093) and priors (11596094) 2026-10-13, and in `2_modelcomparison.qmd` flagged NOT CONVERGED like the ML and VH LNR-6. Superseded by the 4.11 refit |
| `gam_lnr_ebbinghaus` | refit on 0.3.4: 11553388 on `sussexneuro` (zen5), combined 2026-10-12 (11594085), still not converged (Rhat ~3). Predicted anyway on 2026-10-13 (11595464), but left out of `2_modelcomparison.qmd`. The 0.3.3 shards, combined fit and predictions are under `..._20261002` |

Submit the two to-do ones as an array finishes, with
`./hpc fit <model> --constraint=amd_zen5`. Do not reinstall cogmod while any
array has pending tasks (2).

**Superseded 2026-10-13:** every model on every illusion is refitted on
cogmod 0.3.5, the 2026-10-12 data and 1500 + 1000 (4.11). The fits above are
the pre-refit generation; `combine_model.R` keeps the two apart by the
`m$cogmod` stamp and the draw count. They are now in `models/old_20261013/`
(3.6).

### 6.5 The 2026-10-13 refit: who runs what, and in what order

All 21 fits (the registry minus `gam_ddm7_mullerlyer`) are refitted on cogmod 0.3.5
(`eb4c6a3`), the 2026-10-12 data and 1500 warmup + 1000 draws (4.11).
Preparation on `dmm56`, 2026-10-13: the old generation moved to
`models/old_20261013/` (3.6), cogmod installed (2), and a 30-participant
smoke test of each of the seven families on `short`
(`smoke_refit_20261013/`). All seven compiled, started without an init
rejection, and saved: 4-17 min each, divergences 0 except LNR at 2% (warmup
300). The laptop's fits were deleted the same day. The four that existed only
there are in `old_20261013/laptop_only/`.

**The order follows what each fit can tell us, and how soon.**

- **`dmm56`'s `long`: the fast family, fastest first** (LNR, DDM-4, DDM-5, RDM:
  1.2-2.5 days per shard, 4.11). A problem with the new harness then shows up
  in 1-2 days rather than a week. `gam_lnr_verticalhorizontal`, the fastest
  fit in the registry, also tests the chain end to end: fit, combine, predict
  and priors on 0.3.5 and the new data.
- **`gam_lnr_ebbinghaus` in the first wave**, although it is the slowest of the
  fast family. It is the one failure that a longer warmup targets (4.10 C,
  open question 5), and `./hpc progress` shows its step sizes once warmup ends,
  after ~1.5 days.
- **`gam_rdm5_mullerlyer` at once, on `sussexneuro`.** It is the cheapest of
  the `sigmabias` models and the cleanest test of 4.10 B's open point: its
  MullerLyer fit split on 0.3.3, and the Ebbinghaus one converged on 0.3.4.
  If the full formula splits again, the simplified variants come next, and
  they are another week. So this test should not wait behind the fast family.
- **The other eight slow fits go to the two colleagues**: LBA x 3 plus
  RDM-5 Ebbinghaus to one, LNR-6 x 3 plus RDM-5 VerticalHorizontal to the
  other. Each submits all four at once. Their `long` cap runs two models at a
  time, so the second pair starts as the first finishes, ~10-12 days in all.
  The fourth model costs them no wall time: without it, half their slots
  would idle in the second wave. They need about four check-ins.
  Instructions: `refit_colleagues.md`.
- **zen5 is the binding resource, not the quotas.** Every long fit is pinned
  to the three rtx nodes (384 CPUs, shared with other users), because the
  slow family only fits inside 8 days there. With `dmm56` at 192 CPUs and
  two colleagues at 128 each, the demand exceeds the pool. Expect
  `PENDING (Resources)` on whichever account submits last.

| model | where | job | state |
| --- | --- | --- | --- |
| `gam_lnr_verticalhorizontal` | `cc831` `long`, zen5 (was `dmm56`) | 11626372 (was 11596772) | **Converged.** Combined, predicted and prior-checked by `cc831` 2026-11-02 and sent with its `./hpc log`. Uploaded to `dmm56`'s `models/combined/`, `predictions/` and `priors/` the same day, md5-checked, and copied to the laptop's `analysis/models/predictions/` and `priors/`. All 8 chains in one mode (`lp__` means -7,018 to -7,037). Population Rhat max 1.02 (`b_ndt_Intercept`), lp__ Rhat 1.00, min bulk ESS 756, 0.2% divergent. 13 parameters above Rhat 1.05, all participant-level (worst 1.16, `ndt` of Suggestibility S552). elpd_loo 5,248 (SE 799), p_loo 12,057, 862 rows (0.27%) with Pareto k > 0.7. Prior check: 42 parameters, 5 tail flags and 1 conflict, all smooth `sds`, the known flat-smooth artefact (the conflict is `sds_ndt` 3 at 0.08). Shard 1's 81.5 h (`REPORT`): chain 1 adapted to step 0.006 and hit treedepth 10 on every draw, but both of its chains ran 2.4-2.8x slower than rtx-01's, so it was mostly the node (`node_history.md`). `cc831`'s shards report cogmod 0.3.5 at `6463109`, 6 commits after `dmm56`'s `eb4c6a3`, which `cc831` installed later. Those commits change no prior, start or density. NEWS: the `cogmod_priors()`/`cogmod_inits()` rewrite returns the same for every covered family, and the DDM-4 change is speed only, "the same log density and gradient to the last bit". The resolved priors bear that out: on the same illusion, `cc831`'s LNR and `dmm56`'s DDM-4 have identical `ndt` smooth priors (VH and Ebbinghaus). So the two accounts' fits are comparable. The speed-up is for the classic DDM, with `sigmadrift` = 0, so it does not reach `cc831`'s DDM-5 fits. **Fitted by `cc831`** (submitted 2026-10-27 after its smoke tests 11626366-7; sacct, their logs are not readable from `dmm56`): all 4 shards done 2026-10-28 12:43 to 2026-10-30 18:37, 27.6 / 29.4 h on rtx-01, 38.5 h on rtx-00, and **81.5 h for shard 1 on rtx-02**, 2-3x its siblings. Before: 11596772 on `dmm56`, `CANCELLED by 0` (root) 2026-10-14 08:39 after 13.7 h, no reason in the logs, nothing saved |
| `gam_lnr_ebbinghaus` | `cc831` `long`, zen5 (was `dmm56`) | 11626373 (was 11596773) | **Not converged: the 4.10 C adaptation failure is back at 1500 warmup**, in all 8 chains. Step 5e-5 to 8e-4, treedepth 10 on 99.4% of draws, max Rhat 3.0 in every shard (`REPORT`, `node_history.md`). Combined, predicted and prior-checked by `cc831` 2026-11-02, then uploaded and copied like the VerticalHorizontal fit above (md5-checked). Population Rhat max 4.88 (`sd_Participant__ndt_Intercept`), lp__ Rhat 4.37, min bulk ESS 8, every parameter above Rhat 1.05, 0.6% divergent. Chain 3 (shard 2 chain 1) is frozen at an `lp__` mean of -71,525. The other seven are spread over -27,904 to -29,538. elpd_loo -30,330 (SE 805), p_loo 20,257, 1,804 rows (0.57%) with Pareto k > 0.7, so not usable. Prior check: 1 conflict, `bs_nuone` t2 term 1 at -1.46 under `normal(0, 0.53)`, which a drifting fit cannot vouch for. Left out of `2_modelcomparison.qmd` until 2026-11-17, when it was added like the other non-converged fits (user's choice), so that the tables show it was fitted and failed. Its verdict is "Poor" (population Rhat 4.88, the worst in the report), and it ranks fifth of six on Ebbinghaus ELPD, which means nothing for a fit whose warmup never reached the posterior. Next step: reparametrise rather than lengthen (4.10 C), not decided. **Fitted by `cc831`**: shard 4 finished 2026-11-01 02:59 (104.5 h, rtx-00). Before that (sacct): 2026-10-31 11:05, shards 1-3 done (2026-10-29 15:58 to 2026-10-30 16:57; 51.9 h on rtx-01, 75.6 / 79.9 h on rtx-00). Shard 4 has run 88.7 h on rtx-00, with 4.3 days left to the wall. Whether the old generation's adaptation failure (4.10 C) is back shows only in their `REPORT` step sizes. Before: 11596773 on `dmm56`, lost as above |
| `gam_rdm5_mullerlyer` | `dmm56` `sussexneuro`, zen5 | 11612026 (cmdstanr), 11612031 (stanli 0.22.2) | **resubmitted 2026-10-20** as both arms of the second stanli test (6.7). The cmdstanr arm is the production fit. 2026-10-26: the stanli arm is done, all 4 shards; its combine (11625850) and predict (11625852) are queued. cmdstanr shard 3 finished 17:12 (146.8 h, max Rhat 1.85, two modes). Shards 1, 2 and 4 are at 1700-1800 / 2500, ~2.4-2.9 days to go, and shard 4 has one chain in the low mode too (6.7). 2026-10-28: the stanli arm is **combined and predicted**, and is in two modes, four chains against four (6.7). cmdstanr shard 1 is done (11:01), and shards 2 and 4 are running. 2026-10-31: **all 4 cmdstanr shards are done**, shard 4 on 2026-10-29 23:20 (224.9 h, rtx-00) and shard 2 on 2026-10-30 05:08 (230.7 h, rtx-02). Max Rhat per shard 1.03 / 1.02 / 1.85 / 1.86: shards 3 and 4 each have one chain in the low mode, so 2 of the 8 chains, as on 2026-10-26. **Combined** 2026-10-31 (11639134, 71 min, loo 69.7 min): 6 chains at `lp__` 27,304-27,326 and 2 at 25,640-25,658. elpd_loo 38,774 (SE 894), p_loo 13,432, 420 rows with Pareto k > 0.7. Population Rhat max 1.51 (`b_Intercept`), min bulk ESS 15. **Predicted** (11639136, 1.5 min) and pulled. **Prior-checked** 2026-11-02 (11643605) and pulled: 42 parameters, 4 conflicts and 6 tail flags. The conflicts are `Intercept_driftone` -6.2 under `normal(3, 2)`, `Intercept_sigmabias` -5.1 under `normal(0, 1)`, `sds_driftone` 2 at 97 and `bs_sigmabias` t2 term 3 at -1.6, all over a posterior that mixes the two modes. Lost before: 11596823, cancelled by root after 12.3 h (its CSVs are still in `models/stan_csv/*_11596823`). First submitted as `gam_rdm5` (11596782, 18:59) and cancelled after 1.4 h for the rename |
| `gam_ddm4_ebbinghaus` | `dmm56` `long`, zen5 | 11596774 | **fitted**: all 4 shards done by 2026-10-19 12:51 (`REPORT`), 43.2 h on rtx-01, 60.5-67.2 h on rtx-02, 72.3 h on rtx-00. Step 0.012-0.018, divergent 0-0.4%, max Rhat 1.83 per shard, except shard 1 (rtx-00): one chain at step 0.0124 ran at tree depth 9 (mean n_leapfrog 382 against 255), max Rhat 1.95. **Combined** 2026-10-19 (11608478, loo in blocks, 4.8): all 8 chains in one mode (`lp__` within 18 of the median, sd ~105), that chain included. elpd_loo -33,419 (SE 825), p_loo 10,921, 915 rows (0.3%) with Pareto k > 0.7. **Predicted** (11609939, 0.9 min, 25 GB) and **prior-checked** (11609940) 2026-10-19: 34 parameters, 0 conflicts, 4 low-tail flags, all smooth `sds` (`boundary` 1, `ndt` 1-3, posterior medians 0.17-0.26), the known CDF artefact of the `exponential(~0.085)` prior on flat smooths |
| `gam_ddm4_verticalhorizontal` | `dmm56` `long`, zen5 | 11596775 | **fitted**: all 4 shards done 2026-10-18 06:31-07:45 on rtx-01, 41.9-43.2 h each (`REPORT`). Clean by 6.1: step 0.016-0.019 in all 8 chains, n_leapfrog 254, divergent 0-0.5%, no init rejections, max Rhat 1.83 per shard (the expected participant-level band). Combine 11606712 (2026-10-18) **failed** after 43 s in `add_criterion("loo")`: `Cholmod error 'problem too large'`. The chain table printed first: all 8 chains in one mode (`lp__` -20940 to -20964, sd ~105), none frozen. The failure is 8,000 draws x 321,113 rows = 2.57e9 cells, above the 2^31 that `Matrix` can allocate as one dense matrix when brms builds the participant-level predictor. Every 8,000-draw combine at full data will hit it (the ceiling is ~6,600 draws at 324k rows). The 4,000-draw combines of the old generation were 1.3e9. Seen 2026-10-19. The block-wise rerun (11608068) then segfaulted in `loo.matrix()`, the same limit in loo (4.8). **Combined** 2026-10-19 (11608477): elpd_loo -11,994 (SE 830), p_loo 12,089, 1,167 rows (0.4%) with Pareto k > 0.7. **Predicted** (11609938, 0.8 min, 23 GB) and **prior-checked** (11609940) 2026-10-19: 34 parameters, 6 low-tail flags and 1 conflict, all smooth `sds` (`boundary` 1/3, `bias` 1/3, `ndt` 1-3, posterior medians 0.08-0.36). The conflict is `sds_ndt` 3 at 0.08 (prior quantile 0.007), the same flat-smooth artefact one step further out. Nothing on `mu`, `boundary`, `bias` or `poutlier` is flagged |
| `gam_lnr_mullerlyer` | `dmm56` `sussexneuro`, zen5 | 11603736 (see 6.6) | the cmdstanr arm of the stanli speed test (6.6), a production fit. **Fitted**: all 4 shards done 2026-10-21 01:20 to 2026-10-23 00:45. Step 0.0056-0.0076; three chains (shard 1 both, shard 3 chain 2) at max treedepth on 99-100% of draws, one (shard 4 chain 2) on 26%, the others never; divergent 0-0.7%. Combine 11619557 (2026-10-23) **failed** after 15 min in `log_lik()`, "vector memory exhausted (limit reached?)", at 117 GB of its 320G: `~/.Renviron` sets `R_MAX_VSIZE=100Gb`, and `combine_model.R` now lifts it with `mem.maxVSize(Inf)`. **Combined** 2026-10-23 (11619776, 44.8 min, peak 151 GB): all 8 chains in one mode (`lp__` within 25 of the median, sd ~110). elpd_loo 50,468 (SE 849), p_loo 13,215, 940 rows (0.3%) with Pareto k > 0.7. Population Rhat max 1.022 (`sd_Participant__ndt_Intercept`), lp__ 1.015, min bulk ESS 553. **Predicted** 2026-10-23 (11619777, 1.9 min). **Prior-checked** 2026-11-02 (11643605) and pulled: 42 parameters, 0 conflicts, 5 tail flags, all smooth `sds` (the flat-smooth artefact) |
| `gam_lnr_mullerlyer`, stanli | `dmm56` `sussexneuro`, zen5 | 11603743 (see 6.6) | the stanli arm (6.6), in `models_stanli/`. Shards 1, 3, 4 done; shard 2 died 2026-10-21 18:30 after 4.3 days with a bus error (`non-existent physical address`) inside `stanli::sample_model()` on rtx-02, at 2400/2500 in its second chain, nothing saved. **Resubmitted** 2026-10-23 12:52 as 11619556 (`--array=2`, same `sussexneuro`/zen5/64G/14 d), pinned to the 0.21.0 library (`IGC_STANLI_LIB=.../cogmod_stanli/R_libs`) so that it combines with the other three. That resubmission **failed after 15 s** (rtx-02, 12:52:18): "the stanli runtime is not installed. Run stanli_install() once, or set STANLI_RUNTIME". The 0.21.0 runtime had been deleted by the 0.22.2 install (6.6, "The 0.21.0 runtime"). **Resubmitted again** 2026-10-24 as 11623606, on the 0.21.0 library with `IGC_STANLI_RUNTIME=.../cogmod_stanli/runtime_v0.21.0/libstanli.so`. 2026-10-26 18:15: running (rtx-02), at 1900-2000 / 2500 after 48 h, ~15 h to go. **Done** 2026-10-27 04:42 (58.8 h). Combine 11629256 and predict 11629257 submitted 2026-10-28 15:40, on the 0.21.0 library and runtime (6.6) |
| `gam_ddm4_mullerlyer` | `dmm56` `long`, zen5 | 11615774 (cmdstanr), 11615777 (stanli 0.22.2) | **submitted 2026-10-22** as both arms of the third stanli test (6.8). The cmdstanr arm is the production fit. 2026-10-26: cmdstanr shard 2 and stanli shards 1, 2 and 4 are done. cmdstanr shards 1 and 4 have ~1.1-1.4 days to go. **Both shard 3s (rtx-02) project past the 8-day wall** (6.8). They fill `long`'s 8 tasks, so `gam_lnr_verticalhorizontal` and `gam_lnr_ebbinghaus` wait for them. 2026-10-28: the stanli arm is done (shard 3 in 119.1 h, inside the wall), and its combine 11629253 and predict 11629255 were submitted at 15:40. cmdstanr shards 1, 2 and 4 are done. Shard 3 is in its last 500 iterations and should finish ~2026-10-29, before the wall (6.8). Then combine and predict it. 2026-10-31: **all 4 cmdstanr shards are done**, shard 3 on 2026-10-28 23:31 (156.9 h, rtx-02, inside the wall). Step 0.0094-0.0113, n_leapfrog 510-511, divergent 0-0.3%, max Rhat 1.83 per shard (the DDM-4 band). **Combined** 2026-10-31 (11639135, 31.6 min): all 8 chains in one mode (`lp__` 24,009-24,039, sd ~108), the stanli arm's level. elpd_loo 33,158 (SE 888), p_loo 12,064, 1,032 rows (0.3%) with Pareto k > 0.7. Population Rhat max 1.034 (`b_ndt_Intercept`), min bulk ESS 337. **Predicted** (11639137, 2.2 min) and pulled. **Prior-checked** 2026-11-02 (11643605) and pulled: 34 parameters, 0 conflicts, 4 tail flags, all smooth `sds` (`bias` 1, `ndt` 1-3) |
| `gam_ddm5_verticalhorizontal`, `gam_rdm_ebbinghaus` | `dmm56` `long`, zen5, **stanli 0.25.0** | 11639227 (DDM-5 VH), 11639228 (RDM Ebb); cmdstanr refit 11698241 (DDM-5 VH), 11698242 (RDM Ebb) | 2026-11-16 ~08:45: both refits still `PENDING (Priority)`, behind the three running RDM ML shards (next row) and the 12 `gam_rdm5r` tasks, which hold most of the zen5 nodes. 2026-11-15: **being refitted in cmdstanr** (6.11), on `long`, zen5, into `models/`. Until then the stanli fits below are the stand-ins. 2026-11-02: **DDM-5 VH is fitted, combined and converged**, the first DDM-5 in stanli (and the first run of its `sigmadrift` path anywhere). All 4 shards finished 11:09-12:24 on rtx-00, 46.4-47.7 h each. `REPORT`: step 0.0100-0.0126, n_leapfrog 511, no draw at treedepth 10, divergent 0.1-0.2%, max Rhat 1.19-1.34 per shard, `reduce_sum` retained. **Combined** (11643617, 40 min, loo 38.5 min in 2 blocks): all 8 chains in one mode (`lp__` -11,424 to -11,437, sd ~120). Population Rhat max 1.014 (`b_boundary_Intercept`), lp__ 1.002, min bulk ESS 853. 22 parameters above Rhat 1.05, all participant-level (worst 1.21). elpd_loo 1,133 (SE 796), p_loo 11,474, 816 rows (0.25%) with Pareto k > 0.7. **Predicted** (11643618, 1.3 min) and **prior-checked** (11643619) into `models_stanli/`, and both pulled. Prior check: 42 parameters, 1 conflict and 2 tail flags, all smooth `sds` (`sds_ndt` 1 the conflict, the flat-smooth artefact). `lprior` matches to 4e-14 rather than CmdStan's 6 digits, since stanli writes no CSV. `1_models.qmd` reads only `models/priors/`, so the laptop also has a copy there (user's choice, 2026-11-02), the stanli priors file standing in as its predictions do. The old generation's file was moved into the laptop's `models/priors/old_20261013/`. A later `./hpc pull priors` does not touch it, because the cluster's `models/priors/` has no file of that name. 2026-11-06: **RDM Ebbinghaus is fitted**, all 4 shards. Shard 3 finished 2026-11-02 17:01 (50.6 h, rtx-01), after shards 1, 2 and 4 (46.4 / 48.6 h on rtx-01, 34.5 h on rtx-00). `REPORT`: step 0.0063-0.0068, treedepth 9.07-9.92, divergent 0.1%, max Rhat 1.04-1.08 per shard. **Combined** 2026-11-06 (11662076, 22 min, loo 21.3 min in 2 blocks): all 8 chains in one mode (`lp__` -39,067 to -39,079, sd ~100). Chain 1 of shards 1 and 3 hit treedepth 10 on every draw, and both chains of shard 4 on 86-99%. elpd_loo -28,655 (SE 816), p_loo 9,727, 272 rows (0.09%) with Pareto k > 0.7. **Predicted** (11662080, 1.4 min) and **prior-checked** (11662081) into `models_stanli/`, and both pulled with the VH and ML files (next row). Population Rhat max 1.007 (`sd_Participant__Intercept`), min bulk ESS 900. Prior check: 34 parameters, 1 conflict and 4 tail flags. The conflict is `Intercept_driftone` -4.8 under `normal(3, 2)`, the `driftone` conflict kept by design since the 2026-10-12 prior check. The tails are `bs_driftone` t2 term 1 at -4.3 and three smooth `sds` (the flat-smooth artefact). **Submitted 2026-10-31** in stanli only (user's decision after 6.9), with no smoke test and no cmdstanr twin, into `models_stanli/`, 64G, 8 days (6.10). Neither the developers nor this project had run the DDM-5's `sigmadrift` path of `wiener_lpdf` in stanli before |
| `gam_rdm_verticalhorizontal`, `gam_rdm_mullerlyer` | `dmm56` `long`, zen5, **stanli 0.25.0** | 11641546 (RDM VH), 11641547 (RDM ML); cmdstanr refit 11698240 (RDM VH), 11698239 (RDM ML) | 2026-11-16 ~08:45 (`./hpc progress`): **RDM ML shards 1-3 running** since ~19:20 on 2026-11-15, all on rtx-01, 13.4 h in. Chains at 400 / 600, 400 / 400 and 100 / 200 of 2500, still in warmup. Shard 3's rough ETA is ~13 days, past `long`'s 8-day wall, but on the same node as shards 1-2 it is the chains, not the node, and early warmup is the dear part (4.4.1). Check it again once warmup ends. Shard 4 and RDM VH are `PENDING (Priority)`. 2026-11-15: **being refitted in cmdstanr** (6.11), on `long`, zen5, into `models/`. Until then the stanli fits below are the stand-ins. 2026-11-06 09:49: **RDM VH combined** (11662077, 30 min, loo 29.2 min in 2 blocks): all 8 chains in one mode (`lp__` -19,284 to -19,305, sd ~100). elpd_loo -8,933 (SE 835), p_loo 10,142, 324 rows (0.1%) with Pareto k > 0.7. **Predicted** (11662083, 1.4 min) and **prior-checked** (11662084). **RDM ML combined** (11662078, 41.9 min, loo 40.3 min in 2 blocks): all 8 chains in one mode (`lp__` 27,328-27,340, sd ~100). elpd_loo 37,216 (SE 895), p_loo 11,182, 306 rows (0.1%) with Pareto k > 0.7. **Predicted** (11662085, 1.4 min) and **prior-checked** (11662086). All stanli, into `models_stanli/`. The three RDM models' predictions and priors were **pulled** 2026-11-06 10:02 into the laptop's `models_stanli/predictions/` and `priors/` (one tar, md5-checked). The priors also went into `models/priors/`, as for DDM-5 VH above, and the old generation's three `gam_rdm_*` priors files (`gam_rdm_MullerLyer.rds` among them) moved into `models/priors/old_20261013/`. Population Rhat max 1.011 (VH, `sd_Participant__poutlier_Intercept`) and 1.016 (ML), min bulk ESS 982 / 587. Prior check, VH: 4 conflicts and 4 tails. The conflicts are `Intercept_driftone` -6.1 under `normal(3, 2)`, `sds_driftone` t2 term 2 at 61, `bs_driftone` t2 term 1 at 5.7, and `Intercept_poutlier` -8.4 under `normal(-6, 1)`. ML: 2 conflicts and 6 tails. The conflicts are `Intercept_driftone` -5.3 and `sds_driftone` t2 term 2 at 78 (RDM-5 ML had the same, at 97). The tails are smooth `sds` and `Intercept_poutlier` -7.9. RDM VH: all 4 shards done 2026-11-04 05:20-12:54 on rtx-00, 47.8-49.3 h. RDM ML: all 4 done 2026-11-04 09:57 to 2026-11-05 16:27 on rtx-01, 45.5-73.5 h. `REPORT`: step 0.0042-0.0044 (VH) and 0.0030-0.0034 (ML), **treedepth 10 on every draw**, no divergences, max Rhat 1.02-1.03 (VH) and 1.03-1.04 (ML) per shard. A per-shard Rhat covers only that shard's two chains, so a split between shards shows only at combine. **submitted 2026-11-01 ~08:30** with the same settings as 11639227-8 (6.10), into `models_stanli/`. They wait on `long`'s per-user cap (`QOSMaxCpuPerUserLimit`) for 11639227-8's shards, which had ~0.5-1.9 days to go. With RDM Ebbinghaus, the whole RDM family is on stanli |
| `gam_ddm5_ebbinghaus`, `gam_ddm5_mullerlyer` | colleague C (`cc831`), `long`, zen5, **cmdstanr** | 11643549 (DDM-5 Ebb), 11643550 (DDM-5 ML) | 2026-11-16: **both converged.** `cc831` sent the combined fits, predictions, priors and fitlogs through OneDrive (`Downloads/models_cc`; the two LNR fits in the same folder are byte-identical to the 2026-11-02 delivery). Uploaded to `dmm56`'s `models/{combined,predictions,priors}/` in one tar stream into a staging directory, md5-checked, then a no-clobber `mv`. Predictions and priors copied to the laptop's `analysis/models/`, the fitlogs to `fitlogs/`, and the old generation's `gam_ddm5_MullerLyer.rds` and `gam_ddm5_ebbinghaus_Ebbinghaus.rds` priors moved to `priors/old_20261013/`. Both prediction and priors files carry `meta$fit_size` equal to the delivered fit's size, so they were made from it. Read on the laptop with `posterior` and `rstan::get_sampler_params()` only (no brms post-processing, 3.9). **DDM-5 Ebbinghaus:** all 8 chains in one mode (`lp__` -31,642 to -31,671, sd ~118). Population Rhat max 1.016 (`b_boundary_Intercept`, the only one above 1.01), min bulk ESS 734, divergent 0.18%, no draw at treedepth 10. elpd_loo -19,007 (SE 784), p_loo 11,079, 651 rows (0.21%) with Pareto k > 0.7. Prior check: 42 parameters, 0 conflicts, 3 tail flags, all `sds_ndt` (the flat-smooth artefact). **DDM-5 MullerLyer:** all 8 chains in one mode (`lp__` 39,674-39,710, sd ~123). Population Rhat max 1.008, min bulk ESS 1,271, divergent 0.03%, **treedepth 10 on every draw** (step ~0.006, half the Ebbinghaus one; `node_history.md`), which is presumably why its shards and its combine were slow. elpd_loo 52,712 (SE 838), p_loo 11,054, 500 rows (0.15%) with Pareto k > 0.7. Prior check: 0 conflicts, 2 tail flags, both `sds_ndt`. Fitlog `REPORT`s: cogmod 0.3.5 `6463109`, as `cc831`'s LNR shards. `2_modelcomparison.qmd` re-rendered with both the same day. DDM-5 now has the best ELPD on MullerLyer (LNR -2,244 ± 181 behind) and on Ebbinghaus (RDM stand-in -9,648 ± 281 behind). On VerticalHorizontal, LNR-6 leads, and the DDM-5 stanli stand-in is third. The qmd's "Best Model" section still plots LNR. 2026-11-15 (sacct): **both are fitted, combined, predicted and prior-checked by `cc831`**, nothing running. DDM-5 ML shards 2-4 finished 2026-11-06 12:52 to 2026-11-07 01:30 (75.7-79.9 h, all inside the wall). Combines 2026-11-09: Ebbinghaus 11668045 (44 min), MullerLyer 11668046 (2 h 46 min, almost 4x RDM ML's 42 min; why is not known here). Predicts 11669728-9 and priors 11669730-1 the same morning. Then 11669733-4 (2026-11-09 11:36), a `fit` of both models, every task done in 1-2 min on rtx-00: the shards already exist, so presumably they were reloaded rather than refitted, perhaps for their `REPORT` lines. **Not yet uploaded** to `dmm56`'s `models/combined/`, and no files or logs on the laptop, so whether either converged is not known here. 2026-11-06 09:49 (sacct): DDM-5 MullerLyer shard 1 finished 09:30 (75.3 h, rtx-02). Shards 2-4 were at 64-73 h. 2026-11-06 09:05 (sacct): **DDM-5 Ebbinghaus is fitted**, all 4 shards done 2026-11-04 09:18 to 2026-11-05 19:02 (41.5 h rtx-00, 58.2 h rtx-01, 62.1 / 73.9 h rtx-02). No combine job yet. **DDM-5 MullerLyer is running**, all 4 shards, started 2026-11-03 06:10-17:33: 2.6-3.1 days in, 4.9-5.4 days left to the wall, three of them on rtx-02. Their progress is not readable from `dmm56`. **Submitted by `cc831`** by 2026-11-02. At 15:37 all 8 tasks were `PENDING (Priority)`, waiting for a zen5 node. **Handed to `cc831` on 2026-11-01** (user's choice), to use its idle `long` quota rather than queue behind `dmm56`'s. cmdstanr because a second account has no stanli install (`dmm56`'s Lustre home is `drwx------`). DDM-5 is the family whose stanli speed-up is least certain: DDM-5 VH warmed up at ~70 s/it in stanli against 56-84 in cmdstanr (4.11). Instructions: `refit_colleagues.md` → "C: the two DDM-5 fits", which reaches `cc831` only once committed and pushed. So DDM-5 VH is stanli and DDM-5 ML/Ebb are cmdstanr; each model is on one sampler, which is what combine requires |
| `gam_lba_mullerlyer`, `gam_lba_ebbinghaus`, `gam_lba_verticalhorizontal`, `gam_rdm5_ebbinghaus` | colleague A (`oc236`) | 11596852 (LBA VH), 11596853 (RDM-5 Ebb), 11602751-2, 11624187 (LBA Ebb shard 3); combines 11647555 / 61 / 66 (LBA ML / Ebb / VH), 11624188 (RDM-5 Ebb) | 2026-11-17 (Oliver's files, `Downloads/igc_transfer`, delivered twice in byte-identical copies): **all four combined fits**, with prediction files (version 2), priors files (version 1), combine logs and fitlogs. Fit md5s: LBA ML `1eb6656c04a3c95b0561e90754b58156`, LBA Ebb `a95a675d5f13831f288626e26d1ce255`, LBA VH `c06b4ffc28b53a9f32a697f0c46b2768`, RDM-5 Ebb `80882aa6867c5924802e4cc3280de04c`. Every shard is cogmod 0.3.5 `eb4c6a3` and brms 2.21.0. Every prediction and priors file records its fit's size. Read on the laptop with `rstan` and `posterior` only (3.9). The predictions and priors were copied to the laptop's `analysis/models/` and the logs to `fitlogs/`. The 0.3.4 priors files `gam_lba_MullerLyer.rds`, `gam_lba_verticalhorizontal_VerticalHorizontal.rds` and `gam_rdm5_ebbinghaus_Ebbinghaus.rds` were moved to `priors/old_20261013/`. **Uploaded to `dmm56`'s `models/{combined,predictions,priors}/`** the same day, in one tar stream into `models/staging_oc236_20261117/`. All 12 md5s matched, then a no-clobber `mv`, and the emptied staging directory was removed. (In Git Bash, prefix the `ssh` with `MSYS_NO_PATHCONV=1`: otherwise a `VAR=/mnt/...` in the remote command is rewritten to a Windows path, and nothing arrives.) **RDM-5 Ebbinghaus converged again**, as on 0.3.4 (4.10 B). All 8 chains are in one mode (`lp__` -38,184 to -38,196, sd ~115). Population Rhat max 1.007 (`sd_Participant__poutlier_Intercept`), 0 of 42 above 1.01, bulk ESS min 1,198, `lp__` Rhat 1.004. Divergent 0.03%, treedepth 10 on 87.5% of draws, step 0.0053-0.0066. elpd_loo -25,548 (SE 823), p_loo 11,440, 376 rows with Pareto k > 0.7. That is ~3,100 above the RDM stanli stand-in and ~6,500 below DDM-5 (raw differences; the qmd computes their SEs). **All three LBA fits split into modes again** (4.10 B), each with 2-3 chains ~1,400-1,800 `lp__` below the rest. Every population summary mixes the modes. *MullerLyer:* {3,6} (shard 2 chain 1, shard 3 chain 2) sit at `lp__` ~37,185, against 38,532-38,573 for the other six. These are the 0.3.4 run's two modes (`driftone` intercept -4.1 against -6.4, `sigmaone` 1.94 against 2.61, `boundary` 0.38 against 0.57, `sigmabias` -0.03 against -0.40), but the majority now sits in the better one. Population Rhat max 1.58 (`b_sigmabias_Intercept`), 46 of 50 above 1.01, bulk ESS min 14, divergent 0.06%, treedepth 10 on 99.9% of draws. elpd_loo 52,594 (SE 849). *Ebbinghaus* (the first full LBA fit of it): {6,8} (shard 3 chain 2, shard 4 chain 2) sit at ~-34,310, against -32,518 to -32,549. The modes differ in `sigmabias` (intercept -1.30 against -2.05; first t2 term +0.53 against -1.5), in the `boundary` smooth and in the participant SDs, while `driftone` agrees (-8.4 to -8.7). Population Rhat max 1.73 (`sigmabias` t2 term 1), 48 of 50 above 1.01, bulk ESS min 12, no divergences, treedepth 10 on every draw. elpd_loo -18,568 (SE 793), a mixture that would rank above DDM-5's -19,007. *VerticalHorizontal:* four clusters. {1,3,4} and {2,5} share the top `lp__` level (-7,768 to -7,794) but differ on `sigmabias` (intercept -1.68 against -2.50), which is a ridge. {6,7} (shard 3 chain 2, shard 4 chain 1) sit ~1,670 lower, with `driftone` -3.8, `sigmabias` +0.44 and `boundary` 0.44. {8} sits ~1,680 lower, with `driftone` -5.4, `boundary` 1.09 and `ndt` -1.97. The top cluster has `driftone` -9.4. These are the 0.3.4 run's modes again (-9.8 / -5.5 / one chain at `sigmabias` +0.43). Population Rhat max 2.87 (`sigmabias` t2 term 1), bulk ESS min 9, divergent 0.08%, treedepth 10 on 75% of draws. elpd_loo 5,515 (SE 804). So the full LBA formula split on cogmod 0.3.3, 0.3.4 and 0.3.5, on every illusion. Under the 2026-10-13 decision (4.10 B), a replicated split is what calls for a simplified LBA as a new `models.R` entry. Which parameter to simplify (`sigmabias`, as `gam_rdm5r` does, or `sigmaone`, as 4.9 planned) is not decided. All three LBA fits **were added to `2_modelcomparison.qmd`** the same day, on the user's request ("with the new models in"). They are marked NOT CONVERGED, as LNR-6 ML and RDM-5 are. Their convergence verdict is "Poor" in every tab. On Ebbinghaus their mixed-mode ELPD ranks first, 439 ± 212 above DDM-5. The per-model figures (parameter curves, heatmaps) now take their width from the number of models, 1.5 in each with at least 9 in, because a seventh column cut off the panel titles. 2026-11-16 (sacct from 2026-11-12): no job from `oc236`, `asf25` or `cc831`. 2026-11-15 (sacct): no job from `oc236` since 2026-11-06, and the four models are still **not uploaded** to `dmm56`'s `models/combined/`. 2026-11-06 09:05 (sacct): **all three LBA models are combined, predicted and prior-checked**: combines 11647555 / 61 / 66 (MullerLyer, Ebbinghaus, VerticalHorizontal) 2026-11-03 23:22 to 2026-11-04 00:23, 49-60 min each. Predicts 11647556 / 63 / 67, priors 11647557 / 64 / 68 / 70 (VerticalHorizontal twice). Nothing running. None of `oc236`'s outputs, RDM-5 Ebbinghaus included, is in `dmm56`'s `models/combined/` yet, so whether `gam_lba` split into two modes again is not known here. 2026-10-31 11:05 (sacct): **all four are fitted.** LBA Ebbinghaus shard 4 finished 2026-10-28 09:22 (130.5 h, rtx-00), and the resubmitted shard 3 (11624187_3) 2026-10-29 05:55 (87.6 h, rtx-01). Only RDM-5 Ebbinghaus is combined (11624188, after an out-of-memory 11624121), predicted (11624189) and prior-checked (11624190), all 2026-10-25. No LBA combine job since the refit began. Nothing running. 2026-10-26 18:15 (sacct; their logs are not readable from `dmm56`): **LBA VerticalHorizontal, RDM-5 Ebbinghaus and LBA MullerLyer are fitted**, all 4 shards each. The last finished 2026-10-21 14:47, 2026-10-22 22:53 and 2026-10-25 20:14. LBA Ebbinghaus shards 1-2 finished 2026-10-26 (116 / 118 h). Shard 4 has been running 3.8 days (rtx-00). `oc236` cancelled shard 3 on 2026-10-25 14:18 after 94.8 h on rtx-02 and resubmitted it 23 s later as 11624187_3 (rtx-01, 1.2 days in). The reason is not known. 2026-10-20 08:50: LBA VerticalHorizontal shards 1-2 done (2026-10-19 18:10 / 22:07, 77.6 / 81.6 h on rtx-01), shards 3-4 still running. RDM-5 Ebbinghaus all 4 running (3.8 days in, rtx-00). LBA MullerLyer shards 1-2 running since 2026-10-19 ~18:10 / ~22:07 (rtx-01), 3-4 pending, and LBA Ebbinghaus pending (`QOSMaxCpuPerUserLimit`). 2026-10-19 13:00: RDM-5 Ebbinghaus and LBA VerticalHorizontal running since 2026-10-16 12:33 (3.0 days in, rtx-00/01), LBA MullerLyer and Ebbinghaus pending (`QOSMaxCpuPerUserLimit`, i.e. behind oc236's own cap) |
| `gam_lnr6_mullerlyer`, `gam_lnr6_ebbinghaus`, `gam_rdm5_verticalhorizontal`, `gam_lnr6_verticalhorizontal` | colleague B (`asf25`) | 11601935-8; LNR-6 MullerLyer shard 4 11662404_4, combine 11700771 | 2026-11-16 12:00 (Ana's files, OneDrive `Downloads/afc`): **LNR-6 MullerLyer is combined, predicted and prior-checked** by `asf25`, all four shards (combine 11700771, done 2026-11-16 11:10, loo 47.6 min; every shard cogmod 0.3.5 `eb4c6a3`). Uploaded to `dmm56`'s `models/{combined,predictions,priors}/` in one tar stream through a staging dir (md5 matched; fit md5 `a21198b7d5235b887a1f08c9893cfeb3`, 1,109,627,339 bytes). The prediction and priors files were copied to the laptop (both record that fit's size), and the combine log and shard 4's fitlog filed in `analysis/models/fitlogs/`. The pre-refit `priors/gam_lnr6_MullerLyer.rds` was moved to `priors/old_20261013/`. **LNR-6 MullerLyer did not converge: two `sigmabias` modes, 4:4** (4.10 B). Chains {1,5,6,7} (shard 1 chain 1, shard 3, shard 4 chain 1) against {2,3,4,8}: `b_Intercept` (`mu`) 0.98 against 1.18 with a within-chain SD of 0.015-0.03, `b_sigmabias_Intercept` -3.45 against -2.03, and the `mu`, `sigmabias` and `sigmazero` smooths split the same way. The chain means are the same in both halves of the draws, so no chain is drifting across. The two modes are nearly equal in density: `lp__` ~39,129 against ~39,176, a gap of under half an `lp__` SD (~127). That is the ridge case of 4.10 B (the pre-refit ML chain 3), and why the combine's 5-SD `lp__` check did not warn. Population Rhat max 1.74 (`b_Intercept`), 47 of 50 above 1.01, bulk ESS min 12, `lp__` Rhat 1.02, divergent 0.22%, treedepth limit on 76% of draws. elpd_loo 53,102 (SE 847), p_loo 14,882, 968 rows (0.3%) with Pareto k > 0.7. It mixes the two modes, but they predict almost alike: it is **the highest ELPD on MullerLyer**, +390 (SE 177) over DDM-5 and +2,634 (SE 81) over LNR. Priors (0.3.5): 3 conflict (`sigmabias` intercept and two smooth coefficients), 6 tail (`sds`). LNR-6 VH converged on the same refit, so whether the split happens depends on the illusion. Under the 2026-10-13 decision (4.10 B), a replicated split is what calls for the simplified variant (`sigmabias ~ 1 + (1 | Participant)`, as `gam_rdm5r` does for RDM-5); not decided for LNR-6 yet. Earlier on 2026-11-16 (sacct from 2026-11-12): no job from `asf25`, so still no four-shard combine of LNR-6 MullerLyer. 2026-11-15 (sacct): **LNR-6 MullerLyer shard 4 is fitted**: Ana reran it on `asf25`'s `verylong` as 11662404_4 (submitted 2026-11-06 12:09, done 2026-11-11 16:56, 124.8 h on rtx-01, against 192 h on rtx-02 without finishing). Ana also combined shards 1-3 (11662403, 2026-11-06, 38 min), but there is **no combine of all four shards** yet, so LNR-6 MullerLyer has no combined fit, predictions or priors. **LNR-6 Ebbinghaus shards 1-3 have not been rerun**, which is what the step-size rule below advises (shard 4 adapted to 2.6e-4 / 4.1e-4), so that model stays at 1 of 4 shards, with the 4.10 C adaptation failure. Nothing running on `asf25`. 2026-11-06 14:25: both VH fits **uploaded** to `dmm56`'s `models/combined/` (md5 matched; `dmm56`'s scripts matched the repo, so no push), **predicted** (11662497 / 11662498, 1.3-1.4 min, no warnings) and **prior-checked** (11662499, the other seven skipped as up to date). LNR-6 VH: 4 conflict, 7 tail. RDM-5 VH: 6 conflict, 4 tail, 1 weak data. Prediction and priors files pulled to the laptop. The pre-refit priors files of the two were moved to `priors/old_20261013/`. **LNR-6 VH converged**: all 8 chains in one mode (`lp__` -6,502 to -6,532), population Rhat max 1.012 (`b_ndt_Intercept`, the only one above 1.01), bulk ESS min 746, divergent 0.29%, treedepth limit on 25% of draws. elpd_loo 8,165 (SE 800), p_loo 13,501, 884 rows (0.28%) with Pareto k > 0.7. The pre-refit fit had split 4/4 (4.10 B). **RDM-5 VH did not converge**: chains 1 and 7 (shard 1 chain 1, shard 4 chain 1) sit ~500 below the other six (`lp__` -21,092 / -21,098 against -20,588 to -20,606). Population Rhat max 1.51 (`b_sigmabias_Intercept`), 27 of 42 above 1.01, bulk ESS min 15, treedepth limit on every draw. That is the same 6/2 split as RDM-5 MullerLyer on the refit (-1,650). Its elpd_loo -7,927 (SE 836) mixes the two modes. 2026-11-06 13:30 (Ana's files): the combined **RDM-5 VH and LNR-6 VH fits** (md5 `113caff67eb4e6f203ac3b6d88d6cc78`, `888b80c3e7fc712c564e8e0f98eff4b7`), on the laptop outside Dropbox and **not yet in `dmm56`'s `models/combined/`**, and the `./hpc log` of all four fit jobs, filed in `analysis/models/fitlogs/` (the two unfinished models as `gam_lnr6_mullerlyer_fitlog_11601935.txt` and `gam_lnr6_ebbinghaus_fitlog_11601936.txt`). **No prediction files, priors files or combine logs**, so whether the VH chains split is not known here. Every shard is cogmod 0.3.5 `eb4c6a3`. The logs answer the Ebbinghaus question: shard 4 is the **4.10 C adaptation failure** (adapted step 2.6e-4 / 4.1e-4, n_leapfrog 1018, treedepth 9.98, divergent 0.7%, max Rhat 3.04), as in the 0.3.3 LNR-6 Ebbinghaus and in `gam_lnr_ebbinghaus`. By the rule in the next entry (rerun only if the step is above ~1e-3), Ebbinghaus 1-3 are not worth rerunning. At the wall, Ebbinghaus shard 1 had chain 2 done and chain 1 at 1800/2500, shard 2 both chains at 2000, shard 3 both at 2400. MullerLyer shard 4 had chain 1 done and chain 2 at 2400/2500. `REPORT`s of the finished shards: LNR-6 MullerLyer 1-3 step 0.0027-0.0072, n_leapfrog 767-1021, divergent 0.1-0.4%, max Rhat 1.86 / 1.83 / 1.83. LNR-6 VH step 0.0046-0.0101, n_leapfrog 510-795, divergent 0.2-0.4%, max Rhat 1.83 / 1.14 / 1.15 / 1.22 (shards 1-4). RDM-5 VH step 0.0034-0.0047, n_leapfrog 1023 (treedepth 10 on every draw, as RDM-5 MullerLyer), divergent 0, max Rhat 1.83 / 1.03 / 1.03 / 1.84. That is RDM-5 MullerLyer's pattern (6.7), where the 1.85 shards had their chains in different modes, but a 1.83 is also the participant-level band of converged fits. The combine's per-chain `lp__` decides. 2026-11-06 (Ana, by message): the four timed-out LNR-6 shards were **72-96% done** at the wall, so each needs ~8.3-11 days at the rate it ran, and resubmitted unchanged on `long` they would time out again. `verylong` (30 days, 70 CPUs per user, the same 17 nodes including rtx-00-02, open to every group; checked 2026-11-06) takes all four at 16 CPUs each (64). `asf25` is not in `artemis_sussexneuro`. The rerun has to stay cmdstanr at 1500 + 1000: `combine_model.R` refuses mixed samplers and mixed run lengths, so neither stanli nor 1500 + 500 can fill the gaps. Submitted on `dmm56` as 11662389 (MullerLyer 4) and 11662390 (Ebbinghaus 1-3), `verylong`, cmdstanr, 1500 + 1000, after checking that `dmm56`'s cluster scripts matched the repo (md5) and that `models.R` and `data/` are unchanged since 2026-10-13; **cancelled ~11:05 before they started** (user: Ana reruns them on her own `verylong`, so the shards need no transfer and `dmm56` stays free). Asked of Ana: `./hpc log 11601936 | grep REPORT` for Ebbinghaus shard 4 first, and Ebbinghaus 1-3 only if its step sizes are above ~1e-3 (the 4.10 C failure shows as ~1e-4 and Rhat ~3); MullerLyer 4 now, `--array=4 --partition=verylong --time=16-00:00:00 --constraint=amd_zen5`; a combine of MullerLyer 1-3 now to see whether its chains split; and the RDM-5 VH and LNR-6 VH uploads. 2026-11-06 09:05 (sacct): **RDM-5 VerticalHorizontal and LNR-6 VerticalHorizontal are combined, predicted and prior-checked**, 2026-11-04 14:37 to 15:31 (11650071-8). Neither is in `dmm56`'s `models/combined/` yet. The four timed-out LNR-6 shards are still not resubmitted, and nothing is running. 2026-11-02 17:00 (sacct): unchanged since 2026-10-31. No job from `asf25` since 2026-10-30, nothing queued, and the four timed-out LNR-6 shards are not resubmitted. 2026-10-31 11:05 (sacct): **RDM-5 VerticalHorizontal and LNR-6 VerticalHorizontal are fitted**, all 4 shards each. RDM-5 VH shards 2-4 finished 2026-10-28 19:27 / 17:57 / 2026-10-30 05:05 (118.3 / 109.6 h rtx-02, 136.3 h rtx-00). LNR-6 VH finished 2026-10-27 22:13 to 2026-10-29 22:36 (79.3 h rtx-01, 104.6 / 129.8 h rtx-02, 122.1 h rtx-00). The four LNR-6 shards that timed out on 2026-10-24 (MullerLyer 4, Ebbinghaus 1-3) are **still not resubmitted**, and `asf25` has no combine job since the refit began. Nothing running. 2026-10-26 18:15 (sacct; their logs are not readable from `dmm56`): **four LNR-6 shards hit `long`'s 8-day wall on 2026-10-24** (`TIMEOUT`, nothing saved): MullerLyer shard 4 (rtx-02) and Ebbinghaus shards 1-3 (rtx-00, rtx-02, rtx-00). MullerLyer shards 1-2 finished just inside the wall (176 / 184 h, rtx-02), and Ebbinghaus shard 4 in 152 h (rtx-01). So LNR-6 MullerLyer has 3 of 4 shards and LNR-6 Ebbinghaus 1 of 4. Nothing has been resubmitted. Whether the timeouts are the 4.10 C adaptation failure, which made the old LNR-6 Ebbinghaus slow, is not known. RDM-5 VerticalHorizontal shard 1 finished 2026-10-25 14:00 (114 h, rtx-02). Its shards 2-4 have been running 2.2-2.9 days. LNR-6 VerticalHorizontal has all 4 shards running, 2.0-2.2 days in (rtx-00/01/02). 2026-10-20 08:50: still unchanged, nothing finished; LNR-6 MullerLyer 3.8 days in, LNR-6 VH and RDM-5 VH pending. 2026-10-19 13:00: unchanged, LNR-6 MullerLyer (rtx-02) and Ebbinghaus running, the rest pending. 2026-10-18 08:00: LNR-6 MullerLyer running since 2026-10-16 ~13:00. LNR-6 Ebbinghaus shards 1-2 since then, shard 3 since ~18:40, shard 4 only since 2026-10-18 06:31 (rtx-01), so that model ends ~1.7 days after its siblings. RDM-5 VH and LNR-6 VH pending (`QOSMaxCpuPerUserLimit`) |

Update the table as things move, and add a `node_history.md` row for every
shard that finishes. The colleagues send each model's combined fit,
prediction file, priors file and `./hpc log` output. Upload the fit to
`dmm56`'s `models/combined/` (md5-checked) so that `./hpc priors` and
`mixing_participants.R` see every model in one place.

### 6.6 stanli against cmdstanr on `gam_lnr_mullerlyer` (2026-10-17)

**The question: is stanli faster at full data?** If it is, the remaining fits
move to it. cogmod's `benchmarks/stanli/README.md` (stanli 0.21.0) measured
0.53-0.75x cmdstanr's wall time on simulated multilevel race models, with the
DDM-4 still at 1.11x. Those were 10 participants x 100 trials, 4 chains on 4
whole cores and no threads within a chain. Two things it did not test decide
our case. One is `reduce_sum` threading. The other is our N: its cost per
trial grew with N (0.50x to 0.80x CmdStan from 1,000 to 10,000 trials), and
here it is 2,202 participants and ~320,000 trials.

**Design: the same fit twice, only the sampler differs.** Both arms use the
same model, data, priors and `cogmod_inits()`, with 4 shards x 2 chains x 8
threads and 1500 + 1000. Both run on `sussexneuro`, pinned to zen5, submitted
minutes apart. `IGC_BACKEND=stanli` (`fit_model.R`, "Backend") builds the
program that the production brms 2.21.0 writes, through `brm(empty = TRUE)`.
It samples that program in stanli 0.21.0, loaded alone from the stanli
benchmark's library (`cogmod_stanli/R_libs`, which also holds a brms 2.23.1
that must not load). The draws come back through `as_stanfit(exclude =
brms:::exclude_pars(m))` and `rename_pars()`, as `brm()` does after sampling.
The shards go in `models_stanli/`, under jobs and logs named
`igc_fit_gam_lnr_mullerlyer_stanli`. Every `./hpc` command takes
`IGC_BACKEND=stanli`.

**Smoke test** (`smoke_stanli_20261017/`: 30 participants, 300 + 200, `short`,
general VMs): both arms ran, ~5.5 min per shard. stanli kept brms's
`reduce_sum` as a threaded reduction (`retained: 1`, no fallback). Without
`exclude` the stanli shard carried the `z_`/`zs_` latents (621 parameters
against 336); with it, 336 in both. VM timings are noise.

| arm | job | notes |
| --- | --- | --- |
| cmdstanr | 11603736 | a production fit, in `models/` |
| stanli | 11603743 | `models_stanli/`; `--mem=64G`, since its memory at full data is unmeasured |
| combine test, stanli smoke shards | 11603747, 11603750 | 11603747 failed: `as_stanfit()` returns a `stanli_stanfit`, stanli's subclass of `stanfit`, and `readRDS()` cannot restore it without stanli. That would also break predictions and the laptop's qmds. Now `fit_model.R` saves a plain `stanfit` (`as(..., "stanfit", strict = TRUE)`: same slots; rhat, `combine_models()`, WAIC and `posterior_predict()` work on it without stanli). `combine_model.R` converts the old class on read, and 11603750 passed. The shards of 11603743 started before the fix, so they will be the old class until combined |

**What to compare** once both finish:
- wall time per shard, and each chain's warmup and sampling time (the
  `REPORT` lines);
- ms per leapfrog (sampling time / leapfrogs) and ESS per hour on the
  combined fits;
- whether the two posteriors agree.

**Caveats:**
- `--cpus-per-task=16` is 8 cores x 2 hardware threads. The README's "Two
  chains per core" found that SMT costs stanli more than CmdStan. If stanli
  loses narrowly, try `--hint=nomultithread` before ruling it out.
- The nodes are shared with other users, and there are only 4 shards per
  arm.

Both arms started at 12:27, all 8 shards at once on rtx-00 and rtx-02. By
~12:50 every chain was sampling. Memory per task (2 chains) at the start of
warmup: stanli 10.2-10.6 GB, cmdstanr 7.2-8.2 GB.

**Node placement confounds the comparison.** All four cmdstanr shards are on
rtx-02, while stanli has shards 1-2 on rtx-02 and 3-4 on rtx-00. On
2026-10-18 at 08:00 (19.5 h in), every chain on rtx-02 was at 300-400 / 2500
in either arm, and stanli's two rtx-00 shards were at 600. So rtx-02 is the
slow node so far, and the backends are level on it. Compare shards on the
same node, and divide the `REPORT` times by leapfrogs.

Progress: `./hpc progress gam_lnr_mullerlyer` and `IGC_BACKEND=stanli ./hpc
progress gam_lnr_mullerlyer`. stanli writes no CSVs, so its progress shows
iterations but no step sizes. `IGC_BACKEND=stanli ./hpc pull` copies into
`analysis/models_stanli/` (gitignored), never into `analysis/models/`.

2026-10-20 08:45 (68 h in): stanli shards 1 (rtx-02, 64.8 h) and 4 (rtx-00,
64.0 h) done. No cmdstanr shard was done yet: on rtx-02 they were at
1500-2200 / 2500. cmdstanr shard 1 sampled at tree depth 10, the others at 9.

**Combining this run needs the 0.21.0 library.** Since 2026-10-20 `./hpc`
points `IGC_STANLI_LIB` at 0.22.2 (6.7). These shards are the old
`stanli_stanfit` class, and they are stamped 0.21.0, so combine them with
`IGC_BACKEND=stanli IGC_STANLI_LIB=/mnt/lustre/users/psych/dmm56/cogmod_stanli/R_libs ./hpc combine gam_lnr_mullerlyer`.

**The 0.21.0 runtime was deleted by the 0.22.2 install, and that is what
killed shard 2.** `stanli_install()` (0.21.0 and 0.22.2 alike) downloads its
release's runtime into `~/.cache/R/stanli/v<release>/` and then deletes
every *other* release's directory there as stale. The 0.22.2 install job
(11611997, 2026-10-20 14:03:03-14:03:23) therefore removed `v0.21.0/`. The
cache directory's mtime is 14:03, and only `v0.22.2/` is left. Two things
followed:
- Shard 2 of 11603743 was running at the time, with that `libstanli.so`
  mapped. `~` is NFS, so once the file was gone, a page of it that had to be
  read again could not be. That is very likely the bus error ("non-existent
  physical address", inside `sample_model()`) that killed the shard 28 h
  later, at 2400/2500. Shard 3 was also running then, and finished at 22:46
  without hitting it.
- The 2026-10-23 resubmission (11619556) loaded 0.21.0, found no runtime,
  and stopped after 15 s.

**Fix (2026-10-24):** the v0.21.0 Linux runtime asset was downloaded straight
from the release, sha256-checked against the digest GitHub lists, and
unpacked into `cogmod_stanli/runtime_v0.21.0/`, outside the cache. Nothing
there is ever touched by `stanli_install()`. `./hpc` passes
`IGC_STANLI_RUNTIME` to the job as `STANLI_RUNTIME`, which stanli reads before
the cache. `runtime_v0.21.0/check.sh` ran on rtx-01 (11623605): 0.21.0 loads
that runtime, it is thread safe, and a toy model's gradient is right. Shard 2
was resubmitted as 11623606, with the same settings as before:

```bash
IGC_BACKEND=stanli IGC_STANLI_LIB=/mnt/lustre/users/psych/dmm56/cogmod_stanli/R_libs \
IGC_STANLI_RUNTIME=/mnt/lustre/users/psych/dmm56/cogmod_stanli/runtime_v0.21.0/libstanli.so \
./hpc fit gam_lnr_mullerlyer --array=2 --partition=sussexneuro \
  --constraint=amd_zen5 --mem=64G --time=14-00:00:00
```

11623606 finished 2026-10-27 04:42 (58.8 h, rtx-02), so all four shards are
there. They were combined on 2026-10-28 (11629256) with the 0.21.0 library
and its runtime, as above but `combine` instead of `fit` and without the
sbatch arguments, and predicted behind it (11629257). **Combined** in 33.2
min: all 8 chains are in one mode (`lp__` 38,766-38,808, sd ~117), the same
level as the cmdstanr arm's (38,764-38,806). elpd_loo 50,459 (SE 849) and
p_loo 13,217, against cmdstanr's 50,468 and 13,215: 8.6 apart, within the
Monte Carlo error of the two (~10). 950 rows have Pareto k > 0.7.
**Predicted** in 1.2 min. `2_modelcomparison.qmd`'s first section compares
the two arms.

**Never run `stanli_install()` while any stanli job is running.** The 0.22.2
shards (6.7, 6.8) load `~/.cache/R/stanli/v0.22.2/libstanli.so`, and
installing any other release would delete it under them. A new release goes
into a directory of its own outside the cache, as above, and is used through
`IGC_STANLI_RUNTIME`. Do not fetch it with `stanli_install()`.

### 6.7 stanli 0.22.2 against cmdstanr on `gam_rdm5_mullerlyer` (2026-10-20)

**The second sampler test, on a slow-family model.** The user asked for it on
2026-10-20. It is the same design as 6.6: the same model, data, priors and
inits, 4 shards x 2 chains x 8 threads, and 1500 + 1000. Both arms run on
`sussexneuro`, pinned to zen5, with `--time=14-00:00:00`. The stanli arm has
`--mem=64G`. It is also the resubmission of the `gam_rdm5_mullerlyer` lost
on 2026-10-14 (6.5), and the cmdstanr arm is the production fit.

**Why 0.22.2.** It is the release of 2026-10-20. 0.22.0 cut the per-gradient
cost of models that run Stan Math autodiff inside their functions (the brms
DDM-4 program of stanli#455: 1.25-1.37x faster than 0.21.0). 0.22.2 makes
`cm_invgaussian`, the race of Wald accumulators, about 1.9x faster per
gradient. It runs only the branch that each iteration takes in loops with a
very large body. 0.22.0 also moved the C API to ABI 2. An R package from
before 0.22.0 refuses the new runtime, but runtimes are cached per release
(`~/.cache/R/stanli/v<version>/`), so 0.21.0 is unaffected. The R functions
that `fit_model.R` calls have the same signatures in both releases.

**Installed in a library of its own**, `cogmod_stanli/R_libs_0.22.2` (only
stanli; its imports are base R). Installing over the benchmark's
`cogmod_stanli/R_libs` would have replaced the 0.21.0 package files under the
two stanli LNR shards still running. Those shards load the rest of the
package from those files when they save. The install script, the tarball
(sha256 checked against the release) and a portable Makevars
(`-march=x86-64-v3`, the SIGILL fix of cogmod's `benchmarks/stanli/hpc/run.sh`)
are in `cogmod_stanli/src_0.22.2/` and `Makevars_0.22.2.portable`. Install job
11611997: thread safe, a toy model's gradient correct, and rstan 2.32.6 and
brms 2.21.0 resolved from the shared library. `./hpc` now defaults
`IGC_STANLI_LIB` to it. `fit_model.R` refuses to reuse a shard from another
sampler or stanli version, and `combine_model.R` refuses to mix them.

**Smoke test** (30 participants, 300 + 200, `short`, 2 shards per arm):
cmdstanr 11611998 (`smoke_rdm5_20261020_cmdstanr/`), stanli 11611999
(`smoke_rdm5_20261020_stanli/`). Both arms ran clean:
- step 0.029-0.036, 126-155 leapfrogs, 1 divergent transition in total
  (cmdstanr), and 335 parameters in both arms;
- stanli kept `reduce_sum` threaded (`retained: 1`, no fallbacks);
- the 43 population-level and `sd`/`sds` parameters agree, with a
  difference in means of at most 0.26 posterior SDs (median 0.06; the
  comparison script is `smoke_rdm5_20261020_stanli/compare_smoke.R`).

Per chain on the same node (a40-02), stanli took 391-423 s of warmup and 67-87
s of sampling. cmdstanr took 735-768 s and 134-166 s, about **0.53x**. On
a40-03, stanli's shard 2 took 552-557 s and 94-98 s. At 30 participants that
is the reverse of the LNR test, where the backends were level per node at
full data (6.6).

| arm | job | nodes at start |
| --- | --- | --- |
| cmdstanr | 11612026 | shards 1-3 rtx-02, shard 4 rtx-00 |
| stanli 0.22.2 | 11612031 | shards 1-4 rtx-00 |

Both arms started at once, 2026-10-20 ~15:35. **Compare the same node**:
cmdstanr shard 4 against the four stanli shards on rtx-00. rtx-02 was the slow
node in 6.6. The 2026-10-13 projection for RDM-5 at 1500 + 1000 in cmdstanr is
4.4 days per shard (5.8 for the slowest chain, 4.11).

Progress: `./hpc progress gam_rdm5_mullerlyer` and `IGC_BACKEND=stanli ./hpc
progress gam_rdm5_mullerlyer`.

2026-10-24 (99 h in): on rtx-00, stanli's four shards were at 1600-2000 /
2500, and cmdstanr shard 4 at 1300. cmdstanr's rtx-02 shards were at 1000-1700.
cmdstanr shard 3 was the only shard sampling with CSVs to read: step
0.0027 / 0.0038, tree depth 10 in both chains, no divergences, and
**`lp__` 27,306 against 25,662** (sd ~110), so the two chains are in
different modes after ~220 draws. That is the same split as the old
generation's RDM-5 on MullerLyer.

2026-10-26 (147 h in): **the stanli arm is done.** All four shards finished
on rtx-00 in 127.5-147.8 h (2026-10-25 21:52 to 2026-10-26 18:11). Every
chain ran at step 0.0024-0.0032 and tree depth 10.00 (n_leapfrog 1023), with
no divergences. Max Rhat per shard is 1.04-1.07, so both chains of each shard
agree. Whether all eight are in one mode needs the combine. cmdstanr shard 3
finished at 17:12 (146.8 h, rtx-02) with max Rhat 1.85, which is the split
above. cmdstanr shards 1, 2 (rtx-02) and 4 (rtx-00) are at 1700-1800 / 2500,
~2.4-2.9 days to go. **Shard 4's chain 1 is now in the low mode too**
(`lp__` 25,595 against 27,304 for its sibling, sd ~115). Shards 1 and 2 have
all four chains at 27,304-27,333. So far, 2 of the 8 cmdstanr chains are in
the low mode. On rtx-00, stanli ran all 2500 iterations in 5.3-6.2 days,
while cmdstanr shard 4 had reached only 1700-1800 after 6.2 days.

The stanli arm's **combine** (11625850, `general`, 320G, into
`models_stanli/combined/`) and **predict** (11625852,
`--dependency=afterok:11625850`) were submitted on 2026-10-26 at ~18:40. The
combine's chain table answers whether stanli's eight chains share one mode.

**They do not** (combined 2026-10-26, 71 min; predicted 1.0 min). Shards 1
and 3 have both chains at `lp__` 25,625-25,661, and shards 2 and 4 both at
27,323-27,337. So it is four chains against four, and each shard's two chains
agree, which is why the per-shard Rhat was 1.04-1.07. Population Rhat max
1.72 (`b_Intercept`), lp__ 1.71, min bulk ESS 12. elpd_loo 38,298 (SE 895),
p_loo 13,531, 434 rows with Pareto k > 0.7. The cmdstanr arm has the same two
levels (2 of its 8 chains low so far). So the two modes are a property of the
RDM-5 posterior, not of either sampler. It is the old generation's split
(4.10), and the faster sampler only reaches it sooner. Re-predicted 2026-10-28
(11629266) after `compute_efficiency()` learned to read a stanli fit's threads
from `m$threads` (its `stan_args` have none, so `Threads` had been `NA`). In
`2_modelcomparison.qmd` this fit stands in for `gam_rdm5_mullerlyer` until the
cmdstanr arm is combined. 2026-10-28: cmdstanr shard 1 finished 11:01 (188.6
h), and shards 2 and 4 have run 8.1 days of their 14.

### 6.8 stanli 0.22.2 against cmdstanr on `gam_ddm4_mullerlyer` (2026-10-22)

**The third sampler test, so each family has one**: LNR (6.6), RDM (6.7) and
now DDM. The user asked for it on 2026-10-22. It uses the same design as 6.6
and 6.7: same model, data, priors and inits, 4 shards x 2 chains x 8 threads,
1500 + 1000, pinned to zen5. The DDM-4 is the case that stanli 0.22.0 targeted
(stanli#455, 1.25-1.37x faster than 0.21.0 per gradient), and the one where
the 0.21.0 benchmark had stanli at 1.11x cmdstanr's time. The cmdstanr arm is
the production fit of `gam_ddm4_mullerlyer`.

**Both arms are on `long`, not `sussexneuro`.** `dmm56` already held 144 of
`sussexneuro`'s 256-CPU group quota with the 6.6 and 6.7 arms. On `long` it
held nothing, and the two arms are 8 x 16 CPUs, exactly `long`'s
per-user ceiling (4.2). `--time=8-00:00:00` is `long`'s maximum (3.7). DDM-4
shards took 42-72 h at full data (`node_history.md`). The stanli arm has
`--mem=64G`, as in 6.6 and 6.7. There was no smoke test this time: the
DDM-4 program is what 0.22.0 was tested on, and the 0.22.2 install passed
its checks on the RDM-5 (6.7).

| arm | job | submitted |
| --- | --- | --- |
| cmdstanr | 11615774 | 2026-10-22; shards 1-2 rtx-00, 3 rtx-02, 4 rtx-01 |
| stanli 0.22.2 | 11615777 | 2026-10-22; shards 1-2 rtx-00, 3 rtx-02, 4 rtx-01 |

The arms did not start together: on 2026-10-24 cmdstanr's shards had run
55-56 h and stanli's 41-49 h. At that point, on rtx-01, stanli shard 4 was at
2000-2200 / 2500 after 41 h and cmdstanr shard 4 at 1000-1100 after 55 h. On
rtx-00 the two arms were closer (stanli 1400-1700 after 48-49 h, cmdstanr
1000-1800 after 56 h). On rtx-02 they were level per hour, and slow: cmdstanr
shard 3 was at 700 / 2500, and stanli shard 3 at 500. Both rtx-02 shards then
projected (linearly, from warmup) slightly past `long`'s 8-day limit: 5.9 days
to go against 5.7 left (cmdstanr) and 7.3 against 6.2 (stanli).

As in 6.6, compare shards on the same node, per leapfrog.

Progress: `./hpc progress gam_ddm4_mullerlyer` and `IGC_BACKEND=stanli ./hpc
progress gam_ddm4_mullerlyer`.

2026-10-26 18:15: stanli shards 1 and 2 (rtx-00) finished in 74.8 / 80.0 h,
and stanli shard 4 (rtx-01) in 48.6 h. cmdstanr shard 2 (rtx-00) finished in
83.2 h. All four ran at step 0.010-0.012, tree depth ~9 (n_leapfrog 509-511),
divergent 0-0.6%, max Rhat 1.43-1.83 per shard (the DDM-4 band, 6.5). On the
same node, cmdstanr shard 1 (rtx-00) was at 2000-2100 / 2500 after 104.6 h,
~1.1 days to go. cmdstanr shard 4 (rtx-01) was at 1900-2000 after 103.6 h,
~1.4 days to go. **Both rtx-02 shards still project past the 8-day wall.**
cmdstanr shard 3 has chain 1 at 2200 and chain 2 at 1300 / 2500, still in
warmup: ~4.0 days to go against 3.7 left (wall 2026-10-30 10:35 UTC). stanli
shard 3 is at 1100-1200: ~4.9 days to go against 4.2 left (wall 2026-10-30
22:16). Four of `asf25`'s LNR-6 shards on rtx-00 and rtx-02 hit that wall on
2026-10-24 (6.5).

2026-10-28 15:40: **the stanli arm is done.** Shard 3 (rtx-02) finished
2026-10-27 21:22 after 119.1 h, inside the wall after all. Its combine
(11629253, `general`, 320G) and predict (11629255,
`--dependency=afterok:11629253`) were submitted, into `models_stanli/`. The
cmdstanr arm has shards 1 (2026-10-27 18:28, 128.9 h), 2 and 4 (2026-10-28
02:06, 135.4 h). Shard 3 (rtx-02) has chain 1 finished (480,353 s) and chain 2
at 2000 / 2500 in sampling at 14:01 UTC. At the rate since chain 1 finished
(~30 iterations/h) it ends ~2026-10-29 06:00 UTC, and at the sibling shards'
sampling rate (~16/h) ~21:00. Either way that is before the wall (2026-10-30
10:35). Shards 1 and 4 report max Rhat 1.83 per shard, the DDM-4 band. Until
the cmdstanr arm is combined, `2_modelcomparison.qmd` uses the stanli fit as
its stand-in. **Combined** in 23.7 min: all 8 chains are in one mode (`lp__`
24,016-24,043, sd ~107). elpd_loo 33,169 (SE 888), p_loo 12,030, 1,008 rows
(0.3%) with Pareto k > 0.7. **Predicted** in 1.1 min.

### 6.9 What the three sampler tests say (2026-10-31)

Both arms of all three tests were combined and predicted by 2026-10-31, the
cmdstanr arms of the RDM-5 and DDM-4 last (11639134-7). The comparison is the
first section of `2_modelcomparison.qmd`. The numbers below come from the
prediction files. The ELPD difference is paired by trial. The Monte Carlo SE
is that of the difference, from each trial's own MCSE. The curve gap is the
stanli minus cmdstanr prediction of a parameter along illusion strength, in
posterior SDs of the cmdstanr fit, over the whole grid.

| model | ELPD, stanli − cmdstanr | MC SE of the difference | curve gap, max (median) | `lp__` levels | per-chain hours, median (stanli / cmdstanr) | bulk ESS per sampling hour |
| --- | --- | --- | --- | --- | --- | --- |
| LNR (stanli 0.21.0) | −8.6 ± 10.5 | 9.9 | 0.16 (≤ 0.05) SD | one mode in both, 38,756-38,808 | 60.9 / 85.0 (0.72x) | 11.0 / 7.0 |
| DDM-4 (0.22.2) | +11.2 ± 11.8 | 9.6 | 0.13 (≤ 0.06) SD | one mode in both, 24,009-24,043 | 74.4 / 130.1 (0.57x) | 23.2 / 11.4 |
| RDM-5 (0.22.2) | −475.6 ± 17.1 | 23.3 | 0.58 (0.31-0.57) SD | the same two modes in both: 27,304-27,337 and 25,625-25,661 | 137.3 / 204.9 (0.67x) | 2.8 / 2.3 |

**Where the posterior has one mode, the two samplers agree.** On the LNR and
the DDM-4, the ELPDs are within 1.2 Monte Carlo SEs of each other, every
parameter curve is within 0.16 posterior SD, the posterior SDs themselves
match (ratio 0.98-1.01), and every chain of both samplers sits at the same
`lp__` level. That is what two runs of one sampler would give. stanli's
population Rhat and minimum ESS are comparable: better on the DDM-4 (Rhat
1.012 against 1.034, min bulk ESS 549 against 337) and a little worse on the
LNR (1.030 against 1.022, 344 against 553).

**The RDM-5 difference is the mode split, not the sampler.** Both samplers
find the same two modes at the same two `lp__` levels. cmdstanr put 6 of its
8 chains in the high one and stanli 4, so the pooled posteriors are different
mixtures of the same two components. That moves the ELPD by 476 and the
curves by up to 0.58 SD, and makes stanli's posterior SDs 6-16% wider. Neither
fit is a valid posterior summary (4.10 B). The direct check would be per mode:
the high-mode chains of both arms against each other, and the low-mode chains
likewise. The prediction files are pooled over chains and cannot show this,
so that check would need the two combined fits.

**Speed.** On wall clock per chain stanli took 0.57-0.72x cmdstanr's time,
and it had 1.2-2x the bulk ESS per sampling hour. The node confound (6.6)
still applies, but every same-node pair in `node_history.md` points the same
way. The LNR test ran stanli 0.21.0, and the other two 0.22.2. `./hpc` now
uses 0.25.0 (6.10).

### 6.10 stanli 0.25.0, and the first fits in stanli only (2026-10-31)

On 2026-10-31 the user asked for the latest stanli and then for the next two
models "directly ... in stanli only, no smoke test".

**What 0.25.0 changes for this project.** The release is from 2026-10-29. The
developers' reply on stanli#455 (2026-10-30) puts the Linux DDM-4 gap down to
a call on every access to Stan Math's thread-local autodiff stack. 0.22.0
(#470) fixed that, and 0.22.2 already had the fix. Their per-gradient ratios
for the LNR, LBA and RDM are flat from 0.21.0 to main. So 0.25.0 should not be
much faster than 0.22.2 here. What it adds are correctness fixes:
- integer division was promoted to real, which "could produce incorrect log
  densities" (0.24.0, #498);
- in-place writes could change values that a retained loop had already read
  (0.25.0, #508);
- 2-D int arrays written by rows were read wrongly (#523).
None of these touched the three tested programs: their `lp__` levels matched
cmdstanr's (6.9). The developers have not run the DDM-5 (or the LNR-6 or
DDM-7) programs.

**The R side is unchanged for `fit_model.R`.** Checked in the 0.25.0 source
against what `fit_model.R` calls: `stanli_model()`, `unconstrain(partial =)`,
`sample_model()` with every argument it passes, `as_stanfit(exclude =)`,
`get_elapsed_time()` and `$model$reduce_sum_count` all keep their
signatures. As in 0.22.2, `as_stanfit()` keeps the live model in `.MISC`, and
`methods::as(..., "stanfit", strict = TRUE)` keeps that `.MISC` as it did.
0.24.0 added `plain = TRUE`, which would drop it. That is not used, so the
shards are built exactly as before.

**Installed** like 0.22.2 (6.7), except that the runtime never goes through
the cache:
- Release assets fetched on the login node into `cogmod_stanli/src_0.25.0/`,
  sha256 checked against GitHub's digests (`SHA256SUMS` there).
- The linux-x86_64 runtime unpacked into `cogmod_stanli/runtime_v0.25.0/`.
- The package installed into `cogmod_stanli/R_libs_0.25.0` with
  `-march=x86-64-v3` by `src_0.25.0/install_stanli_0.25.0.sh` (job 11639226,
  rtx-01, 20 s).
- `stanli_install()` was never called.

The check in the same job:
- 0.25.0 loads `runtime_v0.25.0/libstanli.so` through `STANLI_RUNTIME`, is
  thread safe, and gets a toy model's gradient exactly;
- rstan 2.32.6 and brms 2.21.0 resolve from the shared library;
- it **reads a 0.21.0 `stanli_stanfit` shard** of the LNR test and turns it
  into a plain `stanfit` (`lp__` mean 38,787, that test's level). So
  re-combining the LNR test needs no old library.

`./hpc` defaults `IGC_STANLI_LIB` to `R_libs_0.25.0` and `IGC_STANLI_RUNTIME`
to `runtime_v0.25.0/libstanli.so`. Every stanli job now gets `STANLI_RUNTIME`,
not only those that set it.

**Submitted** in stanli only (README → "Fitting in stanli"), both on `long`
with `--constraint=amd_zen5 --mem=64G --time=8-00:00:00`, into
`models_stanli/`:

| model | job | cmdstanr projection per shard (4.11) |
| --- | --- | --- |
| `gam_ddm5_verticalhorizontal` | 11639227 | 1.2-2.5 days, slowest chain up to ~4.4 |
| `gam_rdm_ebbinghaus` | 11639228 | the same band |

At 0.57-0.72x (6.9), both should finish well inside the 8 days. In
`2_modelcomparison.qmd` a stanli fit without a cmdstanr twin shows as
"stanli (stand-in)". That label dates from when stanli fits were only tests.
DDM-5 VH started at 12:44 on rtx-00 (all 4 shards) and reached warmup at
~12:55: 0.25.0 loaded from `R_libs_0.25.0`, on the runtime that
`STANLI_RUNTIME` points to, since no other copy of it exists. RDM Ebbinghaus
was `PENDING (Priority)` at 13:15, waiting for zen5. Its shards started
between 13:34 and 17:45, on rtx-01 (1-3) and rtx-00 (4). The first
`./hpc progress` ETAs were inflated by the slow start of warmup: DDM-5 VH
projected ~6 days at iteration 100-200 (18:42). By 2026-11-01 08:00 it was at
900-1000 / 2500 after 19.3 h, ~1.2-1.4 days to go. RDM Ebbinghaus was at
700-1300 / 2500, 0.5-1.9 days to go.

**The older stanli installs were removed** on 2026-10-31 at 13:15, at the
user's suggestion ("unless we still need them"), once both 0.25.0 fits were
submitted. Removed:
- 0.21.0: `cogmod_stanli/R_libs` (the benchmark's library: stanli 0.21.0,
  brms 2.23.1, loo, posterior), `stanli_0.21.0.tar.gz`, `Makevars.portable`
  and `runtime_v0.21.0/`;
- 0.22.2: `R_libs_0.22.2`, `src_0.22.2/`, `Makevars_0.22.2.portable` and
  `~/.cache/R/stanli/v0.22.2`;
- 111 MB in all.

Nothing needs them any more:
- every combined stanli fit (`models_stanli/combined/`) is a plain `stanfit`,
  and so is every shard saved since 11603743;
- 0.25.0 reads that job's three `stanli_stanfit` shards (above), so the LNR
  test can still be re-combined;
- the qmd reads only prediction files.

Rerunning a test on an old version would mean reinstalling it from the GitHub
release, as above. The cogmod benchmark's scripts and `results/` were left in
`cogmod_stanli/`; its `install.R` would rebuild its own library. The warnings
in 6.6 about `~/.cache/R/stanli/v0.22.2` now concern nothing that exists, but
the rule stands: never call `stanli_install()`.

### 6.11 Back to cmdstanr for every fit, and `gam_rdm5r` (2026-11-15)

**Every production fit is cmdstanr again** (user's decision, 2026-11-15). This
reverses the 6.10 decision for new fits. By 2026-11-15, four production models
existed only in stanli: `gam_ddm5_verticalhorizontal` and the three
`gam_rdm_*`. The other 17 were cmdstanr, the colleagues' fits included. 6.9
shows that the two samplers agree wherever the posterior has one mode, and all
four stanli fits did. So the refit does not change any result. It buys one
sampler in the paper's Methods, a DDM-5 family no longer split between
samplers, and CmdStan CSVs, which `./hpc progress` reads for step sizes and
`lp__` mid-run. The cost is 16 shards on `dmm56`'s `long` quota, which was idle.

- **Refits**, cmdstanr, `long`, zen5, 32G, `long`'s 8 days, into `models/`.
  They were submitted slowest model first, so as not to end on a long second
  wave: `gam_rdm_mullerlyer` 11698239, `gam_rdm_verticalhorizontal` 11698240,
  `gam_ddm5_verticalhorizontal` 11698241 and `gam_rdm_ebbinghaus` 11698242.
  Expected per shard (from 6.9's 0.57-0.72x ratio): RDM ML 63-129 h, RDM VH
  ~70-85 h, RDM Ebbinghaus 48-89 h, DDM-5 VH ~40-80 h (`cc831`'s cmdstanr
  DDM-5 shards). The `long` cap runs 8 tasks at a time, so the last two models
  wait for the first two. That makes about 7-10 days in all. RDM ML on rtx-02
  is the one shard at risk of the 8-day wall.
- The stanli fits stay in `models_stanli/` until their cmdstanr twins are
  combined. Then `2_modelcomparison.qmd` and the laptop's `models/priors/`
  switch from the stanli stand-ins to the cmdstanr files.

**`gam_rdm5r`**, the 4.10 B option 1 variant: `gam_rdm5` with `sigmabias ~ 1 +
(1 | Participant)`. On the 2026-10-13 refit, `gam_rdm5` split 6:2 on both
MullerLyer (6.5) and VerticalHorizontal. By the 2026-10-13 decision, that is
the trigger for a simplified variant. It is fitted on all three illusions so
that the family has one formula. It is cmdstanr like everything else, on
`sussexneuro` with `--time=14-00:00:00`, because `gam_rdm5`'s cmdstanr shards
ran 110-231 h (`node_history.md`), past `long`'s wall. 12 tasks x 16 CPUs is
192 of the group's 256, and others were using 12 at submission.

Its first smoke test (11698226, cmdstanr, and 11698228, stanli; 30
participants, `short`) failed in 25 s: `b_sigmabias ~ normal(0, 2)` does not
correspond to any model parameter. `fit_model.R` gave the blanket slope prior
(5.7) to every dpar without a cogmod slope prior. An intercept-only dpar has
no `b` row in the prior table, and brms rejects a prior on a `b` that does not
exist. The loop now skips such a dpar. That is a no-op for every other model:
checked on the laptop for `gam_rdm5`, `gam_ddm4`, `gam_lnr` and `gam_lba`, an
identical prior table to the old loop, and `validate_prior()` passes for all
five. Resubmitted as 11698234 (cmdstanr, 2 shards, 300 + 200, a40-11): clean.
Step 0.031-0.036, n_leapfrog 128-129 (treedepth 7), no divergences, max Rhat
1.05, 308 parameters, 12-16 min. That is the same picture as the RDM-5 smoke
tests above.

**Submitted 2026-11-15 ~13:05**, cmdstanr, 1500 + 1000, `sussexneuro`, zen5,
32G, 14 days, into `models/`: `gam_rdm5r_mullerlyer` 11698290,
`gam_rdm5r_verticalhorizontal` 11698291 and `gam_rdm5r_ebbinghaus` 11698292.
All 12 tasks were accepted, `PENDING (Resources/Priority)` on a zen5 node, as
were the four `long` refits. What to look for: `./hpc progress` once warmup
ends. Chains in one mode have `lp__` within a fraction of their sd. `gam_rdm5`'s
split showed as ~500-1,650 apart, and as treedepth 10 on every draw.

**2026-11-16 ~08:45** (`./hpc queue`, `./hpc progress`): all 12 `gam_rdm5r`
tasks are running, started 2026-11-15 ~13:10-15:00 on rtx-00/01/02, 17.9-19.6 h in.
Still in warmup, at 100-400 / 2500. The slowest two, MullerLyer shard 2 and
Ebbinghaus shard 3 (both on rtx-00, both chains at 100), have rough ETAs of
18-20 days. The faster shards' ETAs are 4-9 days. Early warmup is the dearest
part (4.4.1), so the ETAs will fall. Re-check after warmup, against the 14-day wall.

**2026-11-21** (`./hpc queue`, `./hpc progress`, `sacct`; finished shards in
`node_history.md`):

- **`gam_rdm5r_verticalhorizontal` splits into two modes, like `gam_rdm5`.**
  Chains sit at `lp__` about -21,880 / -21,900 (shard 1 chain 1, shard 2
  chain 1, step 0.0013-0.0017) or -22,400 / -22,450 (shard 2 chain 2, both
  chains of shard 4, step ~0.004). That is ~500-550 apart at sd ~100.
  Shard 1 chain 2 is a third picture: `lp__` -21,964, treedepth 4.6, 868 of
  1,000 draws divergent. Shard 3 finished 08:56 with 16% divergent, accept
  0.67, max Rhat 1.48. So the intercept-only `sigmabias` has not removed the
  VH split. MullerLyer and Ebbinghaus look like one mode so far (`lp__` within
  ~30 and ~40 across six chains each, sd ~110).
- `gam_rdm` ML and VH (cmdstanr refits): one mode in every chain so far,
  at the stanli fits' levels (27,330-27,360 and -19,286 to -19,317).
  ML shards 1-2 done (max Rhat 1.04 / 1.02); 3-4 have ~18-20 h to go. VH
  shard 1 done; 2-3 ~1 day; shard 4 (rtx-00) is at 1,600 / 2,500 after
  4.9 days with ~2.5-2.8 days to go against 3.1 left on `long`'s wall: the
  one at risk.
- `gam_ddm5_verticalhorizontal`: shards 1-2 done (45-46 h, max Rhat
  1.47 / 1.24, in line with the stanli DDM-5 VH and `cc831`'s DDM-5 shards).
  Shard 3 chains within ~40 of each other; ~15 h and ~1.2 days to go.
- `gam_rdm_ebbinghaus`: shard 1 running 19.5 h, at 500 / 2,500;
  shards 2-4 `PENDING (QOSMaxCpuPerUserLimit)` until RDM ML and DDM-5 VH
  shards free `long`'s cap, probably within a day.
- `gam_rdm5r` walls (14 days): Ebbinghaus shard 3 (rtx-00) is still in
  warmup at 1,200 / 2,500 after 6.3 days, ETA ~6.8 days against 7.7 left,
  the tightest. MullerLyer shard 3 (rtx-00) ~5 days against 7.7.

**2026-11-23 ~08:10** (`./hpc queue`, `./hpc progress`, `sacct`, the
finished shards' `REPORT` lines in `node_history.md`):

- **Ready to combine:** `gam_rdm_mullerlyer` (11698239, all four shards,
  max Rhat 1.02-1.05) and `gam_ddm5_verticalhorizontal` (11698241, all four,
  max Rhat 1.13-1.47, the DDM-5 pattern). Combines submitted 08:50,
  running on a40-15: 11783029 (RDM ML) and 11783030 (DDM-5 VH). Queued
  behind them (`afterok`): predict 11783032 / 11783033 and priors
  11783034 / 11783035. All six done by 09:22 (combines ~1 h). The
  predictions and priors files were pulled to the laptop at 09:31, checked by
  md5, so the qmds now use the cmdstanr files. The combined fits stay on the
  cluster. **Both converged and match their stanli twins:**
  - RDM ML: 8 chains, `lp__` 27,317-27,348 (one mode), population Rhat 1.01,
    all ≤ 1.03, bulk ESS ≥ 721, 0 divergent, treedepth at the cap on every
    draw. `elpd_loo` 37,216.2 (SE 895) against stanli 37,216.5.
  - DDM-5 VH: `lp__` -11,415 to -11,438, population Rhat 1.01, the worst
    participant `ndt` offset 1.23 (stanli 1.21), 0.2% divergent. `elpd_loo`
    1,132.5 (SE 795) against stanli 1,133.3. The per-shard max Rhat of up to
    1.47 was those participant offsets, not the population.
- `gam_rdm_verticalhorizontal`: shards 1-3 done (max Rhat 1.02). **Shard 4
  (rtx-00) is a coin flip against `long`'s 8-day wall**: iteration ~2,070 /
  2,500 after 6.4 days, `./hpc progress` ETA ~1.6 days with 1.6 days left (wall ~2026-11-24 22:40).
  If it times out, `combine_model.R` merges whatever shards exist, so the
  model can be combined from 6 chains.
- `gam_rdm_ebbinghaus`: all four running on rtx-01, one mode so far (`lp__`
  -39,075 to -39,108); slowest shard ~2.8 days to go.
- `gam_rdm5r_mullerlyer`: shards 1 and 4 done (max Rhat 1.03 / 1.02), 2-3 one
  mode (`lp__` 24,164-24,185), ~1.5 and ~3.7 days to go against 6.2 left.
- `gam_rdm5r_verticalhorizontal`: shard 1 done with **43% divergent, max Rhat
  2.00**, the split of 2026-11-21. Shard 2's chains still sit ~565 `lp__`
  apart (-21,878 / -22,443).
- `gam_rdm5r_ebbinghaus`: shards 1-2 done; **shard 1 max Rhat 1.45** (shard 2
  1.12), not yet checked for a mode split (the `lp__` read failed when the
  VPN dropped). Running shards 3-4 sit within ~50 (-40,989 to -41,037).
  Shard 3 ~5.2 days to go against 6.3 left.

**2026-11-28 ~09:05 (status check, `squeue` + `sacct` + logs, two
connections): `gam_rdm5r_ebbinghaus` shard 3 (11698292_3, rtx-00) sampled
to the end but FAILED reading its own CSVs**, 12 d 14 h in, at 04:42.
Shard 4 had completed on 2026-11-23 (7 d 18 h). Both chains of shard 3
reached 2500 / 2500 ("Both chains finished successfully"). Then
`brm()` → `read_cmdstan_csv()` → `data.table::fread(cmd = ...)` died on
`sh: /tmp/Rtmp18LAK9/file726a94bdd07b: No such file or directory`: the R
session's temp directory in the node's `/tmp` was gone. That is a different
failure from MullerLyer shard 2's `saveRDS` error on Lustre (5.3.1). The
likely cause is a `/tmp` clean-up on the node after ~10 days, which only
`sussexneuro` / `verylong` runs live long enough to meet. Not confirmed. The
CSVs are intact in
`models/stan_csv/gam_rdm5r_ebbinghaus_Ebbinghaus_3_11698292/`, so the shard
is recoverable with `./hpc rebuild gam_rdm5r_ebbinghaus 3 11698292`, which
was **submitted the same morning as 11860933** (`general`, 2 CPUs, 32G, 2 h;
log `rebuild_gam_rdm5r_ebbinghaus_11860933_3.out`). **Done in ~2 min**
(status 0, 09:12:59). It passed the sibling check against shard 1 (cogmod
0.3.5 `eb4c6a3` on both) and saved `gam_rdm5r_ebbinghaus_Ebbinghaus_3.rds`.
Its `REPORT` gives adapted step sizes 0.00568 / 0.00607. The file is 340 MB
against ~289 MB for shards 1, 2 and 4; the reason is not checked, and the
sibling check found no difference. The CSVs are kept. **Combine 11860965**
(`general`, the defaults: 4 CPUs, 320G) was then submitted with no
dependency: an `afterok` on a job that has already ended is refused ("Job
dependency problem"). Behind it (`afterok:11860965`): **predict 11860966**
(`short`, 1 h) and **priors 11860967** (`short`). At 09:20 the combine was
`PENDING`, waiting for a 320G node.

**`gam_rdm5r_ebbinghaus` combined, predicted and prior-checked
(2026-11-28).** Combine 11860965 ran 09:48-11:04 on a40-02, with loo taking
74.7 min in 2 blocks. Predict 11860966 took 1.1 min and priors 11860967
0.3 min, both done by 11:06. All four shards are cogmod 0.3.5 and cmdstanr.
**All 8 chains are in one mode**: `lp__` means -41,000 to -41,037 (sd
107-118, largest gap 23), none frozen, 0 divergent. Step sizes are
0.0055-0.0072. Six chains hit treedepth 10 on every draw; two never did
(shard 2 chain 1, shard 4 chain 2) and one on 37%. So shard 1's max Rhat of
1.45 was not a mode split. elpd_loo is -27,873.6 (SE 817.7), p_loo 10,364,
with 370 rows (0.1%) at Pareto k > 0.7, 58 of them > 1. Priors: 36
parameters, 1 conflict, 5 tail, 0 weak data. Population Rhat is not in the
combine log; it is in the prediction file.

**Pulled the same day** (one tar stream, md5 checked, modification times
kept) into the laptop's `models/predictions/` and `models/priors/`. The
prediction file records the combined fit's size (914,174,770). **Converged**:
population Rhat max 1.01 (`sd_Participant__ndt_Intercept`), none of the 36
above 1.01. Bulk ESS min 1,230, tail ESS min 1,742, `lp__` Rhat 1.01.
Treedepth limit on 67% of draws. 41 of 13,213 parameters are above 1.01 and
11 above 1.05, the worst a participant's `poutlier` offset at 1.23. So
RDM-5r converged on Ebbinghaus and Müller-Lyer and split on
Vertical-Horizontal. The paper does not use it (6.12).
- **Trap:** `1_models.qmd` reads every file in `models/priors/` and takes
  the model from the name with `^gam_[a-z]+[0-9]*`. That gives `gam_rdm5`
  for `gam_rdm5r_…`, so the new priors file would be labelled a second
  **RDM-5** Ebbinghaus fit. **Moved to the laptop's
  `models/priors/variants/`** (user's choice, 2026-11-28), which the
  non-recursive read skips, so `1_models.qmd` keeps the paper's 21 fits. The
  cluster's `models/priors/` still holds the file, so **a later
  `./hpc pull priors` brings it back**. Move it again after any such pull,
  or pull single files (`./hpc pull priors/<name>.rds`).
  The Müller-Lyer and Vertical-Horizontal RDM-5r prediction files (11846668
  / 11846669) are on the cluster and not pulled. They have no priors files.
  `2_modelcomparison.qmd` lists its models by name, so a prediction file
  alone changes nothing there.


**2026-11-25: `gam_rdm_verticalhorizontal` processed.** Shard 4 made the
wall (saved 2026-11-24 16:53). Combined as 11838994 (43 min on
general-01), predicted (11838997) and prior-checked (11839000) behind it,
pulled at ~10:25 and checked by md5; the laptop's priors file, until then a
copy of the stanli one, is now the cmdstanr one. **Converged and matches its
stanli twin:** 8 chains in one mode (`lp__` -19,285 to -19,311), population
Rhat 1.007, all ≤ 1.010, bulk ESS ≥ 929, 0 divergent, treedepth at the cap on
every draw. `elpd_loo` -8,931.2 (SE 835) against stanli -8,932.5; the curves
agree within 0.006 on every parameter. A chain took 6.05 days on average (max
7.75) against stanli's 2.01, a third of the time rather than 6.9's 0.57-0.72,
so the cost in Table 1 of the paper triples for this cell. Only RDM
Ebbinghaus (11698242) is still a stand-in.

**2026-11-27: `gam_rdm_ebbinghaus` processed, the last stand-in gone.** All
four shards done by 2026-11-25 12:48. Combined as 11846660 (32 min on
a40-16) and predicted as 11846667, both 2026-11-27 (submitted outside this
log). Priors 11850442 (`general`, since `short` was full of another
project's array), then both files pulled and checked by md5. The laptop's
priors file, until then a copy of the stanli one, is now the cmdstanr one.
**Converged and matches its stanli twin:** 8 chains in one mode (`lp__`
-39,050 to -39,081, sd ~105), step sizes 0.0060-0.0073, population Rhat
1.007, bulk ESS ≥ 1,051, 0.04% divergent. `elpd_loo` -28,655.3 (SE 816.2),
and stanli's minus cmdstanr's is 0.0 ± 3.8. A chain took 2.71 days on average
(max 3.28) against stanli's 1.75, 173.5 core-days against 112.2.
`2_modelcomparison.qmd` takes the cmdstanr file by itself (`has_results()`);
only its comment changed.

### 6.12 Study 1 closed, DDM-5 retained (2026-11-24)

**The model comparison is closed** (user's decision, 2026-11-24): most models
are unstable across the three illusions, and DDM-5 has the best overall
characteristics. It is the model of Study 2 (linear effects of difficulty x
strength within the linear subrange, 6.17). The write-up is in
`paper/manuscript.qmd` ("Study 1"), with its numbers from the prediction
files (`models/predictions/`). In brief:

- 13 of 21 fits converged. Only DDM-4, DDM-5 and RDM converged on all three
  illusions. Failures: the free start-point range splits into modes (LNR-6
  ML, RDM-5 ML/VH, LBA x3, and `gam_rdm5r` VH), and LNR's adaptation fails
  on Ebbinghaus (LNR-6 Ebbinghaus never completed).
- DDM-5 has the best ELPD among converged models on ML (+2,244 ± 181 over LNR)
  and Ebbinghaus (+6,541 ± 294 over RDM-5), but not on VH, where LNR-6
  (+7,032 ± 189) and LNR (+4,115 ± 192) beat it.
- Total sampling of the 20 completed fits: ~114,500 core-hours (120,700
  once the cmdstanr RDM VH replaced its stanli stand-in, 2026-11-25, and
  122,200, ~5,090 core-days, once RDM Ebbinghaus did, 2026-11-27).

**What this rules out:** no further Study 1 variant is fitted: no
`sigmabias ~ 1` RDM, no simplified LBA or LNR-6, no LNR reparametrisation
for Ebbinghaus, no DDM-7 subsample. Do not propose them. Still useful: the
cmdstanr RDM VH / Ebbinghaus refits (11698240 / 11698242), which replace
the stanli stand-ins in Table 1 of the paper once combined; and the
remaining `gam_rdm5r` shards (ML 3, Ebbinghaus 3), only to complete the
paper's one sentence on RDM-5r.

### 6.13 `gam_lnr6_ebbinghaus` again, in stanli, to complete the grid (2026-11-24)

**Submitted 2026-11-24 ~15:30 as 11819833** (user's request: "just so that we
have the complete grid"). It is the one cell of the paper's 7 x 3 comparison
with no complete fit of this generation: on the 2026-10-13 refit, shards 1-3
of `asf25`'s cmdstanr run hit `long`'s 8-day wall at 72-96%, and shard 4 had
the 4.10 C adaptation failure (6.5). This is the same model and run length,
not a Study 1 variant, so 6.12 does not rule it out.

- **stanli 0.25.0**, the user's choice, and an exception to 6.11 (every other
  production fit is cmdstanr). The stanli developers have not run the LNR-6
  program (6.10). The plain LNR agreed with cmdstanr within Monte Carlo error
  (6.9).
- `verylong`, `--constraint=amd_zen5 --mem=64G --time=14-00:00:00`, 4 shards x
  16 CPUs, 1500 + 1000, into `models_stanli/`. `verylong` and not `long`: at
  the cmdstanr rate these shards need 8.3-11 days (6.5), so 0.57-0.72x (6.9)
  gives ~4.7-7.9 days, too close to 8. `verylong`'s 70 CPUs are `dmm56`'s own
  and were idle, so `sussexneuro` was not needed.
- Checked before submitting, in one SSH connection: the cluster's scripts
  match the repo (md5, no push), `R_libs_0.25.0` and `runtime_v0.25.0` are in
  place, `models_stanli/` has no `gam_lnr6` shard to be adopted, and `dmm56`
  held `long` 48, `sussexneuro` 32 and `verylong` 0. All four tasks were
  `PENDING (Priority)` at submission, waiting for a zen5 node.
- **What to expect:** most likely the 4.10 C failure again (adapted step ~1e-4,
  treedepth 10 on every draw, Rhat 3-5), which has shown on cogmod 0.3.3,
  0.3.4 and 0.3.5 and with 1000 and 1500 warmup. `./hpc progress` cannot read
  a stanli fit's step size mid-run (no CmdStan CSV), so the first sign is the
  `REPORT` line of a finished shard.
- **When it is done**, whatever the outcome: `IGC_BACKEND=stanli ./hpc combine
  gam_lnr6_ebbinghaus`, then `predict` (`--dependency=afterok:<combine>`),
  `IGC_BACKEND=stanli ./hpc pull predictions`, and re-render
  `2_modelcomparison.qmd`. It already lists the model, so it takes the stanli
  file as that model's fit, and the paper's comparison figure then fills the
  cell from it rather than from `earlier_fits` (the 0.3.4 fit, which until
  then supplies its convergence only). Then update the paper: Estimation
  (one fit sampled with stanli), the counts (21 fits, 20 completed, 13
  converged), the LNR-6 sentences under Convergence, and the note of Figure 2.
- **2026-11-28: shard 1 done (07:35, 5,270 min, rtx-02), and it is the
  expected 4.10 C failure.** `REPORT`: step size 0.000177, treedepth 9.99,
  n_leapfrog 1021, 0.4% divergent, accept 0.89, **max Rhat 3.04**, min neff
  ratio 0.001. At 09:00 the other shards were at 2400 (shard 2), 2000
  (shard 3) and 2200 (shard 4) of 2500, 3.6-3.7 days into `verylong`'s 14.
  **Shard 2 done at 11:39 (5,514 min), the same failure**: step 0.00037,
  treedepth 9.99, 0.9% divergent, max Rhat 3.03. At 12:25 shards 3-4 were at
  2100 and 2200-2300 of 2500.
- **2026-11-29: shards 3 and 4 done, the same failure on all four.** Shard 4
  at 11-28 20:06 (5,794 min): step 0.000242, treedepth 9.99, 0.7% divergent,
  max Rhat 3.04. Shard 3 at 05:59 (6,524 min): step 0.000313, treedepth 9.97,
  1.3% divergent, max Rhat 3.04. Min neff ratio 0.001 on every shard.
  **Combine 11862333 and predict 11862334 (`afterok`) submitted** the same
  day in one SSH connection, on the 0.25.0 library and runtime the shards
  were sampled with. Checked first in that connection: the cluster's
  `combine*`, `predict*`, `predictions.R` and `models.R` matched the repo
  (md5, CRs stripped), the four shards were in `models_stanli/`, and none was
  combined yet. **Both completed** (combine 50.5 min, ended 15:35; predict
  1.7 min, ended 15:37): `models_stanli/combined/gam_lnr6_ebbinghaus_Ebbinghaus.rds`
  (1.09 GB, 8,000 draws) and its 19.5 MB prediction file. The combine warned
  of a frozen chain in shard 4 and of 5 chains more than 5 SDs of lp__ from
  the others (separate modes), as the Rhat of 3 said it would. LOO: looic
  64,559 (SE 1,624), Pareto k > 0.7 for 1.5% of the trials. **Pulled the
  same day** with `IGC_BACKEND=stanli ./hpc pull
  'predictions/gam_lnr6_ebbinghaus_*.rds'`, only that file: a bare `pull
  predictions` would also bring the cluster's `lin_ddm5_*` files into
  `analysis/models_stanli/predictions/`. **`2_modelcomparison.qmd`
  re-rendered** the same day (clean, exit 0): of the paper's figures only
  `study1_comparison.png` changed. Its LNR-6 Ebbinghaus cell now comes from
  this fit, not from `earlier_fits` (no ‡): population R̂ **6.135** across
  the 8 chains, "failed warmup"; ΔELPD from DDM-5 −13,272† ± 205; 4.0 days
  per chain, 8.3 core-months. **The paper was updated the same day** and
  `manuscript.pdf` re-rendered. Estimation now says this one fit is stanli, and
  why. The Pareto-k range is 0.09-1.49%, the top being this fit. Figure 2's
  note drops the ‡ and says this cell's cost is stanli's. Convergence gives
  this fit (step 9e-5 to 4e-4, R̂ 6.14, one chain frozen) and the earlier
  cmdstanr one (4.93) as the same failure on both samplers. The cost total is
  now 21 fits, ~5,350 core-days, ~15 years (5,345 / 14.6 in the qmd's table).
  The TODO is replaced by a comment with the job ids and diagnostics. Counts
  unchanged: 13 of 21 converged.

### 6.14 Study 2: `lin_ddm5`, and a test in stanli 0.31.0 with nutpie (2026-11-24)

**The model.** `lin_ddm5` (`models.R`) is DDM-5 with linear effects instead
of the `t2()` smooths, specified in `analysis/3_linearmodels.qmd`:
`Difference * Strength * Effect + poly(ISI, 2, raw = TRUE)` on the five
parameters, every one of those effects varying by participant (8 terms per
parameter, with their correlations; since 2026-11-25 without `Effect` and
`Difference:Effect`, 6 terms, §6.15: the test below has the old coding), an
intercept varying by study, and
`poly(ISI, 2, raw = TRUE) + (1 | Participant) + (1 | Study)` on `poutlier`.
The predictors come from `igc_linear_data()` and the registry entry's
`linear` field:
- strength in absolute value, with `Effect` its side (+0.5 / −0.5, 0 with no
  illusion);
- the range of stimuli (Müller-Lyer 0.05–0.45 x ±30, what its Study 1
  surfaces cover; Vertical-Horizontal and Ebbinghaus whole; since §6.16 the
  reliable predictor space of each, and the test below had the old range);
- the ISI centred on its study's window (`fit_model.R` sets `ISI_centre` from
  every trial of a study before any subsetting), from −1 to 1. ISI is a
  foreperiod, and its effect is within the window.

The transformations are named in the entry. The untransformed model is
fitted first; the best transformation per illusion, and `log1p` of the
difference on all three, are variants to fit and compare after it.

Two changes to `fit_model.R`'s defaults that leave every older model as it
was:
- the flat-slope prior loop no longer skips `poutlier`. It had no `b` row
  before Study 2, so the loop did nothing for it. cogmod puts normal(0, 0.2)
  on its ISI slopes, which the loop keeps.
- `IGC_PARTICIPANT_SEED` draws `IGC_NPARTICIPANTS` at random over the
  studies. Without it the first N are taken, as before (all from Validation).

**The sampler.** stanli 0.31.0 (released 2026-11-24) has
`stanli::sample_nutpie()`: nuts-rs through nutpieR, driving the stanli
runtime over BridgeStan, with an optional low-rank mass matrix
(`IGC_SAMPLER=nutpie`, `IGC_NUTPIE_ADAPTATION=low_rank|diag`). nutpie runs
each chain on one thread: brms's `reduce_sum` is not parallelised under it,
which matters at full data, not for a test. Its inits are `cogmod_inits()`, as
they are (constrained, one call per chain). The shard records
`m$stanli$sampler` (`nuts` or `nutpie-<adaptation>`), and the reuse check
refuses a shard of another sampler.

**Installed** like 0.25.0 (6.10), never through `stanli_install()`:
- stanli 0.31.0 and its linux-x86_64 runtime, and the nutpieR 1.9.2 source
  (r-universe), were fetched into `cogmod_stanli/src_0.31.0/` and checked
  against their sha256 (`SHA256SUMS` there). The runtime is unpacked in
  `runtime_v0.31.0/`.
- `src_0.31.0/install_stanli_0.31.0.sh` builds both into `R_libs_0.31.0`.
  nutpieR is Rust, with `CARGO_HOME` in `cogmod_stanli/cargo_home`. Its
  DESCRIPTION asks for rustc >= 1.85, but its `nuts-derive` dependency uses
  `if let` chains, stable only from 1.88: the first try (job 11837232, module
  `Rust/1.86.0-GCCcore-13.3.0`) failed on that, and its script is kept as
  `install_stanli_0.31.0_try1_rust186.sh`. The second (job 11837239) builds
  stanli with the R module alone (GCCcore 12.3.0, as the fit jobs), then
  loads `Rust/1.88.0-GCCcore-14.3.0` for nutpieR only (loading it swaps
  GCCcore, and OpenSSL 1.1 for 3), and checks both samplers on a toy model
  with the R module alone, as a fit job sees them. **Both installed.** The
  check failed only on its init, and job 11837250 (`nutpie_init_diag.sh`) found
  why: nutpie rejects a starting point where a gradient component is exactly 0
  ("Invalid initial point"; there μ = 0, σ = 1 on the toy model). Every other
  init works, including a function of the chain, as `fit_model.R` passes
  `cogmod_inits()`, whose jitter keeps it off such points. All variants
  recover the toy posterior, and the stanfit has the sampler parameters
  `report_fit()` reads. `get_elapsed_time()` gives NA for warmup, as
  documented.

**The test (job 11837255).** `lin_ddm5_mullerlyer`, 50 participants drawn with
seed 2026 (6 studies, 6,442 trials), nutpie low-rank, 4 chains in one task,
1000 warmup + 1000 draws, `long` zen5, 4 CPUs, 16G, 2 days, into
`IGComputational/test_lin_ddm5_20261124_nutpie/`:

```bash
MSYS_NO_PATHCONV=1 IGC_BACKEND=stanli \
  IGC_STANLI_LIB=/mnt/lustre/users/psych/dmm56/cogmod_stanli/R_libs_0.31.0 \
  IGC_STANLI_RUNTIME=/mnt/lustre/users/psych/dmm56/cogmod_stanli/runtime_v0.31.0/libstanli.so \
  IGC_SAMPLER=nutpie IGC_NUTPIE_ADAPTATION=low_rank IGC_NPARTICIPANTS=50 IGC_PARTICIPANT_SEED=2026 \
  IGC_CHAINS=4 IGC_WARMUP=1000 IGC_SAMPLES=1000 \
  IGC_MODELS_DIR=/mnt/lustre/users/psych/dmm56/IGComputational/test_lin_ddm5_20261124_nutpie \
  ./hpc fit lin_ddm5_mullerlyer --array=1 --partition=long --constraint=amd_zen5 \
    --cpus-per-task=4 --mem=16G --time=2-00:00:00
```

The user's fallback, if nutpie does not work: stanli's own NUTS
(`IGC_SAMPLER=nuts`), on the same 0.31.0.

**Result (2026-11-25).** Done in 1h44m on rtx-01 (22:28 to 00:12), 1.7 GB.
REPORT: treedepth 6.0, step size 0.099, 26 divergences (0.65%, 19 of them in
chain 1), max Rhat 1.018, min neff ratio 0.071, 2,336 parameters. Chains 1-3
finished by about 1h14. Chain 4 spent about an hour in its first ~200 warmup
iterations at ~1,000 gradients per draw, the cold-start transient, and set the
wall. nutpie works: the NUTS fallback was not needed. Not yet compared with
stanli NUTS on the same participants.

**Predictions of a linear model.** `predictions.R` builds a linear model's
grid with `make_linear_datagrid()`: the GAM's points in raw units (so the two
can be drawn together), coded by `igc_linear_data()`, each strength on its own
side and zero on both (the test's coding jumps there by `Effect`; since §6.15
the two sides meet), the ISI at the
centre of its study's window, participant and study at the population level.
The curves and heatmaps then carry `Illusion_Difference` and
`Illusion_Strength` in raw units (`restore_linear_units()`), and `Type` is
`"Linear"`. `predict_model.R` attaches the entry's `linear` as
`attr(m, "linear")`, as it does the illusion. No version bump: a GAM's file
is unchanged. The test was combined (11838915, 1 min: loo with 56 of 6,442
Pareto k > 0.7) and predicted (11838916) in its own directory, with the fit's
environment plus small requests (combine asks for 320G by default):

```bash
MSYS_NO_PATHCONV=1 IGC_BACKEND=stanli IGC_STANLI_LIB=... IGC_STANLI_RUNTIME=... \
  IGC_MODELS_DIR=/mnt/lustre/users/psych/dmm56/IGComputational/test_lin_ddm5_20261124_nutpie \
  ./hpc combine lin_ddm5_mullerlyer --mem=24G --time=02:00:00
# then ./hpc predict lin_ddm5_mullerlyer --dependency=afterok:<combine> --mem=24G --time=03:00:00
```

The shard and the prediction file are pulled into
`analysis/models/test_lin_ddm5_20261124_nutpie/` (`IGC_LOCAL_MODELS`), which
`3_linearmodels.qmd` reads for its figure of the linear approximation over
DDM-5 (`paper/figures/study2_approximation.png`). That figure replaced Study
1's figure of DDM-5 (`study1_ddm5.png`, deleted) in the manuscript on
2026-11-25, as the link between the two studies.
- `./hpc` still defaults to 0.25.0. A run on 0.31.0 passes
  `IGC_STANLI_LIB` and `IGC_STANLI_RUNTIME`.

### 6.15 Study 2: the two sides of the illusion meet at zero strength (2026-11-25)

**The change.** `igc_lin` (`models.R`) is now
`Difference * Strength + Strength:Effect + Difference:Strength:Effect`, on
the five parameters and in their participant terms: the full product of 6.14
without `Effect` and `Difference:Effect`. `Effect` (±0.5) only enters
multiplied by `Strength`, so each side keeps its own slope and the two meet
at zero strength, with a kink there. Its value on no-illusion trials no longer
matters (it is multiplied by 0). 6 participant terms per parameter instead of
8. `igc_linear_data()` is unchanged. `Strength:Effect` is half the signed
strength, so the model is Study 1's signed coding plus a V in |strength|.
Decided by the user; no transformation yet (the untransformed model first,
as before).

**Why.** The 50-participant test of 6.14 (old coding) drew a jarring jump at
zero strength. At difference 0.10, facilitating vs conflicting end: boundary
2.17 vs 1.45, drift variability 1.11 vs 0.46, error rate 2% vs 17%. The same
coding regressed on the Study 1 surfaces implies only 2.14 vs 1.88 and 1.12
vs 0.76: the fit's gap was 2-3 times what the curvature needs (wide
intervals at 50 participants). And a weak illusion on either side is nearly
the same stimulus, so no parameter can jump between them: the gap only stood
in for the steep rise of the surfaces at weak strengths.

**Cost and what gives it back** (`3_linearmodels.qmd`, worst-parameter R² at
the stimuli, gap → no gap, untransformed): Müller-Lyer .936 → .917,
Vertical-Horizontal .903 → .859 (the bias, the one surface that wants a gap),
Ebbinghaus .868 → .844. A concave strength transformation recovers it on
Müller-Lyer: no gap with √|strength| is .935. The transformation search now
runs on the coding without a gap, and its best per illusion changed:
√|strength| on Müller-Lyer, √difference on Vertical-Horizontal, and
log(difference) with √|strength| on Ebbinghaus (was √difference), gains
0.019-0.035. On Ebbinghaus that one costs the drift 0.03 of R².

**Not tried.** Coding strength 0 as "conflicting" (two values of `Effect`)
keeps the gap: the conflicting line then runs through the no-illusion trials
(1% of the Müller-Lyer trials), and the facilitating end is as before. A
tight prior on `Effect` would only half-close the gap, and a smooth step
(`tanh(S / k)`) adds an arbitrary width.

**What follows.** The figure of the linear approximation still shows the old
test, with its gap (noted in `3_linearmodels.qmd` and the manuscript). Re-run
the 50-participant test with the new formula, in its own `IGC_MODELS_DIR`
(e.g. `test_lin_ddm5_20261125_nutpie`), then point `linear_files` in the qmd
at it.

**Submitted 2026-11-25 ~16:45 as 11841190** (`sussexneuro`, rtx-02, running
at once). It is 6.14's command with three changes: `IGC_MODELS_DIR` is
`test_lin_ddm5_20261125_nutpie`, the job asks for `--partition=sussexneuro
--time=1-00:00:00`, and the stimuli are the linear subrange 0.045–0.45 x ±30
(6.17), where the old test had 0.05–0.45. The rest is unchanged: same 50
participants (seed 2026), stanli 0.31.0 with nutpie low-rank, 4 chains of
1000 + 1000, 4 CPUs, 16G, zen5.

Why `sussexneuro`: `sbatch --test-only` gave a start at once there and on
`short`, ~10 h away on `general` and ~2 days on `long`. `short`'s 2 h cap is
too close to the old test's 1h44m. The group pool held 48 of its 256 CPUs
(`dmm56` 32).

Before submitting, in one SSH connection: `models.R` and `fit_model.R` matched
the repo after `./hpc push`, `igc_lin` was the no-gap formula, the 0.31.0
library (with nutpieR) and runtime were in place, and the directory had no
shard.

**And a 40-participant twin, 11841200** (2026-11-25 ~16:45, the user's
request, hoping for a faster result): the same command with
`IGC_NPARTICIPANTS=40`, into `test_lin_ddm5_20261125_nutpie_n40`, on `short`
with `--time=02:00:00` (its cap), zen5. With seed 2026 its 40 participants are
the first 40 of the 50: `sample()` without replacement draws in the same order
whatever the size (no hashing at n ~2,200). The 50-participant test took 1h44m,
and the save happens only at the end, so a slow chain can make this one time
out with nothing kept. Its first `squeue` showed it `PENDING`, with the zen5
nodes reserved for higher-priority partitions. That was transient: it started
at 16:45 on rtx-02, next to the 50-participant test.

**Results (2026-11-25, both on rtx-02, neither combined yet):**

| job | ppts | rows | wall | treedepth | step | divergent | max Rhat | min neff ratio | params |
|---|---|---|---|---|---|---|---|---|---|
| 11841190 (sussexneuro) | 50 | 7,082 | 1h42m (101.8 min) | 6.1 | 0.102 | 19 (0.5%) | 1.030 | 0.043 | 1,751 |
| 11841200 (short) | 40 | 5,547 | 1h35m (94.2 min) | 6.0 | 0.096 | 41 (1.0%, 39 in chain 4) | 1.022 | 0.038 | 1,441 |

The 40-participant run saved only 7 minutes: about 75 against 63 gradients
per draw, while the wall stays near 1.5 h. No chain stalled at the start this
time (6.14's chain 4 did). Against 6.14's gapped test (1h44m, 26 divergences,
Rhat 1.018, neff 0.071, 2,336 parameters), the no-gap 50 is as fast, with
fewer parameters and a lower minimum neff ratio. The 50-participant fit is the
one to use for the figure: the 40 are a subset of it.

**Combined, predicted and drawn (2026-11-25, 50-participant test only, the
user's choice).** Combine 11841574 (1 min 13 s; loo: 52 of 7,082 Pareto k >
0.7, 8 of them > 1) and predict 11841575 (1 min 42 s), both on `short` with
`--mem=24G --time=00:30:00`: `general` would only have started them the next
morning (`sbatch --test-only`). They were submitted in one SSH connection, the predict job with
`--dependency=afterok:` on the combine job. The commands were generated offline by a copy of `./hpc`
whose `remote()` writes to a file. The shard and the prediction file were
pulled into `analysis/models/test_lin_ddm5_20261125_nutpie/` (one `tar`
stream, md5 checked), `linear_files` in `3_linearmodels.qmd` points at it,
and `study2_approximation.png` and the manuscript were re-rendered. The 40-participant
shard was never combined or pulled, and its directory
(`test_lin_ddm5_20261125_nutpie_n40/`, 43 MB) was deleted on 2026-11-25 at
the user's request, since it will not be used. Its logs
(`fit_lin_ddm5_mullerlyer_stanli_11841200_1.*` in scratch) and the table
above are what remain.

**What the figure shows.** The two half-lines meet, and the error rate
follows DDM-5 closely (hardest level, strength 0: .26 vs .23; +10: .83 vs
.88). The boundary and drift variability do not. At the hardest level they
form a deep V at zero strength. At 0, boundary 1.46 vs DDM-5's 1.94 and drift
variability 0.39 vs 1.02. At −10, 1.90 vs 2.27 and 0.79 vs 1.61. So the median
correct RT there is too short: 0.71 vs 0.86 s. These are the gapped test's
conflicting-side values at zero: the facilitating side now runs down to them,
instead of jumping. Both linear tests sit below DDM-5 on the boundary and the
drift variability at the easiest level, on both sides (no gap: about 2.0 vs
2.7-2.9 and 1.4-1.7 vs 2.3). That level shift is in the gapped test too, so
it may be the 50 participants rather than the coding. Compare only the shapes
with DDM-5's 2,215 until the full fit exists.

**The same with √|strength| (2026-11-25, the user's request), 11842376.** New
registry entry `lin_ddm5sqrt_mullerlyer`: `lin_ddm5_mullerlyer` with
`transform_strength = "sqrt"` (the strength coded √|S| / √30, from 0 to 1),
the same formula and range. On the Study 1 surfaces it recovers what dropping
the gap cost on Müller-Lyer (worst R² .917 → .935). A concave strength lets
the parameters change fast at weak strengths, where the untransformed fit drew
its V. Same command as 11841190 (same 50 participants, seed 2026; stanli
0.31.0, nutpie low-rank, 4 chains of 1000 + 1000, 4 CPUs, 16G, zen5,
`sussexneuro`, 1 day) with `IGC_MODELS_DIR=.../test_lin_ddm5sqrt_20261125_nutpie`.
It was submitted after `./hpc push`, in one SSH connection that first checked
three things: the cluster's `models.R` had the entry, the directory was empty,
and the 0.31.0 library and runtime were in place.
`--test-only` gave a start at once on `sussexneuro` and on `short`. `short`
was not used because its 2 h cap is too close to the untransformed run's 1h42m. It
started at 20:10 on rtx-02. When it is done: combine, predict and pull it as
above (`short`, `--mem=24G --time=00:30:00`), into
`analysis/models/test_lin_ddm5sqrt_20261125_nutpie/`. **Done 2026-11-25 in
56 min** (rtx-02, 20:10 to 21:07; not yet combined): treedepth 6.0, step
0.098, 0.2% divergent, max Rhat 1.019, min neff ratio 0.032, 1,751
parameters. That is half the untransformed run's wall time (1h42m) on the same
participants, with fewer divergences. Combined (11842821, 1.6 min; loo 53 of
7,082 Pareto k > 0.7) and predicted (11842822, 2.6 min, with `isi` and
`grouplevel`) on `short` the same evening, the user's go-ahead. Pulled into
`analysis/models/test_lin_ddm5sqrt_20261125_nutpie/` (shard + prediction file,
md5 checked). **Against the untransformed test** (same 50 participants and
7,082 rows; compared from the prediction files only):
- *The V is mostly gone.* At the hardest level and zero strength the drift
  variability is 1.00 (DDM-5 1.02, untransformed 0.39) and the boundary is
  1.66 (1.94, 1.46). The median correct RT there is 0.73 s (0.86, 0.71).
- *But √ has an infinite slope at zero, so it draws a cusp there at every
  difficulty*, where DDM-5 is smooth. At the easiest level the drift peaks at
  ~10 at zero (DDM-5 8.7), the drift variability at 2.44 (2.28), and the
  boundary at 2.35 (2.92, but with a peak the GAM does not have).
- *Closer to DDM-5 on the parameters.* RMSE over the common grid, link scale,
  untransformed → √: drift 1.26 → 1.03, drift variability 0.78 → 0.68,
  boundary 0.55 → 0.49, bias 0.34 → 0.27, NDT 0.056 → 0.058. On the outcomes
  the two are level: error rate 0.028 / 0.029, median RT 0.050 / 0.064 s.
- *The data do not prefer it.* elpd_loo 1501.4 vs 1484.8, a difference of
  −16.6 (SE 14.8) against √, about one SE.

Both share the level shift against DDM-5 at the easiest level (lower boundary
and drift variability), so that is the 50 participants, not the coding. The
comparison figure was a scratch file of the session, not saved in the repo.
**The user's decision (2026-11-25): keep the untransformed model for now**
(`linear_files` and `best_files` still read it), and test a second illusion
instead of a third Müller-Lyer variant.

**The second illusion: `lin_ddm5_verticalhorizontal`, 11842905 (2026-11-25
21:34, `sussexneuro`, rtx-02).** New registry entry, untransformed, over VH's
linear subrange (= its reliable subrange, 0.03–0.30 x ±45). Same command as
11841190: 50 participants of VH drawn with seed 2026, stanli 0.31.0, nutpie
low-rank, 4 chains of 1000 + 1000, 4 CPUs, 16G, zen5, 1 day. It writes into
the same `test_lin_ddm5_20261125_nutpie/`, where the files carry the model's
name, so nothing collides. Before submitting, in the same connection: the
cluster's `models.R` had the entry, and the directory had no VH file.
`linear_files` (`3_linearmodels.qmd`) and `best_files` (`4_reliability.qmd`)
already point at its prediction file. Both skip a missing file, so once it is
combined, predicted and pulled (as for ML: `short`, `--mem=24G
--time=00:30:00`), re-rendering is all that is left.
`3_linearmodels.qmd`
draws one linear model per illusion (`linear_files`), so comparing the two
fits means either swapping the file or drawing both. **Done 2026-11-25 in
53 min** (rtx-02; 6 studies, 7,171 rows): treedepth 6.0, step 0.086, 0.1%
divergent, **max Rhat 1.051, min neff ratio 0.016** (Müller-Lyer's 11841190:
1.030, 0.043), 1,751 parameters. Combined (11844940, 47 s; loo 59 of 7,171
Pareto k > 0.7, 12 of them > 1) and predicted (11844941, 1.8 min, with `isi`
and `grouplevel`) on `short` on 2026-11-26 (the user's go-ahead), with the
predict job `--dependency=afterok:` on the combine. The shard and the
prediction file were pulled into
`analysis/models/test_lin_ddm5_20261125_nutpie/` (md5 checked), and
`3_linearmodels.qmd`, `4_reliability.qmd`, `study2_approximation.png` and the
manuscript re-rendered. In the figure, VH's linear curves follow DDM-5's error
rate and median RT and its NDT, and the bias to a first approximation (a
nearly flat line through the GAM's curve). The boundary and drift variability
fall short on the facilitating side at the hardest levels, as on Müller-Lyer
but with no V: at −45 the hardest level's drift variability is ~0.6 against
DDM-5's ~1.9.

**The third illusion: `lin_ddm5_ebbinghaus`, 11844926 (2026-11-26 ~09:35,
`sussexneuro`, rtx-02), so that each illusion has a test.** New registry
entry, untransformed, over Ebbinghaus's linear subrange (= its reliable
subrange, 0.05–0.50 x ±1.5). Same command as 11842905 (50 participants of
Ebbinghaus drawn with seed 2026, stanli 0.31.0, nutpie low-rank, 4 chains of
1000 + 1000, 4 CPUs, 16G, zen5, 1 day), into the same
`test_lin_ddm5_20261125_nutpie/`. Before submitting: `./hpc push`, then in
one connection the cluster's `models.R` had the entry, the directory had no
Ebbinghaus file, and the 0.31.0 library (with nutpieR) and runtime were in
place. `--test-only` gave a start at once on `sussexneuro`. The first
submission was lost to a refused SSH connection (login-node burst limit), and
`squeue` confirmed that nothing had been queued before it was resubmitted.
`linear_files` (`3_linearmodels.qmd`) and `best_files` (`4_reliability.qmd`)
already point at its prediction file. As for the other two, combine,
predict and pull it (`short`, `--mem=24G --time=00:30:00`), then re-render.

**Frozen by a Lustre outage (2026-11-26).** From before 13:30 UTC, `ls` of
both `/mnt/lustre/users/...` and `/mnt/lustre/scratch/...` hung on the login
node (`timeout 20` → rc 124), so no log could be read. `squeue`, `sinfo`,
`sacct`, `sstat` and `sbatch --test-only` still answered. **`sstat` tells a
frozen job from a slow one without touching Lustre**: sample `AveCPU` twice,
45 s apart (`sstat -a -P -j <job>.batch -o JobID,AveCPU`). At 14:39 neither
this test nor `gam_lnr6_ebbinghaus` (11819833) moved. This test had
5h45m of CPU after 5h04m of wall on 4 CPUs, i.e. about 1.5 h of full use
before it stopped. The Müller-Lyer test sampled in 1h42m, so this one has
probably finished sampling and is blocked at the save. The user asked to move
it to `short` or `general`, but neither was possible while Lustre hung: the
submission `cd`s into the project directory, and the job reads its R library
and data from Lustre and writes its log and shard there. `--test-only`
(4 CPUs, 16G) gave: `short`, with zen5, 20:18 that day, or at once without
it; `general`, with zen5, 04:53 the next day, or 23:14 without it. `short`'s
2 h cap leaves no room on a non-zen5 node, which is 2-4x slower (4.11).
**Cancelled at 14:44 UTC (the user's decision)** after 5h09m, with Lustre
still hung. Twenty seconds later `sacct` said `CANCELLED+` but `squeue` still
showed it `COMPLETING` on rtx-02: its processes are most likely stuck on
Lustre I/O and cannot be killed until the I/O returns. Nothing was written to
`test_lin_ddm5_20261125_nutpie/`, which can't be checked until Lustre answers.
To resubmit: 11844926's command, on the new partition, once Lustre answers.
**Not resubmitted**: the user went straight to the full fit instead (6.19).
Lustre answered again by 15:56, and the cancelled job had left the queue.

**The ISI in the prediction files (2026-11-25, the user's request).** A linear
model's prediction file now has an `isi` element, made by
`compute_isi_curves()` (`predictions.R`). It is added only for models with a
`linear` entry and has no version bump, since the qmd checks for it. It
holds `curves` and `coefficients`:
- `curves`: the five parameters (posterior median and 95% interval) and the
  error rate, mean and median correct RT (simulated, `curves_iterations` per
  point). They cover 21 points along the coded ISI (−1 to 1, setting
  `isi_n`), for every study in the fit and with no illusion, at the
  hardest, middle and easiest difficulty of the range.
- `coefficients`: posterior summaries of the `polyISI` terms and the
  `sd_Study__` SDs.

Each study is predicted with its own intercept and the participant at the
population level, through brms's `re_formula = ~ (1 | Study)`. brms is
called directly (`posterior_epred(dpar =)`, and `prepare_predictions()` +
cogmod's `posterior_predict_<family>()` one grid point at a time), because
modelbased cannot do it: insight 1.5.4 fails on a formula as
`include_random` (`is.na()` of a formula in `.get_predicted_args()`: job
11842688 failed on it). A check stops the job if the study curves come out
identical, which would mean the intercepts were dropped. The qmd turns the
coded ISI back into seconds with each study's window centre
(`isi_windows`, the same min/max midpoint as `fit_model.R`). Its new section,
"The Effect of the Interval Before the Stimulus", has a figure per illusion:
rows for the outcomes and parameters, columns for the three stimuli,
a line per study along its own window, and a separate y-axis in every panel. It
also has a table of the coefficients. The 50-participant test was re-predicted
for it (11842723, `short`, 1.6 min), and the file pulled (md5 checked).
What the test shows: the foreperiod effect on the median RT (about −30 ms
over the first half of the window) comes through a narrowing boundary, the
only ISI coefficient whose interval excludes zero (start to end −0.19
[−0.33, −0.05], softplus scale), and a U-shaped NDT. The drift is flat. The
error rate at the hardest stimulus rises by a few points. Any later predict
of a `lin_*` model (the √|strength| test included) gets the `isi` element
too.

### 6.16 The reliable predictor space, for every figure and the linear fits (2026-11-25)

**The rule** (the user's: one rule for the three illusions, on a share of
trials). At each end of each predictor, the most extreme values that together
hold less than 5% of an illusion's trials are left out: the difference from
its 5th to its 95th percentile, the absolute strength up to its 95th (quantile
type 1, every trial). Any threshold from 4% to 8% gives the same space.

| Illusion | Difference | Strength | Trials kept |
|---|---|---|---|
| Müller-Lyer | 0.045–0.45 | ±30 | 94.8% |
| Vertical-Horizontal | 0.03–0.30 | ±45 | 96.3% |
| Ebbinghaus | 0.05–0.50 | ±1.5 | 95.6% |

**Why.** Three stimulus designs: Validation (256 participants) the widest
grid, EEG + Reliability a narrower one, the four later studies the main one.
Every value left out comes from Validation alone (~250 participants, ~4,000
trials per level against 10,000-27,000 elsewhere): the Müller-Lyer differences
0.04 and 0.46 and strengths 35/42/49, the Vertical-Horizontal strengths
47.5/57/66.5, the Ebbinghaus differences 0.55/0.70 and strengths 1.74/2.03.
The Study 1 GAMs have no study term, so their edges mix in whatever was
particular to that study. Until now only Müller-Lyer was limited (0.05-0.45 x
±30, by chance almost this space, minus the 0.045 level that four studies
used: 26,941 trials); the other two were drawn, and to be fitted, over their
whole range.

**Where it lives.** `plot_ranges` in `predictions.R` is this space for the
three illusions (it was Müller-Lyer only). `3_linearmodels.qmd` ("The
Reliable Predictor Space") recomputes it from the data and stops if the two
differ. Prediction files made over a wider range are cropped to it when read
(`crop_to_plot_range()`, in `load_predictions()` of `2_modelcomparison.qmd`
and in `3_linearmodels.qmd`), so every Study 1 heatmap and curve and the
Study 2 figure use it now, without re-predicting. A file that does not cover
it all prints a message (`covers_plot_range()`; the old Müller-Lyer files
start at 0.05). The GAM fits themselves are unchanged (every trial).

**The linear fits** are over the whole reliable space: `lin_ddm5_mullerlyer`
is now 0.045-0.45 x ±30 (307,686 trials, was 280,745), and the qmd's
`linear_ranges` is `plot_ranges` for all three. A model fitted on a narrower
subrange would show in the figure as dashed lines stopping short of the edges.
*Later the same day (6.17):* the range the linear models fit is the **linear
subrange**, `igc_linear_ranges` in `models.R`. It is the whole reliable space
by default, not by decision, and is still to be refined. `linear_ranges` in the
qmd now reads it.
The linearity numbers changed with the ranges (worst R² of the coding
retained: .887 / .893 / .874; best transformations now log1p(d) + √|S| on
Müller-Lyer, √d on Vertical-Horizontal, √d + √|S| on Ebbinghaus). The
Müller-Lyer ones are provisional: its surfaces start at 0.05, so the 0.045
stimuli take them extended linearly by half a grid step, and that is where the
R² drops (.917 without them).

**To do on the cluster** (after `./hpc push`): re-predict over the new
`plot_ranges`. `gam_ddm5` on the three illusions first (the Study 2 figure,
and its linearity numbers; Ebbinghaus then has 9 difficulty curves again, not
the 6 that survive cropping), then the other Study 1 models for their
heatmaps at full resolution and Müller-Lyer's 0.045 row. The linear test is
re-predicted when it is re-run (6.15).

**Submitted 2026-11-25** (after `./hpc push`, nothing pending in the queue):
`./hpc predict gam_ddm5_mullerlyer,gam_ddm5_verticalhorizontal,gam_ddm5_ebbinghaus`
→ jobs 11840163 (Müller-Lyer), 11840164 (Vertical-Horizontal), 11840165
(Ebbinghaus), `general`, predict.slurm's defaults. They sat in
`QOSMaxCpuPerUserLimit` on `general` (the per-user cap, filled by another
job of the account, `ceeg_pass1`; estimated start the next day), so they
were moved with `scontrol update JobId=... Partition=sussexneuro`, and given
`TimeLimit=01:00:00`: sussexneuro's default is 60 days, which kept them
pending on `Resources` with 490 CPUs idle, and a DDM-5 predict takes 1-6 min
(sacct of 11716041-11783033). Estimated starts then 13:31-15:31 the same day.
The user had them cancelled and resubmitted on `short` instead (2 h cap, 550
CPUs per user, none in use; `sbatch --test-only` gave a start ~1 h away there
against 2 days on `long`): `./hpc predict gam_ddm5_mullerlyer,gam_ddm5_verticalhorizontal,gam_ddm5_ebbinghaus
--partition=short --time=01:00:00` → **11840605 (Müller-Lyer), 11840606
(Vertical-Horizontal), 11840607 (Ebbinghaus)**. **A predict job belongs on
`short` with `--time=01:00:00`**: it takes minutes, and `general`'s per-user
cap is shared with the account's other work. **Done** 13:33-13:44, about 2
min each, pulled and rendered: the three files cover the reliable space with
9 difficulty levels. The linearity numbers did not move (Müller-Lyer worst
still .887): the 0.045 level is genuinely the least linear part of its
surface, not an extrapolation artefact, and the manuscript's numbers stand.
`plot_approximation()` now colours a curve by its own difference on the GAM's
scale rather than matching levels, so the old linear test (grid 0.05-0.45)
still draws next to the new DDM-5 grid (0.045-0.45). In the paper's
`study1_allmodels.png` (Müller-Lyer) the DDM-5 column now starts at 0.045 and
the six other models at 0.05, until they are re-predicted too: submitted the
same day on `short` (`--time=01:00:00`) as 11840847 (`gam_lnr_mullerlyer`),
11840848 (`gam_lnr6`), 11840849 (`gam_ddm4`), 11840850 (`gam_rdm`), 11840851
(`gam_rdm5`), 11840852 (`gam_lba`). **Done** 14:11-14:14, 2-3 min each,
pulled, `2_modelcomparison.qmd` and the manuscript re-rendered: every column
of `study1_allmodels.png` now covers 0.045-0.45 x ±30. Their stanli twins
(the sampler comparison only) are left at 0.05, and `load_predictions()` says
so for `gam_lnr`, `gam_ddm4`, `gam_rdm` and `gam_rdm5` (stanli) at every
render. **That breaks the appendix's curve comparison** (`plot_sampler_curves()`):
it pairs the two samplers by difficulty level, and the cmdstanr grid
(0.045-0.45, 9 levels, step 0.0506) now shares only 0.45 with the stanli one
(0.05-0.45, 5 levels), so each panel's "gap" is measured on that one level and
the stanli curves draw at 0.45 only. The sampler agreement table (ELPD, from
loo) and the paper (which cites only that) are unaffected. Fixed the same
day by re-predicting the four stanli twins the same way (`IGC_BACKEND=stanli
./hpc predict ... --partition=short --time=01:00:00`): 11841036 (`gam_lnr`),
11841037 (`gam_ddm4`), 11841038 (`gam_rdm`), 11841039 (`gam_rdm5`), done
15:45-15:48, pulled (`IGC_BACKEND=stanli ./hpc pull predictions`) and
re-rendered. Both samplers now share the 9-level grid, no file warns of
coverage, and the curves pair at all five levels again (LNR gaps 0.00-0.11 SD).
**Re-predicting a model means re-predicting its stanli twin too.** The steps that
followed were: `./hpc pull
predictions`, re-render `3_linearmodels.qmd` (the Müller-Lyer linearity
numbers, then the manuscript's two Study 2 paragraphs and its TODOs) and
`2_modelcomparison.qmd`, then the manuscript. A last-minute `curves_strength` /
±49 setting for the Müller-Lyer curves was written and removed the same day:
the figure's axis is this space, not the whole range.

### 6.17 The three ranges of the predictors: full, reliable, linear (2026-11-25)

**The concepts** (the user's framing). Task difficulty and illusion strength
are used over three nested ranges, one per purpose. Keep them apart.

| Range | What it is | Where it lives | Used for |
|---|---|---|---|
| **Full range** | every value shown in any study | the bounds of `restore_units()` / `normalize_units()` in `predictions.R`, and `fit_model.R`'s min/max normalisation | the Study 1 GAMs, fitted to every trial |
| **Reliable subrange** | the full range less the extremes holding < 5% of an illusion's trials: exactly what only Validation showed (6.16) | `plot_ranges` in `predictions.R`; "the reliable predictor space" in the paper, the qmds and 6.16 | every prediction grid, curve, heatmap and figure of both studies; the outer limit of any linear fit |
| **Linear subrange** | the part of the reliable subrange where the effects of the two predictors are taken to be close enough to linear for a linear model to stand in for DDM-5's surfaces | `igc_linear_ranges` in `models.R`, from which the `lin_*` entries take their `linear` range | the fits of Study 2 |

**The full range, study by study** (`3_linearmodels.qmd`, "The Full Range,
Study by Study"; all trials after exclusions). Three designs, 8 levels of
difference and 8 or 10 of strength in each:

| Illusion | Validation (255 ppts) | EEG + Reliability (~600) | Main: International, Suggestibility, PCS, Self-Association (~1,360) | Full range | Reliable subrange | Validation trials outside it |
|---|---|---|---|---|---|---|
| Müller-Lyer | 0.04–0.46 x ±49 | 0.05–0.35 x ±23 | 0.045–0.45 x ±30 | 0.04–0.46 x ±49 | 0.045–0.45 x ±30 | 53% |
| Vertical-Horizontal | 0.03–0.24 x ±66.5 | 0.05–0.225 x ±33 | 0.03–0.30 x ±45 | 0.03–0.30 x ±66.5 | 0.03–0.30 x ±45 | 38% |
| Ebbinghaus | 0.07–0.70 x ±2.03 | 0.09–0.28 x ±1.0 | 0.05–0.50 x ±1.5 | 0.05–0.70 x ±2.03 | 0.05–0.50 x ±1.5 | 44% |

So the reliable subrange is exactly the main design's range on all three
illusions, contains the EEG + Reliability grid, and leaves out only levels of
Validation. Validation is not the widest design in every way: its
Vertical-Horizontal differences stop at 0.24, and its Ebbinghaus ones start
at 0.07. What it alone has is the strongest illusions on all three, and the
largest differences on Müller-Lyer and Ebbinghaus. Only Validation showed no
illusion (strength 0, ~1% of the trials); the other designs' weakest strength
is 2.3-3 on Müller-Lyer.

**The linear subrange is still to be refined.** For now it is the whole
reliable subrange on all three illusions. That is a default, not a decision.
Under the coding of 6.15 the least linear DDM-5 parameter keeps R² .887 / .893
/ .874 over it (ML / VH / Ebb, at the stimuli, trial-weighted, 6.16). A
narrower subrange trades trials for linearity, and no criterion is chosen yet.
Candidates on record:
- the boxes of Study 1, drawn for the *signed* strength coding (D x S),
  formerly `linear_regions` in `2_modelcomparison.qmd`. Müller-Lyer 0.1–0.4 x
  ±30 was drawn by eye and kept by the user on 2026-11-16: worst R² 0.854
  under D x S, 63% of its trials. Vertical-Horizontal 0.03–0.30 x ±45 (96%,
  0.87) and Ebbinghaus 0.08–0.70 x ±1.5 (88%, 0.86) were proposed the same day
  as the largest boxes as bilinear as Müller-Lyer's, never confirmed. The
  Ebbinghaus box reaches past the reliable subrange (0.50).
- leaving out Müller-Lyer's 0.045 level, the least linear part of its surface:
  worst R² .917 rather than .887 (6.16).

**Changing it.** Edit `igc_linear_ranges` in `models.R`; the `lin_*` entries
follow. A variant may instead write its own range into its entry. Then:
- `3_linearmodels.qmd` stops if either range is not within `plot_ranges`.
- Its "how linear" R² use the new range (`linear_ranges` there is
  `igc_linear_ranges`).
- Its approximation figure draws the linear model's dashed lines only over
  the range fitted.
- `2_modelcomparison.qmd` outlines the subrange on every heatmap, and starts
  the Best Model colour gradient at its difficulty bounds. Both happen only
  where it is narrower than the reliable subrange (`linear_subrange()`): with
  the two equal, as now, there is no outline.

Like any change to `models.R`, `./hpc push` it before a fit. It changes the
data of the `lin_*` models, so a shard fitted on the old range must not be
adopted: use a fresh `IGC_MODELS_DIR` or `./hpc archive`.

**Names.** "Reliable predictor space" (the paper, the qmds, 6.16) = the reliable
subrange. Three older names meant the Study 1 boxes above, never the linear
subrange as defined here: "linear-approximation region", `linear_regions`
(retired from `2_modelcomparison.qmd` on 2026-11-25) and "optimal zone"
(2026-11-16). In 6.14 and 6.16, "the range of stimuli" of a linear model is
its linear subrange.

**Still open in the paper.** Study 1's Results and Discussion say the effects
are close to linear "over a central range of stimuli" and that Study 2 tests
linear effects "within that range". Study 2's Methods say the models are fitted
over the reliable predictor space. Both are true for now, but they have to be
brought together once the linear subrange is settled (TODO in
`paper/manuscript.qmd`).

### 6.18 The reliability of the participants' effects: `4_reliability.qmd` (2026-11-25)

The user's request: a new script that reads the best linear model of each
illusion and ranks, by their reliability (D-vour,
`performance::performance_dvour()`), the most interpretable participant-level
effects of each parameter. These are difficulty, strength (incongruent in
particular) and their interaction. It is a pipeline for now: it runs on the
50-participant test (6.15), whose numbers mean nothing.

**Where it is computed.** Like the other scripts, the qmd does not load a fit.
`compute_grouplevel()` (`predictions.R`) adds a `grouplevel` element to every
linear model's prediction file (no version bump, the qmd checks for it). It
holds two tables in the format of `modelbased::estimate_grouplevel()`
(Component, Group, Level, Parameter, Median, MAD, CI, CI_low, CI_high), with
class `estimate_grouplevel` and `coef_name = "Median"`, which is all that
`performance_dvour()` reads:
- `terms`: every participant random effect as fitted;
- `effects`: the interpretable combinations, made draw by draw
  (`igc_grouplevel_effects`):
  - Difficulty = `Difference`;
  - Strength (incongruent / congruent) = `Strength ± 0.5 Strength:Effect`;
  - Difficulty x Strength (incongruent / congruent) =
    `Difference:Strength ± 0.5 Difference:Strength:Effect`.

`estimate_grouplevel()` itself is not used, for two reasons. Its result
carries the whole model in its attributes (55 MB on the test). And it
summarises every random effect at once: a full fit has ~2,200 participants x
31 terms, about 70,000 of them, i.e. GBs of draws. `compute_grouplevel()`
goes one model parameter at a time instead. On the test it reproduced
`estimate_grouplevel(m, dispersion = TRUE)` exactly (Median, MAD and CI of
all 1,550 participant effects), and `performance_dvour()` gave identical
results on the two (checked 2026-11-25 on the pulled shard: draws only, no
brms predictions). The `effects` file is 0.6 MB on the test.

D-vour = SD² of the participants' medians / (that + the mean MAD²).
The `performance` documentation reads it as: above 0.75 strong, around 0.5
use with caution, below 0.5 dominated by uncertainty. It is computed in the
qmd, which also shows its two parts (the SD between participants and the mean
MAD) and ranks the effects. Which model is "best" per illusion is
`best_files` at the top of the qmd: `lin_ddm5weber_<illusion>` on all three
since 2026-12-16 (`linear_model`, 6.19), the untransformed model before.

On the test (50 participants, no meaning, for the record): the drift's
incongruent strength slope was the most reliable effect (0.79), then the
drift's difficulty (0.67), and every effect of the boundary was below 0.15.

**Baselines added (2026-11-25, the user's request).** `igc_grouplevel_effects`
starts with "Baseline" = `Intercept`: each parameter with no illusion, at
the middle difficulty of the range and the centre of the ISI window, relative
to the participant's study. It is the only effect the outlier proportion has.
The test was re-predicted (11842973) and pulled. As the user expected, the
baselines rank high: boundary 0.84, NDT 0.83 and drift 0.71 are three of the
top four, with the drift's incongruent slope (0.79). The outlier proportion
scores 0.36, the drift variability 0.24 and the starting point 0.12.

**Empirical indices (2026-11-25, the user's request).** A section of
`4_reliability.qmd` computes, for every participant and illusion, indices from
the raw trials (`data/illusion_part*.csv`). It uses the trials of the linear
subrange (`igc_linear_ranges`, the rule of `igc_linear_data()`), so the same
trials lie behind the indices and the model. The indices are:
- error rate; median correct RT; IES (mean correct RT / proportion correct);
- the same three on incongruent trials;
- the illusion effect on errors and on median RT (incongruent − congruent);
- PSE and JND, from a per-participant logistic regression of the errors on
  the difference and the signed strength:
  - the PSE is the difference an incongruent illusion of *half* the strongest
    strength of the range cancels (50% errors);
  - the JND is log(3) / −slope of the difference, i.e. 50% to 75% correct with
    no illusion.

The PSE is taken at half the strongest strength because, at the strongest, it
lies beyond the largest difference shown for ~17% of participants on ML and
VH (8% on Ebb). Censoring those would drop the most susceptible.

The PSE and JND are left missing:
- with fewer than 5 errors;
- when the fit fails;
- when the slope of the difference is not negative;
- when the JND lies beyond the largest difference shown (a flat function);
- when the JND is below a tenth of the smallest difference (separation).

Without that rule, a few fits gave PSEs of ±3e14. With it, 36 participants
lose them on ML (1.6%), 45 on VH and 77 on Ebb (3.5%). The section takes about
30 s for ~6,600 participant x illusion pairs. Medians across participants
(ML / VH / Ebb): error rate .23 / .19 / .17; illusion effect on errors .45 /
.31 / .25; PSE 0.18 / 0.085 / 0.12; JND 0.059 / 0.059 / 0.083.

**Structure Analysis (2026-11-25, the user's request).** The last section of
`4_reliability.qmd` builds one correlation matrix, sorted by hierarchical
clustering of the *absolute* correlations: `correlation::cor_sort(1 - abs(r),
distance = "raw")` gives the order, and the signed matrix is shown in it.
That was the user's request, the same day: the default distance, (1 − r) / 2,
put strongly but negatively related variables far apart. It holds every model effect with a
D-vour above `reliable_threshold` (0.5; 1/3 since 2026-12-10, 6.19) and every empirical index, over the
participants who have both (Participant joined to the `grouplevel` Level).
Its choices:
- the correlations are Spearman's, since the RTs, IES, PSE and JND are
  skewed;
- every variable is centred within the participant's study first
  (`center_within_study`). The model's baselines are deviations from the
  study's intercept, while the empirical indices carry the differences
  between studies too.
- ~~Once several illusions have a model, their variables enter the same
  matrix, prefixed ML / VH / Ebb and joined by participant.~~ Replaced on
  2026-11-26 by one matrix per illusion (below).

On the test (50 participants, ML only: 7 reliable effects + 10 indices; no
meaning, for the record), the matrix splits into three clusters:
- the drift's strength effects, with the illusion effect on errors, the
  incongruent error rate and the PSE (drift strength (incongruent) with the
  illusion effect on errors .78, with the PSE .71);
- the boundary baseline, with the RTs and IES (.83 to .90);
- the drift's baseline and difficulty.

The drift's own effects are nearly collinear across participants: baseline
with difficulty .98, and strength (incongruent) with Difficulty x Strength
(incongruent) −.93. Check this on the full fits before reading the drift's
effects as separate traits.

**The user's position on correlations (2026-11-25).** Explore the *derived
individual scores* (the posterior medians), not the model's latent
random-effect correlations (`cor_Participant__…`). Those are more accurate,
but people will use the models to derive individual scores and use those, so
the scores' properties are what matters. Do not propose the latent
correlations instead.

**The model-based PSE (2026-11-25, the user's request).** Why it was added:
the raw incongruent strength slope of the drift correlated −.71 to −.93 with
the drift's baseline and difficulty on the test. That could be a shared gain
(a precise observer has steeper slopes for real and illusory differences
alike) rather than a lack of a separate susceptibility dimension. The
behavioural PSE, which divides by the slope of the difference, was nearly
independent of the JND (.17) and of the drift's baseline (−.10).

How it is computed: `compute_grouplevel()` adds a "PSE" effect to the drift
(`drift_pse()`, `igc_pse_strength = 0.5`, `igc_grouplevel_effect_names`).
Draw by draw, from each participant's total drift coefficients (population +
study intercept + participant, ISI at the window centre), it takes the
physical difference at which the drift is zero under an incongruent illusion
of half the strongest strength: −a / g on the coded scale, back to raw units
through the inverse transformation. A gain common to the drift's coefficients
cancels out of it. The empirical PSE of the qmd now reads the same
`igc_pse_strength`. Checked on the pulled shard: a hand computation for one
participant matches.

On the test (re-predicted 11843176, pulled):
- median 0.176, against 0.183 for the behavioural PSE of the same 50
  participants; Spearman .94 with it (uncentred);
- D-vour 0.82, third of all effects, after the boundary and NDT baselines and
  above the raw strength slope (0.79);
- in the structure matrix (centred within study): .96 with the behavioural
  PSE, .91 with the illusion effect on errors, .78 with the raw strength
  slope, but only −.18 with the drift's baseline, −.23 with its difficulty
  and .14 with the JND.

So a susceptibility measured relative to discrimination comes out largely
separate from it. It still correlates −.50 with the boundary baseline (the
behavioural PSE −.55), which a drift-only quantity need not. That could be
a real relation or a trade-off between the drift and the boundary in the
estimation. Look at it on the full fits.

**Across illusions (2026-11-26, the user's request, once the VH test was
predicted).** Two changes to `4_reliability.qmd`:
- *The D-vour tables are wide*: one row per effect (or raw term) and a column
  of D-vour per illusion, sorted by the lowest of the illusions (`Lowest`),
  so that it shows whether the same effects are reliable everywhere. The SD
  between participants and the mean MAD, which the long tables showed, are
  no longer shown.
- *The same effects on every illusion*: `reliable_effects`, defined in the
  D-vour section, are the effects whose D-vour exceeds `reliable_threshold`
  (0.5; 1/3 since 2026-12-10, 6.19) on **every** illusion that has a model
  (bold in the table).
- *One matrix per illusion*, of those effects and the 10 empirical indices,
  over that illusion's model's participants, centred within study per
  illusion. The matrices share one order: `cor_sort()` on 1 − |r| averaged
  over the illusions, so that they can be compared cell by cell. They are
  in a tabset, one tab per illusion (a `results: asis` loop).
- A table, "The structure across illusions", compares them for each pair of
  illusions. It gives the correlation of the off-diagonal correlations, their
  mean absolute difference, and the participants the two models share.
- The illusions no longer enter one joint matrix. The user's plan is to
  extract dimension scores per illusion and correlate those across
  illusions, over the participants in every model (a TODO in the qmd). The
  tests cannot do it: each drew its 50 participants on its own illusion, and
  ML and VH share 3.

On the tests (ML and VH, 50 participants each; no meaning, for the record):
- *The same six effects reliable on both*, the top six on each: boundary
  baseline .84 / .89, NDT baseline .83 / .82, drift PSE .82 / .79, drift
  strength (incongruent) .79 / .71, drift baseline .71 / .68, drift
  difficulty .67 / .58. ML's drift difficulty x strength terms (.55, .52)
  are not reliable on VH (.12).
- *The structures agree*: the correlations correlate .86 over the 120 pairs
  of variables (mean absolute difference .20). Both have an illusion block
  (drift strength and PSE, behavioural PSE, error rates, illusion effect on
  errors) and a speed block (boundary baseline, RTs, IES, illusion effect on
  RT). On both, the drift's baseline and difficulty are collinear (.98 /
  .93).
- *Where they differ*: on ML the drift's incongruent strength slope
  correlates −.71 / −.74 with the drift's baseline / difficulty, and on VH
  −.13 / .09. On VH the drift's baseline and difficulty correlate .4–.6 with
  the illusion block, and on ML about −.1 to −.2.

**Dimensions: EGA, then CFA (2026-11-26, the user's choice).** A new
section, "Dimensions", at the end of `4_reliability.qmd`. The user weighed
factor analysis against EGA. The deciding points were the near-duplicate
variables (which favour EGA's UVA) and the same participants on every
illusion in the full fits (which favour a CFA). In order:
1. *UVA* (`EGAnet::UVA()`, wTO > 0.25, `reduce.method = "remove"`) on each
   illusion. A variable removed on any illusion is removed on every illusion,
   so the illusions keep the same variables. Within a redundant pair, UVA
   keeps the variable with the lowest maximum wTO to the others.
2. *EGA per illusion* (GLASSO on Spearman, walktrap) with `bootEGA()` (500
   resamples of the participants, `type = "resampling"`, seed 2026): the
   number of dimensions, its stability, and item stability.
3. *The common structure* is the EGA of the illusions pooled, each variable
   standardised within its illusion.
   - Each illusion's communities are matched to the common ones by greatest
     overlap.
   - Each dimension is named after its highest network loading in the
     pooled analysis.
   - The networks are in tabs, in fixed colours. EGAnet colours communities
     by rank, so each plot gets `color.palette` restricted to the numbers it
     has.
4. *CFA of the common structure* (lavaan, MLR + FIML, standardised within
   illusion), per illusion: fit, and whether it is admissible.
5. *Across illusions*: one model of every illusion's variables, over the
   participants in every model, with each variable's residuals correlated
   across illusions. Configural against metric (scaled Δχ², ΔCFI).
   - No scalar test: the variables are centred within study, so their means
     are 0 by construction.
6. *Scores*: regression factor scores from each illusion's own CFA,
   correlated across illusions (Spearman) over the participants in both.
   - Not from the joint model: its scores would be predicted partly from the
     other illusions' variables, and their cross-illusion correlations
     inflated.
   - This follows the user's position on derived scores above. The joint
     model's latent correlations are not reported.

Steps 5 and 6 need ≥ `min_shared` (200) participants in every model, so they
print a message on the tests (3 shared). Their code was checked on simulated
data (scratch, not in the repo): 1,000 cases, 3 factors × 11 variables on
two "illusions", latent cross-illusion correlation .6.
- Configural and metric converged, and the scaled difference test did not
  reject (p = .15), as it should not.
- The per-illusion scores correlated .38–.42 across illusions: factor scores
  attenuate.

Two EGAnet quirks:
- `net.loads()` prints a notice of its change of default even when
  `loading.method` is given, hence its `suppressMessages()`.
- `bootEGA()`'s `$EGA` is the empirical EGA, and its `$frequency` is a data
  frame (`# of Factors`, `Frequency`).

On the tests (no meaning, for the record):
- *UVA* removes 5 of 16 variables: drift difficulty (kept: drift baseline,
  wTO .49 / .47), incongruent median RT (kept: illusion effect on RT,
  .38 / .39), the behavioural PSE (kept: incongruent error rate, .29 / .26),
  and on VH only the overall error rate (.29) and IES (.27).
- *EGA*: ML has 3 dimensions (73% of resamples) and all of its variables in
  the matched common dimension. VH has 2 (47%), with speed merged into the
  discrimination dimension: 64% agreement.
- *The pooled dimensions*: D1 (median RT, NDT, JND, drift baseline), D2
  (incongruent error rate, illusion effect on errors, drift PSE, drift
  strength) and D3 (boundary, incongruent IES, illusion effect on RT).
- *The CFA* at n = 50 is inadmissible on ML (CFI .54, a negative variance)
  and does not converge on VH. The table reports this rather than stopping.

### 6.19 Study 2: the full linear fits, in stanli NUTS on `long` (2026-11-26)

**Not `sussexneuro`** (the user, 2026-11-26): the full linear fits go on the
other partitions, so as not to overload the group pool.

**Regular stanli NUTS with threading, not nutpie** (the user's decision,
2026-11-26, on the agent's recommendation). nutpie runs each chain on one
core, because brms's `reduce_sum` is not parallelised under it (6.14). The
tests are the basis of the estimate: a normal chain took about 1h15m for
1000 + 1000 on 50 participants, about 1/44 of the rows. Scaled up, a
single-core chain at full data takes about 2.3 days at the tests' ~63
gradients per draw, and about 9 days at four times that, past `long`'s 8
days. A stanli fit saves nothing until it ends and keeps no CmdStan CSVs to
rebuild from (5.3.1), so a timeout loses the whole shard. Eight threads make a
gradient about 6-8x faster (threading scales nearly linearly, 6), so nutpie
would need about 6x fewer gradients per draw than NUTS to break even. NUTS is
also the sampler checked against cmdstanr at full data (6.9); nutpie has run
only on 50-participant tests. Against NUTS: 64 zen5 CPUs per model rather than
8, and zen5 is the scarce resource (6.5). **Unmeasured**: NUTS's gradients per
draw on this model. A 50-participant NUTS test would measure it against
nutpie's ~63, and would also compare the two samplers. It was not run.

**`lin_ddm5_ebbinghaus`, 11845408 (submitted 2026-11-26 15:56 UTC)**: all
participants, 4 tasks x 2 chains x 8 threads, 1000 warmup + 1000 draws (the
tests' run length: DDM-4 and DDM-5 adapted at 1000, and only the Ebbinghaus
LNR needed 1500, 4.11), 64G (stanli's memory at full data is unmeasured for
this model, as in 6.13), zen5, 8 days, into `models_stanli/`:

```bash
MSYS_NO_PATHCONV=1 IGC_BACKEND=stanli \
  IGC_STANLI_LIB=/mnt/lustre/users/psych/dmm56/cogmod_stanli/R_libs_0.31.0 \
  IGC_STANLI_RUNTIME=/mnt/lustre/users/psych/dmm56/cogmod_stanli/runtime_v0.31.0/libstanli.so \
  IGC_SAMPLER=nuts IGC_CHAINS=2 IGC_WARMUP=1000 IGC_SAMPLES=1000 \
  ./hpc fit lin_ddm5_ebbinghaus --array=1-4 --partition=long --constraint=amd_zen5 \
    --cpus-per-task=16 --mem=64G --time=8-00:00:00
```

Checks before submitting, in one connection, once Lustre answered again
(15:56): three listings, a write to scratch, and all 15 cluster scripts
matched the repo (md5, CRs stripped as `./hpc push` sends them, so no push).
Also: `models_stanli/` had no `lin_*` shard, and the 0.31.0 library and
runtime were in place. `dmm56` held `verylong` 64, `sussexneuro` 16 and `long` 0.
`--test-only` (16 CPUs, 64G, zen5) gave a start on 2026-11-28 13:28 on
rtx-01. All four tasks were `PENDING (Resources)`: the zen5 nodes were full.
`long`'s 140 CPUs per user take two such models at once. All three illusions
at once would need 5 threads per chain (120 CPUs).

**When it is done**: combine with the same `IGC_BACKEND`, `IGC_STANLI_LIB` and
`IGC_STANLI_RUNTIME`. At 8,000 draws over ~300k rows, its loo needs blocks
(4.8). Then predict (`--dependency=afterok:`, `short`) and pull. The first
`REPORT` lines show whether NUTS's treedepth at full data bears out the
estimate above.

**Failed at initialisation, all four tasks (2026-11-27 00:09-00:31 UTC, 7 min
each, on rtx-02).** Nothing was sampled. Each died in `stanli::unconstrain(sm,
inits(i), partial = TRUE)` (`fit_model.R`, the NUTS branch):

```
mismatch in number dimensions declared and found in context;
processing stage=parameter initialization; variable name=sd_2;
dims declared=(1); dims found=()
```

- **What happens.** brms declares every group-level SD block as
  `vector<lower=0>[M_k] sd_k`, and a `(1 | g)` term on its own makes
  `M_k = 1`. `cogmod_inits()` sets a value's `dim` only when it has more than
  one dimension (`.init_fun()`: `if (length(e$dim) > 1)`), so a `vector[1]`
  comes out as a bare length-1 numeric, which stanli 0.31.0 reads as a scalar.
  Checked locally on a toy `(1 | g)` model: every `sd_k` is length 1 with
  `dim` NULL.
- **Why nothing caught it.** Every Study 2 test used nutpie
  (`IGC_SAMPLER=nutpie`), which takes the init list as it is and never calls
  `unconstrain()`. This was the first NUTS run on stanli 0.31.0.
- **It is a stanli regression, 0.25.0 to 0.31.0.** The GAM models have the
  same length-1 `sd_k` blocks (`poutlier ~ 1 + (1 | Participant)`, one block
  per dpar), and `gam_lnr6_ebbinghaus` (11819833) runs the same `unconstrain()`
  call on stanli 0.25.0 and started on 2026-11-24 without complaint.
  cmdstanr is unaffected: before writing the init JSON it boxes a length-1
  value whose declaration is a one-dimensional container, for exactly this
  reason (`process_init.list()`, cmdstanr 0.9.0, checked).
- **Reproduced on a toy model (job 11850756, `general`, 11 s).**
  `parameters { real mu; vector<lower=0>[1] tau; }`, `unconstrain()` with
  `tau = 0.5` and with `tau = array(0.5, dim = 1)`, each with and without
  `partial = TRUE`. 0.25.0 accepts all four. 0.31.0 refuses the bare number
  (the same error, `variable name=tau`) and accepts the array. Script and
  slurm file in scratch, `IGComputational/stanli_vector1/`.
- **Fixed in `fit_model.R` (2026-11-27).** The NUTS branch reads the
  declarations of the brms program (`cogmod:::.stan_param_decls()`) and
  boxes every length-1 value of a one-dimensional declaration
  (`array(x, dim = 1L)`) before `unconstrain()`, and prints which:
  `stanli inits: one-element arrays: ...`. The nutpie branch is untouched (it
  never failed). Every fit log now also prints its cogmod version, since the
  0.3.5 floor lets 0.3.6 through.
- **Smoke test 11850767** (`general`, a40-11, 30 participants with seed 2026,
  NUTS, 2 chains x 4 threads, 100 + 50, into
  `IGComputational/smoke_lin_nuts_20261127/`): got past initialisation and
  sampled, boxing `sd_2 sd_4 sd_6 sd_8 sd_10 sd_11 sd_12` (the
  `(1 | Study)` SDs and `poutlier`'s two).
- **Upstream.** cogmod: `.init_fun()` now gives a one-element container
  `dim = 1` (0.3.6 NEWS, tests updated; the full suite passes), pushed to
  `dev` as `e8f5c11` on 2026-11-27. Not on the cluster, where production
  stays on 0.3.5 (`eb4c6a3`), so the `fit_model.R` boxing stays. stanli:
  posted as [seantalts/stanli#703](https://github.com/seantalts/stanli/issues/703)
  on 2026-11-27, from `stanli_unconstrain_issue.md`. Once a release fixes it,
  the boxing is harmless and can stay.
- **Not resubmitted yet.** The 26 Nov command above is unchanged.

**The other two illusions go to colleagues' accounts (2026-11-27, the user's
decision): stanli 0.31.0 NUTS, like Ebbinghaus,** so that Study 2 has one
sampler. Their accounts cannot read `dmm56`'s `cogmod_stanli/` (home
`drwx------`), so each builds its own with the new `./hpc install-stanli`.
It fetches the release's source and runtime on the login node, checks the
sha256 recorded in `hpc` (those of `src_0.31.0/SHA256SUMS`), then runs
`install_stanli.slurm`. That builds stanli with the fits' R module and
`-march=x86-64-v3` on a compute node and checks it: a toy NUTS fit and a
boxed `vector[1]`. It does not build nutpieR (Rust) and refuses an existing
install. Tested on `dmm56` into scratch (`IGComputational/stanli_install_test/`,
`IGC_INSTALL_PARTITION=general`, the release files copied there rather than
fetched): `STANLI INSTALL OK`, toy mu 1.01, Rhat 1.003. Their step-by-step is
`lin_colleagues.md`. **cogmod must stay 0.3.5 on their accounts**: GitHub's
`dev` is 0.3.6 since 2026-11-16 (`e6e3feb`), whose DDM-5 likelihood with
`sigmadrift` differs. And "0.3.5" is not one commit: `dev` carried it from
`7c7261a` (2026-10-12) to `6463109` (2026-10-20), and `cogmod_priors.R`
changed by ~1,200 lines between `eb4c6a3` and `6463109`. `dmm56`'s library
is at `eb4c6a3` ("LNR inits", 2026-10-13; the smoke test's shard stamp), so
the colleagues' must be too. Each fit log now prints the version and commit
at the start. A library at another commit is rebuilt with
`IGC_COGMOD_REF=eb4c6a394a72b4e14108fcef00ab5c7c8e107ef3 ./hpc install cogmod`.

**Smoke test result: 11850767 SUCCESSFUL**, 8.8 min, status 0, cogmod 0.3.5
`eb4c6a3`. REPORT after 100 + 50: treedepth 10.00, step 0.00138, accept 0.68,
max Rhat 2.14, 1,125 parameters. That is not a verdict on the model, since
100 warmup iterations are far too few. It only shows that the NUTS path now
initialises and samples.

**Sent to the two colleagues on 2026-11-27**, after the repo was pushed: one
fits `lin_ddm5_mullerlyer`, the other `lin_ddm5_verticalhorizontal`. Each got
a short note and two prompts for the Claude agent that runs their HPC work.
The first prompt covers steps 1-3 of `lin_colleagues.md` and stops after the
smoke test for their go-ahead. It forbids `./hpc install cogmod` and
`./hpc archive` and requires cogmod `eb4c6a3`. It submits step 4 exactly as
written, changes `hpc.local` only, and deletes nothing. The second prompt
covers steps 5-7: checks, combine and predict, the files to send. **Expect
back:** `lin_ddm5_<illusion>_<Illusion>.rds` prediction files and fit logs
through OneDrive, to go in `analysis/models_stanli/predictions/`.

**Ebbinghaus resubmitted on 2026-11-27 (~14:20 UTC) as 11851452**, with the
26 Nov command unchanged (stanli 0.31.0 NUTS, 4 tasks x 2 chains x 8 threads,
1000 + 1000, `long`, zen5, 64G, 8 days, into `models_stanli/`). Checked first,
in one connection: all 16 cluster scripts matched the repo (md5, CRs
stripped), `models_stanli/` held no `lin_` shard, the 0.31.0 library and
runtime were in place, and `dmm56` held `verylong` 64, `sussexneuro` 16 and
`long` 0. All four tasks `PENDING (Priority)`, waiting for a zen5 node. The
first `.out` lines to look for: `cogmod 0.3.5 eb4c6a3...` and
`stanli inits: one-element arrays: sd_2 ...`.

**Status 2026-11-28 ~09:05.**

- **Ebbinghaus (`dmm56`, 11851452).** Every running shard printed both of
  the expected lines. Shard 1 (rtx-01, started 11-27 15:36) was at 700 / 600
  of 2000 after 17.5 h, still in warmup. That is ~2.5 h per 100 iterations,
  so it has ~1.5-2 days to go at that pace. Shards 2-3 (rtx-00, started
  05:43 / 07:35) had printed iteration 1, and shard 4 was
  `PENDING (Resources)`.
- **Müller-Lyer (`asf25`, Ana).** Smoke test 11851423 passed (8.5 min).
  Production is 11853157: all four tasks running on rtx-01 since 11-27
  16:02-16:12, 17 h in. Its logs are not readable from `dmm56`.
- **Vertical-Horizontal (`oc236`, Oliver).** stanli install 11853477 and
  smoke test 11853480 were both done by 11-27 16:28. **No production fit
  submitted**: nothing in `squeue` or `sacct` after the smoke test. The
  first prompt stops there for a go-ahead.

**2026-11-30.**

- **Ebbinghaus (11851452) finished**: all four shards status 0, the last at
  08:04. Wall 1d10h-2d02h per shard; per chain 17-26 h of warmup and 15-24 h
  of sampling (the `.out` timing tables). Four shards of ~1.08 GB in
  `models_stanli/`. Combine 11865175 (`general`, default 320G, with the
  0.31.0 `IGC_STANLI_LIB` / `IGC_STANLI_RUNTIME`): 1h01, MaxRSS 177 GiB, of
  which loo (2 blocks of 4,000 draws x 302,564 rows) 57.5 min. Every shard
  cogmod 0.3.5 and stanli 0.31.0. **The 8 chains agree**: step size
  0.0070-0.0092, no treedepth hits, divergences 0-0.2%, lp__ means within
  ~30 of each other (sd ~230), none frozen. elpd_loo -14,271.6 (SE 763.1),
  p_loo 18,041, Pareto k > 0.7 for 0.7% of the rows (477 above 1).
- **The first predict, 11865176 (`short`, default 64G), ran out of
  memory** (MaxRSS 64.0 GiB, 8.6 min) and **still wrote its file and exited
  0**: three forked components (`convergence`, `ppc`, `curves`) were killed,
  `mclapply()` left NULL for them with only the warning "3 parallel jobs did
  not deliver results", and `par_lapply()` checked only for `try-error`. Now
  that warning is an error (`predictions.R`, pushed 2026-11-30). Re-run as
  **11865977** with `--mem=256G` on `general`; `lin_colleagues.md` step 6
  now gives `--mem=256G` too. **11865977: all eight components, 12.5 min,
  MaxRSS 145 GiB**, 23.7 MB, pulled to `models_stanli/predictions/`
  (`IGC_BACKEND=stanli ./hpc pull ...`, without `MSYS_NO_PATHCONV=1`, which
  stops Git Bash converting scp's local path).
- **Its convergence** (the prediction file's `convergence`): population
  level max R̂ 1.04 (`sd_Participant__Strength`), 20 of 80 above 1.01, min
  bulk ESS 169 (tail 345). Over all 67,815 parameters max R̂ 1.31 (one
  participant's `poutlier` intercept), 6,212 above 1.01 and 193 above 1.05.
  R̂ of lp__ 1.01, 5 divergent transitions (0.06%), no treedepth hits. Per
  chain 11-20 ESS per hour.
- **Müller-Lyer's predict (`asf25`) needs more than 256G.** Her 64G run
  died at 52 GiB. Her 256G run, 11866007 (`short`, general-02, 11.7 min),
  peaked at 237 GiB and lost one component, `curves`, to the OOM killer. It
  wrote a 24.0 MB file and exited 0 all the same: her scripts predate the
  `par_lapply()` fix. Re-run at `--mem=512G` (the user, 2026-11-30), and
  `lin_colleagues.md` now says 512G. The curves are the dear part: far
  beyond the README's 23-25 GB for DDM-4. Her four shards' REPORT lines: max
  Rhat 1.06-1.11, min neff_ratio ~0.01, 36-43 h each. That is better than
  Ebbinghaus's per shard (max Rhat 1.45-1.65, min neff_ratio 0.002, n_leapfrog
  511, treedepth 9, accept 0.91-0.93).
- `3_linearmodels.qmd` re-rendered (and `paper/figures/study2_approximation.png`):
  its Ebbinghaus column has the full fit; Müller-Lyer and
  Vertical-Horizontal are still the 50-participant tests.
- `4_reliability.qmd` re-rendered the same way (its `best_files` take a full
  fit when pulled, as in `3_linearmodels.qmd`), 62 s. Ebbinghaus: 2,181
  participants. Highest D-vour: boundary baseline .93, drift PSE .91, NDT
  baseline .89, drift strength (incongruent) .83, (congruent) .80. The same
  six effects pass .5 on every illusion as on the tests. EGA: 2 dimensions in
  93% of resamples, item stability .93-1.00. The common 2-factor CFA on
  Ebbinghaus converges but fits badly and is inadmissible (CFI .78, RMSEA
  .28, SRMR .11). Not to be read before the other two full fits.
- **Müller-Lyer (`asf25`, 11853157) finished** by 2026-11-29 11:00, all four
  shards `COMPLETED`; not combined yet. Ana's agent runs steps 6-7 of
  `lin_colleagues.md` and sends the prediction file and the logs through
  MyAirBridge (not OneDrive).
- **Vertical-Horizontal moves to `dmm56` (the user, 2026-11-30)**: `oc236`
  had submitted nothing since the smoke test. Before submitting, in one
  connection: the 16 cluster scripts matched the repo (md5, CRs stripped),
  `models_stanli/` held no `lin_ddm5_verticalhorizontal` shard, `dmm56` held
  nothing on `long`, and the three zen5 nodes had 40 / 88 / 66 CPUs idle.
  Submitted as **11865178**, the 26 Nov command with
  `lin_ddm5_verticalhorizontal` (stanli 0.31.0 NUTS, 4 x 2 chains x 8
  threads, 1000 + 1000, `long`, zen5, 64G, 8 days). Oliver is not to submit
  it too. All four tasks started within minutes (rtx-00, rtx-01 x2, rtx-02),
  each printing `cogmod 0.3.5 eb4c6a3...`, `participants: 2202 rows:
  309171` and the `stanli inits: one-element arrays` line.
- `3_linearmodels.qmd` takes each illusion's full fit from
  `models_stanli/predictions/` when its file is there, else the test.
- **Müller-Lyer's prediction file arrived** (Ana, MyAirBridge, 18:51; md5
  `4397aeb7...`), now in `models_stanli/predictions/`, with her logs in
  `models_stanli/logs/` (gitignored). Combine 11865904 (12:09, loo 38 min),
  predict **11866059 at 512G** (`general-01`, 11.3 min): all eight parts,
  24.1 MB, cogmod 0.3.5, brms 2.21.0. 2,217 participants, 307,686 rows,
  68,931 parameters. **It converged better than Ebbinghaus**: population max
  R̂ 1.03 (`sd_Participant__sigmadrift_Difference:Strength`), 6 of 80 above
  1.01, min bulk ESS 204 (tail 405). Over all parameters max R̂ 1.07 (one
  participant's `ndt` intercept), 237 above 1.01 and 7 above 1.05. R̂ of
  lp__ 1.006, 19 divergent (0.24%), no treedepth hits, step size
  0.0073-0.0113, lp__ means within ~75 (sd ~235), none frozen. Per chain
  15-25 ESS per hour. elpd_loo 54,899.5 (SE 809.4), p_loo 17,952, Pareto k >
  0.7 for 0.5% of the rows (333 above 1).
- `3_linearmodels.qmd` re-rendered with it (and the paper figure). The linear
  curves follow DDM-5's outcomes closely; as in the 50-participant test, the
  boundary and the drift variability have a deep V at zero strength at the
  hard levels. Its ISI paragraph now describes the full fit: correct median
  RT 30-60 ms faster over the first half of the window, through the NDT
  (about 25 ms) and the boundary (both terms excluding zero), the drift
  variability falling and the outlier proportion rising; drift, starting
  point and error rate flat. The test's rise in errors at the hardest
  stimulus is gone.
- `4_reliability.qmd` re-rendered (72 s). Müller-Lyer D-vour: boundary
  baseline .91, NDT baseline .86, drift PSE .83, strength (incongruent) .78,
  boundary strength (incongruent) .75, drift baseline and difficulty x
  strength (congruent) .73. Its boundary slopes are reliable (.68-.75) where
  Ebbinghaus's are not (.21-.29). The six effects of the structure analysis
  are unchanged: the 50-participant VH test is the lowest on most rows and
  decides which effects pass. Correlation of the ML and Ebbinghaus matrices
  .88 (2,178 shared participants). EGA: Müller-Lyer 2 dimensions in 100% of
  resamples, Ebbinghaus now 98%. **UVA now removes 10 of 16 variables** (a
  removal on any illusion applies to all), so the common structure is 6
  variables. Pooled EGA: D1 = drift strength (incongruent), drift PSE, JND;
  D2 = IES (incongruent), boundary baseline; NDT baseline in no dimension.
  **The CFA does not converge on Müller-Lyer** and is inadmissible on
  Ebbinghaus (now CFI .86, RMSEA .30, SRMR .12). A two-indicator D2 nearly
  uncorrelated with D1 is empirically under-identified: on Müller-Lyer the
  boundary loads 26.9 (standardised), with a residual variance of -720. JND
  barely loads on D1 (.11). The boundary baseline correlates with the drift
  strength too (-.46), so it would cross-load. To revisit with the full VH
  fit, not before.
- **Vertical-Horizontal at 19:10**: 9 h in, its chains at 200-400 of 2000
  (warmup), the pace of Ebbinghaus (1d10h-2d02h per shard).
- **The first transformed variant, `lin_ddm5sqrt_mullerlyer` (√|strength|),
  submitted on `dmm56` as 11866770** (the user, 2026-11-30 ~19:15 UTC), the
  26 Nov command with that model (stanli 0.31.0 NUTS, 4 x 2 chains x 8
  threads, 1000 + 1000, `long`, zen5, 64G, 8 days, into `models_stanli/`).
  Why this one: already in the registry, the answer to Müller-Lyer's V at
  zero strength (6.15), and its 50-participant test sampled about twice as
  fast as the untransformed one. Checked first, in one connection: the 16
  cluster scripts matched the repo (md5, CRs stripped), `models_stanli/`
  held no `sqrt` shard, the 0.31.0 library and runtime were in place.
  Capacity: `dmm56` held `long` 64 (VH), so this takes it to 128 of 140, and
  no third model fits on `long`. The zen5 nodes had 10 / 8 / 24 CPUs idle,
  so all four tasks are `PENDING (Priority)` and most will wait for VH's
  CPUs. Not on the a40 (zen3) nodes, which had CPUs idle: 2-4x slower puts a
  shard at 3-8 days, against `long`'s 8-day wall with nothing saved on a
  timeout. Not on `verylong` / `sussexneuro`: they can land on VH's CPUs
  (3.10).
- **That is not the qmd's Müller-Lyer variant.** `3_linearmodels.qmd`, as
  rendered on 2026-11-30 over the reliable subrange, names two variants per
  illusion: the best (Müller-Lyer log(1 + d) and √|S|, Vertical-Horizontal √d
  and |S|, Ebbinghaus √d and √|S|) and Weber's law (log(1 + d), |S|, on all
  three). √|S| alone was the Müller-Lyer best on 2026-11-25, before the range
  changed, and so was log d + √|S| on Ebbinghaus. The six are now in the
  registry as `lin_ddm5best_<illusion>` and `lin_ddm5weber_<illusion>`
  (checked locally: every entry codes the difference from -1 to 1 and the
  strength from 0 to 1). The colleagues' instructions for them are the
  "Second round" section of `lin_colleagues.md`.
- **Both `dmm56` fits finished on 2026-12-02** (all shards status 0, ~1.1 GB
  each in `models_stanli/`). VH 11865178: 1d11h-1d20h per shard, per-shard
  max Rhat 1.43-1.69, min neff_ratio 0.002, step size 0.0096-0.0098,
  divergences 0.1-0.2%, treedepth 9.00. That matches Ebbinghaus's per-shard
  numbers, which combined fine. √|S| 11866770: shards 1-3 had max Rhat
  1.13-1.22, step size 0.0079-0.0091 and 0-0.3% divergent. **Shard 4 did
  not sample well**: 266 of 2,000 transitions divergent (13.3%), mean
  treedepth 8.31 against 9.00 everywhere else, accept 0.82, max Rhat 2.195,
  min neff_ratio 0.001. Its chain 2 took 31 h of warmup and 14 h of
  sampling, where chain 1 took 20.6 h and 20.4 h, so chain 2 is probably the
  bad one. The combine's per-chain diagnostics will show whether it sits in
  a separate mode.
- **Second round on the colleagues' accounts** (their `sacct`, 2026-12-04):
  `best` VH (oc236, 11867137) finished 12-03, and `weber` ML and `weber` VH
  (asf25, 11870728 / 11870729) finished 12-03 and 12-04. Neither is combined
  yet. cc831 had submitted no `igc_` job since 11-30, so `best` / `weber`
  Ebbinghaus have not started, and no account has submitted `best` ML.
- **Combined and predicted on 2026-12-04** (the user's go-ahead), all in one
  connection with the 0.31.0 `IGC_STANLI_LIB` / `IGC_STANLI_RUNTIME`
  (`./hpc`'s default is still 0.25.0, which `combine_model.R` would refuse).
  Commands generated offline by a copy of `./hpc`: combines 11900144 (VH)
  and 11900145 (√|S|) on `general` at the default 320G; predict 11900146
  (VH) at `--mem=512G`, `afterok:11900144`. No predict for √|S| until its
  combine has shown what shard 4's chain 2 is.
- **`lin_ddm5best_mullerlyer` (log(1 + d), √|S|) submitted on `dmm56` as
  11900196** (the user, 2026-12-04 ~10:05 UTC), the 26 Nov command with that
  model (stanli 0.31.0 NUTS, 4 x 2 chains x 8 threads, 1000 + 1000, `long`,
  zen5, 64G, 8 days, into `models_stanli/`). Checked first, in one
  connection: 15 of the 16 cluster scripts matched the repo. `models.R` was
  the 2026-11-27 version, without the six `best` / `weber` entries, so
  `dmm56` had not pushed since they were added. The difference was those 54
  added lines only, so `./hpc push` could not touch the two running
  combines. Also checked: no `lin_ddm5best` shard or CSV in
  `models_stanli/`, the 0.31.0 library and runtime in place, and scratch
  writable. The submission script refused to run unless the cluster's
  `models.R` md5 matched the repo's. `dmm56` held nothing on `long` (64 of
  140 now). zen5 idle CPUs at submission: rtx-00 6, rtx-01 38, rtx-02 40.
- **The two Ebbinghaus variants moved from cc831 to `dmm56`** (the user,
  2026-12-04 ~10:15 UTC): `lin_ddm5best_ebbinghaus` **11900237** and
  `lin_ddm5weber_ebbinghaus` **11900238**, the same command, one `./hpc fit`
  for both. Cathy must not submit them. The submission script checked
  first that the cluster's `models.R` md5 matched the repo, that
  `models_stanli/` held no shard of either model, and that neither was
  queued on `dmm56`, `cc831`, `asf25` or `oc236`. Capacity: with `best` ML
  this is 192 CPUs on `long` against the 140 per user, so 52 CPUs' worth of
  tasks wait (`QOSMaxCpuPerUserLimit`) until `best` ML's shards finish.
  Quota is not the binding limit, though: at 10:07 the zen5 nodes had
  122 / 122 / 88 of 128 CPUs allocated, and rtx-00 717 of 734 GB of memory.
  The next CPUs to free were another user's 96 CPUs of 8-hour `general`
  jobs (~5 h left), then ~20 in 1.5-2 days and ~18 in ~3 days. Not on
  `sussexneuro` (3.10) or on the zen3 / zen4 nodes (2-4x slower, against
  the 8-day wall).
- **Both combines finished on 2026-12-04** (status 0). VH 11900144 (7h20,
  loo 436 min): the 8 chains agree (lp__ within 30 of each other for an
  lp_sd of ~240, step 0.0088-0.0105, divergent <= 0.2%, no treedepth hits),
  ELPD 10890.9 (SE 779.1), 0.9% of Pareto k > 0.7. √|S| ML 11900145: **shard
  4's chain 2 is the bad one**: 26.5% divergent and lp__ -33071 against
  -32517 to -32542 for the other seven, at a normal step size (0.0082).
  2.2 lp_sd off, so it tripped neither the frozen nor the 5-SD warning in
  `combine_model.R`: only its divergences show it. That combined file and
  its ELPD (54627.2) include it, so neither is used, and it was not
  predicted.
- **√|S| ML shard 4 refitted as 11911484** (the user, 2026-12-05 ~13:20
  UTC; task 4 only, same command as 11866770). A shard is two chains, so
  chain 1, which was fine, is refitted too. stanli's seed is drawn afresh
  per run (`fit_model.R`, "stanli seed"), so the refit does not replay the
  bad chain. The bad shard was moved, not deleted, to
  `models_stanli/old_20261202/` (its finishing date), out of reach of the
  non-recursive scripts, since `file_refit = "never"` would otherwise reuse
  it. One connection, a command generated offline by a copy of `./hpc`:
  all 16 cluster scripts matched the repo (md5, CRs stripped), no fit of
  the model was queued, the 0.31.0 library and runtime were in place.
  Shard 4 took 41-45 h last time. It queues behind `best` ML shard 4 and
  the eight Ebbinghaus tasks for zen5 CPUs (their estimated start: 12-07).
  **When it is done**: move the current
  `combined/lin_ddm5sqrt_mullerlyer_MullerLyer.rds` aside (date suffix),
  recombine with the 0.31.0 variables, check that the 8 chains agree, then
  predict at 512G.
- **Status, 2026-12-05 ~10:40 UTC.** VH predict 11900146 is `PENDING
  (Priority)` for a 512G node on `general`, estimated start 12-08 04:22.
  `best` ML 11900196: shards 1-2 on rtx-01 since 12-04 10:01, sampling at
  1100-1300 of 2000; shard 3 on rtx-02 since 12-05 02:25 (warmup 200);
  shard 4 pending. Shard 1's chain 2 hit treedepth 10 on each of its first
  100 draws, against a mean of ~9 elsewhere on these models: a step about
  half the others', so slower; whether it is also wrong, the combine will
  tell.
- **Status, 2026-12-08 ~11:00 UTC** (`dmm56`'s queue empty, `sacct` and the
  `REPORT` lines). VH predict 11900146 finished 12-06 21:13 (all 8 parts, 9.6
  min), not pulled yet. √|S| ML shard 4's refit 11911484 finished 12-08 04:59
  on rtx-01, clean (step 0.0087, divergent 0.2%, accept 0.92, max Rhat 1.38).
  `best` ML 11900196: shard 2 clean (Rhat 1.23), **shard 1 is not**: 19.2%
  divergent, accept 0.59, Rhat 1.95, the chain at treedepth 10 noted on 12-05.
  `best` Ebbinghaus 11900237: shards 1-3 clean (Rhat 1.64-1.78, step
  0.0093-0.0101, divergent <= 0.3%).
- **Seven shards killed on artemis-rtx-02** (`best` ML 3-4, `best` Ebb 4,
  `weber` Ebb 1-4). The five running there died at the same second,
  2026-12-06 09:05:00, and the two `weber` tasks that took their place at
  09:05:03 died 22 and 30 min later. Each one: `caught bus error`, `address
  ... cause 'non-existent physical address'` in `stanli::sample_model()`,
  exit 135. That is the signature of the 2026-10-21 bus error (6.6: a mapped
  `libstanli.so` deleted under a running shard), but here the runtime was
  not the cause: the same 0.31.0 library and runtime kept running on rtx-00
  and rtx-01 (`best` Ebb 1-3 sampled through it), and every failure ran on
  rtx-02 while no shard elsewhere failed. So something node-local on rtx-02
  went missing under the processes (a `/tmp` clean-up, as in 6.11 on
  2026-11-28, is the likeliest guess; not confirmed). rtx-02 was not drained
  afterwards and other users' jobs there survived, so the scheduler keeps
  using it.
- **Recombine, predict and resubmit, 2026-12-08 ~11:15 UTC** (the user's
  go-ahead; one connection, commands generated offline by a copy of `./hpc`,
  0.31.0 `IGC_STANLI_LIB` / `IGC_STANLI_RUNTIME`). The script checked first
  that all 16 cluster scripts matched the repo (md5, CRs stripped), the
  0.31.0 library and runtime were in place, all four √|S| shards were there
  with shard 4 newer than the combined file, no shard file existed for any
  task to resubmit, nothing of these models was queued, and scratch was
  writable. Then: the 12-04 combined file moved to
  `combined/lin_ddm5sqrt_mullerlyer_MullerLyer_20261204.rds`, combine
  **11944866** (`general`, 320G), predict **11944867** (`--mem=512G`,
  `afterok:11944866`), and the seven killed shards with the 26 Nov command
  plus **`--exclude=artemis-rtx-02`**: `best` ML 3-4 **11944868**, `best` Ebb
  4 **11944869**, `weber` Ebb 1-4 **11944870**. Excluding rtx-02 leaves two
  zen5 nodes, so they may queue longer. `best` ML shard 1 was left as it is
  (the user resubmitted only the killed shards). Before `best` ML is
  combined, decide whether to refit it as √|S| shard 4 was. **When the combine
  is done**: check that the 8 chains agree, and that the predict log lists
  all 8 parts.
- **Status, 2026-12-10 ~11:00 UTC.** Running on `dmm56`, all on rtx-00/01,
  none failed since the `--exclude=artemis-rtx-02` resubmission: `best` ML
  3-4 (11944868, 1500-1600 and 800-900 of 2000), `best` Ebb 4 (11944869,
  600-700), `weber` Ebb 1-4 (11944870, 500-1001). The √|S| ML recombine
  11944866: **the 8 chains agree** (lp__ means -32542 to -32501 for an sd of
  ~235, step 0.0078-0.0100, divergent <= 0.4%, no treedepth hits), ELPD
  54,777.3 (SE 808.2), 0.6% of Pareto k > 0.7 (328 above 1). Its predict
  11944867 (a40-15, 11.8 min) exited 0: population max R̂ 1.045
  (`sd_Participant__sigmadrift_Strength`), min bulk ESS 133, 9 divergent
  (0.11%).
- **`best` ML shard 1 refitted as 11963063** (the user, 2026-12-10 ~11:00
  UTC), as √|S| shard 4 was. One connection, the command generated offline by
  a copy of `./hpc`: all 16 cluster scripts matched the repo (md5, CRs
  stripped), the 0.31.0 library and runtime were in place, shard 1 was not
  queued. The 12-06 shard 1 was moved, not deleted, to
  `models_stanli/old_20261206/` (its finishing date). Then the 26 Nov command
  with `--array=1 --exclude=artemis-rtx-02`: `PENDING (Priority)`. With it
  `dmm56` holds 128 of `long`'s 140 once everything runs.
- **Pulled** (`IGC_BACKEND=stanli ./hpc pull 'predictions/lin_ddm5[_s][vq]*.rds'`):
  `lin_ddm5_verticalhorizontal` (11900146) and `lin_ddm5sqrt_mullerlyer`
  (11944867), into `models_stanli/predictions/`. **VH's full fit is the one
  graded poor** in `3_linearmodels.qmd`: population max R̂ 1.093
  (`sd_Participant__bias_Difference:Strength`), 11 of 80 above 1.01, min
  bulk ESS 61 (tail 196); over all parameters max R̂ 1.46 and 11.4% above
  1.01. R̂ of lp__ 1.011, lp__ means within 58, 8 divergent (0.10%), no
  treedepth hits: one mode, slow on the starting point's slopes.
- **√|S| against untransformed on Müller-Lyer**: ELPD -122.2 (SE 93.2), so
  not separable. √|S| removes the V at zero strength at the hard levels, and
  adds a cusp at zero (the square root is infinitely steep there), largest
  in the easy levels' drift, drift variability and boundary and the hard
  levels' NDT. On the congruent side its hard levels fall short of DDM-5 at
  the edge, where the untransformed model's overshoot.
- **`3_linearmodels.qmd` updated and re-rendered**, with
  `paper/figures/study2_approximation.png` and `paper/manuscript.pdf`. All
  three illusions are now full fits. `variant_files` takes
  `lin_ddm5{sqrt,best,weber}_<illusion>` whenever its prediction file is
  there. Convergence now has a table, the grades of
  `2_modelcomparison.qmd`, gt, so the TODO is gone. New sections: "The
  Codings Compared" (`loo_compare()` of the stored loo, per illusion) and
  "The Transformed Codings" (`plot_approximation()` now takes a `Column`,
  one per coding). Also an ISI paragraph for VH: median RT 35-70 ms faster
  over the window, through the NDT (about 30 ms, the steepest of the three)
  and the boundary, as on the other two.
- **`4_reliability.qmd` updated and re-rendered** (2m41), all three full fits
  (2,217 / 2,202 / 2,181 participants, 2,169 in all three). VH D-vour:
  boundary baseline .93, NDT baseline .90, drift PSE .90, drift strength
  (incongruent) .80. Its boundary slopes are unreliable (.02-.28), like
  Ebbinghaus's. **Eight effects now pass .5 on every illusion** (six while the
  VH test decided). The two new ones are drift strength (congruent) and
  starting-point strength (incongruent). Matrix similarity: ML-VH .91, ML-Ebb
  .80, VH-Ebb .90. UVA keeps 8 of 18 variables. EGA: 2 dimensions on every
  illusion, in 99-100% of resamples. D1 is the boundary and NDT baselines and
  the median RT (with IES incongruent on ML). D2 is the drift strength
  (incongruent), the drift PSE, the JND and the starting-point strength
  (incongruent), which is in no dimension on VH. **The CFA still fails**: it
  converges on every illusion but is inadmissible, with CFI .55-.63 and
  RMSEA .31-.35. Jointly, configural CFI .693 against metric .688 (ΔCFI
  -.005, scaled Δχ² 136 on 12 df), both inadmissible.
- **The colleagues' accounts** (`squeue`, `sacct` since 11-28): nothing
  running. `best` VH (oc236, 11867137) finished 12-03, and `weber` ML and
  `weber` VH (asf25, 11870728 / 11870729) 12-03 and 12-04. **Neither account
  has run a combine or predict for them since.** cc831 ran only an
  `igc_stanli_install` (11948167, 12-08, 29 s) and submitted no fit. Their
  `models_stanli/` is not readable from `dmm56` (permission denied). Steps 5-7
  of `lin_colleagues.md` (combine, predict at 512G, send the files) are still
  to be done on both accounts.
- **`reliable_threshold` lowered from 0.5 to 1/3** (the user, 2026-12-10), in
  `4_reliability.qmd` (with `reliable_label` "1/3" for the tables, and a dashed
  line in the D-vour plot). At 1/3 the participants' spread is about 0.7 of
  each one's uncertainty (σ_B² = μ_SE² / 2). **12 effects pass on every
  illusion** (8 at 0.5). The four new ones are starting-point strength
  (congruent) .48, drift-variability baseline .44, outlier-proportion
  baseline .37 and drift difficulty × strength (congruent) .36 (its lowest,
  on VH). The matrices now hold 22 variables, and are as alike across
  illusions as before (ML-VH .91, ML-Ebb .82, VH-Ebb .88). UVA keeps 10.
  **Both starting-point strengths drop out**: they are redundant with each
  other (wTO .74-.81), and the illusions kept different ones, so the
  "removed on any illusion" rule removes both. Drift difficulty × strength
  (congruent) goes as redundant with drift strength (incongruent). **EGA now
  finds 3 dimensions** (pooled; VH and Ebb 88% / 94% of resamples):
  - D1: the boundary and NDT baselines, median RT, IES (incongruent) and the
    illusion effect on RT;
  - D2: drift strength (incongruent) and drift PSE;
  - D3, new: the outlier-proportion and drift-variability baselines, with
    the JND.

  On ML the full sample merges D2 into D1 (2 dimensions), but 91% of its
  resamples give 3: unstable there. **The CFA breaks down**: it converges
  only on ML, where it is inadmissible (CFI .71, RMSEA .24), and neither on VH
  nor Ebb nor jointly, so no invariance test and no cross-illusion scores.
  The invariance chunk crashed in `lavTestLRT()` on the NA χ² when neither
  joint model converged. The score chunk would have failed on the missing
  illusions. Both now report non-convergence instead.
- **Status, 2026-12-12 ~08:30 UTC.** `dmm56`'s queue is empty: every
  resubmitted shard COMPLETED (exit 0) on rtx-00/01, none on rtx-02.
  All 12 shard files of `best` ML, `best` Ebb and `weber` Ebb are in
  `models_stanli/`; none is combined yet. Per shard (REPORT):
  `best` ML 1 (11963063, the refit) max R̂ 1.31, divergent 0.1%, accept 0.91
  (the 12-06 shard 1 had 19.2% and 0.59); 3-4 (11944868) R̂ 1.16 / 1.15,
  divergent 0.1% / 0.5%. `best` Ebb 4 (11944869) R̂ 1.31, divergent 0.1%.
  `weber` Ebb 1-4 (11944870) R̂ 1.44-1.62, divergent <= 0.2%, accept
  0.92-0.93, like the other Ebbinghaus fits per shard. Mean treedepth 9.00
  everywhere, i.e. no max-treedepth chain. The CSV directories of the
  shards killed on rtx-02 (`stan_csv/*_11900196`, `*_11900237`,
  `*_11900238`) are still there. The colleagues' accounts ran no `igc` job
  since 12-08, so `best` VH (oc236) and `weber` ML/VH (asf25) are still not
  combined or predicted.
- **Combined and predicted, submitted 2026-12-12 08:33 UTC** (the user's
  go-ahead). One connection, the commands generated offline by a copy of
  `./hpc`, 0.31.0 `IGC_STANLI_LIB` / `IGC_STANLI_RUNTIME`. Checked first:
  all 16 cluster scripts matched the repo (md5, CRs stripped), stanli 0.31.0
  library and runtime in place, 4 shards per model with no `.tmp` and no
  combined or prediction file, nothing of these models queued, scratch
  writable. Combines on `general` at the default 320G, each predict at
  `--mem=512G` with `afterok` on its combine:
  `best` ML **11971209** / **11971210**, `best` Ebb **11971211** /
  **11971212**, `weber` Ebb **11971213** / **11971214**. **When done**:
  check that the 8 chains of each agree (`best` ML's shard 1 is the 12-10
  refit), and that each predict log lists all 8 parts; then pull the
  prediction files and re-render `3_linearmodels.qmd`.
- **The colleagues' three variants refitted on `dmm56`** (the user,
  2026-12-12 08:38 UTC). `best` VH (oc236, 11867137) and `weber` ML / VH
  (asf25, 11870728 / 11870729) have all 4 shards each (COMPLETED, exit 0, by
  12-04), but neither account has combined or predicted them, and their
  `models_stanli/` is not readable from `dmm56`. So instead of waiting:
  `lin_ddm5weber_mullerlyer` **11971229**, `lin_ddm5best_verticalhorizontal`
  **11971230**, `lin_ddm5weber_verticalhorizontal` **11971231**, the 26 Nov
  command (stanli 0.31.0 NUTS, 4 x 2 chains x 8 threads, 1000 + 1000,
  `long`, zen5, 64G, 8 days) plus `--exclude=artemis-rtx-02`, in one
  `./hpc fit`, generated offline and sent in one connection. Checked first:
  all 16 cluster scripts matched the repo, stanli 0.31.0 library and
  runtime in place, cogmod 0.3.5 `eb4c6a3`, no shard, CSV, combined or
  prediction file of the three in `models_stanli/`, none queued, `dmm56`
  at 0 CPUs on `long`. 192 CPUs against `long`'s 140, so four tasks wait on
  the QOS; every zen5 node was fully allocated at submission. The
  colleagues need not combine theirs.
- **Status, 2026-12-12 09:55 UTC.** All three combines show **8 chains that
  agree**, none frozen, no treedepth hits. `best` ML (11971209, still in
  loo at 1h20): lp__ means -32,387 to -32,458 for an sd of 226-250, the
  largest gap -54 (shard 2 chain 1), divergent <= 0.9%, so the refitted
  shard 1 is in the same mode as the rest. `weber` Ebb (11971213, in loo):
  -99,603 to -99,663, sd 222-258, gaps <= 32, divergent <= 0.2%. `best` Ebb
  (11971211) COMPLETED in 1h11 (MaxRSS 174 GiB): -101,031 to -101,084,
  gaps <= 28, divergent <= 0.5%; elpd_loo **-15,708.5 (SE 763.6)**, p_loo
  18,666, 0.8% of Pareto k > 0.7 (538 above 1). That is ~1,440 below the
  untransformed Ebbinghaus fit's -14,271.6 on the same 302,564 rows (raw
  difference; `loo_compare()` in the qmd gives its SE). Its predict 11971212
  is running (a40-11); the other two predicts wait on their combines. The
  three refits wait for zen5 nodes (`weber` ML shown as "Nodes required for
  job are DOWN, DRAINED or reserved for jobs in higher priority
  partitions", i.e. next in line; the others `Priority`).
- **Status, 2026-12-12 10:56 UTC.** `best` Ebb predict 11971212 COMPLETED
  09:58 (14 min, MaxRSS 152 GiB): all 8 parts in its `.err` (the parts are
  `message()`s, so they are in the `.err`, not the `.out`), file 23.7 MB,
  not pulled yet. The `best` ML and `weber` Ebb combines are still in loo
  at 2h22 (`best` Ebb's loo took 67 min); their predicts wait. The three
  refits are all `Priority`.
- **Pulled** (`IGC_BACKEND=stanli ./hpc pull
  'predictions/lin_ddm5best_ebbinghaus_Ebbinghaus.rds'`, 2026-12-12 ~11:05
  UTC) into `models_stanli/predictions/`: 23,698,164 bytes, md5
  `c8278a9cf591b63f2b7ae1f1a08bd160` on both sides. `3_linearmodels.qmd`
  not re-rendered yet.
- **Status, 2026-12-12 12:00 UTC.** `weber` Ebb combine 11971213 COMPLETED
  10:59 (2h26, loo 142 min, MaxRSS 176 GiB): elpd_loo **-13,962.2 (SE
  763.2)**, p_loo 18,105, 0.7% of Pareto k > 0.7 (515 above 1). That is
  ~310 above the untransformed Ebbinghaus fit (-14,271.6) and ~1,750 above
  `best` Ebb (raw differences). Its predict 11971214 COMPLETED 11:11 (11
  min, MaxRSS 133 GiB), all 8 parts in the `.err`, 23.7 MB; not pulled.
  **`best` ML combine 11971209 still in log_lik/loo at 3h26** (no loo line
  yet; AveCPU 4.5 h, so ~1.3 of its 4 CPUs busy; MaxRSS 169 GiB of 320G).
  √|S| ML's whole combine took 50 min. It has `general`'s 8 h limit
  (`combine.slurm` sets no `--time`): it is killed at **16:33 UTC** if not
  done, and saves nothing then (the write is atomic). If it is, resubmit
  it on `long` with a longer `--time`. The three refits still `Priority`.
- **Pulled** `predictions/lin_ddm5weber_ebbinghaus_Ebbinghaus.rds`
  (2026-12-12 ~12:05 UTC) into `models_stanli/predictions/`: 23,701,468
  bytes, md5 `9710e88537611f73ef25712d8069bcb8` on both sides.
- **`best` ML combined and predicted** (checked 2026-12-12 13:30 UTC). The
  combine 11971209 (a40-10) finished at 13:01, 4h27 of its 8 h, with loo at
  263 min, MaxRSS 169 GiB, exit 0. It wrote
  `combined/lin_ddm5best_mullerlyer_MullerLyer.rds` with 8000 draws.
  elpd_loo **54,928.1 (SE 808.3)**, p_loo 18,222. Pareto k > 0.7 for 0.5%
  of the 307,686 rows (336 above 1). That is ~29 above the untransformed ML
  fit (54,899.5) and ~151 above √|S| ML (54,777.3), so close to the
  untransformed fit. The predict 11971210 (a40-14) took 12 min, MaxRSS
  114 GiB, exit 0, with all 8 parts in its `.err`, and wrote
  `predictions/lin_ddm5best_mullerlyer_MullerLyer.rds` (24,086,712 bytes).
  Not pulled yet. The three refits (11971229-31) are still pending
  (`Resources` / `Priority`).
- **Pulled** `predictions/lin_ddm5best_mullerlyer_MullerLyer.rds`
  (2026-12-12 ~13:40 UTC) into `models_stanli/predictions/`: 24,086,712
  bytes, md5 `cfa8c063ea6f4acad6551aa7d8c7ff20` on both sides. All three
  of dmm56's combined variants (`best` ML, `best` and `weber` Ebbinghaus)
  are now local. `3_linearmodels.qmd` has not been re-rendered with them.
- **`3_linearmodels.qmd` re-rendered with them** (2026-12-12 ~14:10 UTC,
  quarto, 35-45 s). Three changes to the qmd. (1) The figure of the
  transformed codings is now one figure per illusion, with the coding's
  name over two lines. With six columns at 7.2 in, the titles were cut off.
  (2) The ELPD table's "From the best" columns were empty. The laptop's
  loo returns `loo_compare()` as a data frame with a `model` column, not
  row names, so the join matched nothing. It now takes either form.
  (3) The prose of Convergence, The Codings Compared and The Transformed
  Codings follows the new tables and figures.
  - **ELPD, ML:** `best` (log(1 + D), √|S|) and untransformed tie (-28.7,
    SE 93.6). √|S| alone is -150.9 (SE 17.6) from `best`.
  - **ELPD, Ebbinghaus:** `weber` (log(1 + D), |S|) is the best coding.
    Untransformed is -309.4 (SE 18.4) from it. `best` (√D, √|S|) is
    -1,746.3 (SE 69.3), with a cusp at zero strength on every level, in
    the drift variability, the boundary and the hard levels' non-decision
    time.
  - **Convergence:** graded poor are `best` ML (population R̂ 1.083 on
    `sd_Participant__sigmadrift_Strength`, bulk ESS 75, R̂ lp__ 1.013) and
    `weber` Ebb (R̂ 1.055 on `sd_Participant__Difference:Strength`, ESS 96),
    besides VH untransformed. `best` Ebb is acceptable (R̂ 1.029, ESS 288).
  - `paper/figures/study2_approximation.png` is redrawn with the same
    (untransformed) models. The manuscript reports no Study 2 ELPD, so it
    is unchanged.
- **The ELPD gaps without the high-k rows** (2026-12-12, from the prediction
  files' pointwise loo, rows with Pareto k <= 0.7 in both fits). The clear
  gaps hold and grow.
  - ML `best` vs √|S|, i.e. log(1 + D) given √|S|: +182.6 (SE 12.8).
  - Ebb `weber` vs untransformed: +385.5 (SE 12.3).
  - Ebb `weber` vs `best`: +1,724.7 (SE 62.3).
  - The codings that differ in strength stay unclear. ML untransformed vs
    √|S| is +152.0 (SE 83.6), and `best` vs untransformed is +41.5 (SE 83.8).
  - The flagged rows (2,300-3,100 per pair) take a little off every gap,
    -13 to -76, but turn none.
  - So far, compressing the difference helps and √|S| does not (it
    makes the cusp). Their combination, log(1 + D) with |S|, is `weber`,
    queued for ML and VH (11971229, 11971231).
- **`weber` VH (11971231) moved to `verylong`** (the user, 2026-12-12 14:28
  UTC). `scontrol update JobId=11971231 Partition=verylong`, after a check
  that all four tasks were still pending. Job id, logs, 8-day limit,
  `amd_zen5` and `--exclude=artemis-rtx-02` are unchanged.
  - **Why:** `long`'s 140 CPUs hold 8 of the 12 queued 16-CPU tasks, so one
    array would have waited a shard's length (34-50 h) for a slot.
    `verylong`'s own 70 CPUs (64 used) let it run beside the other two.
    `--test-only` at 14:12: a zen5 16-CPU job on `verylong` 2026-12-14
    12:21, on `long` 12-15 06:42.
  - **What it does not change:** what holds all three is the zen5 nodes,
    full with others' jobs (rtx-00 8 CPUs idle, rtx-01 0). `verylong` is
    the same nodes at the same priority.
  - **Pending reason** right after the move: "Nodes required for job are
    DOWN, DRAINED or reserved for jobs in higher priority partitions", no
    start estimate. Probably the nodes being held for 11971229's planned
    start (2026-12-12 18:00).
  - **Once it starts:** check its `CPU_IDs` against the `long` jobs on the
    same node (3.10).
- **Status, 2026-12-15.** All three refits running on rtx-00/01, nothing
  else of `dmm56`'s in the queue. `weber` ML (11971229): shards 1-3 done
  (12-14 02:38, 12-14 10:45, 12-15 08:02; 32.7-37.9 h), R̂ 1.33 / 1.57 /
  1.17, divergent 0.2%, accept 0.91-0.93, treedepth 9.00, i.e. like the other
  ML shards. Shard 4 at 1800/2000, ~3 h left. `best` VH (11971230) and
  `weber` VH (11971231, `verylong`): all 8 tasks running for 27-30 h, at
  1200-1600 / 2000, ~9-19 h left. **`best` VH shard 4, chain 2 is still in
  warmup (900/2000) while chain 1 is at 1600**: the pattern of √|S| shard
  4's stuck chain (12-05). Check its REPORT before combining `best` VH.
  `weber` VH's `CPU_IDs` were not checked.
- **`weber` ML combine and predict queued behind its fit** (the user,
  2026-12-15). One connection, the commands generated offline by a copy of
  `./hpc`, 0.31.0 `IGC_STANLI_LIB` / `IGC_STANLI_RUNTIME`. Checked first:
  all 16 cluster scripts matched the repo (md5, CRs stripped), the 0.31.0
  library and runtime in place, shards 1-3 there with no combined or
  prediction file, no combine or predict of this model queued, 11971229
  still running, scratch writable. Combine **11983792** (`general`, default
  320G, `afterok:11971229`, i.e. all four tasks), predict **11983793**
  (`--mem=512G`, `afterok:11983792`). **When done**: check that the 8 chains
  agree and that the predict's `.err` lists all 8 parts, then pull and
  re-render `3_linearmodels.qmd`. If shard 4 fails, the combine never starts
  (`DependencyNeverSatisfied`): cancel both and resubmit after the refit.
- **Oliver's `best` VH received** (2026-12-15, by email to the user): the
  prediction file of his fit 11867137, combined on his account 2026-12-13
  10:30 (4.2 GB) and predicted 10:43, and his four shards' fit logs. Placed in
  `models_stanli/predictions/lin_ddm5best_verticalhorizontal_VerticalHorizontal.rds`
  (24,143,523 bytes, md5 `b7cfe42c2651bb183c151e2c7686b747`) and
  `models_stanli/logs/lin_ddm5best_verticalhorizontal_fitlog.txt`. Checked:
  version 2, √D with |S| over 0.03-0.30 / 45 (the registry entry), 309,171
  rows, 8,000 draws, brms 2.21.0, cogmod 0.3.5 (eb4c6a3), same `plot_range`
  and settings as untransformed VH, every component the same dimensions as
  that file's (all 2,304 curve rows). **The 8 chains agree** (lp__ means
  -74,944 to -74,876, step 0.0093-0.0106), divergent 0.15%, no treedepth
  hits; population max R̂ 1.09 (`sd_Participant__Difference:Strength`),
  bulk ESS 67, R̂ lp__ 1.01. Per shard: R̂ 1.28-1.83, divergent <= 0.2%.
  elpd_loo **10,883.0 (SE 780.1)**, ~8 below untransformed VH (10,890.9).
  So `dmm56`'s refit of it (11971230) is redundant. `3_linearmodels.qmd` not
  re-rendered with it yet.
- **11971230 (`best` VH refit) cancelled** (the user, 2026-12-15), after a
  check that the job name matched: all 4 tasks CANCELLED at 31-33 h, at
  ~1500 / 2000 (shard 4's chain 2 still in warmup), no shard saved. Its
  `stan_csv/*_11971230` directories are left on Lustre. Oliver's prediction
  file is the `best` VH result; its combined fit stays on `oc236` and cannot
  be read from `dmm56`, so a re-prediction (a new `igc_predictions_version`)
  needs Oliver or a refit.
- **Status 2026-12-16 08:45 UTC: every fit of Study 2 is done, the queue was
  empty.** `weber` ML (11971229, shard 4 done 12-15 12:02, R̂ 1.33): combine
  11983792 finished 12:44 (loo 38 min), **the 8 chains agree** (lp__ means
  -32,474 to -32,423, largest gap -36 at sd ~240, divergent <= 0.4%, no
  treedepth hits, none frozen), elpd_loo **55,118.1 (SE 809.5)**, ~190 above
  `best` ML and ~219 above untransformed ML (SE of the differences not
  computed). Predict 11983793 finished 12:56, all 8 parts. Not pulled yet
  (md5 `f45822ebf481f7bbd38b575b9503dcdf`). `weber` VH (11971231): all 4
  shards done 12-15 16:07-22:06 on rtx-00/01, R̂ 1.71 / 1.64 / 1.83 / 1.43,
  divergent <= 0.5%, accept 0.89-0.93.
- **`weber` VH combine and predict submitted** (the user, 2026-12-16 08:48
  UTC), the same way as `weber` ML's: one connection, 0.31.0 library and
  runtime, all cluster scripts matching the repo, 4 shards and no combined or
  prediction file. Combine **12249985** (`general`, 320G, 8 h wall), predict
  **12249986** (`--mem=512G`, `afterok:12249985`). **When done**: check that
  the 8 chains agree and that the predict's `.err` lists all 8 parts, pull
  both `weber` files, and re-render `3_linearmodels.qmd`. If loo runs into the
  8 h wall (`best` ML's took 263 min), the predict never starts: resubmit
  both, the combine on `long` with a longer `--time`.
- **`weber` VH combined and predicted; the codings of Study 2 are all in**
  (checked 2026-12-16 10:22 UTC). Combine 12249985 finished 09:38 (50 min,
  loo 46, 214 GiB peak): the 8 chains agree (lp__ means -74,786 to -74,747,
  one at 1.0% divergent, none frozen, no treedepth hits), elpd_loo
  **11,017.5 (SE 779.3)**. Predict 12249986 finished 09:50, all 8 parts,
  147 GiB peak. Both `weber` files pulled (VH md5
  `d413efe89bba7ddee72bf4f1a671606a`).
- **`weber`, log1p(D) with |S|, has the highest ELPD on all three
  illusions** (`loo_compare()`, difference and its SE):

  | | vs untransformed | vs `best` | vs `sqrt` |
  |---|---|---|---|
  | ML | +218.6 (15.6) | +190.0 (92.5) | +340.8 (93.6) |
  | VH | +126.6 (19.1) | +134.5 (35.8) | |
  | Ebb | +309.4 (18.4) | +1,746.3 (69.3) | |

  Without the rows whose Pareto k is above 0.7 in either fit (about 1%), its
  lead over untransformed holds (238, 158, 386; SE 12, 9, 12), but VH's over
  `best` falls to 25 (SE 28). Mixing: all three `weber` fits are graded poor
  (pop R̂ 1.058 / 1.073 / 1.055, bulk ESS 112 / 70 / 96), and so are `best` ML,
  `best` VH and untransformed VH: each time the SD of one participants' slope.
  `3_linearmodels.qmd` re-rendered with all ten fits and its text updated.
  **Decided for `4_reliability.qmd`** (the user, 2026-12-16): `weber` on all
  three illusions, and then for the paper's `study2_approximation.png` too
  (last two entries below).
- **√D with |S| on Ebbinghaus: `lin_ddm5sqrtd_ebbinghaus`** (the user,
  2026-12-16), the fourth coding considered on 2026-12-12 and left until the
  `weber` fits were in. `best` Ebb (√D, √|S|) changes both predictors, so its
  -1,746 cannot be pinned on either. This one splits it: against `best` it
  differs in the strength alone (what √|S| costs), against `weber` and
  untransformed in the difference alone (√ against log1p against none; on VH
  √D is level with none and behind `weber`). Checked locally: the same
  302,564 trials and formula, `Strength` identical to `weber`'s and
  `Difference` to `best`'s; its `Difference` correlates .995 with `weber`'s
  and .988 with the raw one's. Registry entry added, `./hpc push`ed, and
  submitted 10:29 UTC as **12250132**: the 12-12 command with only the name
  changed (stanli 0.31.0 NUTS, 4 x 2 chains x 8 threads, 1000 + 1000, `long`,
  zen5, 64G, 8 days, `--exclude=artemis-rtx-02`), after the same checks.
  Added to `variant_files` in `3_linearmodels.qmd`. No combine or predict
  queued: look at each shard's `REPORT` for a stuck chain first. All 4
  shards RUNNING on rtx-00 since 10:29:39.
- **The same on Müller-Lyer: `lin_ddm5sqrtd_mullerlyer`** (the user,
  2026-12-16). VH has this coding already (its `best`), so with this fit the
  three codings of the difference (none, √, log1p) with |S| cover all three
  illusions, and the claim for one coding on all of them rests on a complete
  comparison. Checked locally: the same 307,686 trials and formula,
  `Strength` identical to `weber`'s; `Difference` correlates .995 with
  `weber`'s and .989 with the raw one's. Pushed, and submitted 10:39 UTC as
  **12250140**, the same command and checks. All 4 shards RUNNING since
  10:39:39 (1-2 on rtx-00, 3-4 on rtx-01). With 12250132, 128 of `long`'s
  140 CPUs. No combine or predict queued, as above.
- **`4_reliability.qmd` switched to `weber` on all three illusions, and
  re-rendered** (the user, 2026-12-16; 3m07). One setting, `linear_model`,
  names the coding for every illusion. The fallback to the 50-participant
  tests is gone, since they are of the untransformed coding. The PSE needed no
  change: `drift_pse()` converts it back from log1p to raw units. **The
  results barely move**: the same participants and the same 12 effects above
  1/3 (lowest D-vour within .02 for most, drift strength (congruent) .61 to
  .63, drift difficulty × strength (congruent) .36 to .38), the same
  similarity of the matrices (.91 / .82 / .88), the same 10 of 22 variables
  after UVA, and the same 3 pooled dimensions with the same variables. On ML
  the full sample still merges D2 into D1 (8% of its resamples do). The CFA
  still fails: inadmissible on ML (CFI .70, RMSEA .24), not converged on VH
  or Ebb. Jointly, the metric model now converges (inadmissible, CFI .73) but
  the configural one does not, so there is still no invariance test, and no
  cross-illusion scores.
- **The paper's DDM-5 figure switched to `weber` too** (the user,
  2026-12-16). `retained_files` in `3_linearmodels.qmd` names the coding
  retained, for "The Linear Approximation" and `study2_approximation.png`.
  `linear_files`, the untransformed fits, stays the baseline of the
  convergence and ELPD tables and of "The Transformed Codings", and the ISI
  section still reads it, as its text reports those fits' numbers. The curves
  barely change: against DDM-5's over the same stimuli, the RMSE of the median
  RT goes from 22 / 20 / 20 ms to 19 / 19 / 17 ms (ML / VH / Ebb), and the
  error rate's is slightly lower on each. The parameters' move either way, by
  little. The manuscript's caption says that the linear model takes the
  difference as log(1 + d), and its PDF is rebuilt. Study 2's Methods still
  stop at "compared on the data": the result of the comparison is not in the
  paper yet.
- **Redundancy cut-off raised from 0.25 to 0.5** (`uva_cutoff`,
  `4_reliability.qmd`; the user asked for a much higher one, 2026-12-16). No
  pair has a wTO between .43 and .57. Above it are two pairs, each the same
  measure twice: the two starting-point strengths (rho -.99 to -1.00) and the
  drift's baseline and difficulty (.98 to 1.00). **The removal rule changed
  with it**: one decision for all illusions (keep the variable least redundant
  with the rest, on the wTO averaged over the illusions). Under the old rule
  (removed on any, removed on all) both starting-point strengths went, at 0.5
  too, since the illusions kept different ones. Now 20 of 22 variables stay
  (drift difficulty and starting-point strength (congruent) go). At 0.7 the
  drift pair stays, and forms a dimension of its own on VH and Ebb.
  - **EGA: 4 pooled dimensions.** D1 speed and caution (RTs, IES, boundary,
    NDT and drift baselines, starting-point strength); D2 the drift's strength
    slopes; D3 errors and PSEs, the drift PSE with the behavioural indices; D4
    JND, drift variability, outlier proportion. ML 4 (97% of resamples), Ebb 4
    (84%), VH 3 (92%: D4 merges into D1).
  - The CFA converges on all three but is inadmissible on each (CFI .59-.61,
    RMSEA .30-.31). The joint models (60 variables) had not finished after 20
    minutes, so they now run only when every illusion's own solution is
    admissible. The cross-illusion scores are computed for the first time on
    the full fits (indicative only): D1 .58-.60, D4 .48-.55, D2 .08-.27, D3
    .06-.24.
- **Reliable effects per illusion instead of common to all** (the user's
  question, 2026-12-16; explored outside the script, not implemented). Each
  illusion's own set adds, to the 12 common effects: ML 8 (4 boundary slopes,
  3 starting-point effects, drift difficulty x strength (incongruent)), VH 5
  (the NDT slopes), Ebb 7 (4 NDT slopes, 2 starting-point and 1 boundary
  interactions). Within a parameter they are near-copies: the 4 boundary
  slopes on ML all |rho| 1.00, the starting-point effects too. In EGA they
  form dimensions named after their parameter rather than joining the common
  ones. wTO does not flag copies that come in groups of more than two (none
  above .42 among ML's). Share of each explained by the 4 common dimensions
  (R2, each the first component of its variables): the boundary's .84-.86, on
  D1; ML's drift interaction .79, on D2; the starting point's .24-.35; the
  NDT's .02-.13. The NDT slopes are not specific to VH and Ebb: on ML their
  D-vour is .27-.32, just under the cut-off.
- **`4_reliability.qmd` reorganised; a new structure analysis** (the user,
  2026-12-17; render 2m40).
  - D-vour section: the "Across Illusions" figure, squished by its three
    free-y facets of long labels, is one panel with three points per effect,
    in the table's order, bold the 12 of the structure analysis. "By Parameter
    and Effect" has its x labels at 45°. "Every Term as Fitted" is now "The
    Terms as Fitted", without the intercept and the difference (the same
    numbers as Baseline and Difficulty). What it adds is the D-vour of
    `Strength`, the average of the two directions' slopes, and of
    `Strength:Effect`, incongruent − congruent, which the effects' cannot
    give. The drift's `Strength:Effect` is .78-.84, among the most reliable,
    the starting point's .53-.67, the drift's `Strength` .35-.65. These are
    not in the structure analysis. The "Participants in both" table is gone.
  - **Structure Analysis**: each of the 12 effects on each illusion is a
    variable of its own (36), over the 2,169 participants of all three fits,
    centred within study. Cross-illusion rho of the same effect: boundary
    .81-.85, NDT .59-.64, drift baseline .47-.52, outlier .40-.45, drift
    variability .28-.34, the drift's strength slopes .07-.24, the PSE and the
    starting point's -.02-.21.
  - *UVA once* (wTO > .5), a near-duplicate removed only on the illusion
    where its pair is above the cut-off (the user: two parameters redundant
    on one illusion may index different things on another; a first version
    removed a pair on every illusion). Above: the starting point's two
    strengths on all three (.77 / .88 / .78, rho -.99 to -1.00), the drift's
    baseline and difficulty on VH and Ebb (.64; rho 1.00). ML keeps both
    drift ones (.47, rho .98). Removed: ML SP strength (congruent), VH drift
    baseline and SP strength (incongruent), Ebb drift baseline and SP strength
    (congruent); 31 of 36 stay. The most redundant cross-illusion pair is
    boundary ML-Ebb (.38).
  - *hierEGA* through `bootEGA()` (glasso on Spearman, Louvain at both
    levels, network scores, 500 resamples, seed 2026): 8 lower-order
    dimensions (99% of resamples), 3 higher (96%). TEFI now favours the
    hierarchical structure (-39.8 against -36.3 for the lower order). The
    drift's effects form dimensions within each illusion, not across them:
    on ML two (L1 = baseline + difficulty, the near-duplicate pair UVA no
    longer removes there; L2 = the strength slopes and the PSE), on VH one,
    on Ebb one. The baselines form dimensions across illusions: boundary
    (with Ebb's SP strength), drift variability, NDT, outlier proportion (with
    ML's and VH's SP strength). H1 = ML's two drift dimensions; H2 = the VH
    drift, boundary, outlier; H3 = the Ebb drift, drift variability, NDT.
    Least stable: ML's SP strength (.49 lower order, .50 higher), VH's (.74),
    ML's drift strength (congruent) (.74), the Ebb drift at the higher order
    (.71).
  - The two levels drawn with `ggraph` (the user): the parameters' network
    and the lower-order dimensions' network side by side, nodes coloured by
    lower-order dimension, the higher-order ones as rounded convex hulls
    (`ggforce::geom_shape()`: `geom_mark_hull()` needs `concaveman`, not
    installed). Plain Fruchterman-Reingold mixed the dimensions; the layout
    adds a pull of 1 within a lower-order dimension and 0.25 within a
    higher-order one, and draws only the real edges.
  - One matrix of 78 variables: the 11 scores (bold), the 36 parameters and
    the 30 indices, mixed in the order of a hierarchical clustering of
    1 - |r| (the user; it was by kind of variable at first). It forms blocks:
    boundary with the RTs and IES of every illusion (with L4 and H2), each
    illusion's errors with its PSEs and drift PSE, the drift slopes per
    illusion, NDT, drift variability, outlier proportion with the JNDs.
    D-vour dot plot: four background bands, below 1/3 red, 1/3-.5 yellow,
    .5-.75 yellow-green, above green (the user). From its per-illusion blocks (12
    parameters and 10 indices each), "Is the Structure the Same on Every
    Illusion?" is back: ML-VH .91, ML-Ebb .82, VH-Ebb .88, as before.
  - EGAnet 2.4.1 with ggplot2 4.0.3: `bootEGA(EGA.type = "hierEGA",
    scores = "factor")` crashed in its internal item-stability plot (network
    scores run). `bootEGA()`'s default `algorithm` ("walktrap") becomes the
    higher order's unless `lower.algorithm` / `higher.algorithm` are given.
    The higher order names the communities "01".."13" past nine.
    `ggtext::element_markdown()` is not drawn (plotmath bold instead).
  - The old per-illusion analysis is cut to "EGA per Illusion" (the user):
    each illusion's 12 parameters and 10 indices, over its model's
    participants, its own UVA (ML removes SP strength (congruent); VH drift
    baseline and SP strength (incongruent); Ebb drift baseline and SP strength
    (congruent)), then EGA (glasso, walktrap) with `bootEGA()`: ML 4
    dimensions (97% of resamples), VH 3 (95%), Ebb 4 (88%). Removed: the
    per-illusion matrices, the D-vour table of their effects, the stacked
    pooled EGA and the matching to it, the CFA per illusion and across
    illusions, and the CFA scores across illusions.
- **Rank-normalised Pearson instead of Spearman, in `4_reliability.qmd` and
  `5_correlates.qmd`** (the user, 2026-12-17, leaning towards Pearson and
  convinced by the comparison). Every variable is centred within study, then
  replaced by Φ⁻¹((rank − ½) / n) over the participants (the traits:
  standardised within study first); every correlation is then Pearson's
  (UVA, `hierEGA`/`bootEGA`, the per-illusion EGA, the scores' orientation,
  the matrix, `correlationBF` on the values, the R² of the index redundancy).
  Why, against the two alternatives, each run end to end with its own UVA,
  EGA and scores:
  - *Raw Pearson* is driven by heavy tails: the IES on incongruent trials
    (excess kurtosis 54-148), the PSE (14-22), the VH drift's PSE (44), the
    JND (7-10), the outlier proportions (about 4). Against Spearman, 15% of
    the matrix's pairs move by > .05 (up to .22, the IES incongruent's
    correlations shrinking); three trait correlations with BF₀₁ > 3 under
    Spearman get BF₁₀ > 3 (Ebb outlier proportion × Antagonism .084, BF 92),
    and the lapses' higher-order item stability falls to .33-.42.
  - *Spearman* gives the same correlations as rank-normalised Pearson on the
    measured variables (max |Δ| .06, 0.05% of pairs > .05), but mixes two
    coefficients: the networks on ranks, the network scores weighted sums of
    the raw values (the Attentional Lapses score kept the outliers' tail,
    kurtosis 4.5; 0.4 now), and the Bayes factor, a bivariate-normal model,
    on ranks. GLASSO estimates a Gaussian graphical model; rank-normalising
    is the usual fix for non-normal data in network models (the
    nonparanormal, Liu, Lafferty & Wasserman 2009).
  - What changed: UVA keeps the congruent starting-point strength on ML and
    Ebb, the incongruent one on VH (a near tie, wTO .76-.87 for either). The
    lower order is the same 8 dimensions under all three choices. **The
    higher order moved**: Illusion Sensitivity (Ebb) from H3 to H2,
    Attentional Lapses from H2 to H3 (higher-order item stability .70 and
    .24-.68 now, against .71 and .92 under Spearman; |loading| ≤ .35 either
    way). The names were kept: Careful Responding is caution with little VH
    (and, weakly, Ebb) sensitivity; Encoding Precision is long NDT with a
    consistent drift and few lapses (loadings .54, −.24, −.30), but now
    somewhat more cautious (r = .21 with Response Caution, .00 before). The
    per-illusion EGA of VH has 4 dimensions (41% of resamples; 3 at 95%
    under Spearman). Traits: 157 BF₁₀ > 3 (152 before), 543 BF₀₁ > 3 (532);
    140 of the 152 hold; H3 gains Negative Affect (−.08) and
    Conscientiousness (.07), because the Ebb sensitivity left it.
  - The qmds compute the sensitivity themselves: `4_reliability.qmd`'s
    "Sensitivity to the Correlation" (UVA and `hierEGA` under each
    alternative, no resamples; their scores and the raw variables saved in
    the rds), `5_correlates.qmd`'s section of the same name (every trait
    correlation under each, with its own scores). The bootstrapped
    stabilities of the alternatives were computed once, outside the scripts.
  - `dimension_names`' higher-order keys now list the lower-order labels
    ("H2 (L3 Drift (VH), L4 Drift (Ebb), L5 Boundary + Starting Point)"):
    with the old keys ("H2 (L3, L4, L5)"), the reshuffled dimensions would
    have kept their names silently.
- **Why the lapses and the Ebbinghaus sensitivity swap (2026-12-17).** Not
  the data so much as Louvain. Under rank-normalised Pearson, the higher
  order's network has two near-equal partitions: the one used (modularity
  .2657, two Louvain runs in three) and Spearman's, the two dimensions
  swapped (.2677, the other third; the exact optimum over all 4,140
  partitions of the eight scores). EGAnet keeps the most common
  (`consensus.method = "most_common"`, its default for an EGA), and
  `"highest_modularity"` would give Spearman's partition with the same lower
  order (checked, TEFI −40.12 against −39.68). Under Spearman and raw
  Pearson, Louvain finds its partition in every run. Attentional Lapses has
  two links of nearly the same weight (partial r with Response Caution
  −.29, Sensorimotor Latency −.22; between illusions −.26 and −.23, so not a
  trade-off of the fits), the Ebbinghaus sensitivity hardly any (≤ .08).
  **The user kept `most_common`** (2026-12-17), now set explicitly
  (`louvain_consensus`), with a live table of the partitions in
  `4_reliability.qmd`. At the user's request, the structure graph places
  the lower-order dimensions by these links (order within each higher-order
  dimension maximising the |partial r| between neighbours, ties within .05
  to the order of first parameters; spacing 1.35 to 2.1 inches by link
  strength), and their numbers follow that order: L3 Ebb sensitivity, L4 VH
  sensitivity, L6 Attentional Lapses, L7 Sensorimotor Latency, L8 Evidence
  Fluctuation (L3 VH, L4 Ebb, L6 DV, L7 lapses, L8 NDT before).
- **Psychoticism, Makowski et al. 2023 against 2026 (2026-12-17).**
  `5_correlates.qmd`, "Psychoticism: The Published Studies Reconciled".
  The 2023 per-illusion scores (in IllusionGameValidation's
  `data/study3.csv`, with Factor `i`) are random slopes of errors on the
  incongruent strength; they correlate −.66 to −.75 with the congruent error
  rate (all trials) and −.57 to −.74 with the JND of the same illusion, but
  .09/−.05/.22 with the model's sensitivity to it. Their Psychoticism
  correlations reproduce on the 241 matched (ML −.22, BF 56; VH −.19, 12.5;
  i −.17, 5.9) and drop to −.09/−.04/−.01 with the congruent error rate and
  the JND partialled out, not with the lower-order scores (the link sits in
  Validation's trials outside the linear subrange: ML congruent errors ×
  Psychoticism .24 over all trials, .14 within; PCS −.04). The 2026 index
  (incongruent error rate) correlates .69-.84 with the model's sensitivity
  and has evidence of no correlation with Psychoticism on ML and VH, pooled
  and in PCS. Pooled, Psychoticism goes with the JND (.07/.08/.12) and
  Encoding Precision (−.12), and with more Ebbinghaus illusion errors (.08,
  BF 60). A 2023-style slope computed per participant on our trials does
  not reproduce the 2023 scores (r .1-.35 on ML and VH) and was not added.
- **The redundant parameters by their correlation, not UVA (2026-12-17,
  later the same day; the entries above describe the structure before it).**
  The user asked whether the EGA could be confirmed by another method, then
  whether UVA's cut-off should be stricter, and chose a rule instead:
  on each illusion, a parameter correlating above |.95| with one already
  kept there is removed, in the order baseline, strength when incongruent,
  PSE, strength when congruent, difficulty, interactions
  (`redundant_cutoff`, `redundant_priority`, `redundant_reduce()`). 26 of 36
  variables remain (31 with UVA).
  - *Why not UVA.* The 31 variables it kept had a correlation matrix with a
    smallest eigenvalue of 0.0005, and 15 of them a squared multiple
    correlation above .9: the effects of one parameter on one illusion are
    functions of the same random effects (drift baseline and difficulty
    r = .99-1.00, strength incongruent and congruent −.90 to −.99). wTO
    follows that poorly (those pairs at .22-.64). UVA at 0.5 kept the ML
    baseline and difficulty (wTO .46): the old L1, one variable twice, and
    with it the old H1. At 0.40 it removes the strength when incongruent on
    VH and Ebb and keeps its mirror; from 0.35 it removes the boundary of
    two illusions (wTO .32-.37 across illusions) and Response Caution goes.
    A rule at |r| > .90 gives nearly the same lower order; at .80 another
    one (the VH and Ebb baselines together, the VH strength with the
    boundaries), less alike from one study to the next.
  - *The structure now*: 7 lower-order dimensions (90% of 500 resamples;
    item stability 1.00 but for the two starting-point effects in the
    lapses) and 2 higher-order ones. L1 Illusion Sensitivity (ML), L2
    Response Caution, L3 Illusion Sensitivity (VH) in H1 Careful Responding;
    L4 Attentional Lapses, L5 Sensorimotor Latency, L6 Evidence Fluctuation,
    L7 Illusion Sensitivity (Ebb) in H2 Encoding Precision. The two
    higher-order names were carried over by Claude (same contents, less the
    old H1), for the user to confirm. No score is reversed any more.
  - *The higher order is still not settled, and is weak.* Lapses move to
    Careful Responding under Spearman, the Ebbinghaus sensitivity under raw
    Pearson; Louvain is unanimous under each, but modularity is .11-.15 and
    TEFI is the same with and without the higher order (−27.74, −27.70).
  - *Checks run once outside the script* (scratch R, not kept): on the 26
    variables, walktrap gives 6 dimensions (ARI .88 with the 7), an oblimin
    EFA with the 8 factors of a parallel analysis ARI .80, and the
    hierarchical EGA of PCS, Reliability, Suggestibility and Validation
    alone ARI .88, .73, 1.00, 1.00. The exact modularity optimum of the 7
    scores puts the lapses in H1 in Reliability and Suggestibility and the
    Ebbinghaus sensitivity there in PCS and Validation; ML sensitivity with
    caution, and NDT with drift variability, stay together everywhere. An
    EFA of the scores gives the Ebbinghaus sensitivity a communality of .01.
    A CFA was not run: with this collinearity even the 8-factor EFA has an
    RMSEA of .19 (.20 on UVA's 31 variables, with residuals of .017). The drift's baseline correlates
    .48-.53 between illusions but forms no dimension of its own: on each
    illusion it sits with that illusion's strength effects.
  - *EGAnet 2.4.1 bug*: `bootEGA()` failed with "incorrect edge.size value".
    Its plots look edge widths up in a table of weights from 0 to 1
    (`rescale_edges()`), and one network loading is 1.07 (Ebb drift's PSE).
    The qmd replaces that function with `assignInNamespace()` before
    `bootEGA()`; no estimate changes. Also fixed: the matrix's inner frames
    when no cluster holds two lower-order scores of one higher-order
    dimension (an empty table without columns).
  - `5_correlates.qmd` re-rendered: 825 correlations, 154 with BF₁₀ > 3, 528
    with BF₀₁ > 3; conclusions unchanged (Encoding Precision and its parts
    relate the most, |r| ≤ .15; Careful Responding and Response Caution
    evidence of none with all 11 traits). ML sensitivity × Psychoticism is
    now inconclusive (−.04, BF₁₀ 0.36) rather than evidence of none. In the
    Psychoticism section, the 2023 scores correlate .15/−.09/.10 with the
    model's sensitivity, and the 2026 index .60-.91.
- **Names, and "Does the Illusion Game measure illusion sensitivity?"
  (2026-12-17, after the entry above, whose names it replaces).** The user
  asked whether the names fit, whether illusion sensitivity can be told from
  caution and response style, and whether it is shared by the illusions.
  - *Renamed*: L1 "Illusion Sensitivity (ML)" to **"Evidence Strength
    (ML)"** (its score: r −.87 with the ML drift baseline, .60 with the
    empirical PSE), H2 "Encoding Precision" to **"Attentive Responding"**
    (.70 with the 5th percentile of RT, −.59 with the share of responses
    under 300 ms, .44 with the median RT; three RT statistics account for
    70% of it). L4 "Attentional Lapses" to **"Response Lapses"** (the
    user, who turned down "Fast Guessing": responses under 300 ms are faster
    than the NDT, so they are not guesses; and the score does not say why a
    participant lapses, premature responses being as well impulsive as
    inattentive; they are at chance, 49% errors, 0.44% of trials, none in
    73% of participants; the score still goes with easy-trial errors and
    the JND once they are partialled out, .24 and .30). Kept: "Careful
    Responding" (r .91 with Response Caution), and the others. Entries
    above this one say "Attentional Lapses" for the same dimension.
  - *Two sections added to `4_reliability.qmd`*: "The Dimensions and the
    Response Times" (the scores against the fastest responses, the share
    under 300 ms, the median and the slowest, from `trials_all`), and "Does
    the Illusion Game Measure Illusion Sensitivity?" (per illusion, the
    drift's PSE, the raw strength slope and the drift's score against the
    baseline, the empirical PSE, the general parameters of the same and of
    the other illusions; then each measure with itself between illusions,
    corrected by D-vour, with the general parameters partialled out, and
    its range over the studies of 90 or more).
  - *Findings*: the drift's PSE is the sensitivity (D-vour .83-.91; r
    .87-.92 with the empirical PSE; 17%, 18%, 2% from the general
    parameters, 14%, 12%, 2% from those of the other illusions' fits). It
    is illusion-specific (.22, .05, .00 between illusions; .12 for ML-VH
    once the general parameters are partialled out). The raw strength slope
    is confounded with the drift's gain on ML (−.79 with the baseline).
  - *`5_correlates.qmd`*: its "model's sensitivity" is now the drift's PSE
    on each illusion (`sensitivity_of`), not the drift's score. The 2023
    scores correlate −.18/−.25/.07 with it, the 2026 index .92-.93, and
    Psychoticism has evidence of no correlation with it on ML and VH (.02).
  - *Paper*: a commented draft of the point, with notes for the Discussion,
    is in `paper/manuscript.qmd` under Study 2 (its Results are not written
    yet). Its numbers are those of the new section.
- **The √D fits (`lin_ddm5sqrtd_*`), 2026-12-18 ~09:00 UTC: 6 of 8 shards
  done**, exit 0, all saved (~1.1 GB each). Ebb 1-3 (12-17 18:48-23:48,
  rtx-00): R̂ 1.33 / 1.24 / 1.54, divergent 0.1-0.3%, accept 0.91-0.93,
  treedepth 9.00, step 0.0074-0.0081. ML 1, 2, 4 (12-17 20:29 to 12-18
  00:34): R̂ 1.20 / 1.17 / 1.41, divergent 0.1-0.2%, step 0.0085-0.0088.
  Still running at 46 h: Ebb 4 (rtx-00; chain 1 at 1700, chain 2 at 1900 of
  2000: the chain 2 that lagged in warmup on 12-17 has caught up) and ML 3
  (rtx-01; chain 1 done, chain 2 at 1700), ~8 h to go.
- **Their combine and predict queued behind the fits** (the user,
  2026-12-18 ~09:15 UTC), the same way as `weber`'s: one connection, the
  commands generated offline by a copy of `./hpc`, 0.31.0 library and
  runtime. Checked first: all 16 cluster scripts match the repo, the 0.31.0
  library and runtime present, no combined or prediction file, no combine or
  predict of these models queued, both arrays still running, scratch
  writable. Ebbinghaus: combine **12408135** (`general`, 320G,
  `afterok:12250132`), predict **12408136** (`--mem=512G`,
  `afterok:12408135`). Müller-Lyer: combine **12408137**
  (`afterok:12250140`), predict **12408138** (`afterok:12408137`). **When
  done**: check that the 8 chains agree (Ebb 4's and ML 3's REPORTs too) and
  that each predict's `.err` lists all 8 parts, pull both, and re-render
  `3_linearmodels.qmd` (both are in its `variant_files`). If a shard fails,
  its combine never starts (`DependencyNeverSatisfied`): cancel that pair and
  resubmit after the refit. If loo hits `general`'s 8 h wall (`best` ML's
  took 263 min), the predict never starts: resubmit both, the combine on
  `long` with a longer `--time`.
- **The √D fits done, combined, predicted, pulled (2026-12-19).** Ebb 4
  finished 12-18 15:00 (R̂ 1.24, treedepth 9.50, div 0.2%), ML 3 14:36
  (R̂ 1.21, treedepth 9.50, step 0.0048). Combines 12408135/7 (46-49 min,
  loo 43-46 min), predicts 12408136/8 (9-11 min, all 8 parts in the
  `.err`), status 0. The 8 chains of each agree (lp__ range 53 for Ebb, 46
  for ML, at SD ~230), but one chain of each hit max treedepth on nearly
  every iteration: **ML shard 3 chain 2** (step 0.00164 against 0.0078-0.0094,
  0% divergent) and **Ebb shard 4 chain 1** (step 0.00635, 0.1% divergent).
  Same level as the others, so kept, not refitted (unlike `best` ML shard 1,
  whose max-treedepth chain diverged on 19%). Prediction files pulled, md5
  matched (Ebb a2fb7b97..., ML c3ce3239...). Convergence: ML acceptable (pop
  R̂ 1.032, ESS 233), Ebb poor, only just (pop R̂ 1.058 for
  `sd_Participant__bias_Strength`, ESS 106). **ELPD**: Ebb **-13,718.9, the
  best coding on Ebbinghaus**: +243 over `weber` (SE 30; +329, SE 25,
  without the rows with Pareto k > 0.7 in either fit), +553 over
  untransformed (SE 40), +1,990 over `best` (SE 65), so `best` Ebb's deficit
  is all √|S|, and √D alone helps. ML 55,065.1: -53 behind `weber` (SE 29;
  -20, SE 26, on good-k rows), +166 over untransformed (SE 40), +137 over
  `best` (SE 96). With VH's `best` (√D, |S|: -134 behind `weber`, SE 36, but
  -25, SE 28, on good-k rows), √D is first or level on every illusion once
  the poor-k rows are set aside, and `weber` is clearly behind on
  Ebbinghaus. **The retained coding (`weber`, 2026-12-16) is the user's to
  revisit**; nothing switched. `3_linearmodels.qmd` re-rendered with all
  twelve fits, its text updated (convergence, "The Codings Compared", the
  variant figures; their `fig-width` 7.2 -> 8.6 for ML's five columns), and
  the manuscript's author note on the retained coding corrected.
- **Ebbinghaus switched to √D (the user, 2026-12-19): the retained coding is
  now the best of each illusion**, `weber` (log1p(D), |S|) on ML and VH,
  `sqrtd` (√D, |S|) on Ebbinghaus. The model is otherwise identical. The
  user weighed one coding for all against the best per illusion, and took
  the latter because only Ebbinghaus differs and it is the only circle task.
  **Pyllusion's Ebbinghaus difference is an area ratio**: the larger inner
  circle's diameter is `sqrt(1 + |d|) * size_min`
  (`_delboeuf_parameters_sizeinner()`, every release; only commit 9c00cd7,
  reverted two days later in 00516e2, had `(1 + d)`), where ML and VH lines
  are `(1 + d) * size_min`. That allows a different coding but does not
  predict √: under Weber's law log1p of an area ratio is twice that of the
  diameter ratio, the same after rescaling, and a linear code of diameter,
  √(1 + d) − 1, bends less than log1p, not more. The choice rests on the
  ELPD (and the R² search had also picked √ for Ebb's difference, with √|S|).
  Checked before switching, from the prediction files: Ebb participant
  effects under √D correlate ≥ .99 with `weber`'s for everything the
  structure analysis uses (drift baseline .998, strength .999, PSE .996,
  boundary 1.000, NDT .998, sigmadrift .992, poutlier .998); the same 12
  effects pass D-vour > 1/3 on all three (VH holds back those that rise on
  Ebb: boundary difficulty .07 -> .38, drift D×S incongruent .28 -> .47);
  the redundancy rule removes the same Ebb variables (drift D×S congruent
  vs strength incongruent .953 -> .972), so the same 26 variables. Ebb's
  baseline sits at D = 0.22 (middle of the √ range) instead of 0.26.
  Changed: `retained_models` in `3_linearmodels.qmd` (and its Pyllusion
  sentence, which said diameters), `linear_model` (now per illusion) and
  its text in `4_reliability.qmd`, the manuscript's Methods (third variant,
  the retained codings, the area definition), the approximation figure's
  caption and the author notes. `3_linearmodels.qmd`, `4_reliability.qmd`
  and `5_correlates.qmd` re-rendered, so `study2_approximation.png`,
  `study2_structure.png` and `study2_correlates.png` too. **What moved**
  (before/after HTML diffed): the EGA returned the same seven lower-order and
  two higher-order dimensions (the map's guard passed), every dimension score
  correlates ≥ .995 with its `weber` version, and the numbers in the prose
  moved by .01 to .04: higher-order item stability of the lapses and Ebb
  sensitivity .89/.74 -> .93/.78, TEFI -27.77 vs -27.68, lapses–NDT link
  −.31 -> −.32, PSE D-vour .83–.92, Ebb PSE vs boundary −.06 -> −.05, EFA
  Ebb baseline .41 -> .40, 153 (not 154) trait correlations with BF₁₀ > 3 and
  524 with BF₀₁ > 3; Spearman's ρ and raw Pearson now keep 140 and 139 of
  them with no opposite evidence (one each before), and Spearman's ρ now
  removes the same redundant parameters. The paper figure of the correlates
  is unchanged in its counts (143, 39 with BF₁₀ > 3, largest .12). The
  numbers computed once outside the scripts on 2026-12-17 (alternatives'
  item stability, walktrap/EFA ARI, per-study EGAs) were not redone and are
  marked as made with log1p on Ebb. Note: the Ebb outlier proportion
  baseline correlates .998 between codings on raw medians but .948 after
  rank-normalisation (near-tied small values reorder), so its trait
  correlations moved more than the rest (e.g. with Disinhibition .074, BF₁₀
  16, newly with evidence).

### 6.20 The two DDM-6, stanli 0.47.0 and cogmod 0.3.7 (2026-12-31)

**The question** (the user, 2026-12-31): cogmod 0.3.7 makes the DDM's two
remaining variabilities affordable, each on its own. Fit both DDM-6, one model
at a time, in the newest stanli, in parallel enough to stay clear of `long`'s 8
days. This reopens one point of Study 1 at the user's request (6.12).

**The models.** `gam_ddm6ndt` frees `sigmandt` and `gam_ddm6bias` frees
`sigmabias`, each with the same smooth and participant intercept as every
other parameter, on top of DDM-5. cogmod has no boundary variability: the
start point's is the other one there is. Both ask for cogmod >= 0.3.7
(`cogmod` in the registry entry, checked by `fit_model.R`). The DDM-5's 34
priors are identical under `eb4c6a3` (0.3.5) and 0.3.7, so the comparison with
the retained DDM-5 is not confounded by them. Its likelihood did change in
0.3.6, in the tails (cogmod's NEWS).

**What a gradient costs at full data** (Müller-Lyer, 324,580 trials, ms,
stanli 0.47.0). Each cell is the slower of two points: the inits, and the same
with `sigmandt` at 0.13 s or `sigmabias` at 0.5. 64 CPUs were filled with
chains of that size, all timing at once, so memory bandwidth is shared as in
production. CPUs are hyperthreads, as Slurm hands them out.

| | 8 x 8 threads | 4 x 16 | 2 x 32 |
| --- | ---: | ---: | ---: |
| `gam_ddm6ndt`, zen5 (rtx-01) | 92 | 48 | 28 |
| `gam_ddm6ndt`, zen4 (cpu-01) | 133 | 68 | 42 |
| `gam_ddm6ndt`, zen3 (a40-13) | 228 | 124 | 65 |
| `gam_ddm6bias`, zen4 (cpu-01) | 388 | 185 | 92 |
| `gam_ddm6bias`, zen3 (a40-11, a40-14; 2027-01-01) | not timed | 273 | 126 |

For reference, one chain on 16 threads:
- DDM-5: 12 ms on zen5 in 0.47.0, against 72-82 in 0.31.0.
- `gam_ddm6ndt`: 180-205 on zen5 in 0.31.0. CmdStan: 616 on zen4.
- `gam_ddm6bias`: 179-198 on zen5 in 0.31.0. CmdStan: 453 on zen4.

So 0.47.0 is about 4 times faster than 0.31.0 on `gam_ddm6ndt`, 6 times on
DDM-5, and about 9 times faster than CmdStan on `gam_ddm6ndt`.

**The wall can be bounded before the fit.** NUTS makes at most 1,023 gradients
an iteration at tree depth 10, so 1500 + 1000 iterations are at most 2.56 M
gradients, and a chain ends inside 8 days whatever its geometry if a gradient
takes under **270 ms**. DDM-5 on Müller-Lyer ran at that cap (`node_history.md`),
so the bound is a plausible value there, and about twice the DDM-5's 511 on the
other two illusions. Upper bounds in days per chain:

| | 8 threads | 16 | 32 |
| --- | ---: | ---: | ---: |
| `gam_ddm6ndt`, zen5 / zen4 / zen3 | 2.7 / 3.9 / 6.7 | 1.4 / 2.0 / 3.7 | 0.8 / 1.2 / 1.9 |
| `gam_ddm6bias`, zen4 | **11.5** | 5.5 | 2.7 |
| `gam_ddm6bias`, zen3 | not timed | **8.1** | 3.7 |

**The layout: one chain per task, 16 threads, 8 tasks.** `IGC_CHAINS=1
--array=1-8 --cpus-per-task=16`, 128 of `long`'s 140 CPUs, still 8 chains x
(1500 + 1000).
- Threads scale almost linearly (1.8-2.1x from 8 to 16, 1.6-2x from 16 to 32), so
  they shorten a chain at no cost in throughput. More chains would not: each
  pays its own warmup (6.3).
- One chain per task starts as soon as 16 CPUs are free anywhere, and a lost
  task costs one chain rather than two. The risk that kept two chains per task
  (4.5) has been gone since cogmod 0.3.3.
- 32 threads would put only 4 chains at a time under `long`'s cap. It is the
  fallback for `gam_ddm6bias`, with the other half on `verylong` (70 CPUs) and
  `sussexneuro`.
- **Nodes.** `gam_ddm6ndt` is safe on zen5, zen4 and zen3. `gam_ddm6bias`
  on zen3 needs 32 threads: with 16, its bound is over the wall. Exclude rtx-02 (the December bus
  errors, 6.19; its load was 176-207 for 52-100 allocated CPUs). rtx-00 was
  drained ("Kill task failed", since 2026-12-19).

**The commands, once Lustre takes files again** (`lfs df -i /mnt/lustre`).
`gam_ddm6ndt_mullerlyer` was submitted from home instead (next paragraph).
Nothing may be pending when cogmod is installed (2). Seven tasks fill the idle zen4 node and the eighth takes any other:

```bash
./hpc push && ./hpc install-stanli && ./hpc install cogmod
export IGC_BACKEND=stanli IGC_CHAINS=1
./hpc fit gam_ddm6ndt_mullerlyer --array=1-7 --cpus-per-task=16 --mem=32G --constraint=amd_zen4
./hpc fit gam_ddm6ndt_mullerlyer --array=8 --cpus-per-task=16 --mem=32G \
  --exclude=artemis-rtx-02,artemis-general-01,artemis-general-02
```

Look at `sinfo` first: on 2027-01-01 cpu-01 had 120 CPUs free and rtx-01 none.
Left alone, Slurm puts the tasks on zen3. `sbatch --test-only` said 22 January
for any request on `long`, while a real probe of this shape (8 tasks x 16 CPUs,
8 days) started in 20 s: do not plan on its estimate.

**`gam_ddm6ndt_mullerlyer` submitted on 2027-01-01 at ~09:35 UTC** (the user's
go-ahead), stanli 0.47.0, cogmod 0.3.7 (`227c562`), 1500 + 1000, one chain of 16
threads per task, `long`, 8 days, 32G, **from home, not Lustre** (the exports at
the end of this section): **12664595** (shards 1-7, cpu-01, zen4) and
**12664596** (shard 8, rtx-01, zen5). All eight started at once. At most ~2
days a chain by the bounds above. Shards go to
`~/igc_ddm6_20261231/run/models_stanli/`, logs to `run/log/`. **Delete nothing in
that folder until they are done and moved.** When done: check the 8 `lp__` levels,
combine (`general`, 320G), predict, pull, all with the same exports.

The bounds hold: at 4 h 30 min its chains were at ~72 s an iteration on zen4 and
~40 s on zen5, i.e. at the tree depth cap during warmup, at the gradient times
of the table.

**`gam_ddm6bias_mullerlyer` submitted on 2027-01-01 at ~14:18 UTC**, beside it,
at the user's request ("if we have capacity"), same software, run length and
home folder. zen4 and zen5 were full and ~770 CPUs of zen3 were free, hence 32
threads a chain: at most 3.7 days on zen3, 2.7 on zen4. 32G, 8 days, one chain
per task, excluding rtx-02, general-01 and general-02:
- **12665553**, shards 1-2, `verylong` (64 of its 70 CPUs), a40-15.
- **12665554**, shards 3-4, `sussexneuro` (64 CPUs; 82 of the group's 256 were in
  use, so 110 are left to the others), a40-00 and a40-11.
- **12665556**, shards 5-8, `long`, **pending** (`QOSMaxCpuPerUserLimit`) until
  `gam_ddm6ndt` chains end, one for every two of those that finish. They are also the chains to cancel if 1-4 show that the
  model does not sample.

`./hpc push` with the home exports would change the scripts under the pending
shards: not before they have started.

**30 participants, seed 2026** (4,415 trials, 2 chains x (300 + 200)):

| | step size | tree depth | divergent | max Rhat | elpd_loo against DDM-5 |
| --- | ---: | ---: | ---: | ---: | ---: |
| `gam_ddm6ndt` | 0.035 | 7.0 | 0 | 1.08 | **+162.8** (SE 19.6) |
| `gam_ddm6bias` | 0.004 | 10.0 | 1% | 1.22 | +17.5 (SE not computed) |

- **`sigmandt` first.** It samples like the DDM-5 and is informed:
  0.114 s [0.082, 0.151], against a prior median of 0.05 s. That agrees with
  cogmod's own comparison on real data (`benchmarks/ddm7/README.md`).
- **`sigmabias` is the doubtful one.** Every draw is at the tree depth cap, the
  acceptance is 0.64, and its intercept [-4.5, -1.0] on the logit and smooth
  SDs (medians 4 to 8) are wide. 300 warmup iterations are few, so this is not
  a verdict, but every race model that freed its start-point range split into
  modes here (4.10 B). If it does the same at full data, `sigmabias ~ 1 + (1 |
  Participant)` is the variant to try, as for `gam_rdm5r`.
- cogmod's masking result applies: when both ranges are real, `sigmabias` alone
  looks useless. So a `gam_ddm6bias` that gains nothing does not show that the
  start point does not vary.

**stanli 0.47.0, and what its install needs.** Checked against CmdStan at 20
points per model (386 parameters): the log densities agree to 3e-15 and the
gradients to 4e-12 (`sigmandt`) and 5e-10 (`sigmabias`), relative.
- **No runtime to download.** From 0.45.0 the runtime is compiled into the
  package, `stanli_install()` is gone, and GitHub's `stanli_<v>.tar.gz` is only
  the bridge. The full source is on r-universe, which serves the current
  release only: `src_0.47.0/` keeps it.
- **The JIT can be off without an error.** `configure` turns it off unless a
  test compile shows that a * b + c is not fused. That test asks R for
  `CXX20PICFLAGS`, which R 4.3.2's `R CMD config` does not know, so it fails and
  the build is the interpreter alone. `install_stanli.slurm` gives it the flag
  and stops if the JIT is still off. The line to look for is `stanli: compiling
  C++ with -ffp-contract=off`.
- **stanli must load before brms.** It needs RcppParallel >= 6.2 and QuickJSR
  >= 1.8.1, and brms's namespace loads the shared library's 5.1.7 and 1.1.3.
  The newer ones are in stanli's own library, and `fit_model.R` now loads
  stanli first.
- `stanli_thread_safe()` and `get_elapsed_time()` are no longer exported:
  `fit_model.R` uses `:::`.

**Lustre was out of inodes on 2026-12-31, and still at 09:00 on 2027-01-01** (hub `troubleshooting.md`, "No space
left, with space free"), so all of this ran from `~/igc_ddm6_20261231` (NFS):
the test builds of stanli 0.47.0 and cogmod 0.3.7 (`227c562`), the scripts, the
Stan data of the three models and the logs. The Lustre library still has cogmod
0.3.5 (`eb4c6a3`) and no stanli 0.47.0. **Lustre had 6.5 M free inodes again at
14:14 UTC on 2027-01-01** (of 322 M), but both models stay in the home folder
until they are done.
- **The project runs without Lustre** (tested 2027-01-01: push, fit, combine and
  predict on 30 participants, no Lustre file open or mapped by the fit). Every
  path is a variable, and `lib_other` is a copy of the project R library
  without its cogmod. Put these in front of any `./hpc` command:

  ```bash
  H=/its/home/dmm56/igc_ddm6_20261231
  export IGC_USERS_DIR=$H/run IGC_SCRATCH_DIR=$H/run/log IGC_BACKEND=stanli
  export IGC_STANLI_LIB=$H/lib_stanli IGC_R_LIBS=$H/lib_cogmod:$H/lib_other
  ```

  Fits then go to `$H/run/models_stanli/`. Home is NFS, backed up nightly and
  meant for small files: move the fits to Lustre and delete the folder once it
  takes files again. stanli writes no CSVs, so a fit is light on it.
- `./hpc push` hit it first. `tar` deletes a file before it writes the new one,
  so unpacking over the scripts removed all 16 from the cluster. They were
  pushed again and checked by md5. `push` now unpacks into a staging directory
  and renames, so a full disk leaves the scripts as they were.

---

## 7. Open questions

1. **How long is the full-data cold-start transient, and does warmup 1000
   clear it?** The warmup-300 pilot (4.4.1) shows > 300 iterations at 1023
   leapfrog steps (~80 s each) and no adaptation. Warmup 1000 has never been
   run at full data. The first production `gam_lnr` job answers this — see 6.1.
   *Interim, 2026-09-18:* 1 h 15 m in, job 11385713 had not reached iteration
   100, i.e. >40 s per warmup iteration, so warmup 1000 costs 12-17 h. That is
   consistent with the 12-20 h per chain projected in 4.4.1 and comfortably
   inside the 2-day `--time`, but it is also what rules out the 8 h partition
   for full data (6.3). *Answered (4.11):* warmup 1000 adapted every model
   except the Ebbinghaus LNR pair, and costs 10-56 h per chain depending on
   the model.
5. **Does warmup 1500 clear the Ebbinghaus LNR drift?** (4.10 C, 4.11) Both
   LNR models on that illusion ended warmup 1000 with step sizes ~1e-4 and
   chains still moving. If 1500 does not fix it, reparametrise rather than
   lengthen again.
2. **Does cogmod 0.3.3 hold at production scale?** (4.5) The init rejections
   and their root cause are understood and fixed, and a 30-participant smoke
   test on 2026-09-18 started all four chains cleanly, but the failure rate
   grew with N, so the full-data run is the real test. If it holds, 1 chain x
   16 threads per task becomes the better layout.
3. **Do `gam_ddm4` / `gam_ddm5` cost the same per iteration as `gam_lnr`?** At
   30 participants they did (DDM-5 ~1.4x). Not yet measured at scale — the two
   production jobs give the DDM-4 half of the answer.
4. **Does `gam_lnr6` pay for itself?** A free `sigmabias` costs ~15% more per
   gradient and adds a sixth 2-D smooth; whether the start-point range is
   identified at all on this data is what the `waic` comparison against
   `gam_lnr` is for.

*Answered:* `combine_model.R` — run against real shards on 2026-09-18 and
now working; it turned up three bugs the old `combine_models.R` had never had
the chance to show (no `library(cogmod)`, so `add_criterion("waic")` could not
resolve `log_lik_cogmod_lnr()`; a hardcoded `ndraws = 1500` that errors on any
fit with fewer draws; and the inherited `$file` slot that made
`add_criterion()` overwrite shard 1 with the combined fit). Runtime scaling
(4.4, sublinear), memory (4.3, ~6.3-6.5 GB/chain),
initialisation (4.5, root cause found and fixed in cogmod 0.3.3), sampler
health (4.6, clean), warmup length (4.4.1: 300 is enough below full data, and
not enough at it). *Closed by decision:* warm start — not used (2026-09-17),
machinery removed (2026-09-18); `verylong` — not worth it.

## 8. File map

| file | role |
| --- | --- |
| `hpc` | the driver — check/setup/push/install/precompile/models/fit/combine/predict/priors/archive/progress/queue/log/ls/pull/cancel/sh |
| `refit_colleagues.md` | step-by-step for a colleague's account in the 2026-10-13 refit (6.5) |
| `install_pkgs.R` | builds the project R library (`./hpc install`); enforces cogmod >= 0.3.5 (`IGC_COGMOD_MIN`) |
| `precompile.R` | builds the CmdStan precompiled header (`./hpc precompile`) |
| `models.R` | **the model registry** — one entry per model, read by everything else; also Study 2's linear subrange (`igc_linear_ranges`, 6.17) |
| `fit_model.R` | fits the model named by `IGC_MODEL`, one shard per array task |
| `fit.slurm` | array job for the above; its `#SBATCH` defaults are the production config |
| `combine_model.R` | merges one model's shards, adds `loo`, keeps them |
| `combine.slurm` | job for the above |
| `README.md` | command reference, partition quotas, PCH detail |
| `keep_stored_basis.R` | `keep_stored_basis()`, the local workaround for 3.9 |
| `hpc.local` | **gitignored** — this machine's account settings |
| `server.md` | **gitignored** — local notes on this project's cluster directories (account, keys and VPN live in the lab hub's `hpc/private/`) |
