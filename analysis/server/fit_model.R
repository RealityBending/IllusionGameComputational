# =========================================================================
# Fit ONE model, as one shard of an array job
# =========================================================================
# Which model is IGC_MODEL (see models.R); which shard is SLURM_ARRAY_TASK_ID.
# Each shard writes <model>_<illusion>_<task>.rds into IGC_MODELS_DIR and
# combine_model.R merges them. Submitted by `./hpc fit <model>`.
#
# Production fits are cold starts: cogmod_inits() plus Stan's own adaptation.
# The warm-start machinery (inits / inverse metric / step size carried over
# from a pilot fit) was removed on 2026-09-18 -- the decision is to run cold,
# and cogmod 0.3.3 fixed the two things that made cold starts expensive.

# stanli goes first, before brms: from 0.45.0 it needs a newer RcppParallel
# and QuickJSR than the shared library's, which brms's namespace loads (through
# rstan), and a session holds one version of each (AGENT.md 6.20). They are in
# stanli's own library, next to it. What the backend is for is under "Backend".
if (Sys.getenv("IGC_BACKEND") == "stanli") {
  invisible(loadNamespace("stanli", lib.loc = Sys.getenv("IGC_STANLI_LIB")))
}
library(brms)
library(cogmod) # remotes::install_github("DominiqueMakowski/cogmod@dev")
library(dplyr)

# New fits use cogmod >= 0.3.5 (decision 2026-10-12, AGENT.md 2). 0.3.3 fixed
# the LNR/LogNormal tail gradient and the init jitter (AGENT.md 4.5); 0.3.4
# changed the priors of every model with a smooth, and 0.3.5 those of every
# model (`poutlier`, and the DDM's `boundary` and `bias`), so a fit made with
# an older one is on other priors than the new ones. Fail in the first second
# rather than the twentieth hour. IGC_COGMOD_MIN=0.3.4 at submission lets a
# shard of an older model run while the library is still 0.3.4; it cannot
# bring 0.3.4 back once 0.3.5 is installed. combine_model.R refuses shards of
# mixed versions.
cogmod_min <- Sys.getenv("IGC_COGMOD_MIN", unset = "0.3.5")
if (utils::packageVersion("cogmod") < cogmod_min) {
  stop("cogmod ", utils::packageVersion("cogmod"), " is too old; need >= ", cogmod_min, ". ",
       "Run  ./hpc install cogmod", call. = FALSE)
}

# Backend. "cmdstanr" is production. "stanli" (2026-10-17, a speed test on
# gam_lnr_mullerlyer) samples the same program -- brms's Stan code and data,
# reduce_sum included -- in stanli, which interprets it over precompiled Stan
# Math kernels (cogmod's benchmarks/stanli/README.md: exact, and 0.53-0.75x
# cmdstanr's wall time on simulated multilevel race models, stanli 0.21.0).
# Its shards have the production names, so ./hpc gives them their own
# IGC_MODELS_DIR (models_stanli/).
backend <- Sys.getenv("IGC_BACKEND", unset = "cmdstanr")
if (!backend %in% c("cmdstanr", "stanli")) {
  stop("IGC_BACKEND must be 'cmdstanr' or 'stanli', not '", backend, "'", call. = FALSE)
}
if (backend == "stanli") {
  # stanli was loaded at the top, alone from its own library
  # (cogmod_stanli/R_libs_<version>), so that nothing installed there can
  # shadow the production brms 2.21.0: both arms have to sample the program the
  # same brms writes. The first one, 0.21.0's, also held brms 2.23.1.
  # `:::` because 0.45.0 stopped exporting this one and get_elapsed_time().
  if (!stanli:::stanli_thread_safe()) {
    stop("this stanli runtime has no thread support", call. = FALSE)
  }
}

# Sampler, within stanli (2026-11-24, the Study 2 test): "nuts", stanli's own
# NUTS (sample_model(), the default and what every stanli fit so far used), or
# "nutpie", the nuts-rs sampler through nutpieR (stanli::sample_nutpie(), from
# stanli 0.31.0), whose mass-matrix adaptation can be low-rank
# (IGC_NUTPIE_ADAPTATION, "low_rank" or "diag"). nutpieR is installed in the
# stanli library, and loaded from there. nutpie drives stanli's runtime over
# its BridgeStan interface, one thread per chain: brms's reduce_sum is not
# parallelised, so its chains run on one core each (cores = chains).
sampler <- Sys.getenv("IGC_SAMPLER", unset = "nuts")
if (!sampler %in% c("nuts", "nutpie")) {
  stop("IGC_SAMPLER must be 'nuts' or 'nutpie', not '", sampler, "'", call. = FALSE)
}
if (sampler == "nutpie" && backend != "stanli") {
  stop("IGC_SAMPLER=nutpie needs IGC_BACKEND=stanli", call. = FALSE)
}
nutpie_adaptation <- Sys.getenv("IGC_NUTPIE_ADAPTATION", unset = "low_rank")
if (sampler == "nutpie") {
  loadNamespace("nutpieR", lib.loc = Sys.getenv("IGC_STANLI_LIB"))
}

source("models.R")

spec <- igc_model(Sys.getenv("IGC_MODEL", unset = ""))

# A model may need a newer cogmod than the floor above (models.R, `cogmod`)
if (!is.null(spec$cogmod) && utils::packageVersion("cogmod") < spec$cogmod) {
  stop(spec$name, " needs cogmod >= ", spec$cogmod, ", not ",
       utils::packageVersion("cogmod"), ". Run  ./hpc install cogmod", call. = FALSE)
}

task_id <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "1"))
total_cores <- as.numeric(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "2"))

# Chains per array task. Each chain is a separate OS process with its own copy
# of the data and AD stack, so this is the main driver of per-task memory.
# Two is the working compromise: threading scales nearly linearly, so more
# chains per task buys no throughput, while a single chain would put the whole
# task on one chain's survival.
chains_per_task <- as.integer(Sys.getenv("IGC_CHAINS", unset = "2"))
threads_per_chain <- total_cores / chains_per_task # 16 cores / 2 chains = 8 threads

# Output directory (set by ./hpc; falls back to ./models locally)
models_dir <- Sys.getenv("IGC_MODELS_DIR", unset = "models")
dir.create(models_dir, recursive = TRUE, showWarnings = FALSE)

# "never" makes a resubmitted array skip shards whose .rds already exists, so a
# job killed at the wall resumes instead of restarting. The catch is that a
# stale shard is reused silently even if the formula or data changed -- so a
# shard from another cogmod or run length stops the job (see "Reuse" below),
# and you can force a clean refit with:  IGC_FILE_REFIT=always ./hpc fit <model>
# This script does the reuse and the save itself (see "Save" below), so brms's
# third value, "on_change", is not supported.
file_refit <- Sys.getenv("IGC_FILE_REFIT", unset = "never")
if (!file_refit %in% c("never", "always")) {
  stop("IGC_FILE_REFIT must be 'never' or 'always', not '", file_refit, "'", call. = FALSE)
}

# Warmup 1,500 + 1,000 draws per chain since 2026-10-13 (1,000 + 500 until
# 2026-10-09, then 1,000 + 1,000). The draws: at 500, b_ndt_Intercept had a
# bulk ESS of 53-310 and the per-participant solutions never switched
# (AGENT.md 4.10). The warmup: on Ebbinghaus both LNR models were still
# drifting through their sampling phase after warmup 1,000 (step size ~1e-4,
# AGENT.md 4.10 C), and a longer warmup is the cheapest thing to try before
# reparametrising; for the converged models it buys nothing measurable. 1,500
# is the most the slowest models afford inside long's 8-day wall: a warmup
# iteration costs 0.75-1.5x a sampling one, and at 1,500 + 1,000 the slowest
# LNR-6 / RDM-5 chains measured so far project to 5.8-6.6 days, at 2,000 +
# 1,000 to 6.8-7.9 (AGENT.md 4.11). A shard that hits the wall is lost.
# combine_model.R refuses to merge shards of different lengths, so do not push
# a change to these while an array has pending tasks.
warmup <- as.integer(Sys.getenv("IGC_WARMUP", unset = "1500"))
iter <- warmup + as.integer(Sys.getenv("IGC_SAMPLES", unset = "1000"))

cat(sprintf(
  "config: model=%s illusion=%s shard=%d warmup=%d samples=%d chains=%d threads/chain=%g refit=%s backend=%s sampler=%s\n",
  spec$name, spec$illusion, task_id, warmup, iter - warmup,
  chains_per_task, threads_per_chain, file_refit, backend,
  if (sampler == "nutpie") paste0("nutpie (", nutpie_adaptation, ")") else sampler
))
if (backend == "stanli") {
  cat("stanli", format(utils::packageVersion("stanli")), "from", find.package("stanli"),
      "- brms", format(utils::packageVersion("brms")), "from", find.package("brms"), "\n")
}
if (sampler == "nutpie") {
  cat("nutpieR", format(utils::packageVersion("nutpieR")), "from", find.package("nutpieR"), "\n")
}
# Above the 0.3.5 floor nothing stops a newer cogmod, and 0.3.6 changes the
# DDM likelihood when `sigmadrift` is estimated (its NEWS). Even "0.3.5" on
# `dev` spans commits whose priors code differs (eb4c6a3, 2026-10-13, which
# dmm56's library holds, to 6463109, 2026-10-20). Fits meant to sit side by
# side must show the same version and commit here.
cogmod_sha <- utils::packageDescription("cogmod")$RemoteSha
cat("cogmod", format(utils::packageVersion("cogmod")), if (is.null(cogmod_sha)) "(no commit recorded)" else cogmod_sha,
    "from", find.package("cogmod"), "\n")


# Data --------------------------------------------------------------------
# Read straight from GitHub: the compute nodes have outbound internet, so
# nothing but code needs pushing.

df <- rbind(
  read.csv("https://raw.githubusercontent.com/RealityBending/IllusionGameComputational/refs/heads/main/data/illusion_part1.csv"),
  read.csv("https://raw.githubusercontent.com/RealityBending/IllusionGameComputational/refs/heads/main/data/illusion_part2.csv"),
  read.csv("https://raw.githubusercontent.com/RealityBending/IllusionGameComputational/refs/heads/main/data/illusion_part3.csv")
)
df$Illusion_Difference <- abs(df$Illusion_Difference)
df$Illusion_Effect <- factor(
  ifelse(df$Illusion_Strength >= 0, "Conflicting", "Facilitating"),
  levels = c("Conflicting", "Facilitating")
)

# Normalize the predictors within illusion, keeping the sign of the strength
# (which side of the illusion the trial is on).
#
# Difference is centred on [-1, 1] rather than [0, 1] (2026-09-20): 0 is the
# per-illusion mid-point difficulty instead of the hardest trial. For the t2()
# smooths this is an affine reparametrisation and changes nothing -- the basis
# moves with the data, and mgcv centres the smooth regardless, so the intercept
# was never the value at difficulty 0. It is for the parametric predictors
# planned next, where it puts the intercept at mid-difficulty rather than at the
# near-impossible end (noisiest data, and collinear with the slope).
#
# Strength is already centred: normalize(abs()) over a range that starts at 0,
# times the sign, puts 0 at "no illusion".
#
# restore_units() in the .qmd files is the inverse and must match it: a fit made
# under one parametrisation cannot be read with the other.
df <- mutate(df,
  Illusion_DifferenceZ = 2 * as.numeric(datawizard::normalize(Illusion_Difference)) - 1,
  Illusion_StrengthZ = sign(Illusion_Strength) * as.numeric(datawizard::normalize(abs(Illusion_Strength))),
  .by = "Illusion_Type"
)

# The centre of each study's ISI window, from all of its trials and before any
# subsetting below: the linear models (Study 2) centre the ISI on it. The
# window is a design constant of the study (0.5-1.0, 0.6-1.1 or 1.0-1.5 s), so
# it must not depend on which participants a test draws.
df$ISI_centre <- stats::ave(df$ISI, df$Dataset, FUN = function(x) (min(x) + max(x)) / 2)

# Subset size. Production is "all"; set IGC_NPARTICIPANTS=30 for a smoke test.
# The subset is the first N participants of the files, who all come from one
# study (Validation), unless IGC_PARTICIPANT_SEED is set: then N participants
# of this model's illusion are drawn at random with that seed, which spreads
# them over the studies.
n_participants <- Sys.getenv("IGC_NPARTICIPANTS", unset = "all")
participant_seed <- Sys.getenv("IGC_PARTICIPANT_SEED", unset = "")
if (!identical(tolower(n_participants), "all")) {
  if (nzchar(participant_seed)) {
    set.seed(as.integer(participant_seed))
    keep <- sample(unique(df$Participant[df$Illusion_Type == spec$illusion]),
                   as.integer(n_participants))
    set.seed(NULL)
  } else {
    keep <- unique(df$Participant)[seq_len(as.integer(n_participants))]
  }
  df <- df[df$Participant %in% keep, ]
}

data <- df[df$Illusion_Type == spec$illusion, ]

# Study 2's linear models: the range of stimuli and the predictors of the
# registry entry (models.R, igc_linear_data())
if (!is.null(spec$linear)) {
  data <- igc_linear_data(data, spec$linear)
  cat("linear: difference", spec$linear$difference, "(", spec$linear$transform_difference, ")",
      "strength +-", spec$linear$strength, "(", spec$linear$transform_strength, ") | studies:",
      paste(sort(unique(data$Study)), collapse = ", "), "\n")
}
cat("participants:", length(unique(data$Participant)), " rows:", nrow(data), "\n")


# Fit ---------------------------------------------------------------------

f <- spec$formula()

# cogmod's family-aware priors, plus normal(0, 2) on the slopes brms would
# otherwise leave flat. poutlier keeps cogmod's own prior on its intercept; it
# had no slopes until Study 2's linear models gave it the ISI's, which are
# filled like any other's (for every other model poutlier has no `b` row, and
# the loop skips it).
#
# 2, not 1: until 2026-10-12 this was normal(0, 1), and DDM-5's first `mu`
# smooth column sat at +-2.2-2.5, past the 99th percentile in two illusions
# (1_models.qmd, cogmod_priors_review.md). The t2() columns have an rms near
# 1, so this is about 2 link units of linear trend, and the largest slope
# seen so far (2.5) sits at z = 1.3: weak, but proper. The
# user chose to widen it here rather than have cogmod scale the response's
# smooth slopes. Once cogmod sets `boundary` and `bias` slopes itself (0.3.5),
# this reaches only `mu`.
#
# Only the FLAT ones. cogmod already names a slope prior for the dpars it knows
# to be hard to identify, and it is tighter than this blanket on purpose:
# normal(0, 0.2) for `ndt` and normal(0, 0.5) for `sigmadrift` / `sigmabias` /
# `sigmandt`. Until 2026-09-18 this loop overwrote those with normal(0, 1)
# unconditionally, i.e. it widened by 5x and 2x exactly the priors cogmod had
# tightened. Measured over gam_ddm7: `mu`, `bias` and `boundary` arrive flat and
# want filling; the other four arrive set and must be left alone.
priors <- cogmod_priors(f, data)
for (par in c("", setdiff(unique(priors$dpar), ""))) {
  # The blanket `b` row for this dpar: class "b" with no coef, no group.
  blanket <- priors$class == "b" & priors$dpar == par &
    !nzchar(priors$coef) & !nzchar(priors$group)
  # No row at all: this dpar has no slopes (an intercept-only formula, e.g.
  # sigmabias in gam_rdm5r), and brms rejects a prior on a `b` that does not
  # exist. Every other model has the row for every dpar but poutlier.
  if (!any(blanket)) next
  if (any(blanket & nzchar(priors$prior))) next # cogmod set it; keep it
  priors <- c(priors, brms::prior_string("normal(0, 2)", class = "b", dpar = par),
              replace = TRUE)
}

# One-line summary per fit so runs can be compared from the .out logs alone.
report_fit <- function(m, name, wall_min) {
  np <- brms::nuts_params(m) # post-warmup draws only
  stat <- vapply(split(np$Value, np$Parameter), mean, numeric(1))
  rh <- brms::rhat(m)
  ne <- brms::neff_ratio(m)
  cat(sprintf(
    "REPORT %s | wall %.1f min | n_leapfrog %.0f | treedepth %.2f | stepsize %.3g | divergent %.3f | accept %.2f | max Rhat %.3f | min neff_ratio %.3f | n params %d\n",
    name, wall_min, stat[["n_leapfrog__"]], stat[["treedepth__"]], stat[["stepsize__"]],
    stat[["divergent__"]], stat[["accept_stat__"]], max(rh, na.rm = TRUE),
    min(ne, na.rm = TRUE), length(rh)
  ))
  md <- attr(m$fit, "metadata")
  if (!is.null(md$time)) {
    cat("REPORT time per chain (s):\n")
    print(md$time)
  }
  if (!is.null(m$stanli$elapsed)) {
    cat("REPORT time per chain (s), stanli:\n")
    print(m$stanli$elapsed)
  }
  if (!is.null(md$step_size)) {
    cat("REPORT adapted step sizes:", format(unlist(md$step_size), digits = 3), "\n")
  }
  invisible(stat)
}

shard_name <- sprintf("%s_%s_%d", spec$name, spec$illusion, task_id)
shard_file <- file.path(models_dir, paste0(shard_name, ".rds"))

# Save --------------------------------------------------------------------
# On 2026-10-05 five shards sampled for 23-33 h and then died in saveRDS
# ("error writing to connection", Lustre briefly unwritable), leaving truncated
# .rds files and no draws: brm() wrote the shard straight to its final name,
# and the Stan CSVs were in the node's tempdir, deleted with the job. So:
# - the Stan CSVs go to models/stan_csv/<shard>_<job>/ on Lustre and are only
#   deleted once the shard is safely saved. After a failed save, rebuild the
#   fit from them instead of resampling: ./hpc rebuild <model> <shard> <job>
#   runs this script with IGC_REBUILD_JOB set ("Rebuild" below).
# - the shard is written to <shard>.rds.tmp and renamed, so a failed write
#   never leaves a half-written file under the shard's name.
save_shard <- function(m, file, keep_dir) {
  tmp <- paste0(file, ".tmp")
  ok <- tryCatch({
    saveRDS(m, tmp)
    file.rename(tmp, file)
  }, error = function(e) {
    cat("saveRDS failed:", conditionMessage(e), "\n")
    FALSE
  })
  if (!isTRUE(ok)) {
    unlink(tmp)
    stop("could not save ", file, ". The Stan CSVs are kept in ", keep_dir, call. = FALSE)
  }
}

# Reuse a finished shard (file_refit = "never"). An unreadable one -- a
# truncated write from before the .tmp rename -- is refitted, as brms did.
m <- NULL
if (file_refit == "never" && file.exists(shard_file)) {
  m <- tryCatch(readRDS(shard_file), error = function(e) {
    cat("existing shard unreadable (", conditionMessage(e), "); refitting\n")
    NULL
  })
}

# Only a shard of this very run is reused. One from an older generation (below
# the cogmod floor, or another warmup or draw count) would otherwise be adopted
# as if it had just been fitted. Stop rather than refit over it, since it may
# be the only copy. Added for the 2026-10-13 refit (./hpc archive). The
# sampler counts too: a stanli shard is stamped with its version (0.21.0 for
# the LNR test, 0.22.2 from the RDM-5 test on), and a resumed array must not
# mix two.
if (!is.null(m)) {
  old_cogmod <- if (is.null(m$cogmod$version)) "unrecorded" else m$cogmod$version
  old_run <- c(m$fit@sim$warmup, m$fit@sim$iter)
  # A stanli shard made before the sampler was recorded is stanli's own NUTS
  old_sampler <- if (is.null(m$stanli$version)) "cmdstanr" else
    paste("stanli", m$stanli$version, if (is.null(m$stanli$sampler)) "nuts" else m$stanli$sampler)
  this_sampler <- if (backend == "stanli") {
    paste("stanli", format(utils::packageVersion("stanli")),
          if (sampler == "nutpie") paste0("nutpie-", nutpie_adaptation) else "nuts")
  } else "cmdstanr"
  if (old_cogmod == "unrecorded" || package_version(old_cogmod) < cogmod_min ||
      !isTRUE(all(old_run == c(warmup, iter))) || old_sampler != this_sampler) {
    stop(shard_file, " is from another run (cogmod ", old_cogmod, ", ", old_run[1],
         " warmup + ", old_run[2] - old_run[1], " draws, ", old_sampler,
         "; this run wants cogmod >= ", cogmod_min, ", ", warmup, " + ", iter - warmup,
         ", ", this_sampler, "). Move it aside ",
         "(./hpc archive) or refit over it (IGC_FILE_REFIT=always).", call. = FALSE)
  }
  cat("reusing existing shard", shard_file, "\n")
}

csv_dir <- file.path(models_dir, "stan_csv",
                     paste0(shard_name, "_", Sys.getenv("SLURM_ARRAY_JOB_ID", unset = "local")))

t0 <- Sys.time()

# Rebuild ------------------------------------------------------------------
# A shard whose save failed, rebuilt from the CSVs kept in
# models/stan_csv/<shard>_<IGC_REBUILD_JOB>/ (added 2026-11-24, when
# gam_rdm5r_mullerlyer shard 2 sampled for 8.8 days and then hit "error
# writing to connection"). It does what brm() does after sampling, as brms
# 2.21.0 writes it (brm() and .fit_model_cmdstanr()): the brmsfit from the
# cmdstanr arm's own call with empty = TRUE, the draws from brms's
# read_csv_as_stanfit(), then rename_pars(). No compile, no sampling. The
# CmdStanModel attribute stays empty, which only update() without
# recompilation would miss. Nothing is saved unless the result matches a
# sibling shard of the same array (Stan code, data, Stan data, parameters, run
# length, cogmod). The CSVs are kept: delete them once the model is combined.
rebuild_job <- Sys.getenv("IGC_REBUILD_JOB", unset = "")
if (nzchar(rebuild_job)) {
  if (backend != "cmdstanr") stop("IGC_REBUILD_JOB rebuilds cmdstanr shards only", call. = FALSE)
  if (!is.null(m)) stop(shard_file, " already exists: nothing to rebuild", call. = FALSE)
  csv_dir <- file.path(models_dir, "stan_csv", paste0(shard_name, "_", rebuild_job))
  csv_files <- sort(list.files(csv_dir, pattern = "[.]csv$", full.names = TRUE))
  if (!length(csv_files)) stop("no Stan CSVs in ", csv_dir, call. = FALSE)
  cat("rebuild: from", length(csv_files), "CSVs in", csv_dir, "\n")

  # The run as CmdStan recorded it, which is what brm() was called with.
  meta <- cmdstanr::read_cmdstan_csv(csv_files, variables = "", sampler_diagnostics = "")$metadata
  if (!isTRUE(meta$iter_warmup == warmup && meta$iter_sampling == iter - warmup)) {
    stop("the CSVs are ", meta$iter_warmup, " warmup + ", meta$iter_sampling,
         " draws; this run is ", warmup, " + ", iter - warmup, call. = FALSE)
  }
  chains_per_task <- length(csv_files)
  # threading() sets the grainsize from the thread count, and the grainsize is
  # in the Stan data, so it has to be the sampling job's, not this one's.
  threads_per_chain <- as.numeric(meta$threads_per_chain)
  if (length(threads_per_chain) != 1 || is.na(threads_per_chain)) {
    stop("the CSVs do not record the threads per chain", call. = FALSE)
  }
  cat("rebuild: chains", chains_per_task, " threads/chain", threads_per_chain, "\n")

  # The cmdstanr arm's brm() below, argument for argument (output_dir included:
  # brm() keeps it in stan_args), plus empty = TRUE. Keep the two in step.
  m <- brm(f,
    data = data,
    prior = priors,
    init = cogmod_inits(f, data),
    stanvars = cogmod_stanvars(f),
    backend = "cmdstanr",
    warmup = warmup,
    iter = iter,
    algorithm = "sampling",
    chains = chains_per_task,
    cores = chains_per_task,
    threads = threading(threads_per_chain),
    stan_model_args = list(
      stanc_options = list("O1"),
      cpp_options = list(STAN_CPP_OPTIMS = TRUE, STAN_NO_RANGE_CHECKS = TRUE)
    ),
    output_dir = csv_dir,
    empty = TRUE
  )
  m$fit <- brms:::read_csv_as_stanfit(csv_files, variables = meta$stan_variables,
                                      model = NULL, exclude = brms:::exclude_pars(m),
                                      algorithm = "sampling")
  m <- brms:::rename_pars(m)

  # Check against a sibling shard before saving anything. The shard takes the
  # sibling's cogmod stamp: the array that sampled it loaded that cogmod, and
  # the installed one only has to write the same program and priors.
  sib <- list.files(models_dir, full.names = TRUE,
                    pattern = paste0("^", spec$name, "_", spec$illusion, "_[0-9]+[.]rds$"))
  sib <- setdiff(sib, shard_file)
  if (!length(sib)) stop("no sibling shard of ", spec$name, " to check the rebuild against", call. = FALSE)
  ref <- readRDS(sib[1])
  checks <- c(
    stancode = identical(brms::stancode(m), brms::stancode(ref)),
    data = isTRUE(all.equal(m$data, ref$data)),
    standata = isTRUE(all.equal(unclass(brms::standata(m)), unclass(brms::standata(ref)))),
    variables = identical(brms::variables(m), brms::variables(ref)),
    draws = brms::ndraws(m) == brms::ndraws(ref),
    run = identical(c(m$fit@sim$warmup, m$fit@sim$iter), c(ref$fit@sim$warmup, ref$fit@sim$iter)),
    cogmod = identical(format(utils::packageVersion("cogmod")), ref$cogmod$version)
  )
  m$cogmod <- ref$cogmod
  cat("rebuild: checked against", basename(sib[1]), "- cogmod installed",
      format(utils::packageVersion("cogmod")), utils::packageDescription("cogmod")$RemoteSha,
      "/ sibling", ref$cogmod$version, ref$cogmod$sha, "\n")
  print(checks)
  if (!all(checks)) {
    stop("the rebuilt shard differs from ", basename(sib[1]), " in: ",
         paste(names(checks)[!checks], collapse = ", "), ". Nothing saved.", call. = FALSE)
  }
  rm(ref)

  save_shard(m, shard_file, keep_dir = csv_dir)
  chk <- readRDS(shard_file)
  if (brms::ndraws(chk) != brms::ndraws(m)) stop(shard_file, " does not read back", call. = FALSE)
  rm(chk)
  cat("rebuild: saved", shard_file, "- the CSVs in", csv_dir, "are kept\n")
}

if (is.null(m) && backend == "stanli") {
  dir.create(csv_dir, recursive = TRUE, showWarnings = FALSE)
  # brm() up to the point where it would compile: the program, data and
  # threading (reduce_sum, grainsize) the cmdstanr arm samples.
  m <- brm(f,
    data = data,
    prior = priors,
    stanvars = cogmod_stanvars(f),
    backend = "cmdstanr",
    warmup = warmup,
    iter = iter,
    chains = chains_per_task,
    threads = threading(threads_per_chain),
    empty = TRUE
  )
  sm <- stanli::stanli_model(
    code = as.character(brms::stancode(m)),
    data = lapply(unclass(brms::standata(m)), identity),
    threads_per_chain = threads_per_chain
  )
  # The same cogmod_inits() as the cmdstanr arm
  inits <- cogmod_inits(f, data)
  # brm() leaves cmdstanr's seed random; stanli's default is 1 for every shard.
  seed <- sample.int(.Machine$integer.max, 1)
  cat("stanli seed", seed, "\n")
  if (sampler == "nutpie") {
    # nutpie takes the inits as they are, on the constrained scale, one call
    # of the function per chain, and draws in (-2, 2) on the unconstrained
    # scale whatever they leave out. Its warmup is the same length as NUTS's
    # here, rather than nutpie's own default (400, or 800 for low-rank), so
    # that the two samplers are compared on the same run.
    sfit <- stanli::sample_nutpie(sm,
      chains = chains_per_task,
      seed = seed,
      warmup = warmup,
      samples = iter - warmup,
      adaptation = nutpie_adaptation,
      init = inits,
      cores = chains_per_task,
      refresh = 100,
      progress = "text"
    )
  } else {
    # A parameter declared with one dimension and one element (a `vector[1]`)
    # must reach unconstrain() as a one-element array. cogmod_inits() up to
    # 0.3.5 gives it as a bare number, which stanli 0.31.0 reads as a scalar
    # and refuses ("variable name=sd_2; dims declared=(1); dims found=()"):
    # brms's `sd_k` of a group-level term on its own, such as `(1 | Study)` in
    # the linear models, killed all four tasks of 11845408 (AGENT.md 6.19).
    # stanli 0.25.0 accepted it, and cmdstanr boxes such values itself before
    # writing its JSON. cogmod 0.3.6 sets the dim, which this then leaves alone.
    one_d <- Filter(function(d) length(d$dims) == 1,
                    cogmod:::.stan_param_decls(as.character(brms::stancode(m))))
    one_d <- vapply(one_d, `[[`, character(1), "name")
    box_one_element <- function(x) {
      for (nm in intersect(names(x), one_d)) {
        if (is.null(dim(x[[nm]])) && length(x[[nm]]) == 1) x[[nm]] <- array(x[[nm]], dim = 1L)
      }
      x
    }
    init_l <- lapply(seq_len(chains_per_task), function(i) box_one_element(inits(i)))
    boxed <- names(Filter(function(v) identical(dim(v), 1L), init_l[[1]]))
    cat("stanli inits: one-element arrays:", if (length(boxed)) paste(boxed, collapse = " ") else "none", "\n")
    # One row per chain on the unconstrained scale; partial = TRUE draws
    # anything the inits leave out in (-2, 2), as CmdStan does.
    init_u <- do.call(rbind, lapply(init_l, function(x) {
      stanli::unconstrain(sm, x, partial = TRUE)
    }))
    sfit <- stanli::sample_model(sm,
      chains = chains_per_task,
      parallel_chains = chains_per_task,
      threads_per_chain = threads_per_chain,
      seed = seed,
      warmup = warmup,
      samples = iter - warmup,
      init = init_u,
      refresh = 100
    )
  }
  # Whether the threading took: brms's reduce_sum kept as a reduction, or
  # refused and run serially.
  tryCatch(cat("stanli reduce_sum retained:", format(sfit$model$reduce_sum_count),
               " fallbacks:", format(sfit$model$reduce_sum_fallbacks), "\n"),
           error = function(e) cat("stanli reduce_sum: not reported\n"))
  # Without `exclude` the shard keeps the z_ / zs_ latents brm() leaves out
  # (the smoke test: 621 parameters against cmdstanr's 336). Names the
  # program does not have are ignored. as_stanfit() returns stanli's own
  # subclass of stanfit, which readRDS() can only restore where stanli is
  # installed. A plain stanfit has the same slots and reads anywhere,
  # the laptop included.
  sf <- methods::as(stanli::as_stanfit(sfit, exclude = brms:::exclude_pars(m)),
                    "stanfit", strict = TRUE)
  # stanli writes no CSVs: the draws are kept here until the shard is saved.
  saveRDS(sf, file.path(csv_dir, "stanfit.rds"))
  m$fit <- sf
  m <- brms:::rename_pars(m) # what brm() does after sampling
  # nutpie times warmup and sampling together (sample_nutpie()'s help), so its
  # elapsed time may come back without the split, or not at all
  m$stanli <- list(version = format(utils::packageVersion("stanli")), seed = seed,
                   sampler = if (sampler == "nutpie") paste0("nutpie-", nutpie_adaptation) else "nuts",
                   nutpieR = if (sampler == "nutpie") format(utils::packageVersion("nutpieR")) else NULL,
                   elapsed = tryCatch(stanli:::get_elapsed_time(sfit), error = function(e) NULL))
  rm(sfit, sf)

  sha <- utils::packageDescription("cogmod")$RemoteSha
  m$cogmod <- list(version = format(utils::packageVersion("cogmod")),
                   sha = if (is.null(sha)) NA_character_ else sha)
  save_shard(m, shard_file, keep_dir = csv_dir)
  unlink(csv_dir, recursive = TRUE)
}
if (is.null(m)) {
  dir.create(csv_dir, recursive = TRUE, showWarnings = FALSE)
  m <- brm(f,
    data = data,
    prior = priors,
    init = cogmod_inits(f, data),
    stanvars = cogmod_stanvars(f),
    backend = "cmdstanr",
    warmup = warmup,
    iter = iter,
    algorithm = "sampling",
    chains = chains_per_task,
    cores = chains_per_task,
    threads = threading(threads_per_chain),
    # save_pars(all = TRUE) dropped: it keeps every Stan parameter, including
    # the latents behind ~6 x n_participants group-level coefficients, which
    # dominates memory at full scale. Only moment-matched loo needs it; we use
    # waic. Restore it if you ever want loo(moment_match = TRUE).
    stan_model_args = list(
      stanc_options = list("O1"),
      cpp_options = list(STAN_CPP_OPTIMS = TRUE, STAN_NO_RANGE_CHECKS = TRUE)
    ),
    output_dir = csv_dir # passed on to cmdstanr's $sample()
  )

  # Record which cogmod built the shard, for combine_model.R's check and for
  # deciding later which fits predate 0.3.4. Only for a new fit: a shard reused
  # from disk keeps what it had, which for one made before this stamp existed is
  # nothing.
  sha <- utils::packageDescription("cogmod")$RemoteSha
  m$cogmod <- list(version = format(utils::packageVersion("cogmod")),
                   sha = if (is.null(sha)) NA_character_ else sha)
  save_shard(m, shard_file, keep_dir = csv_dir)
  unlink(csv_dir, recursive = TRUE)
}
wall_min <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
cat("cogmod of this shard:", if (is.null(m$cogmod)) "unrecorded" else
  paste(m$cogmod$version, m$cogmod$sha), "\n")

cat(spec$name, "-", spec$illusion, "shard", task_id, ": SUCCESSFUL.\n")
tryCatch(report_fit(m, paste0(spec$name, "_", spec$illusion), wall_min),
  error = function(e) cat("REPORT failed:", conditionMessage(e), "\n")
)
