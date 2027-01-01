#!/bin/bash
#SBATCH --job-name=igc_stanli_install
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=02:00:00
# Build stanli into this account's cogmod_stanli/R_libs_<version>, as the fits
# load it (AGENT.md 6.10, 6.14, 6.20). Run by `./hpc install-stanli`, which
# first fetches the release files on the login node and checks their sha256:
# this script only builds and checks. Up to 0.44 stanli runs on the release's
# runtime in cogmod_stanli/runtime_v<version>; from 0.45.0 the runtime is
# compiled into the package here. nutpieR, needed only for IGC_SAMPLER=nutpie,
# is not built (it wants Rust >= 1.88, 6.14).
set -euo pipefail

D="${IGC_STANLI_HOME:?IGC_STANLI_HOME is not set (run this through ./hpc install-stanli)}"
V="${IGC_STANLI_VERSION:?IGC_STANLI_VERSION is not set}"
L="$D/R_libs_$V"

[ -n "${LMOD_CMD:-}" ] || [ ! -f /etc/profile.d/lmod.sh ] || . /etc/profile.d/lmod.sh
module use "${IGC_EB_MODULES:-/mnt/shared/easybuild/modules/all}"
# The fits' module, so that stanli is built with their toolchain (GCCcore 12.3.0)
module load "${IGC_R_MODULE:-CmdStanR/0.7.1-foss-2023a-R-4.3.2}"
[ -z "${IGC_R_LIBS:-}" ] || export R_LIBS="${IGC_R_LIBS}"
export R_LIBS_USER="${IGC_R_LIBS_USER:-/research/cisc2/shared/cluster_R_libs/x86_64-pc-linux-gnu-library/4.2/}"
# -march=x86-64-v3 rather than the default -march=native: a build on one node
# type died with SIGILL on another (cogmod's benchmarks/stanli/hpc/run.sh)
export R_MAKEVARS_USER="$D/Makevars_$V.portable"
export MAKEFLAGS="-j${SLURM_CPUS_PER_TASK:-4}"

echo "node: $(hostname) | $(gcc --version | head -1)"
mkdir -p "$L"
if [ -e "$D/runtime_v$V/libstanli.so" ]; then
  export STANLI_RUNTIME="$D/runtime_v$V/libstanli.so"
  R CMD INSTALL -l "$L" "$D/src_$V/stanli_$V.tar.gz"
else
  # What the full package needs newer than the cluster has goes into stanli's
  # own library, never into the shared ones. RcppParallel builds TBB with CMake.
  module load "${IGC_CMAKE_MODULE:-CMake/3.26.3-GCCcore-12.3.0}"
  STANLI_NEWLIB="$L" Rscript -e '
    L <- Sys.getenv("STANLI_NEWLIB")
    need <- c(QuickJSR = "1.8.1", BH = "1.87.0.1", RcppParallel = "6.2.0")
    have <- function(p) tryCatch(packageVersion(p, lib.loc = L) >= need[[p]], error = function(e) FALSE)
    for (p in names(need)) if (!have(p)) install.packages(p, lib = L, repos = "https://cloud.r-project.org")
    bad <- names(need)[!vapply(names(need), have, NA)]
    if (length(bad)) stop("not installed: ", paste(bad, collapse = ", "))'
  # The JIT is most of stanli's speed, and configure turns it off unless a test
  # compile proves that a * b + c is not fused. That test asks R for
  # CXX20PICFLAGS, which `R CMD config` of R 4.3.2 does not know: its error
  # message ends up in the compiler call, the test fails, and the build goes
  # through with the interpreter alone (6.20). So give it the flag, and stop if
  # the JIT is still off.
  T="$(mktemp -d)"; trap 'rm -rf "$T"' EXIT
  tar -xzf "$D/src_$V/stanli_$V.tar.gz" -C "$T"
  R CMD config CXX20PICFLAGS 2>/dev/null | grep -q '^-' ||
    sed -i 's/^cxxpicflags=.*/cxxpicflags=-fPIC/' "$T/stanli/configure"
  # Megabytes of compiler notes: kept next to the source, not printed
  LOG="$D/src_$V/install.log"
  R_LIBS="$L:${R_LIBS:-}" R CMD INSTALL -l "$L" "$T/stanli" > "$LOG" 2>&1 ||
    { grep -n ' error: \|^ERROR' "$LOG" | cut -c1-300 | head; tail -n 20 "$LOG" | cut -c1-300; exit 1; }
  grep '^stanli:' "$LOG"
  grep -q 'compiling C++ with -ffp-contract=off' "$LOG" || {
    echo "stanli was built without its JIT: see configure's lines above" >&2
    rm -rf "$L/stanli"; exit 1; }
fi

# The check, as a fit job sees stanli: loaded before brms, whose namespace
# brings the older RcppParallel and QuickJSR of the shared library (6.20); its
# version and runtime; a toy model sampled with NUTS and read back through
# rstan; and the one-element `vector[1]` that fit_model.R boxes before
# unconstrain() (6.19)
STANLI_NEWLIB="$L" Rscript -e '
L <- Sys.getenv("STANLI_NEWLIB")
invisible(loadNamespace("stanli", lib.loc = L))
suppressPackageStartupMessages(library(brms))
for (p in c("stanli", "RcppParallel", "QuickJSR", "StanHeaders", "rstan", "brms"))
  cat(p, format(getNamespaceVersion(p)), "from", dirname(getNamespaceInfo(p, "path")), "\n")
cat("runtime:", stanli:::stanli_runtime_path(), "| thread safe:", stanli:::stanli_thread_safe(), "\n")
if (!stanli:::stanli_thread_safe()) stop("no thread support")
if (exists("stanli_runtime_info", asNamespace("stanli"))) str(stanli::stanli_runtime_info())
m <- stanli::stanli_model(code = "parameters { real mu; vector<lower=0>[1] tau; } model { mu ~ normal(1, 1); tau ~ lognormal(0, 0.5); }")
u <- stanli::unconstrain(m, list(mu = 0.1, tau = array(0.5, dim = 1)), partial = TRUE)
cat("unconstrain of a boxed vector[1]:", signif(u, 4), "\n")
f <- stanli::sample_model(m, chains = 2, warmup = 500, samples = 500, seed = 1, refresh = 250)
s <- rstan::summary(methods::as(stanli::as_stanfit(f), "stanfit", strict = TRUE))$summary
cat("NUTS: mu", round(s["mu", "mean"], 2), "(expected 1), max Rhat", round(max(s[, "Rhat"]), 3), "\n")
print(stanli:::get_elapsed_time(f))
if (abs(s["mu", "mean"] - 1) > 0.3 || max(s[, "Rhat"]) > 1.05) stop("the toy model is off")
cat("STANLI INSTALL OK\n")
'
