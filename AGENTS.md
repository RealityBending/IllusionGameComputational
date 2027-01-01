# IllusionGameComputational

Bayesian cognitive models (LNR, DDM) of reaction times and errors in a visual
illusion task, fitted with brms + cmdstanr and the
[cogmod](https://github.com/DominiqueMakowski/cogmod) package.

## Model fitting runs on a cluster, not here

Fits take one to six days per shard on 324k rows and are run on **Artemis**, the
University of Sussex HPC. Do not try to fit them locally.

Cluster-level instructions (access, storage, partitions and quotas, the R/Stan
toolchain, job conventions, troubleshooting, housekeeping) live in the **lab
HPC hub**: <https://github.com/RealityBending/Lab/tree/main/hpc> — start at
`hpc/README.md`, and follow its rules for agents. Everything specific to this
project lives in `analysis/server/`:

- **`analysis/server/README.md`** — the command reference. Read it before
  running anything against the cluster.
- **`analysis/server/AGENT.md`** — the measurements, the traps, and the
  reasoning behind the current settings. **Read this before changing a
  partition, a resource request, warmup, or the number of chains.** Several of
  those settings look arbitrary and are not; each one that was changed
  carelessly cost a failed run, and they are written up with the evidence.
- cogmod's [`NEWS.md`](https://github.com/DominiqueMakowski/cogmod/blob/main/NEWS.md)
  (0.3.3 entries) records the cold-start initialisation failures and their fix.
  It also explains why freeing `sigmabias` / `sigmandt` makes the DDM so much
  dearer per gradient: a branch into numerical quadrature, not model geometry.
  Read that, and `analysis/server/AGENT.md` §4.7.1, before proposing anything
  about the seven-parameter DDM.
- `analysis/server/cogmod_lba_modes_issue.md` — why the full-data `gam_lba`
  fit split into two posterior modes: not a code bug, but the error
  accumulator's identifiability where it rarely wins. Also what cogmod could
  change, and the reparametrised variants. Read it before refitting any
  `gam_lba*`.
- `analysis/server/cogmod_lba_priors_inits.md` — the cogmod defaults that were
  to be fixed before re-running `gam_lba`, most of them now changed in cogmod
  0.3.4 on `dev` (its status table), and the full `gam_lba` specification.

The workflow, in one line:

```bash
cd analysis/server && ./hpc push && ./hpc fit <model>
```

`./hpc` with no arguments prints its commands; `./hpc models` lists the models.

## Ground rules for this repo

- **One job fits one model.** `analysis/server/models.R` is the single
  definition of what a model is — one formula per family in `igc_formulas`,
  one registry entry per family and illusion — and nothing else. Do not
  hard-code a formula into a fitting script.
- **Model names are `<family>_<illusion>`, MullerLyer included**
  (`gam_lnr_mullerlyer`, since 2026-10-13). Notes, logs and archived fits from
  before then call the MullerLyer models by the bare family name (`gam_lnr`).
- **Study 1 (the model comparison) is closed** (2026-11-24): DDM-5 is
  retained, and Study 2 fits it with linear effects within the linear
  subrange (see the three ranges below). Do not propose further Study 1 variants
  (`analysis/server/AGENT.md` §6.12). The write-up is in
  `paper/manuscript.qmd`. **One exception, the user's (2026-12-31): the two
  DDM-6**, `gam_ddm6ndt_*` (`sigmandt` free) and `gam_ddm6bias_*` (`sigmabias`
  free), to fit in stanli on cogmod >= 0.3.7, one chain per task
  (`analysis/server/AGENT.md` §6.20). Both are running on Müller-Lyer since
  2027-01-01.
- **Not every model in the registry should be submitted.**
  `gam_ddm7_mullerlyer` is known not to be viable **at full data**
  (README → "`gam_ddm7`: do not submit it at full data",
  and `AGENT.md` §4.7). It is viable on a subsample — roughly 200 participants
  — and that run is worth doing; what is ruled out is the full 2,215. Check
  who runs what (`analysis/server/AGENT.md` §6.5 for the 2026-10-13 refit,
  and `./hpc queue`) before launching anything.
- **Never hard-code an account or a path.** Everything is an `IGC_*` variable
  with a default (see README → Paths). A second cluster account sets its own in
  `analysis/server/hpc.local`, which is gitignored.
- **A new generation of fits starts with `./hpc archive`**, which moves every
  existing fit into `models/old_<date>/`. A leftover shard from another
  cogmod or run length now stops a fit rather than being reused, but the same
  run length on changed data would still be adopted.
- **Test runs get their own `IGC_MODELS_DIR`.** Fits use
  `file_refit = "never"`, so a leftover 30-participant test shard in the
  production directory is silently adopted by a production run.
- **The GlobalProtect VPN must be connected** for anything touching the
  cluster; the other cluster-wide rules (few SSH connections, nothing deleted
  without approval, ...) are in the hub's `README.md`.
- `analysis/models/` is gitignored; fitted `.rds` files are not committed.
- **`2_modelcomparison.qmd` does not load fits.** It plots the prediction files
  that `./hpc predict <model>` writes (README → "Predictions for the model
  comparison"). Anything it computes from a fit belongs in
  `analysis/server/predictions.R`, which the qmd and the cluster job share;
  the qmd itself only relabels and plots. Bump `igc_predictions_version` when
  the structure of what that file returns changes.
- **The paper's figures and tables are image files, and the manuscript
  computes nothing.** `2_modelcomparison.qmd` → "Figures for the Paper" draws
  them and saves them to `paper/figures/`, and `paper/manuscript.qmd` only
  includes the files. Tables are drawn as figures too (coloured cells), not
  written as markdown or LaTeX tables. To change a number or a figure in the
  paper, change it there and re-render that script, then the manuscript. The
  DDM panels of the paper's figures turn the drift and the starting point
  around from the fits' coding (`plot_all_models()`, and `plot_approximation()`
  in `3_linearmodels.qmd`, which draws the paper's DDM-5 figure with the
  linear models of Study 2 over it since 2026-11-25), and
  the text follows the figures.
- **The predictors have three ranges; keep them apart**
  (`analysis/server/AGENT.md` §6.17):
  - **The full range**: every value any study showed. The studies used three
    stimulus designs, and Validation alone showed the extremes. The Study 1
    fits use every trial, over this range.
  - **The reliable subrange** (the paper's "reliable predictor space"): the
    full range less the values holding less than 5% of an illusion's trials
    at each end of each predictor, i.e. what only Validation showed. **Every
    prediction and figure, of both studies, is drawn over it**: `plot_ranges`
    in `analysis/server/predictions.R` (§6.16).
  - **The linear subrange**: the part of the reliable subrange that the
    linear models of Study 2 are fitted on, where the effects are taken to
    be close enough to linear. It is `igc_linear_ranges` in
    `analysis/server/models.R`, and the `lin_*` entries take their range from
    it. **Still to be refined**: for now it is the whole reliable subrange,
    as a default, not a decision. The old Study 1 boxes
    (`linear_regions`, "linear-approximation region", "optimal zone") are
    candidates, not it.
- **`1_models.qmd` does not load fits either.** It reads the files that
  `./hpc priors` writes to `models/priors/` (fetched with
  `./hpc pull priors`): for every combined fit, its priors as brms resolved
  them, and where each population-level posterior sits in its prior. The code
  is `analysis/server/priors.R`. Bump `igc_priors_version` there and in the
  qmd when what it returns changes.
- **`3_linearmodels.qmd` (Study 2) does not load fits either.** Its model
  specification reads the DDM-5 prediction files of Study 1, and is where
  the coding of the linear models' predictors (|strength| x its direction,
  the range of stimuli, the per-illusion transformations) is decided and
  drawn for the paper. The old `3_analysis.qmd` (`4_analysis.qmd` from
  2026-11-24) is `old.qmd` in the working tree since 2026-11-25.
- **`4_reliability.qmd` does not load fits either.** It reads, from the
  prediction file of the best linear model of each illusion (since
  2026-12-19, the user's choice: log(1 + Difference) with |Strength| on
  Müller-Lyer and Vertical-Horizontal, √Difference with |Strength| on
  Ebbinghaus, whose difference Pyllusion defines on the circles' area;
  `linear_model` in the qmd, `retained_models` in `3_linearmodels.qmd`;
  log(1 + Difference) on all three from 2026-12-16), the
  participants' effects that `compute_grouplevel()` (`analysis/server/predictions.R`)
  summarises on the cluster from the draws. Those are the raw random effects,
  and interpretable combinations of them: each parameter's baseline,
  difficulty, strength when incongruent or congruent, and their interactions
  with difficulty. `performance::performance_dvour()` ranks them by
  reliability. Its "Empirical Indices" section computes behavioural indices
  per participant from the raw trials of the linear subrange (error rates,
  median RTs, IES, illusion effects, PSE, JND). Its "Structure Analysis"
  (since 2026-12-17) takes the model effects reliable on every illusion
  (D-vour > 1/3 on each, since 2026-12-10; 0.5 before), each effect on each
  illusion as a variable of its own (`ML Drift: Baseline`, ...), over the
  participants of all three full fits, centred within study and then
  **rank-normalised** (rank-based inverse normal transformation, Φ⁻¹((rank −
  ½) / n)), with **Pearson correlations everywhere** (the redundancy rule,
  EGA, scores, matrix): the user's choice, 2026-12-17, after comparing it
  with Spearman's ρ (used until then) and with Pearson's r on the raw values.
  In four steps. First, **the redundant parameters are removed by their
  correlation** (the user, 2026-12-17; a UVA with wTO > 0.5 until then): on
  each illusion, a parameter that correlates above |.95| (`redundant_cutoff`)
  with one already kept on that illusion is removed, the parameters being
  taken in the order of `redundant_priority` (baseline, strength when
  incongruent, PSE, strength when congruent, difficulty, the interactions),
  so that the more interpretable of two copies is kept. It compares
  parameters of the same illusion only: the same parameter on two illusions
  comes from two fits, and its correlation is what a dimension across
  illusions is made of. 26 of 36 variables remain. Do not go back to UVA or
  lower a wTO cut-off: in this nearly singular matrix the wTO follows the
  correlations poorly (pairs at r −.90 to −.99 had .22 to .48), it kept the
  ML drift's baseline and difficulty (r = .99, wTO .46), which made an
  ML-only dimension, 0.40 removes the strength when incongruent rather than
  its mirror, and from 0.35 down the boundary of two illusions goes (wTO .32
  to .37 between illusions). Then one hierarchical EGA
  (`EGAnet::hierEGA()` through `bootEGA()`, for its stability) on the
  parameters kept, drawn as one graph with the higher order above the lower
  (plain `ggplot2`; since 2026-12-17 the lower-order dimensions are placed
  by their links in the higher order, at the user's request: within each
  higher-order dimension, in the order that puts the most strongly linked
  next to each other, which also numbers them, and two neighbours closer the
  stronger their partial correlation, so that the Ebbinghaus sensitivity
  stands apart and Response Caution sits between the Müller-Lyer and
  Vertical-Horizontal sensitivities; one family of colours per higher-order
  dimension, one step of it per lower-order dimension; without a legend;
  the paper's figure from 2026-12-17 to 2026-12-18, and kept in the script
  only since, see "The paper's structure figure" below;
  the line from a lower-order dimension's box to its parameters is as wide
  as its loading on its higher-order dimension, on the scale of the edges,
  and dashed when negative, the loadings being in a table of their own,
  signed as the scores are turned);
  the participants'
  network scores on the lower- and higher-order dimensions; and one
  matrix of every parameter of every illusion, the scores (bold) and the
  empirical indices, mixed in the order of a hierarchical clustering of |r|,
  its main clusters (the same tree cut at 1 − |r| = 0.7, at least three
  variables) framed in the colour of the dimension whose score they hold. The
  dimensions carry interpretative names (`dimension_names` in the qmd, keyed
  by their automatic label, with the scores to turn around so that they rise
  with their name, none at present; the user is still settling the names,
  2026-12-17). A higher-order dimension's automatic label lists its
  lower-order ones by their own labels ("H1 (L1 Drift (ML), L2 Boundary +
  Starting Point, L3 Drift (VH))"), not by their numbers only, so that a
  name cannot follow a number to another dimension. **Seven lower-order
  dimensions and two higher-order ones since the change of the redundant
  parameters** (2026-12-17): L1 Evidence Strength (ML), L2 Response
  Caution and L3 Illusion Sensitivity (VH) in H1 Careful Responding; L4
  Response Lapses, L5 Sensorimotor Latency, L6 Evidence Fluctuation and
  L7 Illusion Sensitivity (Ebb) in H2 Attentive Responding. Each illusion's
  drift is one dimension: baseline, the strength's effects and the PSE.
  Until then there were eight and three: the ML drift's baseline and
  difficulty were "Perceptual Efficiency (ML)", a dimension of their own
  (one variable twice), and made a higher-order dimension with the rest of
  the ML drift; notes from before use those names and other numbers (L1 to
  L8, H1 to H3, with "Encoding Precision" as H3).
  **The names, set by the user on 2026-12-17 after a check of what each
  score goes with** (the qmd's "Does the Illusion Game Measure Illusion
  Sensitivity?" and "The Dimensions and the Response Times"):
  **L1 is "Evidence Strength (ML)", not "Illusion Sensitivity (ML)"**: its
  score follows the ML drift's baseline (r −.87) far more than the illusion
  (.60 with the empirical PSE, against .86 and .87 for the VH and Ebb
  scores), as the raw strength slope does on ML (−.79 with the baseline:
  participants whose evidence builds up faster have it moved more by
  everything). **H2 is "Attentive Responding"**, no longer "Encoding
  Precision" (before that "Perceptual Precision" and "Slow, Consistent
  Processing"): the model cannot tell encoding from executing the response,
  and the score follows how late a participant's fastest responses are (.70
  with the 5th percentile of RT) and how few are premature (−.59 with the
  share under 300 ms), more than their usual speed (.45 with the median),
  with finer JND and fewer errors where the illusion helps; its loadings are
  0.56 for the non-decision time, −0.33 for the lapses and −0.27 for the
  drift variability, and it correlates .21 with Response Caution. **L4 is
  "Response Lapses"** (the user, 2026-12-17; "Attentional Lapses" until
  then, as notes from before call it, and "Fast Guessing" turned down; the
  score does not say why a participant lapses): its
  score goes with the share of responses under 300 ms (.75), which are at
  chance (49% errors) and faster than the non-decision time, so they are
  not guesses made after looking at the stimulus but responses that do not
  come from it. **H1 keeps "Careful Responding"**; it is mostly Response
  Caution again (r = .91).
  **The sensitivity to an illusion is its drift's PSE** (the same section;
  written up as a commented draft in `paper/manuscript.qmd`, Study 2, "Does
  the Illusion Game measure illusion sensitivity?", which the user wants in
  the Results as an important point). It is distinct from response style:
  D-vour .83 to .92, r .87 to .92 with the empirical PSE (.90 to .91 once
  the general parameters, the drift's baseline and the JND are partialled
  out), and the boundary, NDT, outliers and drift variability account for
  17%, 18% and 2% of it (14%, 12%, 2% when taken from the other illusions'
  fits, so not a trade-off within a fit; mostly caution, r −.35 on ML and VH,
  −.05 on Ebb). It is not shared: .22 ML–VH, .05 and .00 with Ebb (.25 at
  most once corrected by D-vour; .17 to .26 and −.18 to .14 in each of the
  five studies of 90 or more), against .82 to .86 for the boundary. Do not
  present a dimension score as "illusion sensitivity" on ML, and do not
  speak of a general illusion sensitivity on these three illusions.
  **The paper's structure figure is the map, not the EGA graph** (the
  user, 2026-12-18; "The Structure, as a Map" in the qmd, saved as
  `paper/figures/study2_structure.png`). The user found that the
  hierarchical EGA forces dimensions into higher-order ones they are
  unrelated to. The map has the seven lower-order dimensions as rings of
  parameters and no higher order. Its lines are plain correlations (not the
  GLASSO's partial ones), grey when positive, red when negative, both solid:
  between the parameters of a dimension, and between two dimensions' scores
  from |r| = .20 (`map_link_min`), with the coefficient written along the
  link, on a wider scale than the parameters' lines. The six links are a
  chain: Evidence Strength (ML) – Response Caution (−.42) – Response Lapses
  (−.37) – Sensorimotor Latency (−.32) – Evidence Fluctuation (−.26), with
  Illusion Sensitivity (VH) on caution (−.38) and on the lapses (.22); the
  fifteen other pairs are at .15 or less, and the Ebbinghaus sensitivity has
  none. Each link has the same sign in every study of 90 or more. The three
  drift dimensions are petals around their baselines, which sit together in
  a dashed circle captioned "The baseline drift rate is shared by the three
  illusions": the drift's baseline correlates .48 to .53 between illusions
  (.43 to .59 in each study of 90 or more), more than the outlier proportion
  or the drift variability, but the EGA can only give each baseline to its
  own illusion's drift. A factor analysis (`psych::fa()`, eight factors,
  oblimin, live in the same section) finds the seven dimensions again
  (factor scores r .90 to 1.00 with theirs) and makes an eighth factor of
  the VH and Ebb baselines (.52, .40; ML .30). The colours are the kind of
  dimension, with a key in the figure: warm for "Drift rate parameters,
  which cluster by illusion", blue for "Other model parameters, which
  cluster by type" (the user's wording; not "drift-related": the drift
  variability clusters by type). They are the two families of the EGA graph,
  where they mean the two higher-order dimensions, and which keeps them. The
  matrix's frames and `5_correlates.qmd` have the map's colours since
  2026-12-18 (`map_colours`, saved as `Lower_Colour` in the rds). A
  higher-order dimension has no colour in the map and keeps its colour of
  the EGA graph there (`higher_colours`, `Higher_Colour` in the rds: blue
  for Careful Responding, orange for Attentive Responding; the user,
  2026-12-18, over a grey), although that orange is also the map's for
  Illusion Sensitivity (VH), and Attentive Responding's own dimensions are
  blue. That colour is for the matrix's frames only: the paper figure of
  `5_correlates.qmd` follows the map (the user, 2026-12-18). Its rows are
  grouped as the map is (`Map_Kind` in the rds): the three drift rate
  dimensions, then the four of the other parameters, each with its colour
  in the map as a chip; then the PSEs and the JNDs. **The two higher-order
  dimensions are no longer in that figure** (the user, 2026-12-18; until
  then each stood above its lower-order ones): each higher-order score is
  an exact weighted sum of the lower-order scores (R² = 1), so its
  correlations with the traits are given by theirs, and it is no more
  interpretable. Attentive Responding reached a little further than its
  parts (.15 with Honesty-Humility, against .10 to .12), and only one of
  the seven higher-order correlations with evidence had no counterpart
  among its own lower-order dimensions (Attentive Responding with Negative
  Affect, −.07); the script computes both. The full matrix of
  `5_correlates.qmd` keeps the higher-order scores. The figure now has 143
  correlations, 39 with BF₁₀ > 3, the largest .12. The dimensions are named
  there as in the map, without their numbers (L1, ...). The matrix's
  clusters with no dimension's score are "Other clusters" in its legend
  (the user found "No dimension score" confusing, 2026-12-18). The
  nodes are named in words (ML Incongruent, VH Boundary, Ebb Start point:
  Incongruent, ...), not by the acronyms of the EGA graph, which the user
  found hard to read. The dimensions are placed by hand (`map_layout`, keyed
  by their automatic labels), and the chunk stops if the EGA returns others.
  The Ebbinghaus drift has three parameters where the two others have four:
  the redundancy rule also removes its difficulty × strength (congruent),
  r = .972 with the strength when incongruent (.953 under log(1 + Difference)).
  **The higher order is the fragile part, and should not be leaned on.**
  Response Lapses and Illusion Sensitivity (Ebb) have no settled place in
  it: the lapses are in Careful Responding under Spearman's ρ, the
  Ebbinghaus sensitivity under Pearson's r on the raw values, and both are in
  Attentive Responding with rank-normalised Pearson (their higher-order item
  stability .93 and .78; the five others keep theirs under every choice, at
  1.00). The lapses load on both (-.20, -.33), the Ebbinghaus sensitivity on
  neither (|.04|). Louvain now ends in one partition in every run, but its
  modularity is .15, and the higher order fits no better than the seven
  dimensions alone (TEFI -27.77 against -27.68). Checked outside the script
  (2026-12-17): the lower order is found again by walktrap and by an EFA
  (adjusted Rand index .88 and .80) and by the hierarchical EGA of each of
  the four larger studies alone (.73 to 1.00), while the higher order of
  these studies moves the same two dimensions; what holds everywhere is ML
  evidence strength with low caution, and NDT with low drift variability. A CFA is
  of no use on these variables: their correlation matrix is nearly singular
  (several are functions of the same random effects of one fit), which
  ruins its fit indices whatever the model. `louvain_consensus =
  "most_common"` (EGAnet's default, set explicitly; the user's choice,
  2026-12-17) is kept; a live table in "Sensitivity to the Correlation"
  shows Louvain's partitions. `4_reliability.qmd` replaces EGAnet's
  `rescale_edges()` before `bootEGA()` (`assignInNamespace`): EGAnet 2.4.1's
  plots fail on a network loading above 1 ("incorrect edge.size value"),
  there is one here (Ebb drift's PSE, 1.07), and `bootEGA()` builds such a
  plot even when none is drawn. It changes no estimate. The negative link
  between NDT and drift variability is not a trade-off of the fits: it is
  stronger between illusions, which are fitted separately (mean r -.19),
  than within one (-.12). Its "Sensitivity to the Correlation" section reruns
  the redundancy rule and the hierarchical EGA (no resamples) under
  Spearman's ρ and raw Pearson, and saves their scores and the raw variables
  (centred only) in `4_reliability_variables.rds` for `5_correlates.qmd`.
  The indices stay out of the redundancy rule and the EGA. From that
  matrix's per-illusion blocks, it also asks whether the structure is the
  same on every illusion. Its last section, "EGA per Illusion", is all that
  is left of the old per-illusion analysis (the CFA and the rest were
  removed on 2026-12-17): an EGA of each illusion's parameters and indices,
  after the same redundancy rule on that illusion (its parameters in the
  order of priority, then its indices), with `bootEGA()` stability. These
  analyses need the same participants in every
  model, i.e. the full fits (`analysis/server/AGENT.md` §6.18).
- **`5_correlates.qmd` (since 2026-12-17) does not load fits either.** It
  correlates every variable of `4_reliability.qmd`'s correlation matrix (the
  dimension scores, the model parameters and the empirical indices) with the
  IPIP-6 and PID-5-BF traits. The correlations are Pearson's on
  rank-normalised variables, as in `4_reliability.qmd` (since 2026-12-17;
  Spearman's before): the traits are standardised within study, then
  rank-normalised over the pooled participants. The evidence
  is a Bayes factor (since 2026-12-17, the user's choice):
  `BayesFactor::correlationBF` on the values, prior "medium.narrow"
  (r = 1/√27), BF₁₀ > 3 for a correlation and BF₀₁ > 3 for none. The FDR is
  kept only to show that every BF₁₀ > 3 is also FDR-significant. Its
  "Sensitivity to the Correlation" section redoes every correlation under
  Spearman's ρ (Bayes factor on the ranks) and raw Pearson, each with its own
  dimension scores: 140 and 139 of the 153 BF₁₀ > 3 hold (of 825
  correlations, since the √Difference coding of Ebbinghaus, 2026-12-19), and
  none has the opposite evidence (137 and 140 of 154, one opposite evidence
  each, with log(1 + Difference) on Ebbinghaus). For Spearman's ρ, do not use the `correlation` package's
  Bayesian Spearman: it ranks with signs kept (`ranktransform(sign = TRUE)`),
  which is not Spearman's ranking on these centred variables (ρ off by up to
  .01). Its "Sensitivity to the Sample" section (since 2026-12-30) adjusts
  every variable for a random intercept per study, as
  `correlation::cor_test(multilevel = TRUE)` does: all 153 hold, none has the
  opposite evidence, and six more have it, all with Response Lapses or the
  outlier proportions. These keep 12 to 15% of their variance between studies
  after the centring, because the rank-normalisation comes after it and they
  are skewed. It reads
  those variables from `analysis/4_reliability_variables.rds`, which
  `4_reliability.qmd` writes straight after its matrix, so render that first.
  The traits are read from the studies' own repositories, as `0_preprocessing.qmd`
  reads the trials, and standardised within study. Five studies have them:
  Validation (scores only, 0–100), Reliability (items already reversed),
  International, Suggestibility and PCS. PCS stored its PID-5 answers as 0,
  0.5, 1 and 2, which are recoded to 0–3. EEG has no questionnaire, and
  Self-Association has neither of these two. Its "Figure for the Paper"
  (`paper/figures/study2_correlates.png`, since 2026-12-17; not yet in the
  manuscript) keeps the dimension scores, and the PSE and the JND of each
  illusion (the user, 2026-12-17), with the matrix's Bayes factors and the
  FDR check over its own correlations. Only the three JNDs are not
  restated by the scores (no score above |.5|, and R² = .36 to .46 from the
  lower-order scores).
  The PSEs are restated by the Illusion Sensitivity scores but are kept as
  the usual behavioural measure of the illusion's effect. Its figure names
  the indices by the illusions' shorthands (PSE (ML), ...), as the
  parameters and the dimensions are (the user, 2026-12-17). Its section
  **"Psychoticism: The Published Studies Reconciled"** (2026-12-17) explains
  why Makowski et al. (2023) found Psychoticism negatively related to
  illusion sensitivity and Makowski et al. (2026, PCS) did not. It reads the
  2023 scores from that study's data file (`raw$Validation`: `MullerLyer`,
  `VerticalHorizontal`, `Ebbinghaus`, `i`; 241 of its 250 participants are
  in the matrix), and the congruent and incongruent error rates over the
  linear subrange and over all trials, which `4_reliability.qmd` saves in
  the rds (`error_rates`, not in the matrix). The answer: the 2023 scores
  (random slopes of errors on incongruent strength) measure the precision
  of the responses (r −.66 to −.75 with the congruent error rate, −.57 to
  −.74 with the JND, −.18/−.25/.07 with the model's sensitivity, which is
  the drift's PSE on each illusion since 2026-12-17), and their
  Psychoticism correlations (reproduced: ML −.22, VH −.19, Factor i −.17)
  vanish once those two are partialled out; the 2026 index (incongruent
  error rate) is the illusion's effect, which Psychoticism does not go with
  on ML and VH; Psychoticism goes with coarser JND and lower Attentive
  Responding; Ebbinghaus is the exception, positive (more illusion errors).
- **Never run brms post-processing on a cluster fit with the laptop's brms.**
  The fits are brms 2.21.0, and the laptop's 2.23.1 rebuilds their smooth
  bases with the wrong signs. `log_lik()`, `loo()`, `posterior_*()`,
  `fitted()`/`predict()` and `modelbased::estimate_*()` then return wrong
  numbers without any warning. Predict on the cluster, use brms 2.21.0, or
  call `analysis/server/keep_stored_basis.R` on the fit straight
  after `readRDS()`. `standata(m)` is unaffected, so it is not a check.
  `analysis/server/AGENT.md` §3.9 has the details.
- **New fits use cogmod 0.3.5** (decision 2026-10-12; 0.3.4 from
  2026-10-02), which changes the priors of every model. Whether to refit the
  older fits is decided once every wanted model is fitted, so do not propose
  it before then. The guards are a 0.3.5 floor, a per-shard `m$cogmod` stamp,
  and a combine step that refuses mixed versions. Read
  `analysis/server/AGENT.md` §2 before `./hpc install cogmod`.

## Two ways to fit more than one model at a time

**`sussexneuro`.** `dmm56` belongs to the `artemis_sussexneuro` group
(verified 2026-09-22), and that departmental partition carries its own
256-CPU group quota, separate from `long`'s per-user 140. A job there runs
*in parallel* with the production arrays at no cost to them —
`./hpc fit <model> --partition=sussexneuro`. Read the hub's
`artemis.md#sussexneuro` first (a shared group pool, over-quota jobs rejected
rather than queued, 60 days is not 60 usable days), and `AGENT.md` §4.2.1 for
how this project uses it.

**A second account.** The per-user CPU quota is the binding constraint, and it
is per account, so two people can fit different models concurrently. Setup is
one file and one line — see README → "Running from a second cluster account".
The model registry is shared through git; only the account is local. A model
one person fits must still be defined and committed in `models.R`.
