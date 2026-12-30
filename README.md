# IllusionGameComputational

*Work in progress.*

Evidence accumulation models of the [Illusion Game](https://doi.org/10.1038/s41598-023-33148-5), a perceptual decision task in which visual illusions interfere with (or facilitate) performance. We pool seven studies (about 2,200 participants and 320,000 trials for each of the Müller-Lyer, Vertical-Horizontal and Ebbinghaus illusions) to compare seven models (**Study 1**), and to derive individual-level indices of illusion sensitivity from the best one (**Study 2**).

## Supplementary Materials

The reports of every analysis, with their code, results and technical details:

- [**Data and preprocessing**](https://realitybending.github.io/IllusionGameComputational/analysis/0_preprocessing.html): the seven datasets, the exclusions, and the observed error rates and response times.
- [**Model specification and priors**](https://realitybending.github.io/IllusionGameComputational/analysis/1_models.html): the formulas of the models of Study 1, their priors, and where each posterior falls within its prior.
- [**Study 1: Model comparison**](https://realitybending.github.io/IllusionGameComputational/analysis/2_modelcomparison.html): convergence (and how some fits failed), computational cost, predictive performance, and the effects of the conditions on every parameter of every model.
- [**Study 2: Linear models**](https://realitybending.github.io/IllusionGameComputational/analysis/3_linearmodels.html): the range of stimuli, the coding of the predictors and the comparison of the codings.
- [**Study 2: Reliability and structure of the individual-level indices**](https://realitybending.github.io/IllusionGameComputational/analysis/4_reliability.html)
- [**Study 2: Correlates of the individual-level indices**](https://realitybending.github.io/IllusionGameComputational/analysis/5_correlates.html): links with personality traits.

The source of each report is the `.qmd` file of the same name in [`analysis/`](analysis/). The models were fitted on a computing cluster: they are defined in [`analysis/server/models.R`](analysis/server/models.R), and [`analysis/server/`](analysis/server/) holds the scripts and the notes on how they were run.

## Idea

Once we have the best model and we can derive very narrow population priors, do a spin-off study where we relax the outlier shape parameters and estimate that + its variability (and perhaps different shapes, uniform etc). Loop Kianté.
