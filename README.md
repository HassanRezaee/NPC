# Network Process Convolution

Research implementation of a Bayesian process-convolution model for crash count data on road networks, published in *Accident Analysis & Prevention* in 2022.

## Method

The model represents spatial dependence along road networks using kernel convolution based on network path distances rather than straight-line distances. The accompanying R example demonstrates the model on simulated crash counts and compares predictions at unobserved locations with Poisson regression and a conditional autoregressive model.

## Publication

Rezaee, H., et al. (2022). A process convolution model for crash count data on a network. *Accident Analysis & Prevention*, 177, 106823. [Read the paper](https://doi.org/10.1016/j.aap.2022.106823).

## Repository contents

- [Implementation guide](IMPLEMENTATION_GUIDE.md) — original detailed walkthrough, assumptions, model specification, and evaluation.
- [NPC_rmd.Rmd](NPC_rmd.Rmd) — R Markdown source for the analysis.
- [NPC_rmd.html](NPC_rmd.html) — rendered research walkthrough (download and open locally).
- [make_graph.R](make_graph.R), [lines_midpoints.R](lines_midpoints.R), [compute_D.R](compute_D.R), and [compute_K.R](compute_K.R) — network construction, path-distance calculations, and kernel functions.
- [sample_crash_data_simulated.RData](sample_crash_data_simulated.RData) — simulated example data.

## Reproducing the example

Consult the implementation guide for the required road-network geometry, covariates, adjacency information for comparison models, and R dependencies. The analysis uses R, network and spatial libraries, and INLA for Bayesian inference. Original data from the industrial partner are not provided as part of this repository; some inputs may need to be supplied independently.

This is a research implementation rather than a production package. The original analysis has been preserved; its execution on current R and package versions has not been revalidated.

[Author website](https://hassanrezaee.com)
