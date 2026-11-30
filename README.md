# ALS-TASD: Fast and Reliable CP Tensor Decomposition

This repository contains the R implementation of the TASD-ALS procedure and the simulation code for the paper "Revisit CP Tensor Decomposition: Statistical Optimality and Fast Convergence" by Runshi Tang, Julien Chhor, Olga Klopp, and Anru R. Zhang, accepted by the *Annals of Statistics*.

The function `tasd_als` in `R/tasd.R` implements the full procedure. After installing the dependencies, load the code from the repository root in R:

```r
source("load_project.R")
load_project()
# fit <- tasd_als(input_tensor, rank)
```

## Reproduce the simulations

Run the following commands from the repository root:

```bash
Rscript install_packages.R
Rscript test_run.R
Rscript run_all.R
```

The nine experiments are organized under `experiments/`, each with its own configuration, simulation, and plotting scripts. The master script runs all experiments and collects the PDF figures in `figures/`. Results and figures are generated locally and are not included in the repository.

To run selected experiments or specify the number of workers, for example:

```bash
Rscript run_all.R --experiments=3,5,7 --workers=8
```
