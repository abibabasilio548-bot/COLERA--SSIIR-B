# Cholera-SIRB

Repository containing the R code for simulation of a deterministic SIR-B cholera model with sensitivity analyses.

## Structure

- `R/cholera_model.R`: main simulation and sensitivity analysis code.
- `figures/`: folder for generated figures.

## Requirements

Install packages:

```r
install.packages(c("deSolve","ggplot2","dplyr","tidyr","viridis"))
```

Run:

```r
source("R/cholera_model.R")
```
