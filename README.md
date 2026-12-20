# jdmix

R package and code to reproduce the simulation studies and the application in

> Mozdzen, A., Wertz, T., Cremaschi, A., Kastner, G. and De Iorio, M. *Repulsion on the Simplex: Quantum Spectra and Bayesian Mixtures* (submitted).

The package fits Gaussian mixtures with Jacobi–Dirichlet (JDir) weights and Gaussian-ensemble (GE) repulsive locations, with a random number of
components.

## Setup

Clone the repository and open R in its folder. The package itself needs base R
only; the qmd files load it with `devtools::load_all()` and also use `rprojroot`,
`ggplot2`, `dplyr`, `patchwork` and `knitr`, rendered with Quarto.

The results in the paper were computed with R 4.6.2 on Ubuntu 22.04, Quarto
1.10.19, devtools 2.5.2, rprojroot 2.1.1, ggplot2 4.0.3, dplyr 1.2.1,
patchwork 1.3.2 and knitr 1.52.

## Reproducing the results

The MCMC output used in the paper is archived on Zenodo
(https://doi.org/10.5281/zenodo.25420137, CC BY 4.0). To reproduce the figures
without rerunning the chains (about 130 core-hours), download `jdmix-results.zip`
and unzip it in the root of the repository, which creates `analysis/results/`;
then render the figure files 2, 4, 6, 7 and 8. The run files 1, 3 and 5 skip
every chain that is already there.

Render the qmd files in `analysis/` with Quarto, in the order of their numbers:

| File | Paper |
|---|---|
| `1_fixedM_runs.qmd`, `2_fixedM_figures.qmd` | Section 5.1 (fixed M) |
| `3_varM_runs.qmd`, `4_varM_figures.qmd` | Section 5.2 (variable M) |
| `5_ecoli_runs.qmd`, `6_ecoli_figures.qmd` | Section 5.3 (E. coli) |
| `7_suppmat_figures.qmd` | Supplementary Material |
| `8_jdir_figures.qmd` | Figures of the Jacobi–Dirichlet distribution (main text and Supplementary Material; no MCMC) |

The run files are long: they use `parallel::mclapply()` on all but two cores
(no parallelisation on Windows) and save one file per chain in
`analysis/results/`, so an interrupted render resumes where it stopped.
Files 2, 4, 7 and 8 write the figures and the numbers quoted in the text to
`overleaf/paper/`, the folder of the paper's LaTeX source, which is created if
it does not exist. The figures of Section 5.3 are written to
`analysis/results/ecoli/`.

The E. coli data (Nakai, 1996, UCI Machine Learning Repository,
https://doi.org/10.24432/C5388M, CC BY 4.0; Horton and Nakai, 1996) are in
`analysis/data/ecoli_full.csv`.

## Code and paper notation

| Code | Paper |
|---|---|
| `alpha` | a |
| `lambda` | ϑ |
| `weights_method = "bump"` | mode-sampler |
| `M_method = "empty"` / `"marginal"` | conditional / partially collapsed birth-death move |
| profile `"flat"` (in the run files) | shallow profile |

## License

MIT
