# jdmix

R package and code to reproduce the simulation studies and the application in

> Mozdzen, A., Wertz, T., Cremaschi, A., Kastner, G. and De Iorio, M. *Repulsion on the Simplex: Quantum Spectra and Bayesian Mixtures* (submitted).

The package fits Gaussian mixtures with Jacobi–Dirichlet (JDir) weights and,
optionally, Gaussian-ensemble (GE) repulsive locations, with a random number of
components.

## Setup

Clone the repository and open R in its folder. The package itself needs base R
only; the qmd files load it with `devtools::load_all()` and also use `rprojroot`,
`ggplot2`, `dplyr`, `patchwork` and `knitr`, rendered with Quarto.

## Reproducing the results

Render the files in this order (Quarto). The run files are long: they use
`parallel::mclapply()` on all but two cores (no parallelisation on Windows) and
save one result file per chain, so an interrupted render resumes where it stopped.

| Paper | Runs | Figures and numbers |
|---|---|---|
| Section 6.3 (fixed M) | `analysis/simstudy/fixedM_runs.qmd` | `analysis/paper/fixedM_figures.qmd` |
| Section 6.4 (variable M) | `analysis/simstudy/varM_runs.qmd` | `analysis/paper/varM_figures.qmd` |
| Section 6.5 (E. coli) | `analysis/application/ecoli_site_signal.qmd` | `analysis/application/ecoli_site_signal_figures.qmd` |
| Supplementary Material | (uses the runs above) | `analysis/paper/suppmat_figures.qmd` |

Run 6.3 before 6.4, since 6.4 reuses its datasets. The figures (PDF) and the
numbers quoted in the text are written to `overleaf/paper/`, the folder of the
paper's LaTeX source, which is created if it does not exist.

The E. coli data (Nakai, 1996, UCI Machine Learning Repository,
https://doi.org/10.24432/C5388M, CC BY 4.0; Horton and Nakai, 1996) are in
`analysis/application/data/ecoli_full.csv`.

## Code and paper notation

| Code | Paper |
|---|---|
| `alpha` | a |
| `lambda` | ϑ |
| `weights_method = "bump"` | mode sampler |
| `M_method = "empty"` / `"marginal"` | conditional / partially marginal birth-death move |
| profile `"flat"` (in the run files) | shallow profile |

## License

MIT
