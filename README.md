<div align="center">

# PLS-SEM in R for Management Research

**A complete, reviewer-ready partial least squares SEM workflow with the free seminr package: measurement model → structural model → PLSpredict → mediation → moderation → IPMA → write-up.**

[![R](https://img.shields.io/badge/R-4.x-276DC3.svg?logo=r)](https://www.r-project.org/)
[![seminr](https://img.shields.io/badge/seminr-2.x-2b4c7e.svg)](https://cran.r-project.org/package=seminr)
[![Quarto](https://img.shields.io/badge/Quarto-report-75AADB.svg)](https://quarto.org/)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)
[![Launch in Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/vijayphd/pls-sem-in-r/HEAD?urlpath=rstudio)

**[Read the full worked analysis →](analysis.md)**

<img src="figures/path-diagram.png" alt="PLS path model: performance pressure predicts work engagement, creative work involvement and unethical pro-organizational behaviour, with supervisor support as a moderator" width="720">

</div>

SmartPLS made PLS-SEM popular in management research, but it is paid software and its point-and-click results are hard to reproduce. This repository does the whole analysis in free R code, following the reporting checklist of Hair, Risher, Sarstedt & Ringle (2019), and states every cut-off with its source. It ends with a results paragraph you can adapt, with every number filled in by code.

It uses the same dataset as [sem-in-r](https://github.com/vijayphd/sem-in-r), the covariance-based (lavaan) version, so you can compare PLS-SEM and CB-SEM results side by side.

## What's covered

| Step | What you get | Judged against |
|---|---|---|
| 0. Method choice | When to use PLS-SEM versus CB-SEM | Hair et al. (2019) |
| 1. Model specification | Composites (Mode A), structural paths, two-stage interaction term | — |
| 2. Indicator loadings | Loading table with keep, review and remove decisions; re-estimation | ≥ 0.708; remove < 0.40 |
| 3. Reliability and convergent validity | Cronbach's α, ρA, ρC, AVE | 0.70 ≤ ρC ≤ 0.95, AVE ≥ 0.50 |
| 4. Discriminant validity | HTMT with bootstrapped upper confidence limits | < 0.85 (0.90 for similar constructs) |
| 5. Collinearity | Structural VIFs | < 3 |
| 6. Structural model | Bootstrapped paths (5,000 resamples), R², f² | 95% CI excludes 0 |
| 7. Predictive power | PLSpredict: Q²predict and PLS versus linear-model RMSE | Shmueli et al. (2019) |
| 8. Mediation | Specific indirect effect and mediation type | Zhao, Lynch & Chen (2010) |
| 9. Moderation | Interaction effect and simple slope plot | Significant interaction |
| 10. IPMA | Importance-performance map for the key outcome | Ringle & Sarstedt (2016) |
| 11. Write-up | An APA-style results paragraph with inline values | — |

## Quick start

```r
install.packages(c("seminr", "tidyverse", "knitr", "rmarkdown"))
```

```bash
git clone https://github.com/vijayphd/pls-sem-in-r.git
cd pls-sem-in-r
quarto render analysis.qmd
```

This writes `analysis.html` (a self-contained report) and `analysis.md`. With 5,000 bootstrap resamples the render takes about two minutes. No Quarto? Open `analysis.qmd` in RStudio and click **Render**, or run the chunks one by one.

## Use it on your own data

1. Put your survey CSV in `data/`, one column per item.
2. Edit `measurement()` with your constructs and items. Use `composite(..., weights = mode_B)` for formative constructs.
3. Edit `structure` with your paths and, if needed, your interaction terms.
4. Update the mediation call (`specific_effect_significance`) and the IPMA target.
5. Re-render. Tables, decisions and the write-up update themselves.

## The example study

[`data/workplace_survey.csv`](data/workplace_survey.md) holds 600 synthetic employees answering 22 five-point Likert items on performance pressure, supervisor support, work engagement, creative work involvement and unethical pro-organizational behaviour. It was generated from a known model with planted problems (a reverse-coded item and a weak item), so you can check that each step finds them. The items were written for this dataset and are not a validated scale.

## Notes and choices

- **Bootstrap.** 5,000 resamples with a fixed seed. Hair et al. recommend 10,000 for final results; change `NBOOT` at the top.
- **PLSpredict.** Run on the mediation part of the model, because `predict_pls` does not support interaction terms. Q²predict uses the full-sample mean as the naive benchmark.
- **IPMA.** A simplified version (standardised total effects against rescaled performance). Full IPMA uses unstandardised effects on rescaled data; section 6 of the analysis explains the difference.
- **Locale.** The setup chunk sets a UTF-8 locale so β, ² and × print correctly on every system.

## Related

- [sem-in-r](https://github.com/vijayphd/sem-in-r): the same study with CB-SEM in lavaan, including CFA fit, measurement invariance and Harman's test
- [analytics-labs](https://github.com/vijayphd/analytics-labs): reliability, EFA and thesis-table labs in R
- [awesome-management-research](https://github.com/vijayphd/awesome-management-research): methods papers, scales and tools, with verified DOIs

## Cite

> Vijayakumar, P. (2026). *PLS-SEM in R for management research: a reviewer-ready workflow*. GitHub. https://github.com/vijayphd/pls-sem-in-r

Please also cite the package: Ray, S., Danks, N. P., & Calero Valdez, A. (2026). *seminr: Building and estimating structural equation models* (R package version 2.6.0). https://doi.org/10.32614/CRAN.package.seminr

## License

Code is [MIT](LICENSE). The data is [CC BY 4.0](https://github.com/vijayphd/teaching-datasets/blob/main/LICENSE-DATA).

---

<sub>Made by [Dr. Vijayakumar P](https://vijayphd.com) · Ph.D. (Management), MBA, UGC JRF · free open textbooks at [yuvijen.com](https://yuvijen.com) · [YouTube](https://www.youtube.com/@profvijayphd) · [LinkedIn](https://www.linkedin.com/in/vijaymbaphd)</sub>
