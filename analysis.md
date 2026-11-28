# PLS-SEM in R with seminr: a complete, reviewer-ready workflow
Dr. Vijayakumar P
2026-11-28

This walk-through runs a partial least squares structural equation model
(PLS-SEM) from start to finish with the free
[`seminr`](https://cran.r-project.org/package=seminr) package. It
follows the reporting guidelines most management journals now expect
(Hair, Risher, Sarstedt & Ringle, 2019), states each cut-off with its
source, and ends with a results paragraph filled in by code.

The data is [`data/workplace_survey.csv`](data/workplace_survey.md): 600
synthetic employees, 22 five-point Likert items, five constructs. The
same data is analysed with covariance-based SEM in
[sem-in-r](https://github.com/vijayphd/sem-in-r), so you can compare the
two approaches on identical data.

## 0. When PLS-SEM, when CB-SEM?

| Use PLS-SEM when… | Use CB-SEM (lavaan, AMOS) when… |
|----|----|
| the goal is **prediction** or explaining variance in key outcomes | the goal is **testing a theory** and overall model fit matters |
| the model includes **formative** constructs | all constructs are reflective (common factors) |
| the model is complex (many constructs, paths, or an IPMA is needed) | you need fit indices, measurement invariance tests or equality constraints |
| you need construct scores for later analysis | the sample is large enough for ML estimation |

PLS-SEM is not a cure for small samples: it still needs enough cases for
the most complex regression in the model and for stable bootstrapping.

``` r
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))   # print β, ² and × correctly on any system
library(seminr)
library(tidyverse)

path <- "data/workplace_survey.csv"
if (!file.exists(path)) path <- "https://raw.githubusercontent.com/vijayphd/pls-sem-in-r/main/data/workplace_survey.csv"
survey <- read_csv(path) |> mutate(PP5 = 6 - PP5) |> as.data.frame()   # PP5 is reverse-worded
NBOOT <- 5000   # Hair et al. recommend 10,000 for final results; 5,000 keeps the render quick
```

`PP5` is reverse-worded, so it is reverse-scored first (see the
[reliability
lab](https://github.com/vijayphd/analytics-labs/blob/main/labs/research-methods/reliability-and-efa-in-r/reliability-and-efa-in-r.md)
for how to spot this).

## 1. The model

| Construct | Items | Role |
|----|----|----|
| Performance pressure (PP) | PP1-PP5 | Exogenous |
| Perceived supervisor support (PSS) | PSS1-PSS4 | Moderator of PP → UPB |
| Work engagement (WE) | WE1-WE4 | Mediator |
| Creative work involvement (CWI) | CWI1-CWI4 | Outcome |
| Unethical pro-organizational behaviour (UPB) | UPB1-UPB5 | Outcome |

Hypotheses: H1 PP → WE (+); H2 WE → CWI (+); H3 PP → CWI (+); H4 PP → WE
→ CWI (indirect, +); H5 PP → UPB (+); H6 PSS weakens PP → UPB (negative
interaction).

All constructs are reflective, estimated as composites with Mode A
weights, the standard PLS-SEM setting. The interaction term uses the
two-stage approach.

``` r
measurement <- function(pss_items) constructs(
  composite("PP",  multi_items("PP", 1:5)),
  composite("PSS", pss_items),
  composite("WE",  multi_items("WE", 1:4)),
  composite("CWI", multi_items("CWI", 1:4)),
  composite("UPB", multi_items("UPB", 1:5)),
  interaction_term(iv = "PP", moderator = "PSS", method = two_stage)
)
structure <- relationships(
  paths(from = "PP", to = c("WE", "CWI", "UPB")),
  paths(from = "WE", to = "CWI"),
  paths(from = c("PSS", "PP*PSS"), to = "UPB")
)
pls_all <- estimate_pls(survey, measurement(multi_items("PSS", 1:4)), structure)
```

## 2. Measurement model

### 2.1 Indicator loadings

Loadings should be at least 0.708, so that the construct explains at
least half of the indicator’s variance. Indicators between 0.40 and 0.70
are removed only if that raises reliability or AVE above threshold;
indicators below 0.40 are removed (Hair et al., 2019).

``` r
loading_table <- function(model) {
  L <- summary(model)$loadings
  L <- L[!grepl("_intxn$", rownames(L)), colnames(L) != "PP*PSS"]
  tibble(item = rownames(L), construct = colnames(L)[apply(abs(L), 1, which.max)], loading = apply(abs(L), 1, max)) |>
    mutate(decision = case_when(loading >= 0.708 ~ "keep", loading >= 0.40 ~ "review", TRUE ~ "remove"))
}
lt <- loading_table(pls_all)
lt |> mutate(loading = round(loading, 3))
```

| item | construct | loading | decision |
|:-----|:----------|--------:|:---------|
| PP1  | PP        |   0.869 | keep     |
| PP2  | PP        |   0.799 | keep     |
| PP3  | PP        |   0.827 | keep     |
| PP4  | PP        |   0.818 | keep     |
| PP5  | PP        |   0.852 | keep     |
| PSS1 | PSS       |   0.872 | keep     |
| PSS2 | PSS       |   0.828 | keep     |
| PSS3 | PSS       |   0.812 | keep     |
| PSS4 | PSS       |   0.296 | remove   |
| WE1  | WE        |   0.850 | keep     |
| WE2  | WE        |   0.796 | keep     |
| WE3  | WE        |   0.858 | keep     |
| WE4  | WE        |   0.868 | keep     |
| CWI1 | CWI       |   0.839 | keep     |
| CWI2 | CWI       |   0.842 | keep     |
| CWI3 | CWI       |   0.818 | keep     |
| CWI4 | CWI       |   0.783 | keep     |
| UPB1 | UPB       |   0.852 | keep     |
| UPB2 | UPB       |   0.871 | keep     |
| UPB3 | UPB       |   0.848 | keep     |
| UPB4 | UPB       |   0.807 | keep     |
| UPB5 | UPB       |   0.789 | keep     |

``` r
weak <- lt |> filter(decision != "keep") |> pull(item)
```

PSS4 loads at 0.296, well below 0.40. It is removed and the model
re-estimated. Report every deletion, with the reason, in the paper.

``` r
pls <- estimate_pls(survey, measurement(multi_items("PSS", 1:3)), structure)
s <- summary(pls)
loading_table(pls) |> mutate(loading = round(loading, 3)) |> filter(construct == "PSS")
```

| item | construct | loading | decision |
|:-----|:----------|--------:|:---------|
| PSS1 | PSS       |   0.875 | keep     |
| PSS2 | PSS       |   0.829 | keep     |
| PSS3 | PSS       |   0.822 | keep     |

### 2.2 Internal consistency reliability and convergent validity

- **Cronbach’s alpha** is a lower bound; **composite reliability ρC** an
  upper bound; **ρA** lies between them. All should be between 0.70 and
  0.95 (above 0.95 suggests redundant items).
- **AVE** (average variance extracted) should be at least 0.50.

``` r
rel <- s$reliability[rownames(s$reliability) != "PP*PSS", ]
as_tibble(unclass(rel), rownames = "construct") |>
  mutate(across(where(is.double), \(x) round(x, 3)),
         verdict = if_else(rhoC >= 0.70 & rhoC <= 0.95 & AVE >= 0.50, "meets criteria", "check"))
```

| construct | alpha |  rhoA |  rhoC |   AVE | verdict        |
|:----------|------:|------:|------:|------:|:---------------|
| PP        | 0.890 | 0.892 | 0.919 | 0.695 | meets criteria |
| WE        | 0.866 | 0.885 | 0.908 | 0.711 | meets criteria |
| PSS       | 0.796 | 0.805 | 0.880 | 0.709 | meets criteria |
| CWI       | 0.839 | 0.845 | 0.892 | 0.674 | meets criteria |
| UPB       | 0.890 | 0.895 | 0.919 | 0.696 | meets criteria |

### 2.3 Discriminant validity: HTMT

The heterotrait-monotrait ratio (Henseler, Ringle & Sarstedt, 2015)
should be below 0.85 for conceptually distinct constructs (0.90 for
similar ones). With bootstrapping we can also test that the upper bound
of its confidence interval stays below the threshold.

``` r
boot <- bootstrap_model(pls, nboot = NBOOT, seed = 2026, cores = 1)
sb <- summary(boot, alpha = 0.05)
```

``` r
htmt <- sb$bootstrapped_HTMT
as_tibble(htmt, rownames = "pair") |>
  filter(!grepl("PP\\*PSS", pair)) |>
  mutate(pair = str_replace(str_squish(pair), " -> ", " and ")) |>
  transmute(pair, HTMT = `Original Est.`, `95% upper` = `97.5% CI`) |>
  mutate(across(where(is.double), \(x) round(x, 3)), `below 0.85` = `95% upper` < 0.85)
```

| pair        |  HTMT | 95% upper | below 0.85 |
|:------------|------:|----------:|:-----------|
| PP and WE   | 0.230 |     0.315 | TRUE       |
| PP and PSS  | 0.236 |     0.334 | TRUE       |
| PP and CWI  | 0.285 |     0.369 | TRUE       |
| PP and UPB  | 0.468 |     0.544 | TRUE       |
| WE and PSS  | 0.390 |     0.477 | TRUE       |
| WE and CWI  | 0.609 |     0.675 | TRUE       |
| WE and UPB  | 0.044 |     0.114 | TRUE       |
| PSS and CWI | 0.167 |     0.266 | TRUE       |
| PSS and UPB | 0.407 |     0.489 | TRUE       |
| CWI and UPB | 0.058 |     0.147 | TRUE       |

## 3. Structural model

### 3.1 Collinearity

Predictor VIFs should ideally be below 3 (and must be below 5) for each
endogenous construct.

``` r
imap_dfr(s$vif_antecedents, \(v, dv) tibble(outcome = dv, predictor = names(v), VIF = round(unname(v), 3))) |>
  filter(!is.na(VIF))   # an outcome with a single predictor has no VIF
```

| outcome | predictor |   VIF |
|:--------|:----------|------:|
| CWI     | PP        | 1.045 |
| CWI     | WE        | 1.045 |
| UPB     | PP        | 1.043 |
| UPB     | PSS       | 1.042 |
| UPB     | PP\*PSS   | 1.001 |

### 3.2 Path coefficients

Bootstrapped with 5000 resamples; a path is supported when its 95%
percentile interval excludes zero.

``` r
paths <- as_tibble(sb$bootstrapped_paths, rownames = "path") |>
  transmute(path = str_squish(path), beta = `Original Est.`, SE = `Bootstrap SD`, t = `T Stat.`,
            lower = `2.5% CI`, upper = `97.5% CI`, supported = sign(lower) == sign(upper))
paths |> mutate(across(where(is.double), \(x) round(x, 3)))
```

| path            |   beta |    SE |      t |  lower |  upper | supported |
|:----------------|-------:|------:|-------:|-------:|-------:|:----------|
| PP -\> WE       |  0.207 | 0.039 |  5.340 |  0.131 |  0.282 | TRUE      |
| PP -\> CWI      |  0.146 | 0.035 |  4.161 |  0.078 |  0.216 | TRUE      |
| PP -\> UPB      |  0.358 | 0.033 | 10.689 |  0.293 |  0.424 | TRUE      |
| WE -\> CWI      |  0.503 | 0.031 | 16.446 |  0.443 |  0.563 | TRUE      |
| PSS -\> UPB     | -0.275 | 0.037 | -7.428 | -0.345 | -0.202 | TRUE      |
| PP\*PSS -\> UPB | -0.186 | 0.032 | -5.789 | -0.250 | -0.123 | TRUE      |

### 3.3 Explanatory power: R² and f²

R² of 0.25, 0.50 and 0.75 are often described as weak, moderate and
substantial, but what counts as high depends on the discipline and the
outcome. f² of 0.02, 0.15 and 0.35 indicate small, medium and large
effects.

``` r
r2 <- s$paths[c("R^2", "AdjR^2"), ]
as_tibble(t(r2), rownames = "outcome") |> mutate(across(where(is.double), \(x) round(x, 3)))
```

| outcome |   R^2 | AdjR^2 |
|:--------|------:|-------:|
| WE      | 0.043 |  0.041 |
| CWI     | 0.305 |  0.303 |
| UPB     | 0.286 |  0.282 |

``` r
f2 <- s$fSquare
tibble(path = c("PP -> WE", "PP -> CWI", "WE -> CWI", "PP*PSS -> UPB"),
       f2 = c(f2["PP", "WE"], f2["PP", "CWI"], f2["WE", "CWI"], f2["PP*PSS", "UPB"])) |>
  mutate(f2 = round(f2, 3), size = cut(f2, c(-Inf, 0.02, 0.15, 0.35, Inf), right = FALSE,
                                        labels = c("negligible", "small", "medium", "large")))
```

| path            |    f2 | size   |
|:----------------|------:|:-------|
| PP -\> WE       | 0.045 | small  |
| PP -\> CWI      | 0.030 | small  |
| WE -\> CWI      | 0.346 | medium |
| PP\*PSS -\> UPB | 0.055 | small  |

Engagement’s R² is small: performance pressure is only one of many
drivers of engagement, and the model does not claim otherwise. The other
two outcomes reach moderate levels for survey research.

`seminr` does not compute f² for paths into an outcome that also has an
interaction term, because dropping a main effect would leave the
interaction undefined.

### 3.4 Predictive power: PLSpredict

Following Shmueli et al. (2019): run 10-fold cross-validated predictions
of each outcome indicator and compare them with (a) a naive benchmark,
the indicator mean (**Q²predict \> 0**), and (b) a linear regression of
the indicators on all exogenous indicators (**PLS RMSE below LM RMSE**).
If PLS beats LM on all indicators the model has high predictive power;
on the majority, medium; on a minority, low.

``` r
pls_pred_model <- estimate_pls(survey, constructs(
  composite("PP", multi_items("PP", 1:5)), composite("WE", multi_items("WE", 1:4)), composite("CWI", multi_items("CWI", 1:4))),
  relationships(paths(from = "PP", to = c("WE", "CWI")), paths(from = "WE", to = "CWI")))
pred <- predict_pls(pls_pred_model, technique = predict_DA, noFolds = 10, reps = 10)
it <- pred$items
targets <- colnames(it$PLS_out_of_sample)
actual <- survey[, targets]
rmse <- function(res) sqrt(colMeans(res^2))
pp <- tibble(item = targets,
             Q2_predict = 1 - colSums(it$PLS_out_of_sample_residuals^2) / colSums(sweep(actual, 2, colMeans(actual))^2),
             RMSE_PLS = rmse(it$PLS_out_of_sample_residuals), RMSE_LM = rmse(it$lm_out_of_sample_residuals)) |>
  mutate(PLS_beats_LM = RMSE_PLS < RMSE_LM)
pp |> mutate(across(where(is.double), \(x) round(x, 3)))
```

| item | Q2_predict | RMSE_PLS | RMSE_LM | PLS_beats_LM |
|:-----|-----------:|---------:|--------:|:-------------|
| WE1  |      0.029 |    1.000 |   1.005 | TRUE         |
| WE2  |      0.008 |    1.028 |   1.031 | TRUE         |
| WE3  |      0.035 |    1.068 |   1.071 | TRUE         |
| WE4  |      0.023 |    1.002 |   1.006 | TRUE         |
| CWI1 |      0.207 |    0.871 |   0.863 | FALSE        |
| CWI2 |      0.236 |    0.833 |   0.828 | FALSE        |
| CWI3 |      0.205 |    0.854 |   0.857 | TRUE         |
| CWI4 |      0.138 |    0.912 |   0.906 | FALSE        |

PLSpredict is run here for the mediation part of the model (PP → WE →
CWI); interaction terms are not supported by `predict_pls`. The
full-sample mean is used as the naive benchmark for Q²predict, a close
approximation to the training-fold mean.

PLS beats the LM benchmark on 5 of 8 indicators, so predictive power is
**medium** by the Shmueli et al. (2019) rule, and Q²predict is positive
for 8 of 8 indicators.

## 4. Mediation

The indirect effect PP → WE → CWI is tested with its bootstrap
confidence interval (Preacher & Hayes, 2008; Zhao, Lynch & Chen, 2010).
The type of mediation follows from whether the direct effect is also
significant, and whether direct and indirect effects share a sign.

``` r
ind <- specific_effect_significance(boot, from = "PP", through = "WE", to = "CWI", alpha = 0.05)[1, ]
direct <- paths |> filter(path == "PP -> CWI")
med_type <- case_when(
  sign(ind["2.5% CI"]) != sign(ind["97.5% CI"]) ~ "no mediation (indirect effect not significant)",
  !direct$supported ~ "full (indirect-only) mediation",
  sign(direct$beta) == sign(ind["Original Est."]) ~ "complementary partial mediation",
  TRUE ~ "competitive partial mediation")
tibble(effect = c("indirect PP -> WE -> CWI", "direct PP -> CWI"),
       estimate = c(ind["Original Est."], direct$beta),
       lower = c(ind["2.5% CI"], direct$lower), upper = c(ind["97.5% CI"], direct$upper)) |>
  mutate(across(where(is.double), \(x) round(x, 3)))
```

| effect                     | estimate | lower | upper |
|:---------------------------|---------:|------:|------:|
| indirect PP -\> WE -\> CWI |    0.104 | 0.065 | 0.145 |
| direct PP -\> CWI          |    0.146 | 0.078 | 0.216 |

Result: **complementary partial mediation**.

## 5. Moderation

The interaction PP × PSS on UPB is estimated with the two-stage approach
(construct scores from a first-stage model, multiplied, then entered in
the second stage). A simple slope plot shows the effect of pressure at
low, average and high supervisor support.

``` r
int <- paths |> filter(path == "PP*PSS -> UPB")
b_pp <- paths |> filter(path == "PP -> UPB") |> pull(beta)
slope_analysis(moderated_model = pls, dv = "UPB", moderator = "PSS", iv = "PP", leg_place = "bottomright")
```

![](analysis_files/figure-commonmark/moderation-1.png)

Because construct scores are standardised, the slope of PP on UPB is
β(PP) + β(PP×PSS) × PSS: 0.54 at low support (−1 SD), 0.36 at the mean
and 0.17 at high support (+1 SD).

## 6. Importance-performance map (IPMA)

IPMA asks which predictors of a target construct are both **important**
(large total effect) and **performing poorly** (low average score), the
best candidates for managerial action. Here the target is creative work
involvement.

This is a simplified IPMA: importance is the standardised total effect,
and performance is each construct’s average indicator score rescaled to
0-100 and weighted by its normalised outer weights. Full IPMA (Ringle &
Sarstedt, 2016) uses unstandardised effects estimated on rescaled data,
which SmartPLS automates; the ranking is usually similar.

``` r
rescaled <- (survey[, -(1:5)] - 1) / 4 * 100           # 1-5 Likert -> 0-100
w <- s$weights
perf <- map_dbl(c("PP", "WE"), \(k) {
  items <- rownames(w)[w[, k] != 0]
  wk <- w[items, k] / sum(w[items, k])
  mean(as.matrix(rescaled[, items]) %*% wk)
})
ipma <- tibble(construct = c("PP", "WE"), importance = s$total_effects[c("PP", "WE"), "CWI"], performance = perf)
ggplot(ipma, aes(importance, performance, label = construct)) +
  geom_point(size = 4, colour = "#2b4c7e") + geom_text(nudge_y = 3) +
  geom_hline(yintercept = mean(ipma$performance), linetype = "dotted") +
  geom_vline(xintercept = mean(ipma$importance), linetype = "dotted") +
  coord_cartesian(xlim = c(0, max(ipma$importance) * 1.2), ylim = c(0, 100)) +
  labs(title = "Importance-performance map for creative work involvement", x = "Importance (total effect)", y = "Performance (0-100)") +
  theme_minimal(base_size = 12)
```

![](analysis_files/figure-commonmark/ipma-1.png)

``` r
ipma |> mutate(across(where(is.double), \(x) round(x, 2)))
```

| construct | importance | performance |
|:----------|-----------:|------------:|
| PP        |       0.25 |       49.26 |
| WE        |       0.50 |       48.97 |

Both predictors perform at about the middle of the scale, but engagement
is about twice as important for creative work involvement, so it is the
first lever for management action.

## 7. Path diagram

``` r
coef <- setNames(paths$beta, paths$path)
nodes <- tibble(id = c("PP", "PSS", "WE", "CWI", "UPB"), x = c(0, 0, 1.6, 3.2, 3.2), y = c(1, -1.2, 1.6, 1.2, -0.6))
half_width <- c(PP = 0.22, PSS = 0.25, WE = 0.42, CWI = 0.42, UPB = 0.42)   # label half-widths, for arrow ends
edges <- tibble(from = c("PP", "PP", "PP", "WE", "PSS"), to = c("WE", "CWI", "UPB", "CWI", "UPB")) |>
  mutate(beta = coef[paste(from, "->", to)]) |>
  left_join(nodes, by = c("from" = "id")) |> left_join(nodes, by = c("to" = "id"), suffix = c("", "end")) |>
  mutate(hw_from = half_width[from], hw_to = half_width[to])
r2v <- s$paths["R^2", ]
draw <- function() {
  ggplot() +
    geom_segment(data = edges, aes(x = x + hw_from, y = y + (yend - y) * hw_from / (xend - x),
                                   xend = xend - hw_to, yend = yend - (yend - y) * hw_to / (xend - x)),
                 arrow = arrow(length = unit(0.18, "cm"), type = "closed"), colour = "grey40") +
    geom_label(data = edges, aes(x = (x + xend) / 2, y = (y + yend) / 2, label = sprintf("%.2f", beta)), size = 3.4, label.size = 0) +
    annotate("segment", x = 0.35, y = -1.2, xend = 1.9, yend = 0.05, linetype = "dashed", colour = "#c0392b",
             arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
    annotate("label", x = 1.25, y = -0.42, label = sprintf("PP×PSS %.2f", coef["PP*PSS -> UPB"]), size = 3.2, colour = "#c0392b", label.size = 0) +
    geom_label(data = nodes, aes(x, y, label = ifelse(id %in% names(r2v), sprintf("%s\nR² = %.2f", id, r2v[id]), id)),
               size = 4, fill = "#eef2f7", label.padding = unit(0.4, "lines")) +
    coord_cartesian(xlim = c(-0.5, 3.7), ylim = c(-1.6, 2)) + theme_void()
}
draw()
```

![](analysis_files/figure-commonmark/diagram-1.png)

``` r
ggsave("figures/path-diagram.png", draw(), width = 8, height = 4.6, dpi = 170, bg = "white")
```

## 8. Write-up

``` r
p <- function(path) paths |> filter(path == !!path)
fmt <- function(r) sprintf("= %.2f, 95%% CI [%.2f, %.2f]", r$beta, r$lower, r$upper)
r2_txt <- function(k) sprintf("%.0f%%", 100 * s$paths["R^2", k])
```

> The measurement model was assessed following Hair et al. (2019). One
> indicator (PSS4) was removed because its loading was below 0.40; all
> remaining loadings exceeded 0.708. Composite reliability ranged from
> 0.88 to 0.92 and AVE from 0.67 to 0.71, supporting reliability and
> convergent validity. All HTMT ratios were below 0.85, with
> bootstrapped upper confidence limits below 0.85, supporting
> discriminant validity. Structural-model VIFs were below 3.
> Bootstrapping with 5000 resamples showed that performance pressure was
> positively related to work engagement (β = 0.21, 95% CI \[0.13,
> 0.28\]), work engagement to creative work involvement (β = 0.50, 95%
> CI \[0.44, 0.56\]), and performance pressure to creative work
> involvement directly (β = 0.15, 95% CI \[0.08, 0.22\]) and to
> unethical pro-organizational behaviour (β = 0.36, 95% CI \[0.29,
> 0.42\]). The indirect effect of pressure on creative work involvement
> through engagement was significant (β = 0.10, 95% CI \[0.06, 0.15\]),
> indicating complementary partial mediation. Supervisor support
> weakened the effect of pressure on unethical pro-organizational
> behaviour (interaction β = -0.19, 95% CI \[-0.25, -0.12\]). The model
> explained 4% of the variance in engagement, 30% in creative work
> involvement and 29% in unethical pro-organizational behaviour.
> PLSpredict indicated medium predictive power (Shmueli et al., 2019).

## References

- Hair, J. F., Risher, J. J., Sarstedt, M., & Ringle, C. M. (2019). When
  to use and how to report the results of PLS-SEM. *European Business
  Review, 31*(1), 2-24. <https://doi.org/10.1108/EBR-11-2018-0203>
- Hair, J. F., Hult, G. T. M., Ringle, C. M., Sarstedt, M., Danks, N.
  P., & Ray, S. (2021). *Partial least squares structural equation
  modeling (PLS-SEM) using R*. Springer.
  <https://doi.org/10.1007/978-3-030-80519-7>
- Henseler, J., Ringle, C. M., & Sarstedt, M. (2015). A new criterion
  for assessing discriminant validity in variance-based structural
  equation modeling. *Journal of the Academy of Marketing Science,
  43*(1), 115-135. <https://doi.org/10.1007/s11747-014-0403-8>
- Preacher, K. J., & Hayes, A. F. (2008). Asymptotic and resampling
  strategies for assessing and comparing indirect effects in multiple
  mediator models. *Behavior Research Methods, 40*(3), 879-891.
  <https://doi.org/10.3758/BRM.40.3.879>
- Ringle, C. M., & Sarstedt, M. (2016). Gain more insight from your
  PLS-SEM results: The importance-performance map analysis. *Industrial
  Management & Data Systems, 116*(9), 1865-1886.
  <https://doi.org/10.1108/IMDS-10-2015-0449>
- Shmueli, G., Sarstedt, M., Hair, J. F., Cheah, J.-H., Ting, H.,
  Vaithilingam, S., & Ringle, C. M. (2019). Predictive model assessment
  in PLS-SEM: Guidelines for using PLSpredict. *European Journal of
  Marketing, 53*(11), 2322-2347.
  <https://doi.org/10.1108/EJM-02-2019-0189>
- Zhao, X., Lynch, J. G., & Chen, Q. (2010). Reconsidering Baron and
  Kenny: Myths and truths about mediation analysis. *Journal of Consumer
  Research, 37*(2), 197-206. <https://doi.org/10.1086/651257>
