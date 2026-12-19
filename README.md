# irtchange

Hypothesis tests of individual change under item response theory (IRT).

Given calibrated item parameters, `irtchange` tests for each person whether
the latent trait changed between two or more occasions. It provides the
Wald (Z), likelihood ratio and score tests (Finkelman, Weiss, & Kim-Kang,
2010; Wang & Weiss, 2018) for:

- dichotomous (1PL, 2PL, 3PL), graded response and generalized partial
  credit items;
- one or several dimensions (compensatory multidimensional models), with
  dimension-level follow-up tests;
- two or more occasions, with different items or missing responses on each
  (parallel forms, adaptive tests);
- asymptotic or parametric bootstrap p-values;
- simulation of Type I error and power for a planned form (`ic_power()`).

It depends only on base R.

## Installation

```r
# install.packages("remotes")
remotes::install_github("neo-metrics/irtchange")
```

## Example

```r
library(irtchange)
items <- ic_generate_items(20, model = "GRM", n_cat = 4, seed = 1)
set.seed(2)
theta <- rnorm(200)
change <- rep(c(0, 0.8), each = 100)
fit <- ic_change(items, list(ic_simulate(items, theta),
                             ic_simulate(items, theta + change)))
summary(fit)
```

The folder `examples/` holds this script with its input and output files.
`ic_references()` lists the sources behind the tests.

## References

Finkelman, M. D., Weiss, D. J., & Kim-Kang, G. (2010). Item selection and
hypothesis testing for the adaptive measurement of change. *Applied
Psychological Measurement, 34*(4), 238-254.
https://doi.org/10.1177/0146621609344844

Wang, C., & Weiss, D. J. (2018). Multivariate hypothesis testing methods for
evaluating significant individual change. *Applied Psychological
Measurement, 42*(3), 221-239. https://doi.org/10.1177/0146621617726787
