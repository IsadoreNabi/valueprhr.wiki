# valueprhr: Value-Price Analysis with Bayesian and Panel Data Methods

**Version 0.1.0** | MIT License | **Author:** José Mauricio Gómez Julián  
**ORCID:** [0009-0000-2412-3150](https://orcid.org/0009-0000-2412-3150) | **Email:** isadore.nabi@pm.me

-----

# 1\. Overview

**valueprhr** is an R package that provides a comprehensive econometric toolkit for analyzing the empirical relationship between **direct prices** (based on labor values) and **prices of production** across economic sectors over time.

The package implements multiple complementary methodologies—from classical panel data models to Bayesian hierarchical specifications—enabling researchers to rigorously test the **labor theory of value** and related hypotheses in political economy.

## 1.1. The Core Problem

In classical and Marxist economics, a fundamental question persists: *How closely do market prices correspond to the underlying labor values embodied in commodities?*

This package addresses the empirical dimension of this question by providing tools to:

  - **Quantify the relationship** between direct prices $p_i^d$ (proportional to labor values) and prices of production $p_i^{\pi}$ (incorporating equalized profit rates).
  - **Test for structural stability** of this relationship across time.
  - **Decompose variation** into within-sector and between-sector components.
  - **Validate predictive power** through rigorous out-of-sample testing.

## 1.2. Key Features

| Feature | Description |
| :--- | :--- |
| **Panel Data Models** | Two-way fixed effects and Mundlak CRE specifications |
| **Bayesian Methods** | Sector-specific GLMs with LOO-CV and hierarchical mixed-effects models |
| **Multivariate Analysis** | PLS regression, Canonical Correlation Analysis, Panel VAR |
| **Validation Framework** | Rolling-window CV, Leave-One-Sector-Out CV |
| **Structural Break Tests** | Chow, CUSUM, MOSUM, supF tests |
| **Comprehensive Diagnostics** | Robust standard errors, model comparison tables |

## 1.3. Package Structure

```text
valueprhr/
├── R/
│   ├── data_preparation.R    # Data transformation functions
│   ├── panel_models.R        # FE and Mundlak CRE models
│   ├── bayesian_glm.R        # Bayesian sector-by-sector GLMs
│   ├── pls_analysis.R        # Partial Least Squares regression
│   ├── cca_pvar.R            # CCA and Panel VAR
│   ├── structural_breaks.R   # Break tests (Chow, CUSUM, etc.)
│   ├── validation.R          # Cross-validation routines
│   ├── summary_comparison.R  # Model comparison and summaries
│   └── utils.R               # Utility functions
├── man/                      # Documentation
├── tests/                    # Unit tests
└── vignettes/                # Tutorials
```

-----

# 2\. Installation

## 2.1. System Requirements

**valueprhr** requires **R ≥ 4.1.0**. To check your current R version:

```r
R.version.string
```

The package is tested on Linux (Ubuntu 20.04+), macOS (10.15+), and Windows (10+).

## 2.2. Installation from GitHub

```r
# Install devtools if not already installed
if (!requireNamespace("devtools", quietly = TRUE)) {
  install.packages("devtools")
}

# Install valueprhr
devtools::install_github("isadorenabi/valueprhr")
```

## 2.3. Dependencies

### Required Dependencies (Imports)

These packages are **automatically installed** with valueprhr: `stats`, `utils`, `Metrics`.

### Optional Dependencies (Suggests)

These packages enable **extended functionality** and are installed on-demand:

```r
suggested_packages <- c(
  "rstanarm", "loo", "plm", "lme4", "pls", "vars", 
  "panelvar", "strucchange", "lmtest", "sandwich",
  "dplyr", "tidyr", "tibble"
)

missing <- suggested_packages[!sapply(suggested_packages, requireNamespace, quietly = TRUE)]
if (length(missing) > 0) {
  install.packages(missing)
}
```

## 2.4. Special Notes for Bayesian Models

The `rstanarm` package requires a working C++ toolchain for Stan (Rtools on Windows, Xcode on macOS, build-essential on Linux).

-----

# 3\. Theoretical Foundations

## 3.1. Classical Framework: Values and Prices

### 3.1.1. The Value of Commodities

In the Marxian tradition, the **value** of a commodity comprises three components:

$$W_i = c_i + v_i + s_i$$

Where:

  - $c_i$: Constant capital (raw materials, depreciation).
  - $v_i$: Variable capital (wages).
  - $s_i$: Surplus value (unpaid labor).

### 3.1.2. Direct Prices vs. Prices of Production

**Direct prices** ($p^d$) represent values in monetary terms:
$$p_i^d = c_i + v_i + s_i$$

**Prices of production** ($p^\pi$) redistribute surplus value via a uniform profit rate $r$:
$$p_i^\pi = (c_i + v_i)(1 + r)$$

The **transformation problem** deals with the deviation between these two, which depends on the sector's organic composition of capital ($\text{OCC}_i = C_i/v_i$) relative to the average.

## 3.2. Empirical Framework

### 3.2.1. The Core Regression Model

The literature tests the correspondence using a log-linear specification on index numbers:

$$\ln(p_{it}^\pi) = \alpha + \beta \ln(p_{it}^d) + u_{it}$$

**Hypotheses:**

  - $\beta = 1$: Unit elasticity (proportionality).
  - $R^2 \approx 1$: Direct prices explain price variation.
  - Stability: $\beta$ remains consistent over time.

-----

# 4\. Data Preparation

## 4.1. Data Source Construction

Before formatting the data for analysis, ensure that the price series are methodologically sound. Market price indices are constructed by temporally disaggregating the aggregate Consumer Price Index (CPI) for all items, utilizing the Input-Output matrix from the corresponding period as the structural indicator. This procedure relies on the closed-form Bayesian solutions implemented in the `BayesianDisaggregation` library, ensuring that the estimated sectoral price movements remain statistically consistent with the macroeconomic aggregate while preserving high-frequency dynamics.

## 4.2. Input Data Format (Wide)

The package expects two data frames in **wide format** (Year as the first column, sectors as subsequent columns).

```r
# Example structure
direct_prices <- data.frame(
  Year = 1960:2020,
  Agriculture = c(45.2, ..., 178.5),
  Manufacturing = c(52.3, ..., 165.2)
)
```

## 4.3. Core Data Functions

### `prepare_panel_data()`

Converts wide-format matrices to long-format panel data suitable for econometric analysis.

```r
panel <- prepare_panel_data(
  direct_prices,
  production_prices,
  log_transform = TRUE
)
```

### `create_mundlak_data()`

Adds Mundlak transformations (sector means $\bar{X}_i$ and within-deviations $X_{it} - \bar{X}_i$) for Correlated Random Effects estimation.

```r
panel_cre <- create_mundlak_data(panel, x_var = "log_direct")
```

### `prepare_log_matrices()`

Extracts and log-transforms price data into matrix format for multivariate methods (PLS, CCA).

-----

# 5\. Panel Data Models

## 5.1. Two-Way Fixed Effects (FE)

Captures sector-specific ($\alpha_i$) and time-specific ($\gamma_t$) heterogeneity.

$$Y_{it} = \alpha_i + \gamma_t + \beta X_{it} + \varepsilon_{it}$$

```r
fe_result <- fit_twoway_fe(panel, robust_se = TRUE, cluster_type = "group")
```

## 5.2. Mundlak Correlated Random Effects (CRE)

Addresses endogeneity by decomposing the effect into within-sector ($\beta_W$) and between-sector ($\beta_B$) components.

$$Y_{it} = \alpha + \beta_W (X_{it} - \bar{X}_i) + \beta_B \bar{X}_i + u_i + \varepsilon_{it}$$

```r
mundlak_result <- fit_mundlak_cre(panel, include_time_fe = TRUE)
```

## 5.3. Specification Testing

Use `test_mundlak_specification(mundlak_result)` to test if Random Effects are consistent ($H_0: \beta_B = \beta_W$). If $p < 0.05$, FE is preferred; otherwise, CRE/RE is acceptable.

## 5.4. Panel Granger Causality

Tests temporal precedence using the Dumitrescu-Hurlin test.

```r
panel_granger_test(panel, lags = c(1, 2))
```

-----

# 6\. Bayesian Models

## 6.1. Sector-by-Sector Bayesian GLM

Fits independent Bayesian linear models for each sector with weakly informative priors.

```r
bayes_sectors <- fit_bayesian_glm_sectors(
  direct_prices, production_prices,
  chains = 4, iter = 4000
)
```

Returns LOO-CV metrics (ELPD, LOOIC) for out-of-sample predictive performance.

## 6.2. Bayesian Hierarchical Model

Pools information across sectors using partial pooling (mixed effects).

$$Y_{it} \sim \mathcal{N}(\alpha_i + \beta_i X_{it} + \delta t, \sigma^2)$$

```r
hier_result <- fit_bayesian_hierarchical(panel, include_time = TRUE)
```

This approach is particularly useful for sectors with smaller sample sizes, as they "borrow strength" from the population mean.

-----

# 7\. Multivariate Analysis

## 7.1. Partial Least Squares (PLS)

Addresses collinearity when $N$ (sectors) is large relative to $T$. Extracts latent components that explain variance in $X$ while maximizing covariance with $Y$.

```r
pls_result <- fit_pls_multivariate(matrices$X_clean, matrices$Y_clean, max_components = 8)
```

## 7.2. Canonical Correlation Analysis (CCA)

Identifies linear combinations of direct prices and production prices that are maximally correlated. Includes PCA preprocessing for high-dimensional data.

```r
cca_result <- run_sparse_cca(matrices$X_clean, matrices$Y_clean, n_components = 3)
```

## 7.3. Panel VAR

Captures dynamic interactions across sectors via `fit_panel_var()`.

-----

# 8\. Cross-Validation

Standard k-fold CV violates temporal ordering. **valueprhr** implements time-aware validation.

## 8.1. Rolling Window CV

Trains on $t_0 \dots t_W$ and tests on $t_{W+1} \dots t_{W+H}$, then rolls forward.

```r
cv_results <- rolling_window_cv(
  panel,
  window_sizes = c(20, 30),
  step_size = 2,
  test_horizon = 3
)
```

## 8.2. Leave-One-Sector-Out (LOSO)

Tests cross-sectional generalization by holding out an entire sector $i$ during training.

```r
loso_results <- leave_one_sector_out(panel)
```

-----

# 9\. Structural Break Tests

Tests the stability hypothesis: does the relationship change at time $\tau$?

## 9.1. Main Function

`test_structural_breaks()` aggregates the panel to a time series and applies:

1.  **Chow Test:** For known break dates.
2.  **CUSUM/MOSUM:** For gradual drift or local instability.
3.  **supF Test:** For unknown break dates (Bai-Perron).

## 9.2. Economic Interpretation of Breaks

A structural break may indicate:

1.  **Methodology change:** Data construction shifts.
2.  **Regime shift:** Changes in profit rate equalization dynamics.
3.  **Technological shock:** Productivity shifts affecting relative values.
4.  **Globalization:** External price transmission effects.

-----

# 10\. Model Comparison & Summary

The package provides a unified reporting workflow:

```r
# 1. Compare models
comp <- compare_models(twoway_result = fe, mundlak_result = cre, bayes_result = bayes)

# 2. Generate summary
summary_list <- generate_analysis_summary(comp, cv_summary, break_results)

# 3. Export to CSV
export_results_csv(comp, cv_results, output_dir = "results/")
```

-----

# 11\. Utility Functions

  - **Error Metrics:** `safe_rmse`, `safe_mae`, `safe_pct`.
  - **Statistical:** `robust_summary` (bootstrap CI), `calculate_mode`.
  - **Evaluation:** `evaluate_insample` (log vs original scale metrics).

-----

# 12\. Complete Pipeline Example

```r
library(valueprhr)

# Load data
direct <- read.csv("direct_prices.csv")
production <- read.csv("production_prices.csv")

# Run full analysis with one command
results <- run_full_analysis(
  direct,
  production,
  run_bayesian = FALSE,
  run_cv = TRUE,
  run_breaks = TRUE,
  verbose = TRUE
)

# Access results
print(results$comparison)
print(results$cv_summary)
print(format_break_results(results$breaks))
```

-----

# 13\. References

  - **Gómez Julián, J. M.** (2023). Value-Price Correspondence: Methods and Evidence. OSF. doi:10.17605/OSF.IO/7J8KF
  - **Shaikh, A.** (2016). *Capitalism: Competition, Conflict, Crises*. Oxford University Press.
  - **Mundlak, Y.** (1978). On the pooling of time series and cross section data. *Econometrica*.
  - **Bai, J., & Perron, P.** (2003). Computation and analysis of multiple structural change models. *Journal of Applied Econometrics*.

-----

# 14\. Citation

If you use **valueprhr** in your research, please cite:

```bibtex
@software{gomezjulian2025valueprhr,
  author = {Gómez Julián, José Mauricio},
  title = {valueprhr: Value-Price Analysis with Bayesian and Panel Data Methods},
  year = {2025},
  url = {https://github.com/isadorenabi/valueprhr},
  note = {R package version 0.1.0}
}
```

-----

**valueprhr** v0.1.0 | MIT License © 2025  
Author: José Mauricio Gómez Julián | Email: isadore.nabi@pm.me