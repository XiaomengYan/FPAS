# FPAS

**Functional Precision-Aware Subsampling (FPAS)** is a subsampling strategy for estimating the truncated inverse of the covariance operator from functional data. This repository provides an R implementation of FPAS and compares it with UNIF, IMPO, and FunprinSS in operator estimation and functional linear regression (FLR).

## R6 classes

Choose a class based on your data source and analysis task. Each class is defined in an R file with the same name.

| Task | Simulated data | User-supplied data |
| --- | --- | --- |
| Operator estimation | `randPre` | `randPreData` |
| Functional linear regression | `randPreFLR` | `randPreDataFLR` |

The operator estimation classes compare subsample and full-sample estimates of the covariance operator, its truncated inverse, the projection onto the leading principal subspace, and individual eigenfunctions. The FLR classes compare the estimated coefficient functions and fitted responses.

For user-supplied data, provide a matrix with one curve per row and one grid point per column, the full-sample covariance matrix, the leading eigenvalues and eigenfunctions, and the truncation rank. For FLR, also provide the response vector, the full-sample coefficient estimate, and the full-sample fitted values.

## Subsampling methods

All four classes implement the same sampling methods.

| Strategy | R6 method | Basis for sampling probabilities |
| --- | --- | --- |
| UNIF | `UniformSample()` | Equal probability for every curve |
| IMPO | `WeightedSample()` | Squared curve norms by default |
| FunprinSS | `LeverageSample()` | Squared scores weighted by inverse eigenvalues, plus a residual term |
| FPAS | `PrecisionSample()` | Squared scores weighted by squared inverse eigenvalues, plus a residual term |

FunprinSS and FPAS use a pilot subsample to estimate sampling probabilities. Both draw the pilot and the main subsample separately, each with the requested sample size.

## Quick start

Install the R packages used by the four classes.

```r
install.packages(c("R6", "RSpectra", "mvtnorm", "fda", "matrixcalc"))
```

Run the following example from the directory containing `randPre.R`. It simulates 1,000 curves with Gaussian scores, retains five principal components, and draws an FPAS subsample of 100 curves.

```r
source("randPre.R")
set.seed(123)

sim <- randPre$new(
  Sample.size = 1000,
  Eigen.value = 100 * (1:50)^(-2.5),
  R = 5,
  Leverage.Type = "U"
)

sX <- sim$PrecisionSample(Sub.Sample.size = 100)
fit <- sim$Compute.subSample.Cov(sX)
sim$HS.loss.inverse(fit)
```

The last line returns the Hilbert–Schmidt distance between the subsample and full-sample estimates of the rank-five truncated inverse. A smaller value indicates closer agreement.
