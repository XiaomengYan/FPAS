# FPAS

## Functional Precision-Aware Subsampling

This repository provides the R implementation of Functional Precision-Aware Subsampling (FPAS) for estimating the truncated inverse of the covariance operator in functional data analysis.

## Code Overview

- `randPre.R`: R6 class for generating simulated functional data, implementing subsampling strategies, and evaluating operator estimation accuracy.
- `randPreData.R`: R6 class for subsampling and operator estimation using user-supplied functional data.
- `randPreFLR.R`: R6 class for simulation studies of subsampling-based functional linear regression (FLR).
- `randPreDataFLR.R`: R6 class for subsampling-based functional linear regression using user-supplied data.

## Subsampling Strategies

All four R6 classes implement the following subsampling strategies:

- **UNIF**: Uniform subsampling.
- **IMPO**: Importance subsampling based on squared functional norms.
- **FunprinSS**: Functional principal subspace sampling.
- **FPAS**: Functional precision-aware subsampling.

## Dependencies

The following R packages are required:

- R6
- RSpectra
- mvtnorm
- fda
- matrixcalc
