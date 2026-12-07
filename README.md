# Parametric and Nonparametric Bootstrap for Weibull & Quantile Estimation in R

An R script comparing **parametric Weibull bootstrap** and **nonparametric / studentized (bootstrap-t) bootstrap** inference on the `Tday` variable from `QC.csv`.

## Overview

Given observations T<sub>1</sub>, ..., T<sub>n</sub> (`data$Tday`), the script estimates a target quantity g under two approaches:

### 1. Parametric Bootstrap (Weibull Model)
With fixed shape parameter r = 1.6, the scale estimator is:

$$\hat{\alpha} = \left(\frac{1}{n} \sum_{i=1}^{n} T_i^r\right)^{1/r}$$

and the target quantity is defined as:

$$\hat{g}_{\mathrm{param}} = \hat{\alpha} \left(-\ln(1 - 0.2)\right)^{5/8}$$

Using B = 100,000 replicates (`set.seed(123)`), the script simulates T<sup>*</sup> ~ Weibull(k = r, &lambda; = &alpha;&#770;) of size n = 60, recomputes &alpha;<sup>*</sup> and g<sup>*</sup>, plots a histogram, and reports the bootstrap mean and 95% quantile interval.

### 2. Nonparametric & Studentized Bootstrap (20th Percentile)
For empirical inference without a parametric distributional assumption, the script estimates the 20th percentile:

$$\hat{g}_{\mathrm{nonparam}} = Q_{0.20}(T)$$

* **Percentile Bootstrap (B = 100,000):** Resamples T<sup>*</sup> with replacement (n = 60), computes Q<sub>0.20</sub>(T<sup>*</sup>), plots a histogram, and computes the bootstrap mean.
* **Studentized Bootstrap / Bootstrap-t (B = 1,000, inner replicates K = 1,000):** Estimates standard errors via nested resampling (`boot_se`), computes studentized pivot statistics:

$$t^* = \frac{g^* - \hat{g}}{\widehat{\mathrm{SE}}^*}$$

and forms a 95% confidence interval using the empirical quantiles of t<sup>*</sup>:

$$\hat{g} - t^*_{0.975}\,\widehat{\mathrm{SE}} \;\le\; g \;\le\; \hat{g} - t^*_{0.025}\,\widehat{\mathrm{SE}}$$

## Repository Structure

```text
.
├── QC.csv                 # Input dataset containing column Tday
├── bootstrap_study.R      # Parametric, nonparametric, and bootstrap-t script
└── README.md              # Project documentation
```

## Requirements & Usage

* **Language:** R (base R only).

Place `QC.csv` in your working directory and run:

```r
source("bootstrap_study.R")
```

## Notes & Performance
* **Runtime:** Running B = 100,000 outer replicates plus 1,000 &times; 1,000 inner replicates in pure R loops can take noticeable time; reduce `B` and `K` during quick testing.
* **Sample size & RNG state:** `n = 60` is hardcoded in the resampling calls (`rweibull` and `sample`), and `set.seed(123)` is called once before the parametric loop.
