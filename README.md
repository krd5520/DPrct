# DPrct

> Privacy-Preserving Synthetic Data for Randomized Control Trials

[![R](https://img.shields.io/badge/R-package-blue.svg)](https://www.r-project.org/)

## Overview

**DPrct** is an R package that provides tools for creating and analyzing privacy-preserving synthetic data from randomized control trials (RCTs). The package implements differential privacy techniques to generate synthetic datasets that maintain the statistical properties of the original data while providing strong privacy guarantees.

### Key Features

- **Differential Privacy Protection**: Generate synthetic data with formal privacy guarantees
- **RCT-Specific Methods**: Tailored approaches designed specifically for randomized control trial data structures
- **Treatment Effect Preservation**: Maintain valid statistical inference for causal effects
- **Easy Integration**: Works seamlessly with standard R workflows and tidyverse packages
- **Flexible Privacy Budgets**: Customizable privacy parameters to balance utility and privacy

## Why DPrct?

Randomized control trials often contain sensitive individual-level data. Sharing RCT data for replication, meta-analysis, or teaching purposes creates privacy concerns. DPrct enables researchers to:

- Share RCT data publicly while protecting participant privacy
- Facilitate reproducible research in sensitive domains
- Enable collaboration across institutions with data governance restrictions
- Create realistic datasets for teaching experimental methods
- Comply with data protection regulations (GDPR, HIPAA, etc.)

## Installation

### From GitHub (Development Version)

```r
# Install devtools if needed
if (!requireNamespace("devtools", quietly = TRUE)) {
  install.packages("devtools")
}

# Install DPrct
devtools::install_github("krd5520/DPrct")
```

### Dependencies

DPrct requires R version ≥ 3.6.0 and depends on the following packages:
- `dplyr`
- `tibble`
- `rlang`

These will be installed automatically when you install DPrct.

## Quick Start

```r
library(DPrct)

# Load your RCT data
# data should contain: outcome, treatment assignment, and covariates

# Generate synthetic data with default privacy parameters
synthetic_data <- create_synthetic_rct(
  data = my_rct_data,
  treatment_var = "treatment",
  outcome_var = "outcome",
  epsilon = 1.0  # Privacy budget
)

# Analyze treatment effects on synthetic data
treatment_effect <- estimate_ate(
  data = synthetic_data,
  treatment_var = "treatment",
  outcome_var = "outcome"
)

# Compare with original data (for validation)
compare_distributions(
  original = my_rct_data,
  synthetic = synthetic_data
)
```

## Core Functions

### Synthetic Data Generation

- `create_synthetic_rct()` - Generate privacy-preserving synthetic RCT data
- `set_privacy_budget()` - Configure epsilon and delta parameters
- `validate_privacy()` - Verify privacy guarantees

### Analysis Functions

- `estimate_ate()` - Estimate average treatment effect
- `estimate_cate()` - Estimate conditional average treatment effects
- `balance_check()` - Check covariate balance in synthetic data

### Utility Assessment

- `compare_distributions()` - Compare original and synthetic data distributions
- `evaluate_utility()` - Comprehensive utility metrics
- `privacy_utility_tradeoff()` - Visualize privacy-utility frontier

## Example Workflow

### 1. Load and Prepare Data

```r
library(DPrct)
library(dplyr)

# Example: Clinical trial data
data <- read.csv("clinical_trial.csv") %>%
  select(
    patient_id,
    treatment,      # 0 = control, 1 = treatment
    outcome,        # Primary outcome
    age,           # Covariate
    gender,        # Covariate
    baseline_score # Covariate
  )
```

### 2. Generate Synthetic Data

```r
# Set privacy parameters
# epsilon: smaller = more privacy, but less utility
# Common values: 0.1 (strong privacy) to 10 (weak privacy)

synthetic_data <- create_synthetic_rct(
  data = data,
  treatment_var = "treatment",
  outcome_var = "outcome",
  covariates = c("age", "gender", "baseline_score"),
  epsilon = 1.0,
  method = "dp_regression"  # or "dp_synthesis"
)
```

### 3. Validate Privacy and Utility

```r
# Check privacy guarantees
privacy_check <- validate_privacy(
  original = data,
  synthetic = synthetic_data,
  epsilon = 1.0
)

# Assess data utility
utility_metrics <- evaluate_utility(
  original = data,
  synthetic = synthetic_data,
  metrics = c("correlation", "distribution", "inference")
)

print(utility_metrics)
```

### 4. Analyze Treatment Effects

```r
# Estimate treatment effect on synthetic data
ate_result <- estimate_ate(
  data = synthetic_data,
  treatment_var = "treatment",
  outcome_var = "outcome",
  covariates = c("age", "gender", "baseline_score")
)

# Compare with original (for validation only - don't publish!)
ate_original <- estimate_ate(
  data = data,
  treatment_var = "treatment",
  outcome_var = "outcome",
  covariates = c("age", "gender", "baseline_score")
)

# Confidence intervals account for both sampling and privacy noise
print(ate_result)
```

## Understanding Differential Privacy

Differential privacy provides mathematical guarantees that the inclusion or exclusion of any single individual's data doesn't significantly affect the output. The key parameter is **epsilon (ε)**:

- **ε = 0.1-0.5**: Strong privacy protection, higher noise
- **ε = 1.0**: Moderate privacy protection (common default)
- **ε = 5.0-10.0**: Weak privacy protection, lower noise

**Delta (δ)** is a secondary parameter (typically set to 1/n²) representing the probability of privacy breach.

### Privacy-Utility Tradeoff

```r
# Explore different epsilon values
privacy_utility_tradeoff(
  data = data,
  epsilon_values = c(0.1, 0.5, 1.0, 2.0, 5.0),
  metrics = c("mse", "correlation", "ate_bias")
)
```

## Advanced Usage

### Custom Privacy Budgets by Variable

```r
synthetic_data <- create_synthetic_rct(
  data = data,
  treatment_var = "treatment",
  outcome_var = "outcome",
  privacy_budget = list(
    outcome = 0.5,      # More privacy for sensitive outcome
    age = 0.3,
    gender = 0.2
  )
)
```

### Stratified Synthesis

```r
# Generate synthetic data separately by treatment group
synthetic_data <- create_synthetic_rct(
  data = data,
  treatment_var = "treatment",
  outcome_var = "outcome",
  stratify = TRUE  # Preserve treatment group structure
)
```

## Data Requirements

DPrct works best with data that:

- Contains a clear binary or multi-level treatment assignment
- Has well-defined outcomes (continuous, binary, or count)
- Includes relevant baseline covariates
- Has sufficient sample size (n ≥ 100 recommended)

## Citation

If you use DPrct in your research, please cite:

```bibtex
@software{dprct2024,
  author = {[Your Name]},
  title = {DPrct: Privacy-Preserving Synthetic Data for Randomized Control Trials},
  year = {2024},
  url = {https://github.com/krd5520/DPrct}
}
```

## Related Literature

DPrct implements methods inspired by recent research in privacy-preserving RCT analysis:

- Movahedi et al. (2021). ["Privacy-Preserving Randomized Controlled Trials"](https://arxiv.org/abs/2101.04766)
- Mukherjee et al. (2023). ["Assessing Utility of Differential Privacy for RCTs"](https://arxiv.org/abs/2309.14581)
- Dwork & Roth (2014). "The Algorithmic Foundations of Differential Privacy"

## Contributing

Contributions are welcome! Please feel free to submit a Pull Request. For major changes:

1. Fork the repository
2. Create a feature branch (`git checkout -b feature/amazing-feature`)
3. Commit your changes (`git commit -m 'Add amazing feature'`)
4. Push to the branch (`git push origin feature/amazing-feature`)
5. Open a Pull Request

### Development Setup

```r
# Clone the repository
git clone https://github.com/krd5520/DPrct.git
cd DPrct

# Install development dependencies
devtools::install_dev_deps()

# Run tests
devtools::test()

# Check package
devtools::check()
```

## Support

- **Issues**: Report bugs or request features via [GitHub Issues](https://github.com/krd5520/DPrct/issues)
- **Documentation**: See package documentation with `?DPrct` or `help(package = "DPrct")`
- **Examples**: Browse the `inst/examples/` directory for more use cases

## Acknowledgments

This work was supported through Digital Credit Observatory (CEGA, University of California, Berkeley/Bill and Melinda Gates
Foundation (MP)), and in-part by NSF awards SES-1853209 and CNS-1702760 to Penn State University. Thank you to the Science Achievement Graduate Fellows program (SAGF) at The Pennsylvania State University for the support through the Janet L. Norwood Science Achievement Graduate Scholarship in Statistics, and to the Huck
Institutes of the Life Sciences at the Pennsylvania State University support through the Dorothy Foehr Huck
and J. Lloyd Huck Chair in Data Privacy and Confidentiality.

---

**Disclaimer**: While DPrct provides strong privacy guarantees through differential privacy, users should carefully consider their specific privacy requirements and regulatory obligations. This package is provided as-is without warranty. Always consult with data protection officers and legal counsel when sharing sensitive data.
