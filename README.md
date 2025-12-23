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

# Generate synthetic data with epsilon, delta privacy parameters using MV Histogram
MVhist_synthetic_data <- synthdata_perturb_mvhist(
  data = my_rct_data,
  epsilon = 1.0  # Privacy budget
  delta=0,
  continuous.vars=c("continuous_column1","continuous_column2"),
  num_bin=5,
  add.cont.variation=TRUE,
  treatment.var = "treatment",
  assign.type="simple"
)

# Generate synthetic data with epsilon, delta privacy parameters using Hybrid Method
hybrid_synthetic_data <- hybrid_synth(
  formula="output~treatment+discrete_column1+continuous_column1+continuous_column2",
  confidential.data = my_rct_data,
  epsilon = 1.0  # Privacy budget
  delta=0,
  continuous.vars=c("continuous_column1","continuous_column2"),
  num_bin=5,
  add.cont.variation=TRUE,
  treatment_var = "treatment",
  assign.type="simple"
)

# Generate synthetic data using GenModel method
genmodel__synthetic_data <- dp_synthdata(
  formula="output~treatment+discrete_column1+continuous_column1+continuous_column2",
  confidential.data = my_rct_data,
  synth.epsilon = 0.5  # Privacy budget
  synth.delta=0,
  continuous.vars=c("continuous_column1","continuous_column2"),
  num_bin=5,
  add.cont.variation=TRUE,
  treatment_var = "treatment",
  assign.type="simple"
  epsilon.list=c(0.1),
  delta.list = c(0),
  bd.sd.list = c(2^(-15), 2^(15)),
  bd.mean.list=c(100),
  alphas.list = c(0.05),
  num.iters = 10000
)



# Compare models in a table with Intent to Treat (ITT) analysis using synthetic data
ITT_table <- ITTtable(
  data=synthetic_data,
  reg.models=c("output1~treatment+discrete_column1+continuous_column1+continuous_column2",
      "output2~treatment+discrete_column1+continuous_column1+continuous_column2"),
  repsonse.vars=c("output1","output2"
  covariate.vars=c("discrete_column1","continuous_column1","continuous_column2")
)
```

## Core Functions

### Basic Differential Privacy Mechanisms
**Note** The last three functions use the algorithms from "Finite Sample Differentially Private Confidence Intervals" by Karwa and Vadhan (2017, 
https://doi.org/10.48550/arXiv.1711.03908)

-`laplace_mechanism()` - Add laplace noise based on sensitivity of query
- `dp_estimate_sd` - Get an estimate of standard deviation from a sample from a normal distribution.
- `dp_confidence_interval` - Get an confidence interval for the population mean from a sample from a normal distribution.
-  `dp_model_summary` - Get an regression model summary from a multiple linear regression model
- 

### Synthetic Data Generation

- `synthdata_perturb_mvhist()` - Generate privacy-preserving synthetic RCT data with MVHistogram method
- `hybrid_method()` - Generate privacy-preserving synthetic RCT data with MVHistogram method
- `dp_synthdata()` - Generate privacy-preserving synthetic RCT data with GenModel method
### Analysis and Utility Functions

- `ITTtable_oneresponse()` - Get intent to treat analysis outputs for one model
- `ITT_table()` - Get a table of intent to treat analysis comparing several models and/or outputs
- `CI_overlap` - Get the confidentence interval overlap between the confidential data and the synthetic data.


## Understanding Differential Privacy

Differential privacy provides mathematical guarantees that the inclusion or exclusion of any single individual's data doesn't significantly affect the output. The key parameter is **epsilon (ε)**:

- **ε = 0.1-0.5**: Strong privacy protection, higher noise
- **ε = 1.0**: Moderate privacy protection (common default)
- **ε = 5.0-10.0**: Weak privacy protection, lower noise

**Delta (δ)** is a secondary parameter (typically set to 1/n²) representing the probability of privacy breach.



## Data Requirements

DPrct works best with data that:

- Contains a clear binary or multi-level treatment assignment
- Has well-defined outcomes (continuous, binary, or count)
- Includes relevant baseline covariates
- Has sufficient sample size 

## Citation

If you use DPrct in your research, please cite:

```bibtex
@software{dprct2024,
  author = {Kaitlyn Webb},
  title = {DPrct: Privacy-Preserving Synthetic Data for Randomized Control Trials},
  year = {2024},
  url = {https://github.com/krd5520/DPrct}
}
```

## Related Literature

DPrct implements methods inspired by recent research in privacy-preserving RCT analysis:

- Karwa & Vadhan (2017). ["Finite Sample Differentially Private Confidence Intervals"](https://arxiv.org/abs/1711.03908)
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

## Acknowledgments

This work was supported through Digital Credit Observatory (CEGA, University of California, Berkeley/Bill and Melinda Gates
Foundation (MP)), and in-part by NSF awards SES-1853209 and CNS-1702760 to Penn State University. Thank you to the Science Achievement Graduate Fellows program (SAGF) at The Pennsylvania State University for the support through the Janet L. Norwood Science Achievement Graduate Scholarship in Statistics, and to the Huck
Institutes of the Life Sciences at the Pennsylvania State University support through the Dorothy Foehr Huck
and J. Lloyd Huck Chair in Data Privacy and Confidentiality.

---

**Disclaimer**: While DPrct provides strong privacy guarantees through differential privacy, users should carefully consider their specific privacy requirements and regulatory obligations. This package is provided as-is without warranty. Always consult with data protection officers and legal counsel when sharing sensitive data.
