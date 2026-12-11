"""Medical sample size calculator.

A zero-dependency Python library implementing fifteen classical sample-size
and power formulas for clinical research, with optional dropout and cluster
design-effect adjustments.

Example
-------
>>> from medical_sample_size import two_means
>>> result = two_means(mean_diff=5, sd=10, power=0.8)
>>> result["total_n"] >= 64
True
"""

from __future__ import annotations

from . import formulas
from .formulas import (
    FORMULAS,
    cluster_rct_adjustment,
    correlation_pearson,
    diagnostic_sensitivity_specificity,
    equivalence_means,
    non_inferiority_means,
    non_inferiority_proportions,
    one_way_anova,
    paired_means,
    paired_proportions_mcnemar,
    roc_auc_hanley_mcneil,
    single_proportion_ci,
    survival_logrank_freedman,
    survival_logrank_schoenfeld,
    two_means,
    two_proportions,
)
from .links import GLOBAL_SITE, MAIN_SITE, SITE_PATHS, global_url, link_pair, main_url
from .normal import norm_cdf, norm_pdf, norm_ppf, z_alpha, z_power

__version__ = "1.0.0"

__all__ = [
    "__version__",
    "FORMULAS",
    "formulas",
    "norm_cdf",
    "norm_pdf",
    "norm_ppf",
    "z_alpha",
    "z_power",
    "two_means",
    "paired_means",
    "two_proportions",
    "paired_proportions_mcnemar",
    "single_proportion_ci",
    "non_inferiority_means",
    "non_inferiority_proportions",
    "equivalence_means",
    "survival_logrank_schoenfeld",
    "survival_logrank_freedman",
    "correlation_pearson",
    "one_way_anova",
    "diagnostic_sensitivity_specificity",
    "roc_auc_hanley_mcneil",
    "cluster_rct_adjustment",
    "MAIN_SITE",
    "GLOBAL_SITE",
    "SITE_PATHS",
    "main_url",
    "global_url",
    "link_pair",
]
