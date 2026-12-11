"""Fifteen classical sample-size and power formulas for clinical research.

Every public function returns a structured dictionary with the same core
keys, so downstream agents can consume the result without method-specific
parsing:

``method``, ``title``, ``n_per_group``, ``n_per_group_raw``, ``total_n``,
``total_n_raw``, ``dropout_rate``, ``design_effect``, ``cluster_size``,
``icc``, ``parameters``, ``assumptions``, ``references`` and ``links``.

Two optional design adjustments are available everywhere:

* ``dropout_rate`` inflates each group by ``1 / (1 - dropout_rate)``.
* ``cluster_size`` (average cluster size ``m``) together with ``icc``
  inflates each group by the design effect ``1 + (m - 1) * ICC``.

Only the Python standard library is used.
"""

from __future__ import annotations

import math
from typing import Any, Mapping

from .links import formula_links
from .normal import norm_cdf, z_alpha, z_power

__all__ = [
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
    "FORMULAS",
]

_REFERENCE_COHEN = (
    "Cohen J. Statistical Power Analysis for the Behavioral Sciences. "
    "2nd ed. Lawrence Erlbaum; 1988."
)


def _ceil(value: float) -> int:
    """Integer ceiling that tolerates floating-point representation noise."""
    return max(1, math.ceil(round(value, 9)))


def _check_probability(name: str, value: float, *, open_interval: bool = True) -> float:
    value = float(value)
    if open_interval:
        if not 0.0 < value < 1.0:
            raise ValueError(f"{name} must satisfy 0 < {name} < 1, got {value!r}")
    elif not 0.0 <= value < 1.0:
        raise ValueError(f"{name} must satisfy 0 <= {name} < 1, got {value!r}")
    return value


def _check_positive(name: str, value: float) -> float:
    value = float(value)
    if not math.isfinite(value) or value <= 0.0:
        raise ValueError(f"{name} must be a positive finite number, got {value!r}")
    return value


def _check_ratio(ratio: float) -> float:
    ratio = _check_positive("ratio", ratio)
    return ratio


def _check_common(
    alpha: float,
    power: float,
    dropout_rate: float,
    cluster_size: int | None,
    icc: float | None,
) -> tuple[float, float, float | None, float | None]:
    alpha = float(alpha)
    if not 0.0 < alpha < 1.0:
        raise ValueError(f"alpha must satisfy 0 < alpha < 1, got {alpha!r}")
    power = float(power)
    if not 0.0 < power < 1.0:
        raise ValueError(f"power must satisfy 0 < power < 1, got {power!r}")
    dropout_rate = _check_probability(
        "dropout_rate", dropout_rate, open_interval=False
    )
    if (cluster_size is None) != (icc is None):
        raise ValueError("cluster_size and icc must be supplied together")
    if cluster_size is not None:
        if isinstance(cluster_size, bool) or int(cluster_size) != cluster_size:
            raise ValueError(f"cluster_size must be an integer, got {cluster_size!r}")
        cluster_size = int(cluster_size)
        if cluster_size < 1:
            raise ValueError(f"cluster_size must be >= 1, got {cluster_size!r}")
        icc = float(icc)
        if not 0.0 <= icc < 1.0:
            raise ValueError(f"icc must satisfy 0 <= icc < 1, got {icc!r}")
    return alpha, power, cluster_size, icc


def _design_effect(cluster_size: int | None, icc: float | None) -> float:
    if cluster_size is None:
        return 1.0
    return 1.0 + (cluster_size - 1) * float(icc)


def _inflate(n: float, design_effect: float, dropout_rate: float) -> int:
    return _ceil(n * design_effect / (1.0 - dropout_rate))


def _make_result(
    *,
    method: str,
    title: str,
    n_raw: Mapping[str, float],
    params: Mapping[str, Any],
    references: list[str],
    link_keys: list[str],
    alpha: float,
    power: float,
    dropout_rate: float,
    design_effect: float,
    cluster_size: int | None,
    icc: float | None,
    assumptions: list[str],
    notes: str = "",
    extra: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    n_adjusted = {
        key: _inflate(value, design_effect, dropout_rate)
        for key, value in n_raw.items()
    }
    result: dict[str, Any] = {
        "method": method,
        "title": title,
        "n_per_group": n_adjusted,
        "n_per_group_raw": {k: float(v) for k, v in n_raw.items()},
        "total_n": int(sum(n_adjusted.values())),
        "total_n_raw": float(sum(n_raw.values())),
        "dropout_rate": dropout_rate,
        "design_effect": round(design_effect, 12),
        "cluster_size": cluster_size,
        "icc": icc,
        "alpha": alpha,
        "power": power,
        "parameters": dict(params),
        "assumptions": assumptions,
        "references": references,
        "links": formula_links(link_keys),
        "notes": notes,
    }
    if extra:
        result.update(extra)
    return result


def two_means(
    mean_diff: float,
    sd: float,
    *,
    ratio: float = 1.0,
    alpha: float = 0.05,
    power: float = 0.80,
    dropout_rate: float = 0.0,
    cluster_size: int | None = None,
    icc: float | None = None,
) -> dict[str, Any]:
    """Two independent means (two-sample t test, normal approximation).

    ``n1 = (z_{1-alpha/2} + z_{power})^2 * sd^2 * (1 + 1/ratio) / mean_diff^2``
    and ``n2 = ratio * n1``.
    """
    alpha, power, cluster_size, icc = _check_common(
        alpha, power, dropout_rate, cluster_size, icc
    )
    mean_diff = _check_positive("mean_diff", abs(float(mean_diff)))
    sd = _check_positive("sd", sd)
    ratio = _check_ratio(ratio)
    z_sum = z_alpha(alpha) + z_power(power)
    n1 = z_sum**2 * sd**2 * (1.0 + 1.0 / ratio) / mean_diff**2
    n2 = ratio * n1
    return _make_result(
        method="two_means",
        title="Two independent means (two-sample t test)",
        n_raw={"group_1": n1, "group_2": n2},
        params={
            "mean_diff": mean_diff,
            "sd": sd,
            "ratio_n2_over_n1": ratio,
            "z_alpha": round(z_alpha(alpha), 12),
            "z_power": round(z_power(power), 12),
        },
        references=[_REFERENCE_COHEN],
        link_keys=["two_means", "power", "effect_size"],
        alpha=alpha,
        power=power,
        dropout_rate=dropout_rate,
        design_effect=_design_effect(cluster_size, icc),
        cluster_size=cluster_size,
        icc=icc,
        assumptions=[
            "Continuous approximately normal outcome",
            "Equal variances in both groups",
            "Two-sided test; allocation ratio n2/n1 is fixed by design",
        ],
    )


def paired_means(
    mean_diff: float,
    sd_diff: float,
    *,
    alpha: float = 0.05,
    power: float = 0.80,
    dropout_rate: float = 0.0,
    cluster_size: int | None = None,
    icc: float | None = None,
) -> dict[str, Any]:
    """Paired means (one-sample t test on within-pair differences)."""
    alpha, power, cluster_size, icc = _check_common(
        alpha, power, dropout_rate, cluster_size, icc
    )
    mean_diff = _check_positive("mean_diff", abs(float(mean_diff)))
    sd_diff = _check_positive("sd_diff", sd_diff)
    z_sum = z_alpha(alpha) + z_power(power)
    n_pairs = z_sum**2 * sd_diff**2 / mean_diff**2
    return _make_result(
        method="paired_means",
        title="Paired means (paired t test)",
        n_raw={"pairs": n_pairs},
        params={
            "mean_diff": mean_diff,
            "sd_diff": sd_diff,
            "z_alpha": round(z_alpha(alpha), 12),
            "z_power": round(z_power(power), 12),
        },
        references=[_REFERENCE_COHEN],
        link_keys=["paired_means", "power"],
        alpha=alpha,
        power=power,
        dropout_rate=dropout_rate,
        design_effect=_design_effect(cluster_size, icc),
        cluster_size=cluster_size,
        icc=icc,
        assumptions=[
            "Paired continuous outcome",
            "Differences approximately normal",
            "Two-sided test",
        ],
    )


def two_proportions(
    p1: float,
    p2: float,
    *,
    alpha: float = 0.05,
    power: float = 0.80,
    continuity_correction: bool = False,
    dropout_rate: float = 0.0,
    cluster_size: int | None = None,
    icc: float | None = None,
) -> dict[str, Any]:
    """Two independent proportions (chi-square / normal approximation).

    Uses the pooled-variance formula and the optional Fleiss continuity
    correction ``n' = (n/4) * (1 + sqrt(1 + 4 / (n * |p1 - p2|)))^2``.
    """
    alpha, power, cluster_size, icc = _check_common(
        alpha, power, dropout_rate, cluster_size, icc
    )
    p1 = _check_probability("p1", p1)
    p2 = _check_probability("p2", p2)
    if p1 == p2:
        raise ValueError("p1 and p2 must differ to define an effect size")
    p_bar = (p1 + p2) / 2.0
    z_a = z_alpha(alpha)
    z_b = z_power(power)
    numerator = (
        z_a * math.sqrt(2.0 * p_bar * (1.0 - p_bar))
        + z_b * math.sqrt(p1 * (1.0 - p1) + p2 * (1.0 - p2))
    ) ** 2
    n_uncorrected = numerator / (p1 - p2) ** 2
    n = n_uncorrected
    if continuity_correction:
        n = (n_uncorrected / 4.0) * (
            1.0 + math.sqrt(1.0 + 4.0 / (n_uncorrected * abs(p1 - p2)))
        ) ** 2
    return _make_result(
        method="two_proportions",
        title="Two independent proportions",
        n_raw={"group_1": n, "group_2": n},
        params={
            "p1": p1,
            "p2": p2,
            "p_bar": p_bar,
            "continuity_correction": bool(continuity_correction),
            "n_uncorrected": round(n_uncorrected, 6),
            "z_alpha": round(z_a, 12),
            "z_power": round(z_b, 12),
        },
        references=[
            "Fleiss JL. Statistical Methods for Rates and Proportions. "
            "2nd ed. Wiley; 1981.",
            _REFERENCE_COHEN,
        ],
        link_keys=["two_proportions", "power"],
        alpha=alpha,
        power=power,
        dropout_rate=dropout_rate,
        design_effect=_design_effect(cluster_size, icc),
        cluster_size=cluster_size,
        icc=icc,
        assumptions=[
            "Two independent binomial proportions",
            "Large-sample normal approximation",
            "Equal allocation; two-sided test",
        ],
        notes=(
            "Set continuity_correction=True for the Fleiss-corrected sample size."
            if continuity_correction
            else "Uncorrected normal approximation."
        ),
    )


def paired_proportions_mcnemar(
    p10: float,
    p01: float,
    *,
    alpha: float = 0.05,
    power: float = 0.80,
    dropout_rate: float = 0.0,
    cluster_size: int | None = None,
    icc: float | None = None,
) -> dict[str, Any]:
    """Paired binary proportions tested with McNemar's test.

    ``p10`` is the probability of a positive response only at the second
    assessment (discordant cell 1,0) and ``p01`` the discordant cell 0,1.
    The Connor (1987) normal approximation is used.
    """
    alpha, power, cluster_size, icc = _check_common(
        alpha, power, dropout_rate, cluster_size, icc
    )
    p10 = _check_probability("p10", p10)
    p01 = _check_probability("p01", p01)
    if p10 + p01 >= 1.0:
        raise ValueError("p10 + p01 must be < 1 (discordant proportions)")
    diff = p10 - p01
    if diff == 0.0:
        raise ValueError("p10 and p01 must differ to define an effect size")
    discordant = p10 + p01
    variance_term = discordant - diff**2
    if variance_term <= 0.0:
        raise ValueError("invalid discordant probabilities for McNemar formula")
    n_pairs = (
        z_alpha(alpha) * math.sqrt(discordant)
        + z_power(power) * math.sqrt(variance_term)
    ) ** 2 / diff**2
    return _make_result(
        method="paired_proportions_mcnemar",
        title="Paired proportions (McNemar test)",
        n_raw={"pairs": n_pairs},
        params={
            "p10": p10,
            "p01": p01,
            "discordant_proportion": discordant,
            "difference": diff,
            "z_alpha": round(z_alpha(alpha), 12),
            "z_power": round(z_power(power), 12),
        },
        references=[
            "Connor RJ. Sample size for testing differences in proportions for "
            "the paired-sample design. Biometrics. 1987;43(1):207-211.",
            "McNemar Q. Note on the sampling error of the difference between "
            "correlated proportions or percentages. Psychometrika. 1947;12(2):153-157.",
        ],
        link_keys=["mcnemar", "power"],
        alpha=alpha,
        power=power,
        dropout_rate=dropout_rate,
        design_effect=_design_effect(cluster_size, icc),
        cluster_size=cluster_size,
        icc=icc,
        assumptions=[
            "Paired binary outcome measured twice on the same subjects",
            "Discordant pairs drive the test",
            "Two-sided McNemar test, normal approximation",
        ],
    )


def single_proportion_ci(
    p: float,
    precision: float,
    *,
    alpha: float = 0.05,
    dropout_rate: float = 0.0,
    cluster_size: int | None = None,
    icc: float | None = None,
) -> dict[str, Any]:
    """Cross-sectional prevalence / single proportion confidence interval.

    ``n = z_{1-alpha/2}^2 * p * (1 - p) / precision^2`` where ``precision``
    is the absolute half-width of the confidence interval.
    """
    alpha, _, cluster_size, icc = _check_common(
        alpha, 0.80, dropout_rate, cluster_size, icc
    )
    p = _check_probability("p", p)
    precision = float(precision)
    if not 0.0 < precision < 1.0:
        raise ValueError(f"precision must satisfy 0 < precision < 1, got {precision!r}")
    z_a = z_alpha(alpha)
    n = z_a**2 * p * (1.0 - p) / precision**2
    return _make_result(
        method="single_proportion_ci",
        title="Single proportion / prevalence confidence interval",
        n_raw={"sample": n},
        params={
            "p": p,
            "precision": precision,
            "z_alpha": round(z_a, 12),
        },
        references=[
            "Cochran WG. Sampling Techniques. 3rd ed. Wiley; 1977.",
            "Daniel WW, Cross CL. Biostatistics: A Foundation for Analysis in "
            "the Health Sciences. 10th ed. Wiley; 2013.",
        ],
        link_keys=["single_proportion", "power"],
        alpha=alpha,
        power=0.80,
        dropout_rate=dropout_rate,
        design_effect=_design_effect(cluster_size, icc),
        cluster_size=cluster_size,
        icc=icc,
        assumptions=[
            "Single cross-sectional sample",
            "Normal approximation to the binomial",
            "Precision is an absolute proportion, not a relative percentage",
        ],
        notes="Power is not a parameter of a confidence-interval width calculation.",
    )


def non_inferiority_means(
    margin: float,
    sd: float,
    *,
    true_difference: float = 0.0,
    alpha: float = 0.025,
    power: float = 0.80,
    dropout_rate: float = 0.0,
    cluster_size: int | None = None,
    icc: float | None = None,
) -> dict[str, Any]:
    """Non-inferiority trial with a continuous outcome.

    One-sided alpha is used.  ``margin`` is the positive non-inferiority
    margin and ``true_difference`` is the expected experimental-minus-control
    difference (higher is better by convention).
    """
    alpha, power, cluster_size, icc = _check_common(
        alpha, power, dropout_rate, cluster_size, icc
    )
    margin = _check_positive("margin", margin)
    sd = _check_positive("sd", sd)
    true_difference = float(true_difference)
    denominator = margin + true_difference
    if denominator <= 0.0:
        raise ValueError(
            "margin + true_difference must be > 0; the alternative must lie "
            "inside the non-inferiority region"
        )
    z_sum = z_alpha(alpha, two_sided=False) + z_power(power)
    n = 2.0 * z_sum**2 * sd**2 / denominator**2
    return _make_result(
        method="non_inferiority_means",
        title="Non-inferiority trial, continuous outcome",
        n_raw={"group_1": n, "group_2": n},
        params={
            "margin": margin,
            "sd": sd,
            "true_difference": true_difference,
            "z_alpha_one_sided": round(z_alpha(alpha, two_sided=False), 12),
            "z_power": round(z_power(power), 12),
        },
        references=[
            "Chow SC, Shao J, Wang H. Sample Size Calculations in Clinical "
            "Research. 2nd ed. Chapman & Hall/CRC; 2008.",
            "EMA. Guideline on the Choice of the Non-Inferiority Margin. 2005.",
        ],
        link_keys=["non_inferiority", "superiority_noninferiority"],
        alpha=alpha,
        power=power,
        dropout_rate=dropout_rate,
        design_effect=_design_effect(cluster_size, icc),
        cluster_size=cluster_size,
        icc=icc,
        assumptions=[
            "Continuous normal outcome",
            "One-sided test at the stated alpha",
            "Positive margin means lower values are worse",
        ],
    )


def non_inferiority_proportions(
    p_treatment: float,
    p_control: float,
    margin: float,
    *,
    alpha: float = 0.025,
    power: float = 0.80,
    dropout_rate: float = 0.0,
    cluster_size: int | None = None,
    icc: float | None = None,
) -> dict[str, Any]:
    """Non-inferiority trial with a binary outcome (risk difference).

    ``margin`` is the positive risk-difference margin.  The expected
    difference is ``p_control - p_treatment`` (higher event risk is worse).
    """
    alpha, power, cluster_size, icc = _check_common(
        alpha, power, dropout_rate, cluster_size, icc
    )
    p_treatment = _check_probability("p_treatment", p_treatment)
    p_control = _check_probability("p_control", p_control)
    margin = float(margin)
    if not 0.0 < margin < 1.0:
        raise ValueError(f"margin must satisfy 0 < margin < 1, got {margin!r}")
    # With higher event risk being worse, non-inferiority is declared when
    # p_treatment - p_control < margin.  The standardised effect is therefore
    # margin - (p_treatment - p_control) = margin + (p_control - p_treatment).
    expected_diff = p_control - p_treatment
    denominator = margin + expected_diff
    if denominator <= 1e-12:
        raise ValueError(
            "margin + (p_control - p_treatment) must be > 0; the expected "
            "difference must lie strictly inside the non-inferiority region"
        )
    p_bar = (p_treatment + p_control) / 2.0
    z_a = z_alpha(alpha, two_sided=False)
    z_b = z_power(power)
    numerator = (
        z_a * math.sqrt(2.0 * p_bar * (1.0 - p_bar))
        + z_b
        * math.sqrt(
            p_treatment * (1.0 - p_treatment) + p_control * (1.0 - p_control)
        )
    ) ** 2
    n = numerator / denominator**2
    return _make_result(
        method="non_inferiority_proportions",
        title="Non-inferiority trial, binary outcome",
        n_raw={"group_1": n, "group_2": n},
        params={
            "p_treatment": p_treatment,
            "p_control": p_control,
            "margin": margin,
            "expected_difference": expected_diff,
            "p_bar": p_bar,
            "z_alpha_one_sided": round(z_a, 12),
            "z_power": round(z_b, 12),
        },
        references=[
            "Chow SC, Shao J, Wang H. Sample Size Calculations in Clinical "
            "Research. 2nd ed. Chapman & Hall/CRC; 2008.",
            "Farrington CP, Manning G. Test statistics and sample size formulae "
            "for comparative binomial trials. Stat Med. 1990;9(12):1447-1454.",
        ],
        link_keys=["non_inferiority", "superiority_noninferiority"],
        alpha=alpha,
        power=power,
        dropout_rate=dropout_rate,
        design_effect=_design_effect(cluster_size, icc),
        cluster_size=cluster_size,
        icc=icc,
        assumptions=[
            "Two independent binomial proportions",
            "One-sided risk-difference test",
            "Equal allocation",
        ],
    )


def equivalence_means(
    margin: float,
    sd: float,
    *,
    true_difference: float = 0.0,
    alpha: float = 0.05,
    power: float = 0.80,
    dropout_rate: float = 0.0,
    cluster_size: int | None = None,
    icc: float | None = None,
) -> dict[str, Any]:
    """Equivalence trial with a continuous outcome (TOST).

    ``alpha`` is the one-sided alpha for each of the two one-sided tests
    (0.05 corresponds to a 90% confidence interval).
    """
    alpha, power, cluster_size, icc = _check_common(
        alpha, power, dropout_rate, cluster_size, icc
    )
    margin = _check_positive("margin", margin)
    sd = _check_positive("sd", sd)
    true_difference = float(true_difference)
    abs_diff = abs(true_difference)
    if abs_diff >= margin:
        raise ValueError(
            "|true_difference| must be smaller than margin for an equivalence design"
        )
    denominator = margin - abs_diff
    z_sum = z_alpha(alpha, two_sided=False) + z_power(power)
    n = 2.0 * z_sum**2 * sd**2 / denominator**2
    return _make_result(
        method="equivalence_means",
        title="Equivalence trial, continuous outcome (TOST)",
        n_raw={"group_1": n, "group_2": n},
        params={
            "margin": margin,
            "sd": sd,
            "true_difference": true_difference,
            "z_alpha_one_sided": round(z_alpha(alpha, two_sided=False), 12),
            "z_power": round(z_power(power), 12),
        },
        references=[
            "Schuirmann DJ. A comparison of the two one-sided tests procedure "
            "and the power approach for assessing equivalence. J Pharmacokinet "
            "Biopharm. 1987;15(6):657-680.",
            "Chow SC, Shao J, Wang H. Sample Size Calculations in Clinical "
            "Research. 2nd ed. Chapman & Hall/CRC; 2008.",
        ],
        link_keys=["superiority_noninferiority", "non_inferiority"],
        alpha=alpha,
        power=power,
        dropout_rate=dropout_rate,
        design_effect=_design_effect(cluster_size, icc),
        cluster_size=cluster_size,
        icc=icc,
        assumptions=[
            "Continuous normal outcome",
            "Two one-sided tests (TOST)",
            "Symmetric equivalence margins around zero",
        ],
    )


def survival_logrank_schoenfeld(
    hazard_ratio: float,
    event_rate: float,
    *,
    ratio: float = 1.0,
    alpha: float = 0.05,
    power: float = 0.80,
    dropout_rate: float = 0.0,
    cluster_size: int | None = None,
    icc: float | None = None,
) -> dict[str, Any]:
    """Log-rank test event count using Schoenfeld (1983).

    ``d = (z_{1-alpha/2} + z_power)^2 / (p1 * p2 * (ln HR)^2)`` and
    ``N = d / event_rate`` where ``event_rate`` is the overall probability
    of observing the event by the end of follow-up.
    """
    alpha, power, cluster_size, icc = _check_common(
        alpha, power, dropout_rate, cluster_size, icc
    )
    hazard_ratio = _check_positive("hazard_ratio", hazard_ratio)
    if hazard_ratio == 1.0:
        raise ValueError("hazard_ratio must differ from 1")
    event_rate = _check_probability("event_rate", event_rate)
    ratio = _check_ratio(ratio)
    p1 = 1.0 / (1.0 + ratio)
    p2 = ratio / (1.0 + ratio)
    z_sum = z_alpha(alpha) + z_power(power)
    events = z_sum**2 / (p1 * p2 * math.log(hazard_ratio) ** 2)
    total = events / event_rate
    return _make_result(
        method="survival_logrank_schoenfeld",
        title="Survival log-rank test (Schoenfeld)",
        n_raw={"group_1": total * p1, "group_2": total * p2},
        params={
            "hazard_ratio": hazard_ratio,
            "event_rate": event_rate,
            "ratio_n2_over_n1": ratio,
            "allocation_group_1": p1,
            "allocation_group_2": p2,
            "events_required": round(events, 6),
            "z_alpha": round(z_alpha(alpha), 12),
            "z_power": round(z_power(power), 12),
        },
        references=[
            "Schoenfeld DA. Sample-size formula for the proportional-hazards "
            "regression model. Biometrics. 1983;39(2):499-503.",
            "Collett D. Modelling Survival Data in Medical Research. 3rd ed. "
            "Chapman & Hall/CRC; 2015.",
        ],
        link_keys=["survival_logrank", "power"],
        alpha=alpha,
        power=power,
        dropout_rate=dropout_rate,
        design_effect=_design_effect(cluster_size, icc),
        cluster_size=cluster_size,
        icc=icc,
        assumptions=[
            "Proportional hazards",
            "Uniform accrual and follow-up sufficient for event_rate",
            "Two-sided log-rank test",
        ],
        notes=(
            "N is derived from events_required / event_rate; dropout inflation "
            "increases accrual but not the required event count."
        ),
        extra={"events_required": round(events, 6)},
    )


def survival_logrank_freedman(
    hazard_ratio: float,
    event_rate: float,
    *,
    ratio: float = 1.0,
    alpha: float = 0.05,
    power: float = 0.80,
    dropout_rate: float = 0.0,
    cluster_size: int | None = None,
    icc: float | None = None,
) -> dict[str, Any]:
    """Log-rank test event count using Freedman (1982).

    ``d = (z_{1-alpha/2} + z_power)^2 * (1 + HR)^2 /
    (p1 * p2 * (1 - HR)^2)``.
    """
    alpha, power, cluster_size, icc = _check_common(
        alpha, power, dropout_rate, cluster_size, icc
    )
    hazard_ratio = _check_positive("hazard_ratio", hazard_ratio)
    if hazard_ratio == 1.0:
        raise ValueError("hazard_ratio must differ from 1")
    event_rate = _check_probability("event_rate", event_rate)
    ratio = _check_ratio(ratio)
    p1 = 1.0 / (1.0 + ratio)
    p2 = ratio / (1.0 + ratio)
    z_sum = z_alpha(alpha) + z_power(power)
    events = (
        z_sum**2
        * (1.0 + hazard_ratio) ** 2
        / (p1 * p2 * (1.0 - hazard_ratio) ** 2)
    )
    total = events / event_rate
    return _make_result(
        method="survival_logrank_freedman",
        title="Survival log-rank test (Freedman)",
        n_raw={"group_1": total * p1, "group_2": total * p2},
        params={
            "hazard_ratio": hazard_ratio,
            "event_rate": event_rate,
            "ratio_n2_over_n1": ratio,
            "allocation_group_1": p1,
            "allocation_group_2": p2,
            "events_required": round(events, 6),
            "z_alpha": round(z_alpha(alpha), 12),
            "z_power": round(z_power(power), 12),
        },
        references=[
            "Freedman LS. Tables of the number of patients required in clinical "
            "trials using the logrank test. Stat Med. 1982;1(2):121-129.",
            "Machin D, Campbell MJ, Tan SB, Tan SH. Sample Size Tables for "
            "Clinical Studies. 4th ed. Wiley-Blackwell; 2018.",
        ],
        link_keys=["survival_logrank", "power"],
        alpha=alpha,
        power=power,
        dropout_rate=dropout_rate,
        design_effect=_design_effect(cluster_size, icc),
        cluster_size=cluster_size,
        icc=icc,
        assumptions=[
            "Proportional hazards",
            "Freedman's large-sample approximation",
            "Two-sided log-rank test",
        ],
        notes=(
            "Freedman's formula is more conservative than Schoenfeld's for the "
            "same hazard ratio."
        ),
        extra={"events_required": round(events, 6)},
    )


def correlation_pearson(
    r: float,
    *,
    alpha: float = 0.05,
    power: float = 0.80,
    dropout_rate: float = 0.0,
    cluster_size: int | None = None,
    icc: float | None = None,
) -> dict[str, Any]:
    """Pearson correlation sample size via Fisher's z transformation.

    ``n = ((z_{1-alpha/2} + z_power) / atanh(r))^2 + 3``.
    """
    alpha, power, cluster_size, icc = _check_common(
        alpha, power, dropout_rate, cluster_size, icc
    )
    r = float(r)
    if not -1.0 < r < 1.0:
        raise ValueError(f"r must satisfy -1 < r < 1, got {r!r}")
    if r == 0.0:
        raise ValueError("r must be non-zero to define an effect size")
    z_sum = z_alpha(alpha) + z_power(power)
    n = (z_sum / math.atanh(r)) ** 2 + 3.0
    return _make_result(
        method="correlation_pearson",
        title="Pearson correlation (Fisher z transformation)",
        n_raw={"sample": n},
        params={
            "r": r,
            "fisher_z": round(math.atanh(r), 12),
            "z_alpha": round(z_alpha(alpha), 12),
            "z_power": round(z_power(power), 12),
        },
        references=[
            "Fisher RA. On the probable error of a coefficient of correlation "
            "deduced from a small sample. Metron. 1921;1:3-32.",
            _REFERENCE_COHEN,
        ],
        link_keys=["pearson", "power"],
        alpha=alpha,
        power=power,
        dropout_rate=dropout_rate,
        design_effect=_design_effect(cluster_size, icc),
        cluster_size=cluster_size,
        icc=icc,
        assumptions=[
            "Bivariate normal distribution",
            "Two-sided test of H0: rho = 0",
            "Fisher z approximation",
        ],
    )


def one_way_anova(
    f: float,
    groups: int,
    *,
    alpha: float = 0.05,
    power: float = 0.80,
    dropout_rate: float = 0.0,
    cluster_size: int | None = None,
    icc: float | None = None,
) -> dict[str, Any]:
    """One-way ANOVA using Cohen's f (closed-form planning approximation).

    ``N_total = (z_{1-alpha/2} + z_power)^2 / f^2`` and
    ``n_per_group = N_total / groups``.

    This is the standard normal approximation recommended for planning by
    Cohen (1988).  It is exact for two groups (where ``f = d / 2``) and
    becomes progressively more liberal as the number of groups grows because
    it ignores the noncentral-F degrees of freedom.  For ``groups > 2`` treat
    the value as a lower bound and confirm the design with a noncentral-F
    calculation (``stats::power.anova.test`` in R, see the cross-check
    script).
    """
    alpha, power, cluster_size, icc = _check_common(
        alpha, power, dropout_rate, cluster_size, icc
    )
    f = _check_positive("f", f)
    if isinstance(groups, bool) or int(groups) != groups:
        raise ValueError(f"groups must be an integer, got {groups!r}")
    groups = int(groups)
    if groups < 2:
        raise ValueError(f"groups must be >= 2, got {groups!r}")
    z_sum = z_alpha(alpha) + z_power(power)
    total = z_sum**2 / f**2
    per_group = total / groups
    return _make_result(
        method="one_way_anova",
        title="One-way ANOVA (Cohen's f approximation)",
        n_raw={f"group_{i + 1}": per_group for i in range(groups)},
        params={
            "cohens_f": f,
            "groups": groups,
            "z_alpha": round(z_alpha(alpha), 12),
            "z_power": round(z_power(power), 12),
        },
        references=[
            _REFERENCE_COHEN,
            "Bausell RB, Li YF. Power Analysis for Experimental Research. "
            "Cambridge University Press; 2002.",
        ],
        link_keys=["anova", "power", "effect_size"],
        alpha=alpha,
        power=power,
        dropout_rate=dropout_rate,
        design_effect=_design_effect(cluster_size, icc),
        cluster_size=cluster_size,
        icc=icc,
        assumptions=[
            "Independent groups, approximately normal outcome",
            "Homogeneity of variance",
            "Cohen's f = between-group SD / within-group SD",
        ],
        notes=(
            "Closed-form normal approximation. Exact only for two groups; for "
            "three or more groups it is a lower bound, so confirm with a "
            "noncentral-F power calculation."
        ),
    )


def diagnostic_sensitivity_specificity(
    sensitivity: float,
    specificity: float,
    precision: float,
    prevalence: float,
    *,
    alpha: float = 0.05,
    dropout_rate: float = 0.0,
    cluster_size: int | None = None,
    icc: float | None = None,
) -> dict[str, Any]:
    """Diagnostic accuracy study: sensitivity and specificity precision.

    Each proportion uses ``n = z^2 * p * (1 - p) / precision^2``.  The total
    sample is driven by prevalence so that both the diseased and non-diseased
    groups reach their required size.
    """
    alpha, _, cluster_size, icc = _check_common(
        alpha, 0.80, dropout_rate, cluster_size, icc
    )
    sensitivity = _check_probability("sensitivity", sensitivity)
    specificity = _check_probability("specificity", specificity)
    precision = float(precision)
    if not 0.0 < precision < 1.0:
        raise ValueError(f"precision must satisfy 0 < precision < 1, got {precision!r}")
    prevalence = _check_probability("prevalence", prevalence)
    z_a = z_alpha(alpha)
    n_diseased = z_a**2 * sensitivity * (1.0 - sensitivity) / precision**2
    n_non_diseased = z_a**2 * specificity * (1.0 - specificity) / precision**2
    total = max(
        n_diseased / prevalence,
        n_non_diseased / (1.0 - prevalence),
    )
    return _make_result(
        method="diagnostic_sensitivity_specificity",
        title="Diagnostic accuracy: sensitivity and specificity precision",
        n_raw={
            "diseased": total * prevalence,
            "non_diseased": total * (1.0 - prevalence),
        },
        params={
            "sensitivity": sensitivity,
            "specificity": specificity,
            "precision": precision,
            "prevalence": prevalence,
            "n_diseased_required": round(n_diseased, 6),
            "n_non_diseased_required": round(n_non_diseased, 6),
            "z_alpha": round(z_a, 12),
        },
        references=[
            "Buderer NM. Statistical methodology: I. Incorporating the prevalence "
            "of disease into the sample size calculation for sensitivity and "
            "specificity. Acad Emerg Med. 1996;3(9):895-900.",
            "STARD 2015: an updated list of essential items for reporting "
            "diagnostic accuracy studies. BMJ. 2015;351:h5527.",
        ],
        link_keys=["stard", "sensitivity_specificity"],
        alpha=alpha,
        power=0.80,
        dropout_rate=dropout_rate,
        design_effect=_design_effect(cluster_size, icc),
        cluster_size=cluster_size,
        icc=icc,
        assumptions=[
            "Cross-sectional diagnostic accuracy design",
            "Sensitivity and specificity are independent planning targets",
            "Prevalence applies to the study sample",
        ],
        notes=(
            "Power is not a parameter of a precision-based accuracy study. "
            "n_diseased_required and n_non_diseased_required are the precision "
            "targets per subgroup; the enrolled subgroup counts follow from the "
            "prevalence-driven total."
        ),
        extra={
            "n_diseased_required": _ceil(n_diseased),
            "n_non_diseased_required": _ceil(n_non_diseased),
        },
    )


def roc_auc_hanley_mcneil(
    auc: float,
    *,
    alpha: float = 0.05,
    power: float = 0.80,
    dropout_rate: float = 0.0,
    cluster_size: int | None = None,
    icc: float | None = None,
) -> dict[str, Any]:
    """Single ROC AUC sample size using Hanley & McNeil variance.

    The variance of the estimated AUC for equal group sizes ``n`` is

    ``V(n) = [A(1-A) + (n-1)(Q1-A^2) + (n-1)(Q2-A^2)] / n^2``

    with ``Q1 = A/(2-A)`` and ``Q2 = 2A^2/(1+A)``.  Solving
    ``(A - 0.5)/sqrt(V(n)) = z_{1-alpha/2} + z_power`` gives the required
    number of subjects per group.
    """
    alpha, power, cluster_size, icc = _check_common(
        alpha, power, dropout_rate, cluster_size, icc
    )
    auc = float(auc)
    if not 0.5 < auc < 1.0:
        raise ValueError(f"auc must satisfy 0.5 < auc < 1, got {auc!r}")
    q1 = auc / (2.0 - auc)
    q2 = 2.0 * auc**2 / (1.0 + auc)
    a_term = auc * (1.0 - auc)
    b_term = (q1 - auc**2) + (q2 - auc**2)
    z_sum = z_alpha(alpha) + z_power(power)
    target_variance = (auc - 0.5) ** 2 / z_sum**2
    # target_variance = (a_term - b_term + n*b_term) / n^2
    discriminant = b_term**2 + 4.0 * target_variance * (a_term - b_term)
    n_float = (b_term + math.sqrt(max(discriminant, 0.0))) / (
        2.0 * target_variance
    )
    n = n_float
    return _make_result(
        method="roc_auc_hanley_mcneil",
        title="Single ROC AUC (Hanley & McNeil)",
        n_raw={"group_1": n, "group_2": n},
        params={
            "auc": auc,
            "q1": round(q1, 12),
            "q2": round(q2, 12),
            "z_alpha": round(z_alpha(alpha), 12),
            "z_power": round(z_power(power), 12),
        },
        references=[
            "Hanley JA, McNeil BJ. The meaning and use of the area under a "
            "receiver operating characteristic (ROC) curve. Radiology. "
            "1982;143(1):29-36.",
            "Obuchowski NA. Sample size calculations in studies of test accuracy. "
            "Stat Methods Med Res. 1998;7(4):371-392.",
        ],
        link_keys=["roc_auc", "roc_auc_glossary", "power"],
        alpha=alpha,
        power=power,
        dropout_rate=dropout_rate,
        design_effect=_design_effect(cluster_size, icc),
        cluster_size=cluster_size,
        icc=icc,
        assumptions=[
            "Equal numbers of diseased and non-diseased subjects",
            "AUC estimated from a single diagnostic test",
            "Hanley-McNeil large-sample variance approximation",
        ],
        notes=(
            "The variance depends on n, so the closed-form quadratic solution "
            "is used instead of a fixed-effect-size approximation."
        ),
    )


def cluster_rct_adjustment(
    n_per_group: int | float,
    cluster_size: int,
    icc: float,
    *,
    arms: int = 2,
    dropout_rate: float = 0.0,
) -> dict[str, Any]:
    """Cluster RCT conversion using ``DE = 1 + (m - 1) * ICC``.

    Takes an individually randomised per-arm sample size and returns the
    design-effect-inflated number of clusters and total participants.
    """
    if isinstance(cluster_size, bool) or int(cluster_size) != cluster_size:
        raise ValueError(f"cluster_size must be an integer, got {cluster_size!r}")
    cluster_size = int(cluster_size)
    if cluster_size < 1:
        raise ValueError(f"cluster_size must be >= 1, got {cluster_size!r}")
    icc = float(icc)
    if not 0.0 <= icc < 1.0:
        raise ValueError(f"icc must satisfy 0 <= icc < 1, got {icc!r}")
    if isinstance(arms, bool) or int(arms) != arms:
        raise ValueError(f"arms must be an integer, got {arms!r}")
    arms = int(arms)
    if arms < 2:
        raise ValueError(f"arms must be >= 2, got {arms!r}")
    dropout_rate = _check_probability(
        "dropout_rate", dropout_rate, open_interval=False
    )
    n_per_group = _check_positive("n_per_group", n_per_group)
    design_effect = 1.0 + (cluster_size - 1) * icc
    adjusted_per_arm = _inflate(n_per_group, design_effect, dropout_rate)
    clusters_per_arm = max(1, math.ceil(adjusted_per_arm / cluster_size))
    total_clusters = clusters_per_arm * arms
    total_n = total_clusters * cluster_size
    return {
        "method": "cluster_rct_adjustment",
        "title": "Cluster RCT design-effect conversion",
        "n_per_group": {"per_arm": adjusted_per_arm},
        "n_per_group_raw": {"per_arm": float(n_per_group)},
        "total_n": total_n,
        "total_n_raw": float(n_per_group) * arms,
        "dropout_rate": dropout_rate,
        "design_effect": round(design_effect, 12),
        "cluster_size": cluster_size,
        "icc": icc,
        "alpha": None,
        "power": None,
        "parameters": {
            "n_per_group_individual": float(n_per_group),
            "cluster_size": cluster_size,
            "icc": icc,
            "arms": arms,
            "design_effect": round(design_effect, 12),
            "adjusted_per_arm": adjusted_per_arm,
        },
        "clusters_per_arm": clusters_per_arm,
        "total_clusters": total_clusters,
        "assumptions": [
            "Equal cluster sizes of m participants",
            "Constant intraclass correlation ICC",
            "Design effect DE = 1 + (m - 1) * ICC",
        ],
        "references": [
            "Donner A, Klar N. Design and Analysis of Cluster Randomization "
            "Trials in Health Research. Arnold; 2000.",
            "Kish L. Survey Sampling. Wiley; 1965.",
        ],
        "links": formula_links(["cluster_rct", "icc"]),
        "notes": (
            "Round up clusters per arm after design-effect and dropout "
            "inflation; total_n counts all participants in complete clusters."
        ),
    }


FORMULAS: dict[str, Any] = {
    "two_means": two_means,
    "paired_means": paired_means,
    "two_proportions": two_proportions,
    "paired_proportions_mcnemar": paired_proportions_mcnemar,
    "single_proportion_ci": single_proportion_ci,
    "non_inferiority_means": non_inferiority_means,
    "non_inferiority_proportions": non_inferiority_proportions,
    "equivalence_means": equivalence_means,
    "survival_logrank_schoenfeld": survival_logrank_schoenfeld,
    "survival_logrank_freedman": survival_logrank_freedman,
    "correlation_pearson": correlation_pearson,
    "one_way_anova": one_way_anova,
    "diagnostic_sensitivity_specificity": diagnostic_sensitivity_specificity,
    "roc_auc_hanley_mcneil": roc_auc_hanley_mcneil,
    "cluster_rct_adjustment": cluster_rct_adjustment,
}
