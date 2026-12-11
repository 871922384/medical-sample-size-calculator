"""Command-line interface for the medical sample size calculator.

Examples
--------
``med-sample-size list``
``med-sample-size two-means --mean-diff 5 --sd 10 --power 0.8``
``med-sample-size two-proportions --p1 0.35 --p2 0.25 --dropout 0.1 --json``
"""

from __future__ import annotations

import argparse
import json
import sys
from typing import Any, Callable

from . import __version__
from .formulas import FORMULAS

_COMMON_ADJUSTMENT_HELP = {
    "dropout": "anticipated dropout proportion, 0 <= dropout < 1 (default: 0)",
    "cluster_size": "average cluster size m for a cluster design (requires --icc)",
    "icc": "intraclass correlation coefficient, 0 <= ICC < 1 (requires --cluster-size)",
}

# Methods driven by a confidence-interval half-width rather than power.
_PRECISION_ONLY = frozenset(
    {"single_proportion_ci", "diagnostic_sensitivity_specificity"}
)


def _add_common(parser: argparse.ArgumentParser, *, power: bool = True,
                alpha_default: float = 0.05) -> None:
    parser.add_argument("--alpha", type=float, default=alpha_default,
                        help=f"type I error rate (default: {alpha_default})")
    if power:
        parser.add_argument("--power", type=float, default=0.80,
                            help="target power, 0 < power < 1 (default: 0.80)")
    parser.add_argument("--dropout", type=float, default=0.0,
                        help=_COMMON_ADJUSTMENT_HELP["dropout"])
    parser.add_argument("--cluster-size", type=int, default=None,
                        help=_COMMON_ADJUSTMENT_HELP["cluster_size"])
    parser.add_argument("--icc", type=float, default=None,
                        help=_COMMON_ADJUSTMENT_HELP["icc"])
    parser.add_argument("--json", action="store_true",
                        help="print the full structured result as JSON")


def _positive_float(value: str) -> float:
    number = float(value)
    if number <= 0:
        raise argparse.ArgumentTypeError("must be a positive number")
    return number


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="med-sample-size",
        description=(
            "Zero-dependency clinical research sample size and power calculator "
            f"({__version__}). Fifteen formulas, dropout and cluster adjustments."
        ),
    )
    parser.add_argument("--version", action="version", version=__version__)
    subparsers = parser.add_subparsers(dest="command", required=True)

    list_parser = subparsers.add_parser("list", help="list all 15 formulas")
    list_parser.add_argument("--json", action="store_true",
                             help="print the formula catalogue as JSON")

    run_parser = subparsers.add_parser(
        "run", help="run a formula with a JSON parameter object"
    )
    run_parser.add_argument(
        "method",
        type=lambda value: value.replace("-", "_"),
        choices=list(FORMULAS),
        help="formula name (hyphens or underscores)",
    )
    run_parser.add_argument("--params", required=True,
                            help="JSON object of formula parameters")
    _add_common(run_parser)

    p = subparsers.add_parser("two-means",
                              help="two independent means (two-sample t test)")
    p.add_argument("--mean-diff", type=_positive_float, required=True)
    p.add_argument("--sd", type=_positive_float, required=True)
    p.add_argument("--ratio", type=_positive_float, default=1.0,
                   help="allocation ratio n2/n1 (default: 1)")
    _add_common(p)

    p = subparsers.add_parser("paired-means", help="paired means (paired t test)")
    p.add_argument("--mean-diff", type=_positive_float, required=True)
    p.add_argument("--sd-diff", type=_positive_float, required=True)
    _add_common(p)

    p = subparsers.add_parser("two-proportions",
                              help="two independent proportions")
    p.add_argument("--p1", type=float, required=True)
    p.add_argument("--p2", type=float, required=True)
    p.add_argument("--continuity-correction", action="store_true")
    _add_common(p)

    p = subparsers.add_parser("paired-proportions-mcnemar",
                              help="paired proportions (McNemar test)")
    p.add_argument("--p10", type=float, required=True,
                   help="discordant proportion positive only at assessment 2")
    p.add_argument("--p01", type=float, required=True,
                   help="discordant proportion positive only at assessment 1")
    _add_common(p)

    p = subparsers.add_parser("single-proportion-ci",
                              help="single proportion / prevalence CI width")
    p.add_argument("--p", type=float, required=True)
    p.add_argument("--precision", type=float, required=True,
                   help="absolute CI half-width")
    _add_common(p, power=False)

    p = subparsers.add_parser("non-inferiority-means",
                              help="non-inferiority, continuous outcome")
    p.add_argument("--margin", type=_positive_float, required=True)
    p.add_argument("--sd", type=_positive_float, required=True)
    p.add_argument("--true-difference", type=float, default=0.0)
    _add_common(p, alpha_default=0.025)

    p = subparsers.add_parser("non-inferiority-proportions",
                              help="non-inferiority, binary outcome")
    p.add_argument("--p-treatment", type=float, required=True)
    p.add_argument("--p-control", type=float, required=True)
    p.add_argument("--margin", type=_positive_float, required=True)
    _add_common(p, alpha_default=0.025)

    p = subparsers.add_parser("equivalence-means",
                              help="equivalence, continuous outcome (TOST)")
    p.add_argument("--margin", type=_positive_float, required=True)
    p.add_argument("--sd", type=_positive_float, required=True)
    p.add_argument("--true-difference", type=float, default=0.0)
    _add_common(p)

    p = subparsers.add_parser("survival-logrank-schoenfeld",
                              help="survival log-rank events (Schoenfeld)")
    p.add_argument("--hazard-ratio", type=_positive_float, required=True)
    p.add_argument("--event-rate", type=float, required=True)
    p.add_argument("--ratio", type=_positive_float, default=1.0)
    _add_common(p)

    p = subparsers.add_parser("survival-logrank-freedman",
                              help="survival log-rank events (Freedman)")
    p.add_argument("--hazard-ratio", type=_positive_float, required=True)
    p.add_argument("--event-rate", type=float, required=True)
    p.add_argument("--ratio", type=_positive_float, default=1.0)
    _add_common(p)

    p = subparsers.add_parser("correlation-pearson",
                              help="Pearson correlation (Fisher z)")
    p.add_argument("--r", type=float, required=True)
    _add_common(p)

    p = subparsers.add_parser("one-way-anova",
                              help="one-way ANOVA (Cohen's f)")
    p.add_argument("--f", type=_positive_float, required=True,
                   help="Cohen's f effect size")
    p.add_argument("--groups", type=int, required=True)
    _add_common(p)

    p = subparsers.add_parser("diagnostic-sensitivity-specificity",
                              help="diagnostic sensitivity/specificity precision")
    p.add_argument("--sensitivity", type=float, required=True)
    p.add_argument("--specificity", type=float, required=True)
    p.add_argument("--precision", type=float, required=True)
    p.add_argument("--prevalence", type=float, required=True)
    _add_common(p, power=False)

    p = subparsers.add_parser("roc-auc-hanley-mcneil",
                              help="single ROC AUC (Hanley & McNeil)")
    p.add_argument("--auc", type=float, required=True)
    _add_common(p)

    p = subparsers.add_parser("cluster-rct-adjustment",
                              help="cluster RCT design-effect conversion")
    p.add_argument("--n-per-group", type=_positive_float, required=True,
                   help="individually randomised per-arm sample size")
    p.add_argument("--cluster-size", type=int, required=True,
                   help="average cluster size m")
    p.add_argument("--icc", type=float, required=True)
    p.add_argument("--arms", type=int, default=2)
    p.add_argument("--dropout", type=float, default=0.0)
    p.add_argument("--json", action="store_true")

    return parser


def _params_from_args(args: argparse.Namespace, method: str) -> dict[str, Any]:
    """Translate CLI flags into the public function keyword arguments."""
    mapping = {
        "two_means": {"mean_diff": "mean_diff", "sd": "sd", "ratio": "ratio"},
        "paired_means": {"mean_diff": "mean_diff", "sd_diff": "sd_diff"},
        "two_proportions": {
            "p1": "p1", "p2": "p2",
            "continuity_correction": "continuity_correction",
        },
        "paired_proportions_mcnemar": {"p10": "p10", "p01": "p01"},
        "single_proportion_ci": {"p": "p", "precision": "precision"},
        "non_inferiority_means": {
            "margin": "margin", "sd": "sd",
            "true_difference": "true_difference",
        },
        "non_inferiority_proportions": {
            "p_treatment": "p_treatment", "p_control": "p_control",
            "margin": "margin",
        },
        "equivalence_means": {
            "margin": "margin", "sd": "sd",
            "true_difference": "true_difference",
        },
        "survival_logrank_schoenfeld": {
            "hazard_ratio": "hazard_ratio", "event_rate": "event_rate",
            "ratio": "ratio",
        },
        "survival_logrank_freedman": {
            "hazard_ratio": "hazard_ratio", "event_rate": "event_rate",
            "ratio": "ratio",
        },
        "correlation_pearson": {"r": "r"},
        "one_way_anova": {"f": "f", "groups": "groups"},
        "diagnostic_sensitivity_specificity": {
            "sensitivity": "sensitivity", "specificity": "specificity",
            "precision": "precision", "prevalence": "prevalence",
        },
        "roc_auc_hanley_mcneil": {"auc": "auc"},
        "cluster_rct_adjustment": {
            "n_per_group": "n_per_group", "cluster_size": "cluster_size",
            "icc": "icc", "arms": "arms",
        },
    }
    params: dict[str, Any] = {}
    for attr, keyword in mapping[method].items():
        value = getattr(args, attr, None)
        if value is not None:
            params[keyword] = value
    if method != "cluster_rct_adjustment":
        if getattr(args, "alpha", None) is not None:
            params["alpha"] = args.alpha
        if getattr(args, "power", None) is not None:
            params["power"] = args.power
        params["dropout_rate"] = args.dropout
        params["cluster_size"] = args.cluster_size
        params["icc"] = args.icc
    else:
        params["dropout_rate"] = args.dropout
    return params


def _num(value: Any) -> str:
    """Compact display for raw (unrounded) sample sizes."""
    if isinstance(value, float):
        return f"{value:.6f}".rstrip("0").rstrip(".")
    return str(value)


def _format_human(result: dict[str, Any]) -> str:
    lines = [f"{result['method']} — {result['title']}"]
    raw = result.get("n_per_group_raw", {})
    adjusted = result["n_per_group"]
    for key, value in adjusted.items():
        lines.append(f"  {key}: {value} (raw {_num(raw.get(key, 'n/a'))})")
    lines.append(f"  total_n: {result['total_n']} (raw {_num(result['total_n_raw'])})")
    if result.get("events_required") is not None:
        lines.append(f"  events_required: {result['events_required']}")
    if result.get("clusters_per_arm") is not None:
        lines.append(
            f"  clusters_per_arm: {result['clusters_per_arm']}; "
            f"total_clusters: {result['total_clusters']}"
        )
    lines.append(
        f"  design_effect: {result['design_effect']}; "
        f"dropout_rate: {result['dropout_rate']}"
    )
    links = result["links"]
    lines.append(f"  jikeyan: {links['jikeyan']}")
    lines.append(f"  global: {links['global']}")
    if result.get("notes"):
        lines.append(f"  note: {result['notes']}")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)

    if args.command == "list":
        catalogue = [
            {"method": name, "title": func.__doc__.strip().splitlines()[0]}
            for name, func in FORMULAS.items()
        ]
        if args.json:
            print(json.dumps(catalogue, ensure_ascii=False, indent=2))
        else:
            print(f"{len(catalogue)} formulas:")
            for item in catalogue:
                print(f"  {item['method']:<38} {item['title']}")
        return 0

    if args.command == "run":
        try:
            params = json.loads(args.params)
        except json.JSONDecodeError as exc:
            print(f"error: --params is not valid JSON: {exc}", file=sys.stderr)
            return 2
        if not isinstance(params, dict):
            print("error: --params must be a JSON object", file=sys.stderr)
            return 2
        params["dropout_rate"] = args.dropout
        if args.cluster_size is not None:
            params["cluster_size"] = args.cluster_size
        if args.icc is not None:
            params["icc"] = args.icc
        if args.method == "cluster_rct_adjustment":
            params.pop("alpha", None)
            params.pop("power", None)
        else:
            params["alpha"] = args.alpha
            if args.method not in _PRECISION_ONLY:
                params["power"] = args.power
        method = args.method
        func: Callable[..., dict[str, Any]] = FORMULAS[method]
    else:
        method = args.command.replace("-", "_")
        func = FORMULAS[method]
        params = _params_from_args(args, method)

    try:
        result = func(**params)
    except (ValueError, TypeError, KeyError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2

    if getattr(args, "json", False):
        print(json.dumps(result, ensure_ascii=False, indent=2))
    else:
        print(_format_human(result))
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
