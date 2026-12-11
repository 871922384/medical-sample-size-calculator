"""Sitemap-verified links to the Jikeyan research site.

Every path below was read verbatim from ``jikeyan.cn``'s
``sitemap-1.xml`` / ``sitemap-2.xml`` / ``sitemap-3.xml`` (62,340 URLs,
checked 2026-12-12).  ``global.jikeyan.cn`` is the overseas Caddy mirror of
the same build; its own ``sitemap-1/2/3.xml`` was fetched on 2026-12-12 and
contains the identical 62,340 paths.  All 47 paths below were checked against
both sitemaps, and live pages were spot-checked (HTTP 200) for ``/``,
``/en/``, ``/en/calculators/``, ``/calculators/two-means/`` and
``/en/tools/sample-size-calculator/`` on both hosts.

No URL is written by hand.  ``tests/test_sample_size.py`` reconciles this
module, the README and every source file against a checked-in static
manifest, and against the real sitemap files when the local Astro build is
available.
"""

from __future__ import annotations

from typing import Iterable

MAIN_SITE = "https://jikeyan.cn"
GLOBAL_SITE = "https://global.jikeyan.cn"

# Paths verified in sitemap-1/2/3.xml.
SITE_PATHS: dict[str, str] = {
    # Entry points and guides
    "zh_home": "/",
    "en_home": "/en/",
    "calculators": "/calculators/",
    "tools": "/tools/",
    "sample_size_tool": "/tools/sample-size-estimator/",
    "sample_size_tool_en": "/en/tools/sample-size-calculator/",
    "sample_size_guide": "/guides/sample-size-estimation-primer/",
    "sample_size_guide_en": "/en/guides/clinical-study-sample-size-guide/",
    "power": "/glossary/power-analysis/",
    "dropout": "/glossary/sample-size-dropout/",
    "effect_size": "/glossary/effect-size-cohens-d/",
    # Dedicated calculator pages
    "two_means": "/calculators/two-means/",
    "paired_means": "/calculators/paired-means/",
    "two_proportions": "/calculators/two-proportions/",
    "single_proportion": "/calculators/single-proportion/",
    "non_inferiority": "/calculators/non-inferiority/",
    "survival_logrank": "/calculators/survival-logrank/",
    "roc_auc": "/calculators/roc-auc/",
    # Statistics explainers used by formulas without a dedicated calculator
    "mcnemar": "/stats/mcnemar-test/",
    "pearson": "/stats/pearson-correlation/",
    "anova": "/stats/one-way-anova/",
    "stard": "/stats/stard-diagnostic-accuracy/",
    "superiority_noninferiority": "/stats/sample-size-superiority-noninferiority/",
    "roc_auc_explainer": "/stats/roc-auc-interpretation/",
    # Concept pages
    "cluster_rct": "/glossary/cluster-rct/",
    "icc": "/glossary/intraclass-correlation/",
    "sensitivity_specificity": "/glossary/sensitivity-specificity/",
    "roc_auc_glossary": "/glossary/roc-auc/",
    # Localised calculator indexes (eight-language navigation)
    "en_calculators": "/en/calculators/",
    "ja_calculators": "/ja/calculators/",
    "es_calculators": "/es/calculators/",
    "de_calculators": "/de/calculators/",
    "ko_calculators": "/ko/calculators/",
    "fr_calculators": "/fr/calculators/",
    "pt_calculators": "/pt/calculators/",
    "ja_tool": "/ja/tools/sample-size-calculator/",
    "es_tool": "/es/tools/sample-size-calculator/",
    "de_tool": "/de/tools/sample-size-calculator/",
    "ko_tool": "/ko/tools/sample-size-calculator/",
    "fr_tool": "/fr/tools/sample-size-calculator/",
    "pt_tool": "/pt/tools/sample-size-calculator/",
    "ja_guide": "/ja/guides/clinical-study-sample-size-guide/",
    "es_guide": "/es/guides/clinical-study-sample-size-guide/",
    "de_guide": "/de/guides/clinical-study-sample-size-guide/",
    "ko_guide": "/ko/guides/clinical-study-sample-size-guide/",
    "fr_guide": "/fr/guides/clinical-study-sample-size-guide/",
    "pt_guide": "/pt/guides/clinical-study-sample-size-guide/",
}


def main_url(key: str) -> str:
    """Return the canonical ``jikeyan.cn`` URL for a named path."""
    return MAIN_SITE + SITE_PATHS[key]


def global_url(key: str) -> str:
    """Return the overseas mirror URL for a named path."""
    return GLOBAL_SITE + SITE_PATHS[key]


def link_pair(key: str) -> dict[str, str]:
    """Return ``{"jikeyan": ..., "global": ...}`` for a named path."""
    return {"jikeyan": main_url(key), "global": global_url(key)}


def all_documented_paths() -> list[str]:
    """Every sitemap path this project is allowed to publish."""
    return sorted(set(SITE_PATHS.values()))


def formula_links(keys: Iterable[str]) -> dict[str, str | list[str]]:
    """Build links for one formula, including optional related pages.

    The first key is the primary page; any further keys are exposed under
    ``jikeyan_related`` / ``global_related`` so readers can go deeper without
    inventing a dedicated calculator that does not exist.
    """
    keys = list(keys)
    if not keys:
        raise ValueError("at least one link key is required")
    result: dict[str, str | list[str]] = link_pair(keys[0])
    if len(keys) > 1:
        result["jikeyan_related"] = [main_url(k) for k in keys[1:]]
        result["global_related"] = [global_url(k) for k in keys[1:]]
    return result
