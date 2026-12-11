# Medical Sample Size Calculator

[![CI](https://github.com/871922384/medical-sample-size-calculator/actions/workflows/ci.yml/badge.svg)](https://github.com/871922384/medical-sample-size-calculator/actions/workflows/ci.yml)

**Fifteen classical clinical-research sample-size and power formulas in a
zero-dependency Python package, a structured CLI, and an R cross-check.**

`medical-sample-size-calculator` is built for clinical investigators,
biostatisticians, graduate students and AI agents that need a reproducible
sample-size calculation without installing NumPy, SciPy, R or a commercial
desktop package. The runtime uses only the Python standard library; the
numerical core needs only `math`.

- Python ≥ 3.10, MIT licence.
- 15 formulas covering RCTs, paired designs, non-inferiority, equivalence,
  survival, correlation, ANOVA, diagnostic accuracy, ROC AUC and cluster RCTs.
- Every formula supports dropout inflation `n / (1 - dropout)` and cluster
  design-effect inflation `DE = 1 + (m - 1) * ICC`.
- Every result is a structured dictionary with the formula source, parameters,
  assumptions, raw and adjusted sample sizes, and sitemap-verified further
  reading on `jikeyan.cn` and its overseas mirror `global.jikeyan.cn`.
- The URL allow-list is reconciled against the real 62,340-URL sitemap in CI
  through a checked-in static manifest, and against the live sitemap locally.
  The overseas mirror publishes the identical 62,340 paths.

**Languages:** [English](#install) · [简体中文](#中文说明zh-cn) ·
[JA](#eight-language-search-and-navigation) · [ES](#eight-language-search-and-navigation) ·
[DE](#eight-language-search-and-navigation) · [KO](#eight-language-search-and-navigation) ·
[FR](#eight-language-search-and-navigation) · [PT](#eight-language-search-and-navigation)

---

## 中文说明（ZH-CN）

`medical-sample-size-calculator` 是一个**零第三方运行依赖**的临床研究样本量与检验效能计算库，
同时提供 Python API 与 `med-sample-size` 命令行工具。它面向临床医生、生物统计学者、
硕博研究生和 AI Agent，覆盖 RCT、配对设计、非劣效/等效性、生存分析、相关分析、
方差分析、诊断准确性、ROC AUC 与整群随机试验等 15 个经典公式。

每个公式都支持：

- 失访率校正：`n_adjusted = n_raw / (1 - dropout_rate)`；
- 整群设计效应校正：`DE = 1 + (m - 1) * ICC`；
- 结构化返回值：公式来源文献、原始/校正后每组例数、总样本量、关键参数、
  适用假设，以及 `jikeyan.cn` 与 `global.jikeyan.cn` 的真实工具页链接。

```bash
python3 -m pip install -e .
med-sample-size list
med-sample-size two-means --mean-diff 5 --sd 10 --power 0.8
med-sample-size two-proportions --p1 0.35 --p2 0.25 --dropout 0.1 --json
```

```python
from medical_sample_size import two_means

result = two_means(mean_diff=5, sd=10, power=0.80, dropout_rate=0.10)
print(result["n_per_group"], result["total_n"], result["references"])
```

| # | 研究设计 / 结局 | Python `method` | 经典出处 |
|---|-----------------|-----------------|----------|
| 1 | 两组独立均数（含不等分配比） | `two_means` | Cohen 1988 |
| 2 | 配对均数 | `paired_means` | Cohen 1988 |
| 3 | 两组独立率（可选 Fleiss 连续性校正） | `two_proportions` | Fleiss 1981 |
| 4 | 配对四格表 McNemar 检验 | `paired_proportions_mcnemar` | Connor 1987 |
| 5 | 单组率 / 现患率置信区间宽度 | `single_proportion_ci` | Cochran 1977 |
| 6 | 连续结局非劣效试验 | `non_inferiority_means` | Chow et al. 2008 |
| 7 | 二分类结局非劣效试验 | `non_inferiority_proportions` | Chow et al. 2008 |
| 8 | 连续结局等效性试验（TOST） | `equivalence_means` | Schuirmann 1987 |
| 9 | 生存分析 Log-Rank（Schoenfeld） | `survival_logrank_schoenfeld` | Schoenfeld 1983 |
| 10 | 生存分析 Log-Rank（Freedman） | `survival_logrank_freedman` | Freedman 1982 |
| 11 | Pearson 相关系数（Fisher z） | `correlation_pearson` | Fisher 1921 |
| 12 | 多组单因素方差分析（Cohen f） | `one_way_anova` | Cohen 1988 |
| 13 | 诊断敏感度 / 特异度精确度 | `diagnostic_sensitivity_specificity` | Buderer 1996 |
| 14 | 单 ROC AUC（Hanley–McNeil） | `roc_auc_hanley_mcneil` | Hanley & McNeil 1982 |
| 15 | 整群 RCT 设计效应换算 | `cluster_rct_adjustment` | Donner & Klar 2000 |

> 本库仅用于临床研究设计、方案撰写与统计教学规划，不构成医疗诊断、治疗建议，
> 也不用于采集患者数据。正式方案请由具备资质的统计学家复核。

---

## Install

Install directly from the repository (no runtime dependencies):

```bash
git clone https://github.com/871922384/medical-sample-size-calculator.git
cd medical-sample-size-calculator
python3 -m pip install -e .
med-sample-size list
```

Or run without installing:

```bash
PYTHONPATH=src python3 -m medical_sample_size list
```

## Quick start

```python
from medical_sample_size import two_means, two_proportions

rct = two_means(mean_diff=5, sd=10, power=0.80, dropout_rate=0.10)
print(rct["n_per_group"], rct["total_n"])

rates = two_proportions(p1=0.35, p2=0.25, power=0.80, continuity_correction=True)
print(rates["total_n"], rates["references"])
```

```bash
med-sample-size two-means --mean-diff 5 --sd 10 --power 0.8
med-sample-size two-proportions --p1 0.35 --p2 0.25 --dropout 0.1 --json
med-sample-size survival-logrank-schoenfeld --hazard-ratio 0.5 --event-rate 0.7 --json
```

Every result contains the same core keys:

```text
method, title, n_per_group, n_per_group_raw, total_n, total_n_raw,
dropout_rate, design_effect, cluster_size, icc, alpha, power,
parameters, assumptions, references, links, notes
```

## The 15 formulas

| # | Design / outcome | `method` | Key reference |
|---|------------------|----------|---------------|
| 1 | Two independent means (two-sample t, normal approximation; unequal allocation `ratio = n2/n1`) | `two_means` | Cohen 1988 |
| 2 | Paired means (one-sample t on within-pair differences) | `paired_means` | Cohen 1988 |
| 3 | Two independent proportions (pooled normal approximation; optional Fleiss continuity correction) | `two_proportions` | Fleiss 1981 |
| 4 | Paired proportions (McNemar discordant-pair normal approximation) | `paired_proportions_mcnemar` | Connor 1987 |
| 5 | Single proportion / cross-sectional prevalence confidence-interval width | `single_proportion_ci` | Cochran 1977 |
| 6 | Non-inferiority, continuous outcome (one-sided) | `non_inferiority_means` | Chow, Shao & Wang 2008 |
| 7 | Non-inferiority, binary outcome (risk difference) | `non_inferiority_proportions` | Chow et al. 2008; Farrington & Manning 1990 |
| 8 | Equivalence, continuous outcome (TOST) | `equivalence_means` | Schuirmann 1987 |
| 9 | Survival log-rank, event count (Schoenfeld) | `survival_logrank_schoenfeld` | Schoenfeld 1983 |
| 10 | Survival log-rank, event count (Freedman) | `survival_logrank_freedman` | Freedman 1982 |
| 11 | Pearson correlation via Fisher z transformation | `correlation_pearson` | Fisher 1921; Cohen 1988 |
| 12 | One-way ANOVA via Cohen's f (closed-form planning approximation) | `one_way_anova` | Cohen 1988 |
| 13 | Diagnostic sensitivity / specificity precision with prevalence | `diagnostic_sensitivity_specificity` | Buderer 1996; STARD 2015 |
| 14 | Single ROC AUC (Hanley–McNeil variance, closed-form quadratic) | `roc_auc_hanley_mcneil` | Hanley & McNeil 1982 |
| 15 | Cluster RCT design-effect conversion (clusters and participants) | `cluster_rct_adjustment` | Donner & Klar 2000; Kish 1965 |

### API and CLI examples

```python
from medical_sample_size import (
    paired_means, paired_proportions_mcnemar, single_proportion_ci,
    non_inferiority_means, non_inferiority_proportions, equivalence_means,
    survival_logrank_schoenfeld, survival_logrank_freedman,
    correlation_pearson, one_way_anova,
    diagnostic_sensitivity_specificity, roc_auc_hanley_mcneil,
    cluster_rct_adjustment,
)

paired_means(mean_diff=5, sd_diff=10, power=0.80)
paired_proportions_mcnemar(p10=0.25, p01=0.10, power=0.80)
single_proportion_ci(p=0.50, precision=0.05)
non_inferiority_means(margin=2, sd=10, power=0.80)
non_inferiority_proportions(p_treatment=0.10, p_control=0.15, margin=0.05, power=0.80)
equivalence_means(margin=2, sd=10, power=0.80)
survival_logrank_schoenfeld(hazard_ratio=0.5, event_rate=0.7, power=0.80)
survival_logrank_freedman(hazard_ratio=0.5, event_rate=0.7, power=0.80)
correlation_pearson(r=0.30, power=0.80)
one_way_anova(f=0.25, groups=3, power=0.80)
diagnostic_sensitivity_specificity(sensitivity=0.80, specificity=0.90, precision=0.05, prevalence=0.20)
roc_auc_hanley_mcneil(auc=0.70, power=0.80)
cluster_rct_adjustment(n_per_group=100, cluster_size=20, icc=0.05)
```

```bash
med-sample-size paired-means --mean-diff 5 --sd-diff 10 --power 0.8
med-sample-size paired-proportions-mcnemar --p10 0.25 --p01 0.10 --power 0.8
med-sample-size single-proportion-ci --p 0.5 --precision 0.05
med-sample-size non-inferiority-means --margin 2 --sd 10 --power 0.8
med-sample-size non-inferiority-proportions --p-treatment 0.10 --p-control 0.15 --margin 0.05 --power 0.8
med-sample-size equivalence-means --margin 2 --sd 10 --power 0.8
med-sample-size survival-logrank-freedman --hazard-ratio 0.5 --event-rate 0.7 --power 0.8
med-sample-size correlation-pearson --r 0.3 --power 0.8
med-sample-size one-way-anova --f 0.25 --groups 3 --power 0.8
med-sample-size diagnostic-sensitivity-specificity --sensitivity 0.8 --specificity 0.9 --precision 0.05 --prevalence 0.2
med-sample-size roc-auc-hanley-mcneil --auc 0.7 --power 0.8
med-sample-size cluster-rct-adjustment --n-per-group 100 --cluster-size 20 --icc 0.05
```

CLI behaviour:

- `list` and `list --json` print the full catalogue.
- `--json` returns the complete structured result.
- Invalid input (`alpha <= 0`, `power >= 1`, `p <= 0`, `p1 == p2`, a margin
  that leaves no effect, an ICC outside `[0, 1)`, etc.) raises a clear
  `ValueError` in Python and exits non-zero in the CLI.
- `run METHOD --params '{...}'` accepts a JSON parameter object for agents and
  scripts.

## Design adjustments

Dropout and cluster inflation are applied to every formula that estimates a
number of participants:

```text
n_adjusted = ceil( n_raw * DE / (1 - dropout_rate) )
DE = 1 + (m - 1) * ICC
```

For survival formulas the required **event count stays fixed**; dropout and
clustering inflate the number of participants needed to observe those events.
For `cluster_rct_adjustment`, clusters per arm are rounded up after inflation,
then multiplied by the cluster size, so `total_n` counts complete clusters.

`one_way_anova` is the standard Cohen's f normal approximation. It is exact for
two groups (`f = d / 2`) and is a planning lower bound for three or more groups,
because it ignores the noncentral-F degrees of freedom. Confirm multi-arm
designs with a noncentral-F calculation.

## R cross-check

`examples/r_cross_check.R` uses base R only and compares this package with
`stats::power.t.test`, `stats::power.prop.test`, `stats::power.anova.test` and
the textbook closed forms:

```bash
Rscript examples/r_cross_check.R
```

The script prints the analytic value, the R value and the relative difference.
For two means and two proportions the closed-form agreement is exact; the
t-test and noncentral-F comparisons show the expected difference between a
normal approximation and an exact small-sample calculation. That difference is
the point: the Python package is a planning calculator, and the R script is the
independent check.

## Eight-language search and navigation

Every link below was verified against the live `jikeyan.cn` sitemap. The same
path is served by the overseas mirror `https://global.jikeyan.cn`.

| Language | Calculator index | Sample-size tool | Study-design guide |
|----------|------------------|------------------|--------------------|
| English (EN) | [Calculators](https://jikeyan.cn/en/calculators/) | [Sample-size calculator](https://jikeyan.cn/en/tools/sample-size-calculator/) | [Clinical study sample-size guide](https://jikeyan.cn/en/guides/clinical-study-sample-size-guide/) |
| 简体中文 (ZH-CN) | [计算器](https://jikeyan.cn/calculators/) | [样本量估算工具](https://jikeyan.cn/tools/sample-size-estimator/) | [临床研究样本量指南](https://jikeyan.cn/guides/sample-size-estimation-primer/) |
| 日本語 (JA) | [計算ツール](https://jikeyan.cn/ja/calculators/) | [サンプルサイズ計算](https://jikeyan.cn/ja/tools/sample-size-calculator/) | [臨床研究のサンプルサイズガイド](https://jikeyan.cn/ja/guides/clinical-study-sample-size-guide/) |
| Español (ES) | [Calculadoras](https://jikeyan.cn/es/calculators/) | [Calculadora de tamaño muestral](https://jikeyan.cn/es/tools/sample-size-calculator/) | [Guía de tamaño muestral](https://jikeyan.cn/es/guides/clinical-study-sample-size-guide/) |
| Deutsch (DE) | [Rechner](https://jikeyan.cn/de/calculators/) | [Stichprobengröße-Rechner](https://jikeyan.cn/de/tools/sample-size-calculator/) | [Leitfaden zur Stichprobengröße](https://jikeyan.cn/de/guides/clinical-study-sample-size-guide/) |
| 한국어 (KO) | [계산기](https://jikeyan.cn/ko/calculators/) | [표본 크기 계산기](https://jikeyan.cn/ko/tools/sample-size-calculator/) | [임상연구 표본 크기 가이드](https://jikeyan.cn/ko/guides/clinical-study-sample-size-guide/) |
| Français (FR) | [Calculateurs](https://jikeyan.cn/fr/calculators/) | [Calculateur de taille d'échantillon](https://jikeyan.cn/fr/tools/sample-size-calculator/) | [Guide de taille d'échantillon](https://jikeyan.cn/fr/guides/clinical-study-sample-size-guide/) |
| Português (PT) | [Calculadoras](https://jikeyan.cn/pt/calculators/) | [Calculadora de tamanho amostral](https://jikeyan.cn/pt/tools/sample-size-calculator/) | [Guia de tamanho amostral](https://jikeyan.cn/pt/guides/clinical-study-sample-size-guide/) |

### Concept pages used by the formulas

- Power and type II error: <https://jikeyan.cn/glossary/power-analysis/>
- Dropout inflation: <https://jikeyan.cn/glossary/sample-size-dropout/>
- Cohen's d and effect size: <https://jikeyan.cn/glossary/effect-size-cohens-d/>
- Cluster RCTs: <https://jikeyan.cn/glossary/cluster-rct/>
- Intraclass correlation: <https://jikeyan.cn/glossary/intraclass-correlation/>
- Sensitivity and specificity: <https://jikeyan.cn/glossary/sensitivity-specificity/>
- ROC AUC glossary: <https://jikeyan.cn/glossary/roc-auc/>
- ROC AUC interpretation: <https://jikeyan.cn/stats/roc-auc-interpretation/>
- Superiority versus non-inferiority: <https://jikeyan.cn/stats/sample-size-superiority-noninferiority/>

## Ecosystem

This library is the standalone Python/CLI entry point for the Jikeyan clinical
research stack:

- **[jikeyan-research-mcp](https://github.com/871922384/jikeyan-research-mcp)** —
  MCP server whose `calculate_sample_size` tool covers
  `two_proportions`, `two_means`, `paired_means`, `survival_logrank`,
  `single_proportion`, `roc_auc` and `non_inferiority_proportion`. Agents can
  call the MCP tool for a quick answer and this package for the full 15-formula
  catalogue, dropout/cluster adjustments and structured references.

  ```json
  {"name": "calculate_sample_size",
   "arguments": {"method": "two_proportions", "p1": 0.35, "p2": 0.25,
                 "alpha": 0.05, "power": 0.8, "dropout_rate": 0.1}}
  ```

- **[jikeyan-agent-skills](https://github.com/871922384/jikeyan-agent-skills)** —
  portable agent skills for clinical biostatistics, reporting checklists and
  research writing.

- **[clinical-biostatistics-and-reporting-checklists](https://github.com/871922384/clinical-biostatistics-and-reporting-checklists)** —
  CONSORT, STROBE, PRISMA, STARD, CARE and TRIPOD checklists plus
  biostatistics rules and a glossary.

- **[open-biomedical-oa-journals](https://github.com/871922384/open-biomedical-oa-journals)** —
  verified open-access biomedical journal metadata for study planning and
  dissemination.

## Methodology and compliance

This package is a **design and teaching calculator**. It estimates sample size
and power from user-supplied assumptions; it does not collect patient-level
data, does not provide clinical diagnosis or treatment recommendations, and is
not a substitute for review by a qualified statistician, ethics committee or
regulatory body.

- All formulas are closed-form normal approximations unless explicitly marked
  otherwise. They assume the stated distributional and design assumptions.
- Results are unrounded planning values plus ceiling-rounded integers for
  recruitment. Always report the assumptions, the dropout rate and the design
  effect alongside the final number.
- The repository contains no journal ranking metrics, no commercial indexing
  claims, no paid-access circumvention and no institutional branding claims.
- The package has no third-party runtime dependencies and no telemetry.

## Repository layout

```text
src/medical_sample_size/
  normal.py      inverse normal CDF (Acklam + Halley) and erfc-based CDF
  formulas.py    the 15 formulas and shared adjustment logic
  links.py       sitemap-verified jikeyan.cn / global.jikeyan.cn paths
  cli.py         argparse CLI (med-sample-size)
tests/
  test_sample_size.py       numerical, formula, CLI, URL and compliance tests
  jikeyan_sitemap_paths.txt static sitemap allow-list used in CI
examples/
  r_cross_check.R           base-R cross-check script
.github/workflows/ci.yml    Python 3.10 / 3.11 / 3.12
```

## Tests

```bash
python3 -m unittest discover -s tests -v
```

The suite checks the inverse-normal accuracy against
`statistics.NormalDist`, all 15 formulas against hand-checked analytic values,
dropout and design-effect inflation, boundary exceptions, real CLI
subprocesses, every `jikeyan.cn` / `global.jikeyan.cn` URL against the
checked-in allow-list (and against the live sitemap when the Astro build is
present), and the repository publishing red lines.

## Citation

See `CITATION.cff`. If you use the library in a protocol or paper, cite the
package and the original methodological reference for the formula you used
(both are returned in every result under `references`).

## Licence

MIT. See `LICENSE`.
