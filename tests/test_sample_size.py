"""End-to-end tests for the zero-dependency clinical sample-size library.

Run from the repository root::

    python3 -m unittest discover -s tests -v

The suite checks four independent things:

1. numerical accuracy of the inverse normal CDF against ``statistics.NormalDist``;
2. all fifteen closed-form formulas against hand-checked analytic values,
   including dropout inflation and cluster design-effect inflation;
3. the CLI as a real subprocess (``python -m medical_sample_size``);
4. that every jikeyan.cn / global.jikeyan.cn URL really exists in the live
   sitemap (static allow-list in CI, full sitemap locally), plus a compliance
   scan for the repository's publishing red lines.
"""

from __future__ import annotations

import json
import os
import re
import subprocess
import sys
import unittest
from pathlib import Path
from statistics import NormalDist

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
MANIFEST = ROOT / "tests" / "jikeyan_sitemap_paths.txt"
DIST = Path(
    os.environ.get(
        "JIKEYAN_DIST",
        "/Users/rex/code/astro_junshian/site-icon18/dist/jikeyan",
    )
)
sys.path.insert(0, str(SRC))

from medical_sample_size import FORMULAS  # noqa: E402
from medical_sample_size import (  # noqa: E402
    cluster_rct_adjustment,
    correlation_pearson,
    diagnostic_sensitivity_specificity,
    equivalence_means,
    non_inferiority_means,
    non_inferiority_proportions,
    norm_cdf,
    norm_ppf,
    one_way_anova,
    paired_means,
    paired_proportions_mcnemar,
    roc_auc_hanley_mcneil,
    single_proportion_ci,
    survival_logrank_freedman,
    survival_logrank_schoenfeld,
    two_means,
    two_proportions,
    z_alpha,
    z_power,
)
from medical_sample_size.links import (  # noqa: E402
    GLOBAL_SITE,
    MAIN_SITE,
    SITE_PATHS,
)

ND = NormalDist()


class TestNormalDistribution(unittest.TestCase):
    def test_known_quantiles(self):
        cases = {
            0.975: 1.959963984540054,
            0.90: 1.2815515655446004,
            0.80: 0.8416212335729143,
            0.995: 2.5758293035489004,
            0.9995: 3.2905267314919255,
        }
        for p, expected in cases.items():
            self.assertAlmostEqual(norm_ppf(p), expected, places=9)
            self.assertAlmostEqual(norm_ppf(p), ND.inv_cdf(p), places=12)

    def test_z_helpers(self):
        self.assertAlmostEqual(z_alpha(0.05), 1.959963984540054, places=12)
        self.assertAlmostEqual(z_alpha(0.05, two_sided=False),
                               1.6448536269514722, places=12)
        self.assertAlmostEqual(z_power(0.80), 0.8416212335729143, places=12)

    def test_cdf_round_trip(self):
        for p in (1e-8, 0.001, 0.025, 0.2, 0.5, 0.8, 0.975, 0.999):
            x = norm_ppf(p)
            self.assertAlmostEqual(norm_cdf(x), p, places=12)

    def test_cdf_symmetry_and_center(self):
        self.assertEqual(norm_cdf(0.0), 0.5)
        for x in (0.1, 0.7, 1.3, 2.5, 4.0):
            self.assertAlmostEqual(norm_cdf(x) + norm_cdf(-x), 1.0, places=14)

    def test_extreme_tail(self):
        self.assertAlmostEqual(norm_ppf(1e-9), -5.997807015007687, places=9)
        self.assertAlmostEqual(norm_ppf(1 - 1e-9), 5.997807015007687, places=8)

    def test_invalid_probabilities(self):
        for p in (0.0, 1.0, -0.1, 1.1, float("nan")):
            with self.assertRaises(ValueError):
                norm_ppf(p)
        with self.assertRaises(ValueError):
            z_alpha(0.0)
        with self.assertRaises(ValueError):
            z_power(1.0)


class TestFormulas(unittest.TestCase):
    """Hand-checked analytic reference values (normal approximation)."""

    def assert_raw(self, result, expected: dict[str, float], places: int = 6):
        for key, value in expected.items():
            self.assertIn(key, result["n_per_group_raw"])
            self.assertAlmostEqual(
                result["n_per_group_raw"][key], value, places=places,
                msg=f"{result['method']}::{key}",
            )

    def test_catalogue_has_fifteen(self):
        self.assertEqual(len(FORMULAS), 15)
        self.assertEqual(len(set(FORMULAS)), 15)

    def test_two_means(self):
        result = two_means(5, 10, power=0.80)
        self.assert_raw(result, {"group_1": 62.791037875,
                                 "group_2": 62.791037875})
        self.assertEqual(result["total_n"], 126)
        self.assertEqual(result["n_per_group"], {"group_1": 63, "group_2": 63})

    def test_two_means_unequal_allocation(self):
        result = two_means(5, 10, ratio=2.0, power=0.80)
        n1 = 47.093278406
        self.assert_raw(result, {"group_1": n1, "group_2": 2.0 * n1})
        self.assertAlmostEqual(
            result["n_per_group_raw"]["group_2"]
            / result["n_per_group_raw"]["group_1"],
            2.0,
            places=9,
        )
        self.assertEqual(result["n_per_group"],
                         {"group_1": 48, "group_2": 95})

    def test_paired_means(self):
        result = paired_means(5, 10, power=0.80)
        self.assert_raw(result, {"pairs": 31.395518937})
        self.assertEqual(result["total_n"], 32)

    def test_two_proportions(self):
        result = two_proportions(0.35, 0.25, power=0.80)
        self.assert_raw(result, {"group_1": 328.471542635,
                                 "group_2": 328.471542635})
        self.assertEqual(result["total_n"], 658)

    def test_two_proportions_continuity_correction(self):
        plain = two_proportions(0.35, 0.25, power=0.80)
        corrected = two_proportions(
            0.35, 0.25, power=0.80, continuity_correction=True
        )
        expected = (plain["n_per_group_raw"]["group_1"] / 4.0) * (
            1.0 + (1.0 + 4.0 / (plain["n_per_group_raw"]["group_1"] * 0.10)) ** 0.5
        ) ** 2
        self.assertAlmostEqual(
            corrected["n_per_group_raw"]["group_1"], expected, places=9
        )
        self.assertGreater(corrected["total_n"], plain["total_n"])

    def test_paired_proportions_mcnemar(self):
        result = paired_proportions_mcnemar(0.25, 0.10, power=0.80)
        self.assert_raw(result, {"pairs": 119.708412586})
        self.assertEqual(result["total_n"], 120)

    def test_single_proportion_ci(self):
        result = single_proportion_ci(0.5, 0.05)
        self.assert_raw(result, {"sample": 384.145882069})
        self.assertEqual(result["total_n"], 385)

    def test_non_inferiority_means(self):
        result = non_inferiority_means(2.0, 10.0, power=0.80)
        self.assert_raw(result, {"group_1": 392.443986717,
                                 "group_2": 392.443986717})
        self.assertEqual(result["total_n"], 786)

    def test_non_inferiority_proportions(self):
        result = non_inferiority_proportions(
            p_treatment=0.10, p_control=0.15, margin=0.05, power=0.80
        )
        self.assert_raw(result, {"group_1": 171.399214581,
                                 "group_2": 171.399214581})
        self.assertEqual(result["total_n"], 344)

    def test_equivalence_means(self):
        result = equivalence_means(2.0, 10.0, power=0.80)
        self.assert_raw(result, {"group_1": 309.127861601,
                                 "group_2": 309.127861601})
        self.assertEqual(result["total_n"], 620)

    def test_schoenfeld(self):
        result = survival_logrank_schoenfeld(
            hazard_ratio=0.5, event_rate=0.7, power=0.80
        )
        self.assertAlmostEqual(result["events_required"], 65.345658848, places=6)
        self.assert_raw(result, {"group_1": 46.675470899,
                                 "group_2": 46.675470899})
        self.assertEqual(result["total_n"], 94)

    def test_freedman(self):
        result = survival_logrank_freedman(
            hazard_ratio=0.5, event_rate=0.7, power=0.80
        )
        self.assertAlmostEqual(result["events_required"], 282.559670437, places=6)
        self.assert_raw(result, {"group_1": 201.828336026,
                                 "group_2": 201.828336026})
        self.assertEqual(result["total_n"], 404)
        self.assertGreater(result["events_required"],
                           survival_logrank_schoenfeld(0.5, 0.7)["events_required"])

    def test_correlation_pearson(self):
        result = correlation_pearson(0.3, power=0.80)
        self.assert_raw(result, {"sample": 84.927811116})
        self.assertEqual(result["total_n"], 85)

    def test_one_way_anova(self):
        result = one_way_anova(0.25, 3, power=0.80)
        self.assert_raw(result, {
            "group_1": 41.860691917,
            "group_2": 41.860691917,
            "group_3": 41.860691917,
        })
        self.assertEqual(result["total_n"], 126)
        # For two groups the Cohen's f approximation must equal two_means
        # with d = 2f.
        two_group = one_way_anova(0.25, 2, power=0.80)
        self.assertAlmostEqual(
            two_group["n_per_group_raw"]["group_1"],
            two_means(0.5, 1.0, power=0.80)["n_per_group_raw"]["group_1"],
            places=9,
        )

    def test_diagnostic_sensitivity_specificity(self):
        result = diagnostic_sensitivity_specificity(0.8, 0.9, 0.05, 0.2)
        self.assert_raw(result, {"diseased": 245.853364524,
                                 "non_diseased": 983.413458098})
        self.assertEqual(result["n_diseased_required"], 246)
        self.assertEqual(result["n_non_diseased_required"], 139)
        self.assertEqual(result["total_n"], 1230)

    def test_roc_auc(self):
        result = roc_auc_hanley_mcneil(0.7, power=0.80)
        self.assert_raw(result, {"group_1": 27.021765790,
                                 "group_2": 27.021765790})
        self.assertEqual(result["total_n"], 56)
        # Re-substitute the solved n into the Hanley-McNeil variance and check
        # that the implied z statistic equals the planning z sum.
        n = result["n_per_group_raw"]["group_1"]
        a = 0.7
        q1 = a / (2 - a)
        q2 = 2 * a * a / (1 + a)
        var = (a * (1 - a) + (n - 1) * (q1 - a * a)
               + (n - 1) * (q2 - a * a)) / (n * n)
        implied_z = (a - 0.5) / var ** 0.5
        self.assertAlmostEqual(implied_z, z_alpha(0.05) + z_power(0.80), places=6)

    def test_cluster_rct(self):
        result = cluster_rct_adjustment(100, 20, 0.05)
        self.assertAlmostEqual(result["design_effect"], 1.95, places=12)
        self.assertEqual(result["n_per_group"]["per_arm"], 195)
        self.assertEqual(result["clusters_per_arm"], 10)
        self.assertEqual(result["total_clusters"], 20)
        self.assertEqual(result["total_n"], 400)

    def test_result_shape(self):
        common = {
            "method", "title", "n_per_group", "n_per_group_raw", "total_n",
            "total_n_raw", "dropout_rate", "design_effect", "cluster_size",
            "icc", "parameters", "assumptions", "references", "links", "notes",
        }
        for name, func in FORMULAS.items():
            with self.subTest(method=name):
                kwargs = CASES[name]
                result = func(**kwargs)
                self.assertTrue(common.issubset(result), name)
                self.assertTrue(result["references"], name)
                self.assertTrue(result["assumptions"], name)
                self.assertTrue(result["links"]["jikeyan"].startswith(MAIN_SITE))
                self.assertTrue(result["links"]["global"].startswith(GLOBAL_SITE))


CASES = {
    "two_means": dict(mean_diff=5, sd=10),
    "paired_means": dict(mean_diff=5, sd_diff=10),
    "two_proportions": dict(p1=0.35, p2=0.25),
    "paired_proportions_mcnemar": dict(p10=0.25, p01=0.10),
    "single_proportion_ci": dict(p=0.5, precision=0.05),
    "non_inferiority_means": dict(margin=2, sd=10),
    "non_inferiority_proportions": dict(
        p_treatment=0.10, p_control=0.15, margin=0.05
    ),
    "equivalence_means": dict(margin=2, sd=10),
    "survival_logrank_schoenfeld": dict(hazard_ratio=0.5, event_rate=0.7),
    "survival_logrank_freedman": dict(hazard_ratio=0.5, event_rate=0.7),
    "correlation_pearson": dict(r=0.3),
    "one_way_anova": dict(f=0.25, groups=3),
    "diagnostic_sensitivity_specificity": dict(
        sensitivity=0.8, specificity=0.9, precision=0.05, prevalence=0.2
    ),
    "roc_auc_hanley_mcneil": dict(auc=0.7),
    "cluster_rct_adjustment": dict(n_per_group=100, cluster_size=20, icc=0.05),
}


class TestAdjustments(unittest.TestCase):
    def test_dropout_inflates_every_formula(self):
        for name, func in FORMULAS.items():
            if name == "cluster_rct_adjustment":
                continue
            with self.subTest(method=name):
                base = func(**CASES[name])
                inflated = func(**CASES[name], dropout_rate=0.10)
                for key, value in base["n_per_group_raw"].items():
                    self.assertGreaterEqual(
                        inflated["n_per_group"][key],
                        value / 0.9 - 1e-9,
                    )
                self.assertGreater(inflated["total_n"], base["total_n"])

    def test_cluster_design_effect_inflates_every_formula(self):
        for name, func in FORMULAS.items():
            if name == "cluster_rct_adjustment":
                continue
            with self.subTest(method=name):
                base = func(**CASES[name])
                clustered = func(**CASES[name], cluster_size=10, icc=0.05)
                self.assertAlmostEqual(clustered["design_effect"], 1.45, places=12)
                for key, value in base["n_per_group_raw"].items():
                    self.assertGreaterEqual(
                        clustered["n_per_group"][key], value * 1.45 - 1e-9
                    )

    def test_combined_dropout_and_cluster(self):
        result = two_means(5, 10, dropout_rate=0.2, cluster_size=10, icc=0.05)
        self.assertEqual(result["design_effect"], 1.45)
        self.assertEqual(result["n_per_group"]["group_1"], 114)
        self.assertEqual(result["total_n"], 228)

    def test_cluster_converter_dropout(self):
        result = cluster_rct_adjustment(100, 20, 0.05, dropout_rate=0.10)
        self.assertEqual(result["n_per_group"]["per_arm"], 217)
        self.assertEqual(result["clusters_per_arm"], 11)
        self.assertEqual(result["total_n"], 440)


class TestValidation(unittest.TestCase):
    def test_common_bounds(self):
        for kwargs in (
            dict(alpha=0.0), dict(alpha=1.0),
            dict(power=0.0), dict(power=1.0),
            dict(dropout_rate=1.0), dict(dropout_rate=-0.1),
        ):
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                two_means(5, 10, **kwargs)

    def test_bad_effect_inputs(self):
        bad = [
            (two_means, dict(mean_diff=0, sd=10)),
            (two_means, dict(mean_diff=5, sd=-1)),
            (two_proportions, dict(p1=0.0, p2=0.2)),
            (two_proportions, dict(p1=1.0, p2=0.2)),
            (two_proportions, dict(p1=0.2, p2=0.2)),
            (paired_proportions_mcnemar, dict(p10=0.5, p01=0.6)),
            (paired_proportions_mcnemar, dict(p10=0.2, p01=0.2)),
            (single_proportion_ci, dict(p=0.5, precision=0.0)),
            (non_inferiority_means, dict(margin=0, sd=10)),
            (non_inferiority_means, dict(margin=1, sd=10, true_difference=-1)),
            (non_inferiority_proportions,
             dict(p_treatment=0.2, p_control=0.1, margin=0.05)),
            (equivalence_means, dict(margin=1, sd=10, true_difference=1)),
            (survival_logrank_schoenfeld, dict(hazard_ratio=1.0, event_rate=0.5)),
            (survival_logrank_freedman, dict(hazard_ratio=0.0, event_rate=0.5)),
            (correlation_pearson, dict(r=0.0)),
            (correlation_pearson, dict(r=1.0)),
            (one_way_anova, dict(f=0.25, groups=1)),
            (diagnostic_sensitivity_specificity,
             dict(sensitivity=0.0, specificity=0.9, precision=0.05, prevalence=0.2)),
            (roc_auc_hanley_mcneil, dict(auc=0.5)),
            (cluster_rct_adjustment, dict(n_per_group=100, cluster_size=0, icc=0.05)),
            (cluster_rct_adjustment, dict(n_per_group=100, cluster_size=20, icc=1.0)),
        ]
        for func, kwargs in bad:
            with self.subTest(func=func.__name__, kwargs=kwargs):
                with self.assertRaises(ValueError):
                    func(**kwargs)

    def test_cluster_pair_required(self):
        with self.assertRaises(ValueError):
            two_means(5, 10, cluster_size=10)
        with self.assertRaises(ValueError):
            two_means(5, 10, icc=0.05)


class TestCLI(unittest.TestCase):
    def run_cli(self, *args: str) -> subprocess.CompletedProcess:
        env = os.environ.copy()
        env["PYTHONPATH"] = str(SRC)
        return subprocess.run(
            [sys.executable, "-m", "medical_sample_size", *args],
            cwd=ROOT,
            env=env,
            capture_output=True,
            text=True,
            timeout=60,
        )

    def test_list_json(self):
        proc = self.run_cli("list", "--json")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        catalogue = json.loads(proc.stdout)
        self.assertEqual(len(catalogue), 15)
        self.assertEqual({item["method"] for item in catalogue}, set(FORMULAS))

    def test_two_means_json(self):
        proc = self.run_cli("two-means", "--mean-diff", "5", "--sd", "10", "--json")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        payload = json.loads(proc.stdout)
        self.assertEqual(payload["total_n"], 126)
        self.assertEqual(payload["method"], "two_means")

    def test_two_proportions_json_with_dropout(self):
        proc = self.run_cli(
            "two-proportions", "--p1", "0.35", "--p2", "0.25",
            "--dropout", "0.1", "--json",
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        payload = json.loads(proc.stdout)
        self.assertEqual(payload["total_n"], 730)
        self.assertEqual(payload["dropout_rate"], 0.1)

    def test_survival_json(self):
        proc = self.run_cli(
            "survival-logrank-schoenfeld", "--hazard-ratio", "0.5",
            "--event-rate", "0.7", "--json",
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        payload = json.loads(proc.stdout)
        self.assertEqual(payload["total_n"], 94)
        self.assertAlmostEqual(payload["events_required"], 65.345658848, places=6)

    def test_cluster_json(self):
        proc = self.run_cli(
            "cluster-rct-adjustment", "--n-per-group", "100",
            "--cluster-size", "20", "--icc", "0.05", "--json",
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        payload = json.loads(proc.stdout)
        self.assertEqual(payload["total_clusters"], 20)
        self.assertEqual(payload["total_n"], 400)

    def test_run_json_for_precision_only_method(self):
        proc = self.run_cli(
            "run", "single_proportion_ci",
            "--params", '{"p": 0.5, "precision": 0.05}', "--json",
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(json.loads(proc.stdout)["total_n"], 385)

    def test_run_accepts_hyphenated_method_and_cluster(self):
        proc = self.run_cli(
            "run", "two-proportions",
            "--params", '{"p1": 0.35, "p2": 0.25}', "--json",
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(json.loads(proc.stdout)["total_n"], 658)

        proc = self.run_cli(
            "run", "cluster-rct-adjustment",
            "--params", '{"n_per_group": 100, "cluster_size": 20, "icc": 0.05}',
            "--json",
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(json.loads(proc.stdout)["total_n"], 400)

    def test_invalid_input_exit_code(self):
        proc = self.run_cli("two-means", "--mean-diff", "5", "--sd", "10",
                            "--alpha", "0")
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("alpha", proc.stderr)

    def test_invalid_method_input_exit_code(self):
        proc = self.run_cli("two-proportions", "--p1", "1.2", "--p2", "0.2")
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("p1", proc.stderr)


class TestLinks(unittest.TestCase):
    URL_RE = re.compile(
        r"https?://(?:global\.)?jikeyan\.cn(/[^\s\)\]\"'<>,]*)"
    )

    @classmethod
    def setUpClass(cls):
        cls.manifest = {
            line.strip()
            for line in MANIFEST.read_text(encoding="utf-8").splitlines()
            if line.strip() and not line.startswith("#")
        }

    def repo_text_files(self):
        suffixes = {".py", ".md", ".toml", ".cff", ".yml", ".yaml", ".R", ".txt"}
        excluded = {
            MANIFEST,
            ROOT / "tests" / "test_sample_size.py",
        }
        for path in ROOT.rglob("*"):
            if not path.is_file() or path in excluded:
                continue
            if ".git" in path.parts or "private" in path.parts:
                continue
            if path.suffix in suffixes:
                yield path

    def test_site_paths_are_in_manifest(self):
        for key, path in SITE_PATHS.items():
            with self.subTest(key=key):
                self.assertIn(path, self.manifest)

    def test_every_repo_url_is_sitemap_verified(self):
        seen = set()
        for path in self.repo_text_files():
            text = path.read_text(encoding="utf-8", errors="ignore")
            for match in self.URL_RE.finditer(text):
                url_path = match.group(1).split("?")[0].split("#")[0]
                seen.add(url_path)
                self.assertIn(
                    url_path, self.manifest,
                    f"unverified jikeyan URL {url_path!r} in {path.relative_to(ROOT)}",
                )
        self.assertGreaterEqual(len(seen), 15)

    def test_manifest_matches_real_sitemap_when_available(self):
        if not DIST.exists():
            self.skipTest("local Astro build not available; static manifest used")
        real = set()
        for sitemap in sorted(DIST.glob("sitemap-*.xml")):
            text = sitemap.read_text(encoding="utf-8", errors="ignore")
            for loc in re.findall(r"<loc>([^<]+)</loc>", text):
                if loc.startswith(MAIN_SITE):
                    real.add(loc[len(MAIN_SITE):])
        self.assertGreater(len(real), 60_000)
        missing = sorted(self.manifest - real)
        self.assertEqual(missing, [], f"manifest paths absent from sitemap: {missing}")

    def test_global_paths_mirror_main_paths(self):
        # global.jikeyan.cn is a Caddy mirror of the same Astro build, so every
        # verified main-site path must be usable verbatim on the mirror.
        for key, path in SITE_PATHS.items():
            with self.subTest(key=key):
                self.assertTrue(path.startswith("/"))
                self.assertEqual(GLOBAL_SITE + path, GLOBAL_SITE + SITE_PATHS[key])
        self.assertEqual(
            GLOBAL_SITE + SITE_PATHS["two_means"],
            "https://global.jikeyan.cn/calculators/two-means/",
        )


class TestCompliance(unittest.TestCase):
    """Repository publishing red lines: zero hits expected."""

    FORBIDDEN = [
        r"\bJCR\b",
        r"中科院分区",
        r"期刊分区",
        r"\bZotero\b",
        r"sci-?hub",
        r"impact\s+factor",
        r"\b(?:salary|wage|payroll)\b",
        r"工资|薪资",
        r"医院官方",
        r"official\s+(?:hospital\s+)?endorsement",
        r"paywall\s+bypass|付费墙绕过",
        r"诊断建议",
        r"patient\s+health\s+information",
        r"\bPHI\b",
    ]

    def test_no_forbidden_claims(self):
        patterns = [re.compile(p, re.IGNORECASE) for p in self.FORBIDDEN]
        suffixes = {".py", ".md", ".toml", ".cff", ".yml", ".yaml", ".R", ".txt"}
        excluded = {MANIFEST, ROOT / "tests" / "test_sample_size.py"}
        hits = []
        for path in ROOT.rglob("*"):
            if not path.is_file() or path in excluded:
                continue
            if ".git" in path.parts or "private" in path.parts:
                continue
            if path.suffix not in suffixes:
                continue
            for lineno, line in enumerate(
                path.read_text(encoding="utf-8", errors="ignore").splitlines(), 1
            ):
                for pattern in patterns:
                    if pattern.search(line):
                        hits.append(f"{path.relative_to(ROOT)}:{lineno}: {line.strip()}")
        self.assertEqual(hits, [], "compliance red-line hits:\n" + "\n".join(hits))


if __name__ == "__main__":
    unittest.main(verbosity=2)
