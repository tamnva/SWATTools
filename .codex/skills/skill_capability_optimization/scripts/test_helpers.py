"""Regression checks for project workflow helpers; no study files or runs required."""
from __future__ import annotations

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

from review import recent, review
from validate import validate
from SWATTools.run_model.calibration_checks import daily_mean, limits, progress, score_daily


class CloseoutTests(unittest.TestCase):
    def test_context_size(self):
        script = Path(__file__).with_name("context_size.py")
        with tempfile.TemporaryDirectory() as folder:
            source = Path(folder) / "sample file.md"
            source.write_bytes(b"\xef\xbb\xbfone\r\ntwo\n")
            result = subprocess.run([sys.executable, str(script), str(source), str(source)],
                                    capture_output=True, text=True, check=True)
            self.assertEqual(result.stdout.splitlines()[1].split()[:3], ["8", "2", "2"])
            self.assertEqual(result.stdout.splitlines()[-1].split()[:3], ["16", "4", "4"])
            self.assertNotIn("one\ntwo", result.stdout)
            missing = subprocess.run([sys.executable, str(script), str(source.with_name("absent.md"))],
                                     capture_output=True, text=True)
            self.assertNotEqual(missing.returncode, 0)
            self.assertIn("absent.md", missing.stderr)

    def test_run_status(self):
        script = Path(__file__).resolve().parents[2] / "skill_compile_swat/scripts/run_status.py"
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            output = root / "flow_worker_1.csv"
            manifest = {"completed": True, "n_workers": 1, "n_parameter_sets": 1,
                        "output_files": [str(output)], "observed_filenames": ["flow.csv"],
                        "evaluation_period": ["2024-01-01", "2024-01-01"]}

            def check():
                (root / "run_manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
                return subprocess.run([sys.executable, str(script), folder], capture_output=True, text=True)

            self.assertNotEqual(check().returncode, 0)
            output.write_text("date,value,parameterset\n")
            self.assertNotEqual(check().returncode, 0)
            output.write_text("date,value,parameterset\n2024-01-01,1,1\n")
            result = check()
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("outputs=1", result.stdout)
            manifest["completed"] = False
            self.assertNotEqual(check().returncode, 0)

    def test_lookup_and_retries(self):
        with tempfile.TemporaryDirectory() as folder:
            db = Path(folder) / "reviews.sqlite3"
            self.assertEqual(review(db, "dates")["tasks"], 0)
            self.assertFalse(db.exists())
            review(db, "dates", "task-a", "watch", "duplicate date")
            review(db, "dates", "task-a", "applied", "guard tested")
            self.assertEqual(review(db, "dates")["latest"], "applied")
            self.assertEqual(recent(db), [{"pattern": "dates", "tasks": 1}])
            self.assertEqual(review(db, "dates", "task-b", "reuse", "guard worked")["tasks"], 2)

    def test_skill_routing(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            skill = root / ".codex/skills/skill_example/SKILL.md"
            skill.parent.mkdir(parents=True)
            skill.write_text("---\nname: skill_example\ndescription: Check\n---\n")
            (root / "AGENTS.md").write_text("[Research](.codex/research_framework.md)")
            framework = root / ".codex/research_framework.md"
            framework.write_text("[Example](skills/skill_example/SKILL.md)")
            self.assertEqual(validate(root), [])

            framework.write_text("[Missing](missing.md)")
            errors = validate(root)
            self.assertTrue(any("missing.md" in error for error in errors))
            self.assertIn("skill_example: unreachable from AGENTS.md", errors)


class CalibrationTests(unittest.TestCase):
    def test_numeric_calendar_dates(self):
        days = daily_mean(pd.DataFrame({"t": [20240101, 20240102], "n": [2, 4]}), "t", "n")
        self.assertEqual(days.index.strftime("%Y-%m-%d").tolist(), ["2024-01-01", "2024-01-02"])

    def test_partial_days_gaps_and_duplicates(self):
        raw = pd.DataFrame({"t": ["2024-02-28 18:00", "2024-02-28 19:00", "2024-03-01 01:00"],
                            "n": [2, 4, 1]})
        days = daily_mean(raw, "t", "n")
        self.assertEqual(days.n_samples.tolist(), [2, 0, 1])
        self.assertEqual(days.value.iloc[0], 3)
        self.assertTrue(pd.isna(days.value.iloc[1]))
        with self.assertRaises(ValueError):
            daily_mean(pd.concat([raw, raw]), "t", "n")

    def test_masks_and_unrounded_thresholds(self):
        pairs = pd.DataFrame({"date": ["2024-02-28", "2024-02-29", "2024-03-01"],
                              "q": [0, 1, 2], "qs": [0, 1, 2],
                              "n": [None, 0, 2], "ns": [9, 0, 1]})
        def score(limit):
            return score_daily(pairs, "2024-02-28", "2024-03-01",
                               [["q", "qs", "1"], ["n", "ns", limit]])
        result = score("0.5")
        self.assertTrue(result["passed"])
        self.assertEqual(result["targets"]["q"]["days"], 3)
        self.assertEqual(result["targets"]["n"]["days"], 2)
        self.assertFalse(score("0.50000001")["passed"])
        pairs.loc[0, "ns"] = float("nan")
        with self.assertRaises(ValueError):
            score("0.5")
        pairs.loc[1, "date"] = "2024-02-28"
        with self.assertRaisesRegex(ValueError, "dates"):
            score("0.5")

    def test_joint_row_only(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "trials.csv"
            path.write_text("trial,Q,N,status\n1,.9,.4,ok\n2,.79,.9, COMPLETED \n3,1,1,failed \n"
                            "4,,,invalid\n5,1,1,running\n6,1,1,cancelled\n")
            result = progress([path], limits([["Q", ".8"], ["N", ".7"]]))
            self.assertEqual(result["passed"], 0)
            self.assertEqual(result["invalid"], 4)
            self.assertEqual(result["best_joint"]["trial"], "2")
