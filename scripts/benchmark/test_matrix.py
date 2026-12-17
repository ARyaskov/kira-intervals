import hashlib
from pathlib import Path
import random
import sys
import tempfile
import unittest

import extended_fixtures
from matrix import regressions, CASES, Phase, bootstrap_change, check_outputs, digest, fixture, measure, summarize, write_row


class MatrixTests(unittest.TestCase):
    def test_regressions_require_matched_samples_and_both_thresholds(self):
        def phase(before, after, bound):
            return {"summary": {k: {"wall_ms": {"median": v}} for k, v in
                                (("baseline", before), ("candidate", after))},
                    "bootstrap_median_change": {"lower_pct": bound}}
        phases = {"noise": phase(20, 25, -1), "tiny": phase(0.2, 0.3, 30),
                  "slower": phase(10, 13, 12), "faster": phase(10, 5, -50)}
        report = {"cases": {"test": {"phases": phases}}}
        errors = regressions(report, 10, 1)
        self.assertEqual(len(errors), 1)
        self.assertIn("test/slower", errors[0])
        phases["slower"]["bootstrap_median_change"] = None
        with self.assertRaises(ValueError):
            regressions(report, 10, 1)

    def test_case_generation_is_deterministic(self):
        for case in CASES:
            observations = []
            for _ in range(2):
                with tempfile.TemporaryDirectory() as tmp:
                    root = Path(tmp)
                    phases = fixture(root, case, 32, 11, random.Random(257), "2M")
                    observations.append((phases, {
                        p.name: digest(p) for p in root.iterdir()
                    }))
            self.assertTrue(observations[0][0], case)
            self.assertEqual(*observations, msg=case)

    def test_metrics_include_full_stdout_and_optional_stats(self):
        source = (
            "import sys; "
            "sys.stdout.buffer.write(b'first\x00last'); "
            "print('spill_bytes=57 workers_created=4 batch_query_ms=2.5', file=sys.stderr)"
        )
        # Escape the NUL in the Python source passed to the child.
        source = source.replace("\x00", "\\x00")
        phase = Phase("probe", ("-c", source), 1)
        with tempfile.TemporaryDirectory() as tmp:
            sample = measure(Path(sys.executable), phase, "unused", Path(tmp), 1, None)
        stdout = b"first\x00last"
        self.assertEqual(sample["stdout_bytes"], len(stdout))
        self.assertEqual(sample["stdout_sha256"], hashlib.sha256(stdout).hexdigest())
        self.assertEqual(sample["spill_bytes"], 57)
        self.assertEqual(sample["workers_created"], 4)
        self.assertEqual(sample["batch_query_ms"], 2.5)
        self.assertNotIn("index_open_ms", sample)
        check_outputs("probe", "probe", {"before": [sample], "after": [sample]})
        with self.assertRaisesRegex(RuntimeError, "stdout differs"):
            check_outputs("probe", "probe", {
                "before": [sample], "after": [{**sample, "stdout_sha256": "wrong"}],
            })

    def test_extended_workload_preserves_new_path_opt_in_and_ties(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            phases = extended_fixtures.fixture(
                root, "sectioned-index", 32, 11, random.Random(257), Phase, write_row
            )
            self.assertEqual([p.name for p in phases], ["build", "open_and_validate", "one_section_query"])
            self.assertEqual((root / "queries").read_text().count("\n"), 12)
            phases = extended_fixtures.fixture(
                root, "sectioned-index", 32, 11, random.Random(257), Phase, write_row,
                new_paths=True,
            )
            self.assertEqual([p.name for p in phases[-2:]], ["batch_queries", "bounded_build"])
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            phases = extended_fixtures.fixture(
                root, "dense-sorted", 32, 11, random.Random(257), Phase, write_row
            )
            self.assertEqual(len(phases), 3)
            self.assertTrue(all("-sorted" in p.args for p in phases))
            for name in ("a.bed", "b.bed"):
                self.assertEqual(len((root / name).read_text().splitlines()), 32)

    def test_bootstrap_requires_twenty_pairs(self):
        old = [{"wall_ms": 10}] * 20
        new = [{"wall_ms": 5}] * 20
        rng = random.Random(257)
        self.assertIsNone(bootstrap_change({"baseline": old[:19], "candidate": new[:19]}, rng))
        self.assertEqual(bootstrap_change({"baseline": old, "candidate": new}, rng), {
            "samples": 1000, "lower_pct": -50.0, "upper_pct": -50.0,
        })

    def test_tail_percentile_requires_twenty_observations(self):
        series = [{"wall_ms": n, "workers_created": 4} for n in range(1, 21)]
        self.assertNotIn("p95", summarize(series[:-1])["wall_ms"])
        self.assertEqual(summarize(series)["wall_ms"], {
            "count": 20, "median": 10.5, "p95": 19,
        })


if __name__ == "__main__":
    unittest.main()
