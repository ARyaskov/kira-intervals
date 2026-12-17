import hashlib
from pathlib import Path
import random
import sys
import tempfile
import unittest

from matrix import CASES, Phase, check_outputs, digest, fixture, measure, summarize


class MatrixTests(unittest.TestCase):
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

    def test_tail_percentile_requires_twenty_observations(self):
        series = [{"wall_ms": n, "workers_created": 4} for n in range(1, 21)]
        self.assertNotIn("p95", summarize(series[:-1])["wall_ms"])
        self.assertEqual(summarize(series)["wall_ms"], {
            "count": 20, "median": 10.5, "p95": 19,
        })


if __name__ == "__main__":
    unittest.main()
