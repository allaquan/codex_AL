"""Small end-to-end check for the resumable scan workflow."""

import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from cluster.scan import collect, load_config, run_point
from cluster import scan


class ScanSmokeTest(unittest.TestCase):
    def test_partial_checkpoint_resumes_after_failure(self):
        config = {
            "dimension": 1, "size": 4, "W": 1.0, "gamma": 1.0,
            "J": 0.0, "sigma_u": 0.1, "alphas": [1.0], "sigmas": [1.0],
            "models": [{"name": "iid", "q": 0.0, "ell": 0.0}],
            "realizations": 3, "seed": 123, "starting_sites": "all",
            "time_log10_min": 0, "time_log10_max": 1, "time_count": 3,
            "checkpoint_every": 1,
        }
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            config_path = root / "config.json"
            config_path.write_text(json.dumps(config))
            loaded, digest = load_config(config_path)
            output = root / "resumable"
            actual = scan.return_probability
            calls = 0

            def fail_on_second_call(*args):
                nonlocal calls
                calls += 1
                if calls == 2:
                    raise RuntimeError("simulated interruption")
                return actual(*args)

            with patch.object(scan, "return_probability", side_effect=fail_on_second_call):
                with self.assertRaisesRegex(RuntimeError, "simulated interruption"):
                    run_point(loaded, digest, 0, output)

            partial = output / digest / "points" / "p000000.partial.npz"
            with np.load(partial, allow_pickle=False) as saved:
                self.assertEqual(int(saved["completed_reps"]), 1)

            resumed = run_point(loaded, digest, 0, output)
            fresh = run_point(loaded, digest, 0, root / "fresh")
            self.assertFalse(partial.exists())
            with np.load(resumed, allow_pickle=False) as a, np.load(fresh, allow_pickle=False) as b:
                np.testing.assert_allclose(a["samples"], b["samples"])

    def test_one_point_can_be_collected(self):
        config = {
            "dimension": 1,
            "size": 4,
            "W": 1.0,
            "gamma": 1.0,
            "J": 0.0,
            "sigma_u": 0.1,
            "alphas": [1.0],
            "sigmas": [0.0],
            "models": [{"name": "iid", "q": 0.0, "ell": 0.0}],
            "realizations": 1,
            "seed": 123,
            "time_log10_min": 0,
            "time_log10_max": 1,
            "time_count": 3,
        }
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            config_path = root / "config.json"
            config_path.write_text(json.dumps(config))
            loaded, digest = load_config(config_path)

            point_path = run_point(loaded, digest, 0, root / "results")
            self.assertTrue(point_path.is_file())
            result_path = collect(loaded, digest, root / "results")

            with np.load(result_path, allow_pickle=False) as result:
                self.assertEqual(result["samples"].shape, (1, 1, 1, 1))
                self.assertEqual(result["means"].shape, (1, 1, 1))
                self.assertTrue(np.isfinite(result["means"]).all())
                self.assertGreaterEqual(float(result["means"][0, 0, 0]), 0.0)
                self.assertLessEqual(float(result["means"][0, 0, 0]), 1.0)


if __name__ == "__main__":
    unittest.main()
