"""Small end-to-end check for the resumable scan workflow."""

import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

from cluster.scan import collect, load_config, run_point


class ScanSmokeTest(unittest.TestCase):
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
