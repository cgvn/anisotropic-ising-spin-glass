import importlib.util
import pathlib
import tempfile
import unittest

import numpy as np


ROOT = pathlib.Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "inverse_rg_experiment",
    ROOT / "experiments" / "inverse_rg" / "experiment.py",
)
EXPERIMENT = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(EXPERIMENT)


class InverseRGExperimentTests(unittest.TestCase):
    def test_block_topologies_expand_to_27_labeled_bonds(self):
        expected = {
            "Pxy": {"xy": 15, "z": 12},
            "Pz": {"xy": 16, "z": 11},
        }
        for topology, counts in expected.items():
            with self.subTest(topology=topology):
                kinds = [
                    name.split("_")[0]
                    for name in EXPERIMENT.block_input_layout(topology)
                ]
                self.assertEqual(len(kinds), 27)
                self.assertEqual(kinds.count("xy"), counts["xy"])
                self.assertEqual(kinds.count("z"), counts["z"])

    def test_exact_block_retains_all_intermediate_couplings(self):
        output, intermediates = EXPERIMENT.evaluate_block(
            "Pxy", np.linspace(-1.0, 1.0, 27)
        )
        self.assertTrue(np.isfinite(output))
        self.assertEqual(len(intermediates), 26)
        self.assertEqual(intermediates[-1]["effective_coupling"], output)

    def test_block_map_isotropic_limit_matches_between_directions(self):
        values = np.full(27, 0.73)
        np.testing.assert_allclose(
            EXPERIMENT.block_output("Pxy", values),
            EXPERIMENT.block_output("Pz", values),
            rtol=1e-12,
            atol=1e-12,
        )

    def test_block_jacobian_and_move_pair_collision(self):
        values = np.linspace(-1.0, 1.0, 27)
        for topology in ("Pxy", "Pz"):
            with self.subTest(topology=topology):
                jacobian = EXPERIMENT.block_jacobian(topology, values)
                self.assertEqual(jacobian.shape, (1, 27))
                changed = values.copy()
                changed[0] += 0.125
                changed[1] -= 0.125
                self.assertNotEqual(float(np.linalg.norm(changed - values)), 0.0)
                self.assertAlmostEqual(
                    EXPERIMENT.block_output(topology, values),
                    EXPERIMENT.block_output(topology, changed),
                    places=12,
                )

    def test_traced_distribution_step_replays_saved_pairings_exactly(self):
        rng = np.random.default_rng(99)
        xy = rng.normal(size=12)
        z = rng.normal(size=12)
        output, plan = EXPERIMENT._apply_traced_transform(
            EXPERIMENT._pxy_topology, xy, z, rng=np.random.default_rng(7)
        )
        replay, replayed_plan = EXPERIMENT._apply_traced_transform(
            EXPERIMENT._pxy_topology, xy, z, pairings=plan
        )
        np.testing.assert_array_equal(output, replay)
        self.assertEqual(len(plan), EXPERIMENT.EXPECTED_OPERATION_COUNTS["Pxy"])
        self.assertEqual(len(replayed_plan), len(plan))

    def test_smoke_run_writes_reproducible_trajectory_artifacts(self):
        with tempfile.TemporaryDirectory() as temporary:
            report_path = EXPERIMENT.run_experiment(
                temporary,
                sample_size=8,
                realizations=1,
                steps=2,
                seed=123,
                bins=(4,),
                depths=(1, 2),
                inverse_starts=1,
            )
            self.assertTrue(report_path.is_file())
            import json

            report = json.loads(report_path.read_text(encoding="utf-8"))
            self.assertEqual(len(report["results"]), len(EXPERIMENT.DEFAULT_CASES))
            arrays_path = pathlib.Path(temporary) / report["results"][0][
                "trajectory_arrays"
            ]
            with np.load(arrays_path) as data:
                self.assertEqual(data["raw_xy"].shape, (3, 8))
                self.assertEqual(data["normalized_xy"].shape, (3, 8))
                self.assertEqual(data["pairings_xy"].shape, (2, 12, 2, 8))
                self.assertEqual(data["pairings_z"].shape, (2, 9, 2, 8))
                expected_xy = data["raw_xy"].copy()
                expected_z = data["raw_z"].copy()
            replayed_xy, replayed_z = EXPERIMENT.replay_saved_trajectory(
                arrays_path
            )
            np.testing.assert_array_equal(np.asarray(replayed_xy), expected_xy)
            np.testing.assert_array_equal(np.asarray(replayed_z), expected_z)
            sensitivity = report["results"][0]["trajectory_sensitivity"]
            self.assertEqual(
                len(sensitivity[0]["normalized_fixed_grid_histogram_tv"]), 6
            )
            diagnostics = report["results"][0]["numeric_diagnostics"]
            self.assertEqual(len(diagnostics), 2 * (2 + 1))
            collisions = report["results"][0]["initial_representation_collisions"]
            self.assertGreater(
                collisions["Pxy"]["scale_collision"]["raw_input_l2_difference"],
                0.0,
            )
            self.assertEqual(
                collisions["Pxy"]["sample_order_collision"][
                    "histogram_values_equal"
                ],
                True,
            )
            self.assertTrue(
                (pathlib.Path(temporary) / report["results"][0]["histogram_csv"]).is_file()
            )


if __name__ == "__main__":
    unittest.main()
