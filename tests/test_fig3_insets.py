import pathlib
import sys
import unittest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "examples"))

from recreate_fig3_top_insets import PANELS, ZERO_TEMPERATURE_KXY, build_rulers


class Fig3InsetRulerTests(unittest.TestCase):
    def test_rulers_include_zero_temperature_and_span_full_inset_range(self):
        for panel in PANELS.values():
            with self.subTest(panel=panel.key):
                rulers = build_rulers(panel)
                self.assertEqual(len(rulers), 11)
                self.assertEqual(rulers[0].label, "R0")
                self.assertEqual(rulers[0].paper_inverse_kxy, 0.0)
                self.assertAlmostEqual(
                    rulers[0].inverse_kxy, 1.0 / ZERO_TEMPERATURE_KXY
                )
                self.assertEqual(rulers[0].kxy, ZERO_TEMPERATURE_KXY)
                self.assertEqual(rulers[0].kz, ZERO_TEMPERATURE_KXY / 2.0)
                self.assertAlmostEqual(
                    rulers[1].inverse_kxy, panel.max_inverse_kxy / 10.0
                )
                self.assertAlmostEqual(
                    rulers[-1].inverse_kxy, panel.max_inverse_kxy
                )

    def test_ruler_paper_reference_values_match_each_ruler(self):
        for panel in PANELS.values():
            with self.subTest(panel=panel.key):
                rulers = build_rulers(panel)
                self.assertEqual(
                    [ruler.paper_p for ruler in rulers], list(panel.paper_p)
                )
                for ruler in rulers[1:]:
                    self.assertAlmostEqual(ruler.kz, ruler.kxy / 2.0)


if __name__ == "__main__":
    unittest.main()
