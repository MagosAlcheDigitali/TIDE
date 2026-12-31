"""Check the analytical limiting case and observed fixed-stage controls."""
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from head_reference import deck, manning_flow, run


class HeadReferenceTests(unittest.TestCase):
    def test_hand_computed_full_circle(self):
        # D=4 gives R=1 and A=4*pi; n=L=deltaH=1.
        self.assertAlmostEqual(manning_flow(1, diameter=4, length=1, roughness=1), 4 * math.pi)

    def test_scaling_zero_and_reversed_pressure_gradient(self):
        q = manning_flow(0.1)
        self.assertEqual(manning_flow(0), 0)
        self.assertAlmostEqual(manning_flow(-0.1), -q)
        self.assertAlmostEqual(manning_flow(0.4), 2 * q)
        self.assertAlmostEqual(manning_flow(0.1, length=40), q / 2)
        self.assertAlmostEqual(manning_flow(0.1, roughness=0.026), q / 2)

    def test_invalid_geometry_and_unsubmerged_controls_are_rejected(self):
        for kwargs in (dict(diameter=0), dict(length=-1), dict(roughness=float("nan"))):
            with self.subTest(parameters=kwargs), self.assertRaises(ValueError):
                manning_flow(0.1, **kwargs)
        for up, down, step in ((1, 1.8, 0.5), (4.1, 1.8, 0.5), (2.2, 1.8, 0), (float("nan"), 1.8, 0.5)):
            with self.subTest(up=up, down=down, step=step), self.assertRaises(ValueError):
                deck(up, down, step)

    def test_real_forward_reverse_and_zero_head_controls(self):
        for up in (1.4, 1.8, 2.2):
            with self.subTest(up=up):
                result, rows, report = run(deck(up, 1.8, 0.5), up, 1.8, 0.5)
                self.assertTrue(result["referenceChecksPassed"])
                self.assertEqual(result["warnings"], 0)
                self.assertAlmostEqual(rows[-1][0], 1980, places=7)
                self.assertEqual(result["requestedEndSeconds"], 1980)
                self.assertAlmostEqual(result["observedEndSeconds"], 1980, places=7)
                self.assertIn("Flow Routing Continuity", report)
                if up == 1.8:
                    self.assertIsNone(result["relativeFlowErrorPercent"])
                    self.assertEqual(result["observedTailMeanFlowCms"], 0)
                else:
                    self.assertGreater(result["observedTailMeanFlowCms"] * (up - 1.8), 0)

    def test_wrong_observed_boundary_is_rejected_and_engine_reused(self):
        code = deck(2.2, 1.8, 0.5)
        with self.assertRaisesRegex(ValueError, "boundary heads differ"):
            run(code, 2.3, 1.8, 0.5)
        result, _, _ = run(code, 2.2, 1.8, 0.5)
        self.assertTrue(result["referenceChecksPassed"])

    def test_full_at_rest_startup_control(self):
        result, _, _ = run(deck(1.9, 1.8, 0.5, "at-rest"), 1.9, 1.8, 0.5)
        self.assertEqual(result["initialState"]["pipeFlowsCms"], [0.0, 0.0])
        self.assertTrue(result["initiallyFull"])
        self.assertTrue(result["referenceChecksPassed"])

    def test_non_si_units_are_rejected_and_engine_reused(self):
        code = deck(2.2, 1.8, 0.5)
        with self.assertRaisesRegex(ValueError, "observed CMS/SI units"):
            run(code.replace("FLOW_UNITS CMS", "FLOW_UNITS CFS"), 2.2, 1.8, 0.5)
        result, _, _ = run(code, 2.2, 1.8, 0.5)
        self.assertTrue(result["referenceChecksPassed"])

    def test_partial_initial_depth_and_continuity_failure_remain_failures(self):
        result, _, _ = run(deck(1.9, 1.8, 0.5, "analytic"), 1.9, 1.8, 0.5)
        self.assertTrue(result["analyticalAgreement"])
        self.assertFalse(result["initiallyFull"])
        self.assertFalse(result["passedContinuity"])
        self.assertFalse(result["referenceChecksPassed"])


if __name__ == "__main__":
    unittest.main()
