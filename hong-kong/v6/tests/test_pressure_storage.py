"""Analytical and conservation checks of the isolated lumped research model."""
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from pressure_storage import (advance, simulate, equal_head_exact, transient_refinement,
                              STORAGE_AREA, TOTAL_BALANCE_TOLERANCE)
from head_reference import manning_flow, LENGTH


class PressureStorageTests(unittest.TestCase):
    def test_equilibrium_forward_reverse_and_zero_flow(self):
        for left, right in ((2.2, 1.8), (1.4, 1.8), (1.8, 1.8)):
            head = (left + right) / 2
            row = advance(head, left, right, 2)
            self.assertAlmostEqual(row['headM'], head)
            self.assertAlmostEqual(row['leftFlowCms'], manning_flow(left - right))
            self.assertAlmostEqual(row['rightFlowCms'], manning_flow(left - right))

    def test_implicit_step_obeys_storage_balance_without_repair(self):
        old_head, dt = 1.5, 0.1
        row = advance(old_head, 2.2, 1.8, dt)
        direct_storage = STORAGE_AREA * (row['headM'] - old_head)
        transfers = dt * (row['leftFlowCms'] - row['rightFlowCms'])
        self.assertAlmostEqual(direct_storage, transfers, places=12)
        self.assertAlmostEqual(row['storageM3'], STORAGE_AREA * (row['headM'] - 1), places=12)
        self.assertGreater(row['rightFlowCms'] * -1, 0, 'Both boundaries initially feed the low junction')

    def test_monotone_approach_and_large_step_boundedness(self):
        for initial in (1.4, 2.8):
            for dt in (0.5, 2, 1000):
                with self.subTest(initial=initial, dt=dt):
                    head = initial
                    for _ in range(10):
                        row = advance(head, 2.2, 1.8, dt)
                        self.assertGreaterEqual(row['headM'], min(head, 2))
                        self.assertLessEqual(row['headM'], max(head, 2))
                        head = row['headM']

    def test_accumulated_ledger_and_analytical_limit(self):
        for left in (1.4, 1.8, 2.2):
            result, rows = simulate(left, 1.8, 2)
            self.assertTrue(result['allChecksPassed'], result)
            change = STORAGE_AREA * (rows[-1]['headM'] - 1.5)
            net_transfer = math.fsum(2 * (row['leftFlowCms'] - row['rightFlowCms']) for row in rows)
            self.assertLessEqual(abs(change - net_transfer), TOTAL_BALANCE_TOLERANCE)

    def test_larger_storage_slows_the_same_head_change(self):
        small = advance(1.5, 2.2, 1.8, 1, area=1)
        large = advance(1.5, 2.2, 1.8, 1, area=10)
        self.assertLess(large['headM'], small['headM'])

    def test_closed_form_initial_half_arrival_and_equilibrium(self):
        for initial in (1.5, 2.1):
            arrival = STORAGE_AREA * math.sqrt(abs(initial - 1.8)) / manning_flow(1, length=LENGTH / 2)
            self.assertAlmostEqual(equal_head_exact(initial, 1.8, 0), initial)
            self.assertAlmostEqual(equal_head_exact(initial, 1.8, arrival / 2), 1.8 + (initial - 1.8) / 4)
            self.assertEqual(equal_head_exact(initial, 1.8, arrival * 2), 1.8)
        with self.assertRaises(ValueError):
            equal_head_exact(1.5, 1.8, -1)

    def test_transient_refinement_reduces_error_against_closed_form(self):
        rows = transient_refinement()
        self.assertTrue(all(row['finerErrorDecreased'] for row in rows))
        for initial in (1.5, 2.1):
            errors = [row['absoluteHeadErrorM'] for row in rows if row['initialHeadM'] == initial]
            self.assertTrue(all(a > b > 0 for a, b in zip(errors, errors[1:])))

    def test_invalid_controls_and_horizons_are_rejected(self):
        for arguments in ((1.3, 2.2, 1.8, 1), (1.5, float('nan'), 1.8, 1),
                          (1.5, 2.2, 1.8, 0), (1.5, 2.2, 1.8, math.inf)):
            with self.subTest(arguments=arguments), self.assertRaises(ValueError):
                advance(*arguments)
        with self.assertRaises(ValueError):
            advance(1.5, 2.2, 1.8, 1, area=-1)
        with self.assertRaises(ValueError):
            simulate(2.2, 1.8, 0.35)


if __name__ == '__main__':
    unittest.main()
