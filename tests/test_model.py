import unittest

import numpy as np

from kinetic_voltmeter.model import (
    ModelParameters,
    cumulative_electrical_quantities,
    effective_cor,
    full_conversion_charge,
    phase_volumes,
    phase_weights,
    zinc_oxide_front,
)


class ElectricalIntegrationTests(unittest.TestCase):
    def test_constant_signal_has_exact_integral(self):
        time = np.array([0.0, 1.0, 2.0, 3.0])
        voltage = np.full_like(time, 1.5)
        current = np.full_like(time, 2.0)
        charge, energy = cumulative_electrical_quantities(time, voltage, current)
        np.testing.assert_allclose(charge, [0.0, 2.0, 4.0, 6.0])
        np.testing.assert_allclose(energy, [0.0, 3.0, 6.0, 9.0])

    def test_time_must_increase(self):
        with self.assertRaises(ValueError):
            cumulative_electrical_quantities([0, 1, 1], [1, 1, 1], [1, 1, 1])


class ContinuumModelTests(unittest.TestCase):
    def setUp(self):
        self.params = ModelParameters()

    def test_full_conversion_charge_matches_project_scale(self):
        self.assertAlmostEqual(full_conversion_charge(self.params), 8772.203544, places=5)

    def test_front_reaches_geometric_limit(self):
        q_full = full_conversion_charge(self.params)
        front = zinc_oxide_front([0.0, q_full], self.params)
        np.testing.assert_allclose(front, [0.0, self.params.maximum_front_m], atol=1e-14)

    def test_front_is_clipped_outside_physical_charge_range(self):
        q_full = full_conversion_charge(self.params)
        front = zinc_oxide_front([-100.0, 2.0 * q_full], self.params)
        np.testing.assert_allclose(front, [0.0, self.params.maximum_front_m], atol=1e-14)

    def test_phase_volume_is_conserved(self):
        front = np.linspace(0.0, self.params.maximum_front_m, 50)
        zinc_oxide, gel = phase_volumes(front, self.params)
        expected = np.pi * self.params.effective_length_m * (
            self.params.outer_radius_m**2 - self.params.collector_radius_m**2
        )
        np.testing.assert_allclose(zinc_oxide + gel, expected, rtol=1e-13)

    def test_phase_weights_sum_to_one(self):
        q = np.linspace(0.0, full_conversion_charge(self.params), 100)
        weights = phase_weights(zinc_oxide_front(q, self.params), self.params)
        np.testing.assert_allclose(weights[0] + weights[1], 1.0, atol=1e-14)

    def test_cor_has_calibrated_endpoints(self):
        q_full = full_conversion_charge(self.params)
        cor = effective_cor([0.0, q_full], self.params)
        np.testing.assert_allclose(cor, [self.params.initial_cor, self.params.converted_cor], atol=1e-14)

    def test_cor_is_monotonic_for_default_parameters(self):
        q = np.linspace(0.0, full_conversion_charge(self.params), 200)
        self.assertTrue(np.all(np.diff(effective_cor(q, self.params)) >= 0.0))

    def test_invalid_geometry_is_rejected(self):
        params = ModelParameters(collector_radius_m=0.005)
        with self.assertRaises(ValueError):
            full_conversion_charge(params)


if __name__ == "__main__":
    unittest.main()
