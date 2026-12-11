import math
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "analysis"))
from electronics_response import CRRC, ELECTRON_FC, Sampling, TabulatedResponse, TemplateFit, TimeGrid
from electronics_response import cfd, joint_waveform, phase_schedule, proxy_charge, shape_charge
from iteration1_electronics import summarize_timing


class ElectronicsTest(unittest.TestCase):
    def setUp(self):
        self.grid = TimeGrid()
        self.time = self.grid.time_ns
        self.response = CRRC(50.0)
        self.kernel = self.response(self.time - self.time[0])

    def charge(self, arrivals):
        return proxy_charge(self.grid.counts(arrivals))

    def test_charge_conservation_and_uncovered_input(self):
        arrivals = [-50.0, -49.875, 0.0, 0.0, 0.125, 8.6, 800.0]
        counts = self.grid.counts(arrivals)
        self.assertEqual(counts[0], 1)
        self.assertEqual(counts[1], 1)
        self.assertEqual(counts[-1], 1)
        q = proxy_charge(counts)
        self.assertAlmostEqual(q.sum(), -len(arrivals) * ELECTRON_FC, places=15)
        self.assertAlmostEqual((q / self.grid.step_ns).sum() * self.grid.step_ns, q.sum(), places=15)
        for invalid in ([-51.0], [801.0], [math.nan]):
            with self.assertRaises(ValueError):
                self.grid.counts(invalid)

    def test_single_impulse_causality_and_exact_discrete_response(self):
        t0 = 7.0
        wave = shape_charge(self.charge([t0]), self.kernel)
        self.assertTrue(np.all(wave[self.time <= t0] == 0))
        np.testing.assert_allclose(wave, ELECTRON_FC * self.response(self.time - t0), atol=1e-17)
        np.testing.assert_array_equal(-wave, shape_charge(self.charge([t0]), self.kernel, -1))

    def test_peak_and_rising_cfd(self):
        t0 = 7.0
        for tau in (10.0, 25.0, 50.0, 100.0):
            kernel = CRRC(tau)(self.time - self.time[0])
            for polarity in (-1, 1):
                wave = shape_charge(self.charge([t0]), kernel, polarity)
                result = cfd(self.time, wave, 0.2, polarity)
                self.assertEqual(result.status, "ok")
                self.assertEqual(result.peak_ns, t0 + tau)
                self.assertAlmostEqual(result.peak_norm, ELECTRON_FC, places=15)
                self.assertLess(result.time_ns, result.peak_ns)
                self.assertAlmostEqual(float(CRRC(tau)(result.time_ns - t0)), .2, delta=.0005)
        self.assertEqual(cfd(np.arange(3), np.array([0.0, 1.0, 2.0])).status, "peak_clipped")
        self.assertEqual(cfd(np.arange(3), np.array([1.0, 2.0, 1.0])).status, "left_censored")
        first_crossing = cfd(np.arange(6), np.array([0.0, 1.0, 0.0, 2.0, 4.0, 0.0]))
        self.assertAlmostEqual(first_crossing.time_ns, .8)

    def test_multiple_pulse_linearity_current_and_charge_conventions(self):
        q1, q2 = self.charge([0, 0, 15.5]), self.charge([2, 8.5, 20.5])
        combined = shape_charge(q1 + q2, self.kernel)
        np.testing.assert_allclose(combined, shape_charge(q1, self.kernel) + shape_charge(q2, self.kernel),
                                   rtol=1e-14, atol=1e-18)
        current = (q1 + q2) / self.grid.step_ns
        from_current = -np.convolve(current, self.kernel)[:len(current)] * self.grid.step_ns
        np.testing.assert_allclose(combined, from_current, rtol=1e-14, atol=1e-18)

    def test_timestep_convergence_to_exact_arrival_convolution(self):
        arrivals = np.array([1.13, 7.07, 27.43])
        evaluation = np.arange(0.0, 250.0)
        reference = ELECTRON_FC * self.response(evaluation[:, None] - arrivals).sum(axis=1)
        errors = []
        for step in (1.0, .5, .25, .125, .0625):
            grid = TimeGrid(-50.0, 400.0, step)
            t = grid.time_ns
            q = proxy_charge(grid.counts(arrivals))
            wave = shape_charge(q, self.response(t - t[0]))
            errors.append(np.linalg.norm(np.interp(evaluation, t, wave) - reference))
        self.assertLess(errors[-1], errors[0] / 3)
        self.assertLess(errors[-1], errors[1])

    def test_joint_response_time_is_extracted_from_summed_waveform(self):
        qa, qb = self.charge([1.0]), self.charge([21.0] * 5)
        wa, wb = (shape_charge(q, self.kernel) for q in (qa, qb))
        q, wave = joint_waveform(qa, qb, wa, wb)
        self.assertAlmostEqual(q.sum(), -6 * ELECTRON_FC, places=15)
        np.testing.assert_allclose(wave, shape_charge(q, self.kernel), atol=1e-18)
        a, b, joint = (cfd(self.time, w).time_ns for w in (wa, wb, wave))
        self.assertGreater(abs(joint - min(a, b)), 1.0)
        self.assertGreater(abs(joint - (a + b) / 2.0), 1.0)

    def test_single_side_without_signal(self):
        qa, qb = self.charge([]), self.charge([21.0, 25.0])
        wa, wb = (shape_charge(q, self.kernel) for q in (qa, qb))
        _, wave = joint_waveform(qa, qb, wa, wb)
        np.testing.assert_array_equal(wave, wb)
        self.assertEqual(cfd(self.time, wa).status, "no_signal")
        self.assertEqual(cfd(self.time, wave), cfd(self.time, wb))

    def test_zero_collection_retained_in_efficiency_and_valid_sets(self):
        q = self.charge([])
        wave = shape_charge(q, self.kernel)
        self.assertEqual(q.sum(), 0.0)
        self.assertEqual(cfd(self.time, wave).status, "no_signal")
        self.assertTrue(math.isnan(cfd(self.time, wave).time_ns))
        ticks = Sampling().times(0)
        self.assertEqual(TemplateFit(ticks, self.response, -50).fit(np.zeros(len(ticks))).status, "no_signal")
        zeros = {"event": 0, "scope": "AB_A", "cfd_valid": 0, "fit_valid": 0, "n_collected": 0,
                 "common_complete": 1, "all_times_valid": 0, "common_valid_all_scopes": 0, "common_valid_scan": 0,
                 "cfd_status": "no_signal", "fit_status": "no_signal", "first_anode_ns": math.nan,
                 "charge_centroid_ns": math.nan, "cfd_ns": math.nan, "fit_t0_ns": math.nan}
        hit = dict(zeros, event=2, n_collected=2, cfd_valid=1, cfd_status="ok",
                   first_anode_ns=3., charge_centroid_ns=4., cfd_ns=8., fit_status="search_boundary")
        stats = summarize_timing([zeros, hit], 0, 42)
        self.assertEqual(stats["common_efficiency"]["cfd"]["denominator"], 2)
        self.assertEqual(stats["common_efficiency"]["template_fit"]["estimate"], 0.0)
        self.assertEqual(stats["common_native"]["cfd_ns"]["event_ids"], [2])
        self.assertIsNone(stats["common_all_times_valid_in_scope"]["cfd_ns"]["mean"])

    def test_ideal_template_varying_phase_amplitude_and_sampling(self):
        for tau in (10., 25., 50., 100.):
            response = CRRC(tau)
            for config in (Sampling(), Sampling(12.5, 12, -20), Sampling(25, 6, -20)):
                for phase in (0., config.period_ns / 3, .95 * config.period_ns):
                    ticks = config.times(phase)
                    fit = TemplateFit(ticks, response, -50)
                    for amplitude, polarity in ((.003, -1), (0.2, 1), (50.0, 1)):
                        t0, pedestal = 5.123, 0.01
                        samples = pedestal + polarity * amplitude * response(ticks - t0)
                        result = fit.fit(samples, polarity)
                        self.assertEqual(result.status, "ok", (tau, config, phase, result))
                        self.assertAlmostEqual(result.t0_ns, t0, delta=2e-5)
                        self.assertAlmostEqual(result.amplitude_norm, amplitude, delta=amplitude * 2e-6)
                        self.assertAlmostEqual(result.pedestal_norm, pedestal, delta=1e-6)
        sparse = Sampling(points=3).times(0)
        self.assertEqual(TemplateFit(sparse, self.response, -80).fit(np.array([0., 0., 1.])).status,
                         "insufficient_samples")

    def test_phase_is_deterministic_and_shared_by_event(self):
        x = phase_schedule("random", 25, 0, 5, 42, 3)
        self.assertEqual(x, phase_schedule("random", 25, 0, 5, 42, 3))
        self.assertNotEqual(x, phase_schedule("random", 25, 0, 5, 42, 4))
        np.testing.assert_array_equal(phase_schedule("scan", 25, 0, 4, 42, 0), [0., 6.25, 12.5, 18.75])
        with self.assertRaises(ValueError):
            Sampling().times(25)

    def test_tabulated_response_adapter(self):
        response = TabulatedResponse([0, 10, 40, 80], [0, 2, 1, 0])
        np.testing.assert_allclose(response([-1, 0, 5, 10, 40, 80, 81]), [0, 0, .5, 1, .5, 0, 0])
        with self.assertRaises(ValueError):
            TabulatedResponse([0, 10, 10], [0, 1, 0])


if __name__ == "__main__":
    unittest.main()
