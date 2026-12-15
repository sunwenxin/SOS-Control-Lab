"""Regression tests for the SOS cart-pendulum example by GPT Astra.

Run python test_pendulum.py in the experiment directory. The suite does not
write the reference solution, trace or animation. All angles in the dynamics
are in radians; only the input to sim() and the reported errors use degrees.
"""
import json
from pathlib import Path
import unittest

import numpy as np
from numpy.testing import assert_allclose

import pendulum as model
from run import check


ROOT = Path(model.__file__).resolve().parent


class CartPendulumTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report = json.loads((ROOT / "solution.json").read_text(encoding="utf-8"))
        cls.sol = cls.report["solution"].copy()
        for name in ("K", "P", "X", "G", "S"):
            cls.sol[name] = np.asarray(cls.sol[name], dtype=float)

    def test_force_and_moment_balance(self):
        """Independently solve the uneliminated SI equations at nonzero rates."""
        M, m, L, g = model.M, model.m, model.L, model.g
        self.assertEqual(self.report["plant"], dict(M=M, m=m, L=L, g=g))
        nu = np.sqrt(g / L)
        scale = np.array([L, L * nu, 1., nu])
        for state in ([0., 0., 0., 0.], [.2, -.8, .34, 1.7], [-.1, .4, -.46, -1.9]):
            z = np.array(state) / scale
            _, velocity, angle, omega = state
            s3, c2 = angle - angle**3 / 6, 1 - angle**2 / 2
            k0, k1 = self.sol["K"]
            # The controller always uses the cubic approximation, even for
            # the physical plant. Its centrifugal compensation has units N.
            force = M * g * ((k0 + (angle / self.sol["T"])**2 * k1) @ z)
            force -= m * L * omega**2 * s3
            for real in (True, False):
                with self.subTest(state=state, real=real):
                    s, c = (np.sin(angle), np.cos(angle)) if real else (s3, c2)
                    acc, angular_acc = np.linalg.solve(
                        [[M + m, m * L * c], [c, L]],
                        [force + m * L * omega**2 * s, g * s],
                    )
                    rate = model.rhs(0., z, self.sol, real=real) * scale
                    assert_allclose(rate, [velocity, acc, omega, angular_acc],
                                    atol=1e-11, rtol=1e-11)

    def test_stored_certificate(self):
        """Check the recovered Gram identity, force budget and true decay rate."""
        sol = self.sol
        assert_allclose(sol["P"] @ sol["X"], np.eye(4), atol=1e-10)
        for key in ("P", "X", "G", "S"):
            assert_allclose(sol[key], sol[key].T, atol=1e-10)
            self.assertGreater(np.linalg.eigvalsh(sol[key])[0], -1e-7)
        proof = check(sol)
        for key, value in proof.items():
            self.assertAlmostEqual(value, self.report["certificate"][key], delta=1e-8)
        self.assertGreater(proof["Q_lower"], 0.)
        self.assertGreater(proof["true_rate_per_s"], 0.)
        self.assertLessEqual(proof["force_bound_N"], sol["force"] + 1e-6)
        self.assertGreaterEqual(proof["max_rest_angle_deg"], 20.)
        self.assertLess(proof["max_rest_angle_deg"], np.rad2deg(sol["T"]))

    def test_new_design(self):
        """Compare guarantees rather than solver-specific optimal gain entries."""
        sol = model.design()
        proof = check(sol)
        self.assertLess(proof["Gram_residual"], 1e-6)
        self.assertGreater(proof["Q_lower"], 0.)
        self.assertGreater(proof["true_rate_per_s"], 0.)
        self.assertGreaterEqual(proof["max_rest_angle_deg"], 20.)

    def test_nominal_trajectory(self):
        """Keep the book's 20-degree regression independent of CSV regeneration."""
        t, state, force, energy = model.sim(self.sol, deg=20., real=True, end=8.)
        proof = self.report["certificate"]
        envelope = energy[0] * np.exp(-2 * proof["true_rate_per_s"] * t)
        self.assertLessEqual(energy[0], proof["rho"])
        self.assertLessEqual(np.max(energy - envelope), 1e-9)
        self.assertLess(np.max(np.abs(force)), self.sol["force"])
        self.assertLess(np.max(np.abs(state[:, 0])), self.sol["rail"])
        self.assertLess(abs(state[-1, 0]), .001)
        self.assertLess(abs(np.rad2deg(state[-1, 2])), .02)

    def test_saved_traces(self):
        """Reintegrate both systems and verify all 15 columns, including dV/dt."""
        deg = self.report["results"]["theta0_deg"]
        t, x, force, value = model.sim(self.sol, deg, real=True, end=8.)
        _, approx, force_hat, value_hat = model.sim(self.sol, deg, real=False, end=8.)
        z = x / model.scale
        dz = np.array([model.rhs(ti, zi, self.sol, real=True) for ti, zi in zip(t, z)])
        derivative = 2 * np.einsum("ij,jk,ik->i", z, self.sol["P"], dz)
        angle_error = np.rad2deg(x[:, 2] - approx[:, 2])
        expected = np.column_stack((t, x, force, value, derivative, approx,
                                    force_hat, value_hat, angle_error))
        stored = np.loadtxt(ROOT / "traces.csv", delimiter=",", skiprows=1)
        self.assertTrue(np.isfinite(stored).all())
        assert_allclose(stored, expected, atol=1e-8, rtol=1e-7)
        self.assertAlmostEqual(np.max(np.abs(angle_error)),
                               self.report["results"]["max_angle_error_deg"], delta=1e-8)


if __name__ == "__main__":
    unittest.main(verbosity=2)
