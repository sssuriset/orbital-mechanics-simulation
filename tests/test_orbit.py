import unittest
import numpy as np
from orbit import (R0, V0, MU, METHODS, accel, energy, angmom, orbital_elements,
                   solve_kepler, kepler_reference, simulate, metrics, first_revolution)


class TestOrbit(unittest.TestCase):
    def test_initial_conditions_and_reference_period(self):
        _, _, _, T = orbital_elements()
        r, v = kepler_reference(np.array([0., T, 10*T]))
        np.testing.assert_allclose(r, np.tile(R0, (3, 1)), rtol=0, atol=1e-6)
        np.testing.assert_allclose(v, np.tile(V0, (3, 1)), rtol=0, atol=1e-8)

    def test_kepler_equation(self):
        M = np.linspace(-np.pi, np.pi, 100, endpoint=False)
        for e in (0., .012, .6, .95, .999):
            E = solve_kepler(M, e)
            np.testing.assert_allclose(E - e*np.sin(E), M, rtol=0, atol=3e-14)

    def test_circular_and_retrograde_reference(self):
        speed = np.sqrt(MU/np.linalg.norm(R0))
        t = orbital_elements(R0, np.array([0., speed]))[3]/4
        circular, _ = kepler_reference(t, R0, np.array([0., speed]))
        retrograde, _ = kepler_reference(t, R0, np.array([0., -speed]))
        np.testing.assert_allclose(circular, [0., R0[0]], rtol=0, atol=1e-7)
        np.testing.assert_allclose(retrograde, [0., -R0[0]], rtol=0, atol=1e-7)

    def test_rotated_eccentric_reference(self):
        r0 = np.array([7e6, 1e6])
        v0 = np.array([-1000., 6200.])
        _, _, _, T = orbital_elements(r0, v0)
        t = np.linspace(0, T, 201)
        r, v = kepler_reference(t, r0, v0)
        np.testing.assert_allclose(r[0], r0, rtol=0, atol=1e-6)
        np.testing.assert_allclose(v[0], v0, rtol=0, atol=1e-8)
        self.assertLess(np.max(abs((energy(r,v)-energy(r0,v0))/energy(r0,v0))), 1e-11)
        self.assertLess(np.max(abs((angmom(r,v)-angmom(r0,v0))/angmom(r0,v0))), 1e-11)

    def test_one_step_formulas(self):
        dt = 10.
        a = accel(R0)
        _, r, v, _ = simulate(METHODS[0], dt, dt)
        np.testing.assert_allclose(r[-1], R0 + dt*V0)
        np.testing.assert_allclose(v[-1], V0 + dt*a)
        _, r, v, _ = simulate(METHODS[1], dt, dt)
        np.testing.assert_allclose(v[-1], V0 + dt*a)
        np.testing.assert_allclose(r[-1], R0 + dt*v[-1])
        _, r, v, _ = simulate(METHODS[2], dt, dt)
        np.testing.assert_allclose(r[-1], R0 + dt*V0 + dt**2*a/2)
        np.testing.assert_allclose(v[-1], V0 + dt*(a+accel(r[-1]))/2)

    def test_exact_final_time(self):
        for method in METHODS:
            t, r, v, _ = simulate(method, 3, 10)
            np.testing.assert_allclose(t, [0, 3, 6, 9, 10])
            self.assertEqual(r.shape, v.shape)
        t, r, v, _ = simulate(METHODS[0], 60, 1)
        np.testing.assert_allclose(t,[0,1])

    def test_angular_momentum(self):
        for method in METHODS[1:]:
            _, r, v, _ = simulate(method, 10., 5724.)
            h = angmom(r,v)
            self.assertLess(np.max(abs((h-h[0])/h[0])), 1e-12)

    def test_convergence_order(self):
        T = orbital_elements()[3]
        for method, expected in zip(METHODS, (1, 1, 2)):
            coarse, _ = metrics(method,T/1920,T)
            fine, _ = metrics(method,T/3840,T)
            p = np.log2(coarse['rms_position_error_m']/fine['rms_position_error_m'])
            self.assertAlmostEqual(p, expected, delta=.08)

    def test_first_revolution(self):
        T = orbital_elements()[3]
        t = np.linspace(0, 1.5*T, 1001)
        theta = 2*np.pi*t/T
        r = np.column_stack([np.cos(theta),np.sin(theta)])
        self.assertAlmostEqual(first_revolution(t,r), T, places=8)
        self.assertTrue(np.isnan(first_revolution(t[:100],r[:100])))

    def test_invalid_input(self):
        with self.assertRaises(ValueError):
            simulate('unknown', 10, 100)
        with self.assertRaises(ValueError):
            simulate(METHODS[0], 0, 100)
        with self.assertRaises(ValueError):
            orbital_elements(R0, V0*10)


if __name__ == '__main__':
    unittest.main()
