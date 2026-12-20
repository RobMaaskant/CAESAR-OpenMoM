import os
import unittest
import numpy as np
from example import report
from pythonmom import C0, mesh, dipole, assemble, solve, far_field


class Dipole(unittest.TestCase):
    def test_comparison(self):
        data = report(os.environ.get("TEST_GPU") == "1")
        self.assertTrue(all(data['checks'].values()), data['checks'])
        sweep = data['sweep']
        self.assertEqual(len(sweep), 33)
        self.assertLess(sweep[0]['X'], 0)
        self.assertGreater(sweep[-1]['X'], 0)
        self.assertTrue(all(r['R'] > 0 for r in sweep))
        np.testing.assert_allclose([sweep[16]['R'], sweep[16]['X']], data['cpu']['ohm'])

    def test_topology(self):
        m, p = dipole(C0/1e9)
        self.assertEqual((len(m.triangles), len(m.edges)), (22, 21))
        self.assertAlmostEqual(m.lengths[p], np.sqrt(2)*C0/1e11)
        np.testing.assert_allclose(m.edges[p].mean(axis=0), [0, 0])

    def test_invalid_mesh(self):
        for faces in ([[0, 1, 4]], [[0, 1, 1]], [[0, 2, 1]],
                      [[0, 1, 2], [0, 1, 2]]):
            with self.assertRaises(ValueError):
                mesh([(0, 0), (1, 0), (0, 1)], faces)

    def test_complex_drive_and_scaling(self):
        m, p = dipole(C0/1e9)
        z = assemble(m, 1e9)
        current, zin = solve(m, z, p)
        other, z2 = solve(m, z, p, 2j)
        np.testing.assert_allclose(other, 2j*current, rtol=1e-10)
        self.assertAlmostEqual(zin, z2)
        scaled, q = dipole(C0/2e9)
        np.testing.assert_allclose(assemble(scaled, 2e9), z/4, rtol=1e-9)
        self.assertEqual(p, q)

    def test_transverse(self):
        m, p = dipole(C0/1e9)
        current, _ = solve(m, assemble(m, 1e9), p)
        direction = np.array([[.6, 0, .8]])
        e = far_field(m, current, 1e9, direction)
        self.assertLess(abs(np.sum(direction*e)), 1e-14)
