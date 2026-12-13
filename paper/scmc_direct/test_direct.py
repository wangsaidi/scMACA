"""Small numerical tests. No archived data or study results are needed."""
import unittest
from pathlib import Path
import shutil
import tempfile

import fit
import score
import numpy as np
import pandas as pd


class DirectChecks(unittest.TestCase):
    def test_boundary_tie(self):
        # The last two references tie at rank 30. The query itself is ineligible.
        z = np.r_[0, np.arange(1, 31), 30].astype(float)[:, None]
        labels = np.array(["A"]*31 + ["B"])
        groups = [(np.array([i]), np.delete(np.arange(len(z)), i)) for i in range(len(z))]
        y, same = score.retrieve(z, z, groups, labels)
        self.assertAlmostEqual(y[0, 0], z[1:].mean())
        self.assertAlmostEqual(same[0], 30/31)

    def test_averaging_before_bootstrap(self):
        table = pd.DataFrame([(i, k, method, (k+i) if method == "M4" else 1.)
                             for i in range(10) for k in (1, 18) for method in ("M4", "scMC")],
                             columns=["donor", "seed", "arm", "error"])
        result = list(score.paired(table, "error", "M4", 20261212))[-1]
        self.assertEqual(result["donors"], 10)
        self.assertAlmostEqual(result["delta"], 13.)

    def test_operator(self):
        rng = np.random.default_rng(20261213)
        x, y, data = [rng.normal(size=shape) for shape in [(80, 52), (80, 23), (52, 70)]]
        x -= x.mean(0)
        y -= y.mean(0)
        with tempfile.TemporaryDirectory() as d:
            folder = Path(d)
            (folder/"shape.txt").write_text("80 52 23 70")
            for name, values in zip("XYD", (x, y, data)):
                values.T.astype("<f8").tofile(folder/(name+".bin"))
            a, original, err = fit.operator(folder)
            np.testing.assert_allclose(a, x.T @ x - (y.T @ x).T @ (y.T @ x), atol=1e-9)
            np.testing.assert_array_equal(data, original)
            del original
            values, v = np.linalg.eigh(a)
            self.assertLess(values[-40], 0)
            fit.project(a, data, v[:, -40:])
            if shutil.which("Rscript"):
                a.astype("<f8").tofile(folder/"A.bin")
                fit.command("Rscript", "solve.R", folder/"solver.log", folder, 1)
                basis = np.fromfile(folder/"vectors.bin", dtype="<f8").reshape((52, 40), order="F")
                fit.project(a, data, basis)


if __name__ == "__main__":
    unittest.main()
