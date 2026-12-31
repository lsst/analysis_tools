# This file is part of analysis_tools.
#
# Developed for the LSST Data Management System.
# This product includes software developed by the LSST Project
# (https://www.lsst.org).
# See the COPYRIGHT file at the top-level directory of this distribution
# for details of code ownership.
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

import unittest

import numpy as np
import pandas as pd
from astropy.table import Table

import lsst.utils.tests
from lsst.analysis.tools.atools import TargetRefCatDeltaColorMetrics
from lsst.analysis.tools.tasks import SourceObjectTableAnalysisTask
from lsst.pipe.base import InMemoryDatasetHandle, NoWorkFound

MAS_PER_DEGREE = 3.6e6


class LoadObjectsTestCase(lsst.utils.tests.TestCase):
    """Test that the objects of a visit are read with their epochs."""

    def setUp(self):
        config = SourceObjectTableAnalysisTask.ConfigClass()
        config.refCat_bands = ["r"]
        config.refCat_selectors = ["flag"]
        self.task = SourceObjectTableAnalysisTask(config=config)
        self.nObject = 3
        # Patch numbers are the same in all tracts.
        self.patches = [(1, 7), (2, 7), (2, 8)]

    def _makeHandles(self, patches):
        """Make handles of an object table and an epoch table for each patch,
        where the epoch of an object follows from its ID.
        """
        objects, epochs = [], []
        for tract, patch in patches:
            objectId = 1000 * tract + 10 * patch + np.arange(self.nObject)
            objects.append(
                InMemoryDatasetHandle(
                    pd.DataFrame(
                        {
                            "objectId": objectId,
                            "detect_isPrimary": True,
                            "r_ra": 1.0,
                            "r_dec": 2.0,
                            "r_flag": False,
                        }
                    ),
                    storageClass="DataFrame",
                    tract=tract,
                    patch=patch,
                )
            )
            epochs.append(
                InMemoryDatasetHandle(
                    Table({"objectId": objectId, "r_epoch": 60000.0 + objectId}),
                    storageClass="ArrowAstropy",
                    tract=tract,
                    patch=patch,
                )
            )
        return objects, epochs

    def testSeveralTracts(self):
        objects, epochs = self._makeHandles(self.patches)
        # The order of the two lists can differ.
        table = self.task.loadReferenceObjects(objects, epochs[::-1])
        self.assertEqual(len(table), self.nObject * len(self.patches))
        np.testing.assert_array_equal(table["r_epoch"], 60000.0 + table["objectId"])

    def testPatchWithoutEpochs(self):
        """Test that only the objects of a patch without epochs are left out,
        with a warning.
        """
        objects, epochs = self._makeHandles(self.patches)
        with self.assertLogs(self.task.log.name, "WARNING") as logs:
            table = self.task.loadReferenceObjects(objects, epochs[1:])
        self.assertEqual(len(logs.output), 1)
        self.assertIn("tract 1, patch 7", logs.output[0])
        np.testing.assert_array_equal(np.unique(table["objectId"] // 1000), [2])

    def testNoEpochs(self):
        objects, _ = self._makeHandles(self.patches)
        with self.assertLogs(self.task.log.name, "WARNING"), self.assertRaises(NoWorkFound):
            self.task.loadReferenceObjects(objects, [])

    def testWithoutCorrections(self):
        objects, _ = self._makeHandles(self.patches)
        table = self.task.loadReferenceObjects(objects, None)
        self.assertEqual(len(table), self.nObject * len(self.patches))


class TargetRefCatDeltaColorMetricsTestCase(lsst.utils.tests.TestCase):
    """Test the AB1 metrics, far from the equator and from RA 0."""

    def setUp(self):
        rng = np.random.default_rng(8)
        n = 1000
        self.ra, self.dec = rng.uniform(299, 301, n), rng.uniform(-41, -39, n)
        self.scatter = rng.normal(0, 1, (2, n))

    def _run(self, raError, decError):
        """Run the tool on sources with errors in mas on the sky."""
        dec = self.dec + decError / MAS_PER_DEGREE
        data = {
            "coord_ra": self.ra + raError / MAS_PER_DEGREE / np.cos(np.radians(self.dec)),
            "coord_dec": dec,
            # The position before the correction for proper motion.
            "ra": self.ra,
            "dec": dec + 50.0 / MAS_PER_DEGREE,
            "r_ra": self.ra,
            "r_dec": self.dec,
            "psfFlux": np.full(len(dec), 1e5),
        }
        tool = TargetRefCatDeltaColorMetrics()
        tool.finalize()
        return {name: float(value) for name, value in tool.process(data).items() if name.startswith("AB1")}

    def testDec(self):
        """Test that the difference in Dec uses the corrected position."""
        metrics = self._run(3.0 * self.scatter[0], 5.0 * self.scatter[1])
        self.assertFloatsAlmostEqual(metrics["AB1_Dec"], np.std(5.0 * self.scatter[1]), rtol=0.01)

    def testErrorInDecOnly(self):
        """Test that an error in Dec does not appear in RA."""
        metrics = self._run(np.zeros(len(self.ra)), 5.0 * self.scatter[1])
        self.assertLess(metrics["AB1_RA"], 0.01)

    def testTotal(self):
        metrics = self._run(3.0 * self.scatter[0], 5.0 * self.scatter[1])
        self.assertFloatsAlmostEqual(metrics["AB1_RA"], np.std(3.0 * self.scatter[0]), rtol=0.01)
        self.assertFloatsAlmostEqual(
            metrics["AB1_tot"], np.hypot(metrics["AB1_RA"], metrics["AB1_Dec"]), rtol=0.01
        )


class MemoryTester(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
