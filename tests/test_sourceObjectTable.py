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
from lsst.analysis.tools.tasks import SourceObjectTableAnalysisTask
from lsst.pipe.base import InMemoryDatasetHandle, NoWorkFound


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


class MemoryTester(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
