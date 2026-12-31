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
import unittest.mock

import numpy as np
from astropy.table import Table

import lsst.afw.image as afwImage
import lsst.afw.table as afwTable
import lsst.daf.base as dafBase
import lsst.utils.tests
from lsst.analysis.tools.tasks.photometricCatalogMatch import (
    PhotometricCatalogMatchTask,
    PhotometricCatalogMatchVisitTask,
)
from lsst.pipe.base import InMemoryDatasetHandle, InputQuantizedConnection, NoWorkFound


class MatchVisitTestCase(lsst.utils.tests.TestCase):
    """Test the match of a visit in which a detector has no WCS."""

    def setUp(self):
        self.nDetector, self.nStar = 4, 10
        rng = np.random.default_rng(3)
        self.detector = np.repeat(np.arange(self.nDetector), self.nStar)
        n = len(self.detector)
        # The detectors are 0.2 degrees wide and in a row.
        self.ra = 30.0 + 0.2 * self.detector + rng.uniform(0.01, 0.19, n)
        self.dec = rng.uniform(0.01, 0.19, n)

    def _makeSummary(self, badDetectors):
        schema = afwTable.ExposureTable.makeMinimalSchema()
        schema.addField("raCorners", type="ArrayD", size=4)
        schema.addField("decCorners", type="ArrayD", size=4)
        catalog = afwTable.ExposureCatalog(schema)
        visitInfo = afwImage.VisitInfo(date=dafBase.DateTime("2025-07-01T00:00:00", dafBase.DateTime.TAI))
        for i in range(self.nDetector):
            record = catalog.addNew()
            record.setId(i)
            record.setVisitInfo(visitInfo)
            bad = i in badDetectors
            ra0 = 30.0 + 0.2 * i
            record["raCorners"] = np.full(4, np.nan) if bad else ra0 + np.array([0.0, 0.2, 0.2, 0.0])
            record["decCorners"] = np.full(4, np.nan) if bad else np.array([0.0, 0.0, 0.2, 0.2])
        return catalog

    def _runQuantum(self, badDetectors):
        """Match the visit, whose sources have an ID that is the same as in
        the reference catalog.
        """
        config = PhotometricCatalogMatchVisitTask.ConfigClass()
        config.referenceCatalogLoader.refObjLoader.filterMap = {"r_57": "monster_ComCam_r"}
        config.referenceCatalogLoader.doApplyColorTerms = False
        task = PhotometricCatalogMatchVisitTask(config=config)

        n = len(self.detector)
        bad = np.isin(self.detector, badDetectors)
        columns = {"sourceId": np.arange(n), "detector": self.detector}
        columns["coord_ra"] = np.where(bad, np.nan, self.ra)
        columns["coord_dec"] = np.where(bad, np.nan, self.dec)
        for name in ("x", "y", "ap09Flux", "ap09FluxErr", "psfFlux", "psfFluxErr", "extendedness"):
            columns[name] = np.ones(n)
        for selector in (*config.selectorActions, *config.extraColumnSelectors):
            for name, _ in selector.getFormattedInputSchema():
                columns.setdefault(name, np.zeros(n, dtype=bool))

        inputs = {
            "catalog": InMemoryDatasetHandle(
                Table(columns), storageClass="ArrowAstropy", physical_filter="r_57", visit=1
            ),
            "refCat": [unittest.mock.Mock()],
            "visitSummaryTable": self._makeSummary(badDetectors),
        }
        inputRefs = InputQuantizedConnection()
        inputRefs.refCat = []
        butlerQC = unittest.mock.Mock()
        butlerQC.get.return_value = inputs
        with unittest.mock.patch(
            "lsst.analysis.tools.tasks.photometricCatalogMatch.LoadReferenceCatalogTask"
        ) as loader:
            loader.return_value.getSkyCircleCatalog.return_value = {
                "ra": self.ra,
                "dec": self.dec,
                "refId": np.arange(n),
                "refMag": np.full((n, 1), 20.0),
                "refMagErr": np.full((n, 1), 0.01),
            }
            task.runQuantum(butlerQC, inputRefs, None)
        outputs, _ = butlerQC.put.call_args.args
        return outputs.matchedCatalog

    def testAllGood(self):
        matched = self._runQuantum([])
        self.assertEqual(len(matched), len(self.detector))
        np.testing.assert_array_equal(matched["sourceId_target"], matched["refId_ref"])

    def testBadDetectors(self):
        for bad in ([0], [1, 3]):
            with self.subTest(bad=bad):
                matched = self._runQuantum(bad)
                self.assertEqual(len(matched), (self.nDetector - len(bad)) * self.nStar)
                np.testing.assert_array_equal(matched["sourceId_target"], matched["refId_ref"])
                self.assertFalse(np.isin(matched["detector_target"], bad).any())

    def testOnlyBadDetectors(self):
        with self.assertRaises(NoWorkFound):
            self._runQuantum(range(self.nDetector))


class MatchTestCase(lsst.utils.tests.TestCase):
    def testNonFinitePositions(self):
        """Test that sources without a position do not shift the matches of
        the others.
        """
        n = 20
        ra, dec = 10.0 + 0.01 * np.arange(n), np.zeros(n)
        reference = Table({"ra": ra, "dec": dec, "refId": np.arange(n)})
        target = Table({"coord_ra": ra.copy(), "coord_dec": dec, "objectId": np.arange(n)})
        target["coord_ra"][[2, 7]] = np.nan
        config = PhotometricCatalogMatchTask.ConfigClass()
        config.selectorBands = []
        config.matchesRefCat = False
        config.referenceCatalogLoader.doApplyColorTerms = False
        task = PhotometricCatalogMatchTask(config=config)
        matched = task.run(targetCatalog=target, refCatalog=reference, bands=["r"]).matchedCatalog
        self.assertEqual(len(matched), n - 2)
        np.testing.assert_array_equal(matched["objectId_target"], matched["refId_ref"])


class MemoryTester(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
