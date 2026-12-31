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
from astropy.table import Table

import lsst.utils.tests
from lsst.analysis.tools.tasks.photometricCatalogMatch import (
    PhotometricCatalogMatchTask,
)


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
