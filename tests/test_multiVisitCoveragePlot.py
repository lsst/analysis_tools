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

import lsst.utils.tests
from lsst.analysis.tools.actions.plot.multiVisitCoveragePlot import MultiVisitCoveragePlot
from lsst.skymap.discreteSkyMap import DiscreteSkyMap


class MultiVisitCoveragePlotTestCase(lsst.utils.tests.TestCase):
    """Test the selection of data for tracts."""

    def testTrimDataToTracts(self):
        """Test that data on both sides of RA 0 are kept."""
        skyMapConfig = DiscreteSkyMap.ConfigClass()
        skyMapConfig.raList, skyMapConfig.decList = [0.3, 359.0, 100.0], [30.0, 30.0, 30.0]
        skyMapConfig.radiusList = [1.0] * 3
        skymap = DiscreteSkyMap(config=skyMapConfig)
        data = {
            "ra": np.array([359.5, 0.5, 357.0, 5.0, 180.0, 100.0, 359.5]),
            "decl": np.array([30.0, 30.0, 30.0, 30.0, 30.0, 30.0, 0.0]),
        }
        for tracts, expected in (
            ([0], [359.5, 0.5]),
            ([0, 1], [359.5, 0.5, 357.0]),
            ([1, 0], [359.5, 0.5, 357.0]),
            ([2], [100.0]),
        ):
            plot = MultiVisitCoveragePlot()
            plot.tractsToPlotList = tracts
            with self.subTest(tracts=tracts):
                trimmed = plot._trimDataToTracts(data, skymap)
                self.assertEqual(list(trimmed["ra"]), expected)
                self.assertEqual(len(trimmed["decl"]), len(expected))


class MemoryTester(lsst.utils.tests.MemoryTestCase):
    """Test for leaks of memory and file descriptors."""


def setup_module(module):
    """Configure pytest."""
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
