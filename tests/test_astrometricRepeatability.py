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
from lsst.analysis.tools.actions.vector import PerGroupRAOffset
from lsst.analysis.tools.atools import (
    AstrometricRepeatability,
    StellarAstrometricResidualsRAFocalPlanePlot,
    StellarAstrometricResidualsRASkyPlot,
    StellarAstrometricResidualStdDevRAFocalPlanePlot,
    TargetRefCatDeltaRAScatterPlot,
    TargetRefCatDeltaRAScatterVisitPlot,
    TargetRefCatDeltaRASkyPlot,
    TargetRefCatDeltaRASkyVisitPlot,
)

MAS_PER_DEGREE = 3.6e6


class RADifferenceTestCase(lsst.utils.tests.TestCase):
    """Test that differences in RA do not depend on errors in Dec or on the
    distance from RA 0.
    """

    def setUp(self):
        self.rng = np.random.default_rng(5)
        self.nStar, self.nVisit = 300, 20

    def _makeSources(self, ra0, dec0, raError, decError):
        """Make sources of all stars in all visits.

        Parameters
        ----------
        ra0, dec0 : `float`
            Center of the field in degrees.
        raError, decError : `float`
            Scatter of the positions on the sky in mas.

        Returns
        -------
        data : `dict` [`str`, `numpy.ndarray`]
            Columns of the sources.
        offsets : `numpy.ndarray`
            Offset in RA of each source in mas, an array with one row for each
            star.
        """
        shape = (self.nStar, self.nVisit)
        dec = np.broadcast_to(dec0 + self.rng.uniform(-0.4, 0.4, (self.nStar, 1)), shape)
        width = 0.4 / np.cos(np.radians(dec0))
        ra = np.broadcast_to(ra0 + self.rng.uniform(-width, width, (self.nStar, 1)), shape)
        offsets = self.rng.normal(0, 1, shape) * raError
        ra = (ra + offsets / MAS_PER_DEGREE / np.cos(np.radians(dec))) % 360
        dec = dec + self.rng.normal(0, 1, shape) * decError / MAS_PER_DEGREE
        data = {
            "coord_ra": ra.ravel(),
            "coord_dec": dec.ravel(),
            "isolated_star_id": np.repeat(np.arange(self.nStar), self.nVisit),
            "psfFlux": np.full(ra.size, 1e5),
        }
        return data, offsets

    def testRepeatability(self):
        for ra0, dec0 in ((150.0, 2.0), (300.0, -40.0), (0.0, -30.0)):
            with self.subTest(ra=ra0, dec=dec0):
                data, offsets = self._makeSources(ra0, dec0, raError=3.0, decError=5.0)
                tool = AstrometricRepeatability()
                tool.coordinate = "RA"
                tool.finalize()
                result = tool.process(data, band="r")["astromRepeatStdev"]
                self.assertFloatsAlmostEqual(
                    float(result), np.median(np.std(offsets, axis=1, ddof=1)), rtol=1e-3
                )

    def testResiduals(self):
        data, offsets = self._makeSources(300.0, -40.0, raError=3.0, decError=5.0)
        expected = (offsets - offsets.mean(axis=1, keepdims=True)).ravel()
        for toolClass in (
            StellarAstrometricResidualsRASkyPlot,
            StellarAstrometricResidualsRAFocalPlanePlot,
            StellarAstrometricResidualStdDevRAFocalPlanePlot,
        ):
            with self.subTest(tool=toolClass.__name__):
                residual = toolClass().process.buildActions.residual(data)
                self.assertFloatsAlmostEqual(residual, expected, atol=1e-3, rtol=None)

    def testReferenceCatalog(self):
        """Test that a shift in Dec is not a difference in RA."""
        data, _ = self._makeSources(300.0, -40.0, raError=0.0, decError=0.0)
        matched = {
            "ra_ref": data["coord_ra"],
            "dec_ref": data["coord_dec"],
            "coord_ra_target": data["coord_ra"]
            + 2.0 / MAS_PER_DEGREE / np.cos(np.radians(data["coord_dec"])),
            "coord_dec_target": data["coord_dec"] + 5.0 / MAS_PER_DEGREE,
        }
        for toolClass, name in (
            (TargetRefCatDeltaRAScatterPlot, "yStars"),
            (TargetRefCatDeltaRAScatterVisitPlot, "yStars"),
            (TargetRefCatDeltaRASkyPlot, "zStars"),
            (TargetRefCatDeltaRASkyVisitPlot, "zStars"),
        ):
            with self.subTest(tool=toolClass.__name__):
                difference = getattr(toolClass().process.buildActions, name)(matched)
                self.assertFloatsAlmostEqual(difference, 2.0, atol=1e-3, rtol=None)

    def testOffsetAction(self):
        action = PerGroupRAOffset()
        self.assertEqual(
            {name for name, _ in action.getInputSchema()}, {"coord_ra", "coord_dec", "isolated_star_id"}
        )
        data = {
            "coord_ra": np.array([359.0, 10.0, 1.0, 12.0]),
            "coord_dec": np.array([0.0, 60.0, 0.0, 60.0]),
            "isolated_star_id": np.array([7, 3, 7, 3]),
        }
        self.assertFloatsAlmostEqual(action(data), np.array([0.0, 0.0, 2.0, 1.0]), rtol=1e-12, atol=1e-12)


class MemoryTester(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
