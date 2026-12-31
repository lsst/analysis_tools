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
from lsst.analysis.tools.atools import AstrometricRelativeRepeatability
from lsst.analysis.tools.tasks import AssociatedSourcesTractAnalysisTask
from lsst.pipe.base import InMemoryDatasetHandle

MAS_PER_DEGREE = 3.6e6
DAYS_PER_YEAR = 365.25


class AssociatedSourcesTestCase(lsst.utils.tests.TestCase):
    """Test the correction of associated sources for the motion of the stars.

    The simulated stars move and have no parallax, so all sources of a star
    must have the same position after the correction.
    """

    def setUp(self):
        self.nStar = 5
        self.mjds = 61000.0 + 200.0 * np.arange(6)
        self.visits = 100 + np.arange(len(self.mjds))
        self.ra = 10.0 + 0.01 * np.arange(self.nStar)
        self.dec = 1e-3 * np.arange(self.nStar)
        self.pmRa = np.array([50.0, -80.0, 100.0, 20.0, -30.0])
        self.pmDec = np.array([-60.0, 40.0, 90.0, -110.0, 70.0])
        self.starIds = 900_000 + np.arange(self.nStar)
        self.motions = self._makeMotions(self.starIds, np.arange(self.nStar))

    def _makeMotions(self, ids, stars):
        """Make a catalog of stellar motions of the stars with the given
        indices.
        """
        return Table(
            {
                "isolated_star_id": ids,
                "ra": self.ra[stars],
                "dec": self.dec[stars],
                "raPM": self.pmRa[stars],
                "decPM": self.pmDec[stars],
                "parallax": np.zeros(len(stars)),
            }
        )

    def _run(self, motions, **kwargs):
        """Return the table of corrected sources.

        Parameters
        ----------
        motions : `astropy.table.Table`
            Catalog of stellar motions.
        **kwargs
            Configuration of the task.
        """
        config = AssociatedSourcesTractAnalysisTask.ConfigClass()
        config.atools.repeatability = AstrometricRelativeRepeatability
        config.update(**kwargs)
        # This completes the tools, which then ask for their columns.
        config.freeze()
        task = AssociatedSourcesTractAnalysisTask(config=config)
        catalogs, associated = [], []
        for visit, mjd in zip(self.visits, self.mjds):
            years = (mjd - np.median(self.mjds)) / DAYS_PER_YEAR
            sourceIds = 1000 * visit + np.arange(self.nStar)
            catalogs.append(
                InMemoryDatasetHandle(
                    Table(
                        {
                            "sourceId": sourceIds,
                            "visit": np.full(self.nStar, visit),
                            "band": np.full(self.nStar, "r"),
                            "coord_ra": self.ra + self.pmRa * years / MAS_PER_DEGREE,
                            "coord_dec": self.dec + self.pmDec * years / MAS_PER_DEGREE,
                            "psfFlux": np.full(self.nStar, 1e5),
                            "psfFluxErr": np.full(self.nStar, 100.0),
                            "extendedness": np.zeros(self.nStar),
                        }
                    ),
                    storageClass="ArrowAstropy",
                )
            )
            associated.append(Table({"sourceId": sourceIds, "obj_index": np.arange(self.nStar)}))
        associated = Table(np.concatenate([table.as_array() for table in associated]))
        ids = Table({"isolated_star_id": self.starIds, "ra": self.ra, "dec": self.dec})
        visitTable = pd.DataFrame({"visitId": self.visits, "expMidptMJD": self.mjds})
        return task.prepareAssociatedSources(catalogs, associated, ids, motions, visitTable)

    def assertAtRest(self, table, moving=()):
        """Check that the stars do not move, apart from the given ones."""
        self.assertEqual(len(table), self.nStar * len(self.mjds))
        for star, starId in enumerate(self.starIds):
            with self.subTest(star=star):
                rows = table["isolated_star_id"] == starId
                self.assertEqual(rows.sum(), len(self.mjds))
                scatter = np.ptp(table["coord_dec"][rows]) * MAS_PER_DEGREE
                if star in moving:
                    self.assertGreater(scatter, 10.0)
                else:
                    self.assertLess(scatter, 1e-3)
                    self.assertLess(np.ptp(table["coord_ra"][rows]) * MAS_PER_DEGREE, 1e-3)

    def testAllSourcesAreCorrected(self):
        """Test that every source of each star is corrected."""
        self.assertAtRest(self._run(self.motions))

    def testInvalidMotion(self):
        """Test a star whose motion could not be fitted. It stays without a
        correction, and none of its sources is lost.
        """
        for column in ("raPM", "parallax"):
            with self.subTest(column=column):
                motions = self._makeMotions(self.starIds, np.arange(self.nStar))
                motions[column][2] = np.nan
                self.assertAtRest(self._run(motions), moving=[2])

    def testOrderOfMotions(self):
        """Test a catalog of motions in another order and with one star
        missing.
        """
        stars = np.array([3, 0, 4, 1])
        self.assertAtRest(self._run(self._makeMotions(self.starIds[stars], stars)), moving=[2])

    def testMotionsOfAnotherAssociation(self):
        """Test motions with the ids of another association, which numbers
        the same stars in another way.
        """
        stars = np.array([1, 2, 3, 4])
        motions = self._makeMotions(self.starIds[:4], stars)
        self.assertAtRest(self._run(motions, astrometricCorrectionMatchRadius=0.2), moving=[0])

    def testNoMotionInMatchRadius(self):
        """Test a catalog of motions that has none of the stars."""
        motions = self._makeMotions(self.starIds, np.arange(self.nStar))
        motions["dec"] += 1.0
        table = self._run(motions, astrometricCorrectionMatchRadius=0.2)
        self.assertAtRest(table, moving=range(self.nStar))


class MemoryTester(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
