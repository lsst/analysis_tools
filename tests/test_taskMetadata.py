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
from __future__ import annotations

import json
from unittest import TestCase, main

import numpy as np

import lsst.utils.tests
from lsst.analysis.tools.atools import TaskMetadataMetricTool
from lsst.analysis.tools.interfaces import MetricMeasurementBundle
from lsst.analysis.tools.interfaces._stages import BaseMetricAction
from lsst.analysis.tools.tasks import TaskMetadataAnalysisTask


def _make_task():
    """Create a TaskMetadataAnalysisTask with one tool whose metrics are
    always present and one whose metric is often missing.
    """
    config = TaskMetadataAnalysisTask.ConfigClass()
    config.raiseNoWorkFoundOnEmptyMetadata = True
    config.atools.always = TaskMetadataMetricTool
    config.atools.always.taskName = "test"
    config.atools.always.metrics = {"flag": "", "value": "pixel"}
    config.atools.optional = TaskMetadataMetricTool
    config.atools.optional.taskName = "test"
    config.atools.optional.metrics = {"optionalValue": ""}
    config.freeze()
    return TaskMetadataAnalysisTask(config=config)


class TaskMetadataMetricTestCase(TestCase):
    """Tests for metrics extracted from task metadata."""

    def testBoolMetric(self):
        """A boolean becomes a metric of 0 or 1, which can be written to
        JSON.
        """
        task = _make_task()
        for flag in (True, False, np.True_, np.False_):
            with self.subTest(flag=flag):
                metadata = {"test": {"flag": flag, "value": 1.5}}
                bundle = task.run(data=metadata, plotInfo={}).metrics
                measurements = {m.metric_name.metric: m for m in bundle["always"]}
                self.assertEqual(measurements["flag"].quantity.value, int(flag))
                self.assertEqual(measurements["value"].quantity.value, 1.5)

                stored = json.loads(MetricMeasurementBundle(bundle).json())
                self.assertEqual(stored["always"][0]["value"], int(flag))

    def testBoolSubkeyMetric(self):
        """Booleans within a mapping are converted too."""
        action = BaseMetricAction()
        action.units = {"flags": ""}
        results = action({"flags": {"a": True, "b": False}})
        self.assertEqual(results["flags_a"].quantity.value, 1)
        self.assertEqual(results["flags_b"].quantity.value, 0)

    def testMissingMetricSkipsOnlyItsTool(self):
        """A tool whose metric is missing produces nothing, while the other
        tools are unaffected.
        """
        task = _make_task()
        metadata = {"test": {"flag": False, "value": 1.5}}
        task.validateMetrics(metadata, "test")
        bundle = task.run(data=metadata, plotInfo={}).metrics
        self.assertEqual(set(bundle.keys()), {"always"})


class MyMemoryTestCase(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    main()
