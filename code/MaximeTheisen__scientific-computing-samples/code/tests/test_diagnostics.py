"""Numerical and command-line checks with synthetic XVG data."""

from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np

from martini import plot_xvg

SCRIPT = Path(plot_xvg.__file__).resolve()


class DiagnosticTests(unittest.TestCase):
    def test_synthetic_temperature_plot(self):
        with tempfile.TemporaryDirectory() as work:
            samples = Path(work) / "npt_temperature.xvg"
            samples.write_text(
                '# synthetic data only\n@ title "Temperature"\n'
                + "".join(f"{t * 100} {298 + t % 5}\n" for t in range(50)),
                encoding="ascii",
            )
            subprocess.run([sys.executable, str(SCRIPT), "--prefix", "npt"],
                           cwd=work, check=True)
            plot = Path(work) / "npt_analysis.png"
            self.assertEqual(plot.read_bytes()[:8], b"\x89PNG\r\n\x1a\n")

    def test_time_units_are_independent_of_run_duration(self):
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "series.xvg"
            for label, end, expected in [("ns", 800, 800), ("ps", 200, 0.2)]:
                path.write_text(f'@ xaxis label "Time ({label})"\n0 1\n{end} 2\n')
                data = plot_xvg.load_xvg(path)
                x, xlabel = plot_xvg.x_axis(path, data)
                self.assertEqual(xlabel, "Time (ns)")
                np.testing.assert_allclose(x, [0, expected])
                steps, xlabel = plot_xvg.x_axis(path, data, "step")
                self.assertEqual(xlabel, "Step")
                np.testing.assert_array_equal(steps, [0, end])

    def test_window_is_capped_and_centred_on_short_traces(self):
        t = np.arange(8)
        centres, means, width = plot_xvg.running_average(t, t ** 2, 50)
        self.assertEqual(width, 2)
        np.testing.assert_allclose(centres, np.arange(7) + 0.5)
        np.testing.assert_allclose(means, [0.5, 2.5, 6.5, 12.5, 20.5, 30.5, 42.5])

    def test_target_is_optional_and_summary_uses_raw_samples(self):
        fig, ax = plot_xvg.plt.subplots()
        self.addCleanup(plot_xvg.plt.close, fig)
        values = np.arange(8)
        for target in (None, 298.15):
            ax.clear()
            result = plot_xvg.plot_panel(ax, values, values, "blue", "K",
                                         "Temperature", "Step", hline=target)
            self.assertEqual(result, (6.5, 0.5))
            annotation = ax.texts[0].get_text()
            if target is None:
                self.assertNotIn("target", annotation)
            else:
                self.assertIn("target: 298.15", annotation)

    def test_short_box_data(self):
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "equil_box.xvg"
            path.write_text("".join(f"{i} 10 20 30\n" for i in range(8)))
            subprocess.run([sys.executable, str(SCRIPT), "--prefix", "equil",
                            "--window", "50"], cwd=work, check=True)
            self.assertTrue((path.parent / "equil_analysis.png").is_file())

    def test_rejects_missing_data_column(self):
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "invalid.xvg"
            path.write_text("0\n1\n")
            with self.assertRaisesRegex(ValueError, "two columns"):
                plot_xvg.load_xvg(path)
