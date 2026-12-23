import numpy as np
import pandas as pd

from pipeline import spherex


def test_stamp_keeps_all_the_light_wherever_the_star_falls():
    y, x = np.mgrid[-16:17, -16:17]
    e = np.exp(-(x**2 + y**2) / (2 * 3.0**2))
    e /= e.sum()
    yy, xx = np.mgrid[-5:6, -5:6]
    for dx, dy in ((0, 0), (0.3, -0.45), (-0.5, 0.2)):
        assert abs(spherex.stamp_psf(e, xx - dx, yy - dy).sum() - 1) < 0.02


def test_binning_drops_an_outlier():
    d = pd.DataFrame({"wavelength_um": [2.0] * 6, "flux_ujy": [100, 101, 99, 100, 102, 900.0], "err_ujy": [1.0] * 6})
    b = spherex.binned(d)
    assert len(b) == 1 and b["n"][0] == 5 and abs(b["flux_ujy"][0] - 100.4) < 0.1
