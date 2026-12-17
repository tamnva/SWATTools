import numpy as np
import pytest
import rasterio
from rasterio.transform import from_origin

from SWATTools.model_setup.main import crop_dem_to_aoi


@pytest.mark.parametrize("latitude, longitude, window", [
    ((0.02, 0.06), (0.02, 0.06), (3, 8, 2, 7)),
    ((0.02, 0.06), (-0.01, 0.06), (3, 8, 0, 7)),
    ((0.02, 0.06), (0.02, 0.10), (3, 8, 2, 10)),
    ((-0.01, 0.06), (0.02, 0.06), (3, 10, 2, 7)),
    ((0.02, 0.10), (0.02, 0.06), (0, 8, 2, 7)),
    ((0.02, 0.10), (-0.01, 0.06), (0, 8, 0, 7)),
    ((-1, 1), (-1, 1), (0, 10, 0, 10)),
    ((1, 2), (1, 2), (0, 10, 0, 10)),
])
def test_dem_extent(tmp_path, latitude, longitude, window):
    dem = tmp_path / "source.tif"
    transform = from_origin(0, 10000, 1000, 1000)
    values = np.arange(100, dtype="int16").reshape(10, 10)
    with rasterio.open(dem, "w", driver="GTiff", width=10, height=10, count=1,
                       dtype="int16", crs="EPSG:3857", transform=transform, nodata=0) as dst:
        dst.write(values, 1)

    result = crop_dem_to_aoi(dem, tmp_path / "gis" / "dem.tif", latitude, longitude)
    with rasterio.open(result) as cropped:
        top, bottom, left, right = window
        assert cropped.transform == from_origin(left * 1000, 10000 - top * 1000, 1000, 1000)
        expected = values[top:bottom, left:right]
        np.testing.assert_equal(cropped.read(1), np.where(expected == 0, np.nan, expected))
