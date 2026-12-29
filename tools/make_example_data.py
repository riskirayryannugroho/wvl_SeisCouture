"""
Generate the synthetic example dataset in ../examples/dummy/.

Everything here is made up: a procedurally generated hillshade basemap, a
handful of sinuous "roads", and source/receiver stations placed along them.
CRS is WGS 84 / UTM zone 54N (EPSG:32654).

Run:
    uv run python tools/make_example_data.py
"""

import os

import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
from rasterio.transform import from_origin
from shapely.geometry import LineString
from matplotlib import colormaps

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', 'examples', 'dummy')

EPSG = 32654
X0, Y0 = 480_000.0, 4_730_000.0   # lower-left corner of the area
WIDTH, HEIGHT = 4000.0, 3000.0    # metres
PIXEL = 5.0                       # metres per pixel


def make_terrain(nx, ny, rng):
    """Smooth synthetic elevation (m) from a sum of Gaussian hills plus a ridge."""
    xs = np.linspace(0, WIDTH, nx)
    ys = np.linspace(HEIGHT, 0, ny)          # row 0 = north
    xx, yy = np.meshgrid(xs, ys)
    z = 200.0 + 0.03 * xx
    for _ in range(25):
        cx, cy = rng.uniform(0, WIDTH), rng.uniform(0, HEIGHT)
        amp = rng.uniform(-60, 160)
        sig = rng.uniform(200, 700)
        z += amp * np.exp(-((xx - cx) ** 2 + (yy - cy) ** 2) / (2 * sig ** 2))
    ridge = 2000 + 400 * np.sin(xx / 900.0)
    z += 120 * np.exp(-((yy - ridge) ** 2) / (2 * 250.0 ** 2))
    z += 4 * rng.standard_normal(z.shape)
    return z


def hillshade_rgb(z, azimuth=315.0, altitude=45.0):
    """Blend a terrain colour ramp with a hillshade into an RGB uint8 image."""
    dy, dx = np.gradient(z, PIXEL)
    slope = np.pi / 2 - np.arctan(np.hypot(dx, dy))
    aspect = np.arctan2(-dx, dy)
    az, alt = np.radians(azimuth), np.radians(altitude)
    shade = (np.sin(alt) * np.sin(slope)
             + np.cos(alt) * np.cos(slope) * np.cos(az - aspect))
    shade = np.clip(shade, 0, 1)
    zn = (z - z.min()) / (z.max() - z.min())
    colour = colormaps['gist_earth'](0.25 + 0.6 * zn)[..., :3]
    rgb = colour * (0.45 + 0.55 * shade[..., None])
    return (np.clip(rgb, 0, 1) * 255).astype(np.uint8)


def make_roads():
    """Return {name: LineString} in projected coordinates."""
    t = np.linspace(0, 1, 400)
    local = {
        'Ridge Road':   np.c_[t * WIDTH, 1500 + 220 * np.sin(2 * np.pi * t * WIDTH / 2500)],
        'South Road':   np.c_[t * WIDTH, 550 + 130 * np.sin(2 * np.pi * t * WIDTH / 1700 + 1)],
        'West Track':   np.c_[1150 + 160 * np.sin(2 * np.pi * t * HEIGHT / 1800), t * HEIGHT],
        'East Track':   np.c_[2900 + 190 * np.cos(2 * np.pi * t * HEIGHT / 2200), t * HEIGHT],
        'Forest Track': np.c_[300 + t * 3400, 2750 - t * 2300 + 90 * np.sin(t * 9)],
    }
    return {k: LineString(v + [X0, Y0]) for k, v in local.items()}


def stations_along(line, interval, start_sp, line_no):
    n = int(line.length // interval) + 1
    rows = []
    for i in range(n):
        p = line.interpolate(i * interval)
        rows.append({'Line': line_no, 'Point': i + 1, 'SP': start_sp + i,
                     'X': round(p.x, 2), 'Y': round(p.y, 2), 'Z': 0.0})
    return rows


def main():
    os.makedirs(OUT, exist_ok=True)
    rng = np.random.default_rng(7)

    # --- Basemap GeoTIFF ---
    nx, ny = int(WIDTH / PIXEL), int(HEIGHT / PIXEL)
    rgb = hillshade_rgb(make_terrain(nx, ny, rng))
    transform = from_origin(X0, Y0 + HEIGHT, PIXEL, PIXEL)
    tif = os.path.join(OUT, 'example_basemap.tif')
    with rasterio.open(tif, 'w', driver='GTiff', width=nx, height=ny, count=3,
                       dtype='uint8', crs=f'EPSG:{EPSG}', transform=transform,
                       compress='deflate') as dst:
        for b in range(3):
            dst.write(rgb[..., b], b + 1)

    # --- Roads shapefile ---
    roads = make_roads()
    gdf = gpd.GeoDataFrame({'name': list(roads)}, geometry=list(roads.values()),
                           crs=f'EPSG:{EPSG}')
    gdf.to_file(os.path.join(OUT, 'example_roads.shp'))

    # --- Receivers (25 m) on the E-W roads + forest track ---
    rec = []
    for i, name in enumerate(['Ridge Road', 'South Road', 'Forest Track']):
        rec += stations_along(roads[name], 25.0, 5001 + 1000 * i, i + 1)
    pd.DataFrame(rec).to_csv(os.path.join(OUT, 'example_receivers.csv'), index=False)

    # --- Sources (50 m) on the N-S tracks ---
    src = []
    for i, name in enumerate(['West Track', 'East Track']):
        src += stations_along(roads[name], 50.0, 1001 + 1000 * i, i + 1)
    pd.DataFrame(src).to_csv(os.path.join(OUT, 'example_sources.csv'), index=False)

    print(f"Wrote example data to {os.path.abspath(OUT)}: "
          f"{len(rec)} receivers, {len(src)} sources, {len(roads)} roads")


if __name__ == '__main__':
    main()
