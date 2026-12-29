"""
Regenerate the README screenshots in ../docs/screenshots/ by driving the real
GUI with the synthetic example data (run make_example_data.py first).

File dialogs are stubbed so the normal load handlers run unchanged.

Run:
    uv run python tools/make_screenshots.py
"""

import os
import sys

import numpy as np
import geopandas as gpd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..'))
EX = os.path.join(ROOT, 'examples', 'dummy')
OUT = os.path.join(ROOT, 'docs', 'screenshots')
sys.path.insert(0, ROOT)

import wvl_SeisCouture as ssd                              # noqa: E402
from PyQt5.QtWidgets import QApplication, QFileDialog      # noqa: E402

_next_path = []
QFileDialog.getOpenFileName = staticmethod(lambda *a, **k: (_next_path.pop(0), ''))


def open_with(handler, path):
    _next_path.append(path)
    handler()


def settle(app, win):
    for _ in range(5):
        app.processEvents()
    win.canvas.draw()
    app.processEvents()


def shot(app, win, name):
    settle(app, win)
    path = os.path.join(OUT, name)
    win.grab().save(path)
    print('saved', path)


def rough_trace(line, n=30, jitter=8.0, seed=0):
    """Coarse, slightly-off vertices along a road, like a hand-clicked trace."""
    rng = np.random.default_rng(seed)
    pts = [line.interpolate(f, normalized=True) for f in np.linspace(0.02, 0.98, n)]
    return [(p.x + rng.uniform(-jitter, jitter), p.y + rng.uniform(-jitter, jitter))
            for p in pts]


def main():
    os.makedirs(OUT, exist_ok=True)
    app = QApplication(sys.argv)
    app.setStyle('Fusion')
    font = app.font()
    font.setPointSize(9)       # usual desktop default; the offscreen platform uses 12
    app.setFont(font)
    win = ssd.SeismicSurveyDesigner()
    win.resize(1500, 900)
    win.show()
    settle(app, win)

    # GIS layers
    open_with(win.on_load_geotiff, os.path.join(EX, 'example_basemap.tif'))
    open_with(win.on_load_shapefile, os.path.join(EX, 'example_roads.shp'))
    win._snap_combo.setCurrentIndex(1)
    win.on_set_snap_layer()

    # Receivers from CSV
    open_with(win.on_load_receiver_csv, os.path.join(EX, 'example_receivers.csv'))

    # Digitize two source lines, snapped to the N-S tracks
    roads = gpd.read_file(os.path.join(EX, 'example_roads.shp')).set_index('name')
    win._chk_snap.setChecked(True)
    win._act_src_line.trigger()
    for seed, name in enumerate(['West Track', 'East Track']):
        win.canvas.temp_vertices = rough_trace(roads.geometry[name], seed=seed)
        win.on_line_finished()

    # Leave an in-progress receiver line on screen to show live digitizing
    win._act_rec_line.trigger()
    win.canvas.temp_vertices = rough_trace(roads.geometry['Ridge Road'], n=8, seed=5)[:4]
    win.canvas._clear_temp_drawing()
    win.canvas.redraw_all(win.data)
    shot(app, win, '01_digitize.png')
    win.on_cancel_line()
    win._act_pan.trigger()

    # Fold
    win._open_section(ssd.TAB_FOLD)
    win.on_calculate_fold()
    win._vmax_spin.setValue(int(np.percentile(win.data.fold_full[win.data.fold_full > 0], 98)))
    shot(app, win, '02_fold_full.png')

    win._fold_type_combo.setCurrentIndex(3)
    shot(app, win, '03_fold_far_offset.png')

    # Statistics, zoomed in on a line crossing with the bin grid shown
    win._fold_type_combo.setCurrentIndex(0)
    win._fold_box.setCurrentIndex(2)
    win.on_bin_grid_toggled(True)
    ax = win.canvas.ax
    cx, cy = roads.geometry['West Track'].intersection(roads.geometry['Ridge Road']).coords[0]
    ax.set_xlim(cx - 300, cx + 300)
    ax.set_ylim(cy - 240, cy + 240)
    win.canvas.redraw_all(win.data)
    shot(app, win, '04_statistics_bingrid.png')

    # Display tab: other symbols, sizes and fold colours, grid over the fold map
    win._open_section(ssd.TAB_DISPLAY)
    win._src_marker.setCurrentIndex(win._src_marker.findData('o'))
    win._src_size.setValue(8)
    win._rec_marker.setCurrentIndex(win._rec_marker.findData('v'))
    win._rec_size.setValue(6)
    win._fold_cmap_combo.setCurrentIndex(win._fold_cmap_combo.findData(ssd.CUSTOM_CMAP))
    shot(app, win, '06_display.png')
    win._on_reset_style()

    # Survey Design tab: infill sources between receivers on CSV line 1 (every 50 m),
    # with a receiver delete polygon in progress
    win.on_bin_grid_toggled(False)
    win._set_fold_visible(False)
    win._infill_line_combo.setCurrentIndex(1)
    win._infill_spacing.setValue(50)
    win._rad_infill_between.setChecked(True)
    ex, ey = roads.geometry['East Track'].intersection(roads.geometry['Ridge Road']).coords[0]
    ax.set_xlim(ex - 1300, ex + 500)
    ax.set_ylim(ey - 700, ey + 700)
    win._open_section(ssd.TAB_DESIGN, ssd.SEC_ADD, ssd.SUB_INFILL)
    win.canvas.redraw_all(win.data)
    shot(app, win, '07_infill_preview.png')
    win.on_create_infill()
    win._rad_del_rec.setChecked(True)
    win._act_del_poly.trigger()          # also opens Survey Design > Delete
    win.canvas.temp_vertices = [(ex - 1150, ey - 250), (ex - 700, ey - 420),
                                (ex - 380, ey - 120), (ex - 650, ey + 230),
                                (ex - 1100, ey + 150)]
    win.canvas.redraw_all(win.data)
    shot(app, win, '05_edit_infill_delete.png')

    win.close()

    # New project: preview of a slanted 3D grid over the basemap
    win = ssd.SeismicSurveyDesigner()
    win.resize(1500, 900)
    win.show()
    open_with(win.on_load_geotiff, os.path.join(EX, 'example_basemap.tif'))
    win._open_section(ssd.TAB_DESIGN, ssd.SEC_ADD, ssd.SUB_GRID)
    win._grid_layout_combo.setCurrentIndex(2)       # 26.6 degrees
    shot(app, win, '08_grid_slant.png')

    # Orthogonal grid with a shot template
    win._grid_layout_combo.setCurrentIndex(0)
    win._put_grid_values({'length': 3900, 'width': 2900, 'rec_line_spacing': 200,
                          'src_line_spacing': 200})
    win.on_create_grid()
    win._tmpl_along.setValue(1000)
    win._tmpl_across.setValue(800)
    win._chk_template.setChecked(True)
    win._open_section(ssd.TAB_DESIGN, ssd.SEC_TEMPLATE)
    win.on_zoom_out_full()
    shot(app, win, '09_shot_template.png')
    win.close()


if __name__ == '__main__':
    main()
