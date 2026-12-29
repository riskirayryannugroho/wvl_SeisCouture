"""Regenerate the pictures of the Help tab (wvl_SeisCouture_help/images/) by driving
the app through the steps that the help pages describe.

    uv run python tools/make_help_images.py
"""
import os
import sys

import numpy as np
import geopandas as gpd

from make_screenshots import EX, ROOT, open_with, settle, ssd
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle
from PyQt5.QtCore import Qt
from PyQt5.QtWidgets import QApplication

OUT = os.path.join(ROOT, 'wvl_SeisCouture_help', 'images')
WIDTH = 860        # pixels; fits beside the topic list on a laptop screen


def save(app, win, name, widget=None):
    """Whole window scaled to WIDTH, or one *widget* at its real size."""
    settle(app, win)
    pic = (widget or win).grab()
    if widget is None:
        pic = pic.scaledToWidth(WIDTH, Qt.SmoothTransformation)
    pic.save(os.path.join(OUT, name), quality=88)
    print('saved', name)


def new_window(app):
    win = ssd.SeismicSurveyDesigner()
    win.resize(1180, 760)
    win.show()
    settle(app, win)
    open_with(win.on_load_geotiff, os.path.join(EX, 'example_basemap.tif'))
    settle(app, win)
    return win


def words_picture():
    """Drawing for the word list: template, offset, midpoint and bin."""
    fig = Figure(figsize=(8.6, 5.0), dpi=100)
    ax = fig.add_axes([0.01, 0.02, 0.98, 0.96])
    ax.set_xlim(-0.6, 13.6)
    ax.set_ylim(-0.7, 7.4)
    ax.set_aspect('equal')
    ax.axis('off')
    x = np.arange(0, 10.01, 0.4)
    ax.add_patch(Rectangle((1.8, 0.7), 6.6, 4.6, fc='#e8f1fb', ec='#3d6ea5', ls='--'))
    for y in range(0, 7, 1):
        live = (x > 1.8) & (x < 8.4) & (0.7 < y < 5.3)
        ax.plot(x[~live], np.full((~live).sum(), y), '^', color='#9dbbd8', ms=5)
        ax.plot(x[live], np.full(live.sum(), y), '^', color='#1f5fa8', ms=6)
    for sx in np.arange(1, 10, 2.06):
        ax.plot(np.full(12, sx), np.arange(12) * 0.5 + 0.25, '*', color='#e41a1c', ms=6)
    s, r = np.array([5.12, 3.25]), np.array([7.6, 5.0])
    m = (s + r) / 2
    ax.plot(*zip(s, r), color='black', lw=1.8)
    ax.plot(*s, '*', color='#e41a1c', ms=18, mec='black')
    ax.plot(*r, '^', color='#1f5fa8', ms=12, mec='black')
    ax.add_patch(Rectangle(m - 0.22, 0.44, 0.44, fc='#ffd54d', ec='black', zorder=5))
    ax.plot(*m, 'o', color='black', ms=5, zorder=6)

    def label(text, at, xy):
        ax.annotate(text, xy=at, xytext=xy, fontsize=10.5, va='center',
                    arrowprops=dict(arrowstyle='-', color='#666666', lw=0.9),
                    bbox=dict(fc='white', ec='none', pad=1.5), zorder=10)
    label('Receiver line', (10.0, 6.0), (10.7, 6.9))
    label('Live receiver', r, (10.7, 5.9))
    label('Offset = length\nof the black line', s + 0.82 * (r - s), (10.7, 4.8))
    label('Midpoint, inside\na bin (yellow)', m, (10.7, 3.6))
    label('Shot', s, (10.7, 2.5))
    label('Shot template\n(blue area)', (8.4, 1.4), (10.7, 1.4))
    label('Source line', (9.24, 0.25), (10.7, 0.2))
    fig.savefig(os.path.join(OUT, 'words.png'))
    print('saved words.png')


def main():
    os.makedirs(OUT, exist_ok=True)
    app = QApplication(sys.argv)
    app.setStyle('Fusion')
    font = app.font()
    font.setPointSize(9)
    app.setFont(font)
    words_picture()

    # Quick start, step by step
    win = new_window(app)
    win._open_section(ssd.TAB_DESIGN, ssd.SEC_ADD, ssd.SUB_GRID)
    settle(app, win)
    win._grid_rli.setValue(200)
    win._grid_sli.setValue(200)
    save(app, win, 'grid_3d.jpg')
    win._btn_create_grid.click()
    win._open_section(ssd.TAB_DESIGN, ssd.SEC_TEMPLATE)
    win._chk_template.click()
    win._tmpl_along.setValue(800)
    win._tmpl_across.setValue(800)
    save(app, win, 'template.jpg')
    win._open_section(ssd.TAB_FOLD)
    win._btn_calc.click()
    fold = win.data.fold_full
    middle = fold[fold.shape[0] // 2 - 5:fold.shape[0] // 2 + 5,
                  fold.shape[1] // 2 - 5:fold.shape[1] // 2 + 5]
    assert (middle == 32).all(), 'quick_start.html says that the fold in the middle is 32'
    win._vmax_spin.setValue(40)
    save(app, win, 'quick_start.jpg')
    win._open_section(ssd.TAB_DESIGN, ssd.SEC_DELETE)
    settle(app, win)
    save(app, win, 'delete.png', win._rad_del_src.parentWidget())
    win.close()

    # Drawing along a road, then infill
    win = new_window(app)
    roads = os.path.join(EX, 'example_roads.shp')
    open_with(win.on_load_shapefile, roads)
    save(app, win, 'load_data.png', win._btn_load_src.parentWidget())
    win._act_src_line.trigger()
    win._chk_snap.click()
    track = gpd.read_file(roads).set_index('name').geometry['West Track']
    clicks = [track.interpolate(t, normalized=True) for t in (0.05, 0.4, 0.75)]
    win.canvas.temp_vertices = [(p.x, p.y) for p in clicks]
    win.canvas._update_temp_drawing()
    settle(app, win)
    after = track.interpolate(0.9, normalized=True)
    win.canvas._show_snap_ring(win._snap_click(after.x, after.y))
    save(app, win, 'draw_and_snap.jpg')
    win.on_cancel_line()
    open_with(win.on_load_receiver_csv, os.path.join(EX, 'example_receivers.csv'))
    win._open_section(ssd.TAB_DESIGN, ssd.SEC_ADD, ssd.SUB_INFILL)
    win._infill_line_combo.setCurrentIndex(1)
    save(app, win, 'infill.jpg')
    win.close()


if __name__ == '__main__':
    main()
