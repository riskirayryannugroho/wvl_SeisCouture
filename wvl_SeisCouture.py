"""
wvl_SeisCouture - seismic survey designer
=======================
Interactive tool for seismic survey design with GIS overlay,
digitizing, fold map calculation, and CSV export.

Requirements:
    pip install PyQt5 matplotlib numpy pandas geopandas rasterio shapely scipy pyproj

Run:
    python wvl_SeisCouture.py
"""

import copy
import ntpath
import sys
import time
import os
import re
import pickle
from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
import rasterio.enums
import rasterio.windows
import shapely
from shapely.geometry import LineString
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import cKDTree

import matplotlib
matplotlib.use('Qt5Agg')
from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg, NavigationToolbar2QT
from matplotlib.figure import Figure
from matplotlib.path import Path as MplPath
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap

from PyQt5.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout,
    QSplitter, QGroupBox, QPushButton, QLabel, QLineEdit,
    QDoubleSpinBox, QSpinBox, QCheckBox, QRadioButton, QComboBox,
    QListWidget, QListWidgetItem, QFileDialog, QMessageBox,
    QToolBar, QToolButton, QTabBar, QStackedWidget, QAction, QActionGroup, QTextEdit, QSizePolicy,
    QScrollArea, QToolBox, QGridLayout, QColorDialog, QAbstractSpinBox,
    QTextBrowser
)
from PyQt5.QtCore import Qt, pyqtSignal, QEvent, QTimer, QUrl
from PyQt5.QtGui import QColor, QDesktopServices, QFont

# ============================================================
# CONSTANTS
# ============================================================

DEFAULT_EPSG = 32654           # WGS 84 / UTM zone 54N
DEFAULT_SRC_INTERVAL = 50  # meters
DEFAULT_REC_INTERVAL = 25  # meters
DEFAULT_SNAP_DIST = 25     # meters
DEFAULT_BIN_SIZE = 25.0      # meters
DEFAULT_RASTER_DPI = 300    # ≈ 2000 px / 14" figsize — raster detail level

SRC_LINE_COLORS = ['#e41a1c', '#ff7f00', '#e6ab02', '#a65628', '#984ea3',
                   '#f781bf', '#d95f02', '#7570b3']
REC_LINE_COLORS = ['#377eb8', '#4daf4a', '#00ced1', '#1f78b4', '#006d2c',
                   '#0570b0', '#2ca25f', '#6a3d9a']

MIN_UI_FONT_PT = 10         # smallest application font size
INFILL_MIN_DIST = 1.0       # m; infill skips positions this close to an existing source
UNDO_LIMIT = 50             # number of edits that can be undone

# General tabs, in display order
TAB_FILE, TAB_DISPLAY, TAB_DESIGN, TAB_FOLD, TAB_HELP = range(5)
# Sections of the Survey Design tab
SEC_ADD, SEC_TEMPLATE, SEC_DELETE = range(3)
# Subtabs of the first section
SUB_DRAW, SUB_GRID, SUB_INFILL = range(3)
STACKING_ENABLED = False      # stacking of fold maps A + B is under maintenance
MODE_SECTION = {'delete_point': (SEC_DELETE, None), 'delete_line': (SEC_DELETE, None),
                'delete_grid': (SEC_DELETE, None),
                'delete_rect': (SEC_DELETE, None), 'delete_poly': (SEC_DELETE, None),
                'grid_area': (SEC_ADD, SUB_GRID), 'move_grid': (SEC_ADD, SUB_GRID),
                'rotate_grid': (SEC_ADD, SUB_GRID)}      # others: SEC_ADD, SUB_DRAW
# Help pages: (file, title, place in the app it is about as _open_section() arguments)
HELP_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'wvl_SeisCouture_help')
HELP_TOPICS = [
    ('quick_start.html',    "Quick start",                   (TAB_FILE,)),
    ('load_data.html',      "Load a map, roads and CSV",     (TAB_FILE,)),
    ('draw_and_snap.html',  "Draw lines and snap to roads",  (TAB_DESIGN, SEC_ADD, SUB_DRAW)),
    ('grid_3d.html',        "Add, move and rotate a 3D grid", (TAB_DESIGN, SEC_ADD, SUB_GRID)),
    ('infill.html',         "Infill sources",                (TAB_DESIGN, SEC_ADD, SUB_INFILL)),
    ('fold_map.html',       "Shot template and fold map",    (TAB_FOLD,)),
    ('delete_and_save.html', "Delete, undo, save and export", (TAB_DESIGN, SEC_DELETE)),
    ('words_and_problems.html', "Word list and problems",    None),
]
HOVER_MODES = ('delete_point', 'delete_line', 'delete_grid')   # highlight what a click deletes
DRAW_MODES = ('source_line', 'receiver_line', 'source_point', 'receiver_point')
RECT_MODES = ('delete_rect', 'grid_area')     # modes that drag a rectangle
NAV_MODES = ('pan', 'zoom_box')     # modes that move the view, not the survey

# Display tab choices: (label, matplotlib name)
MARKERS = [("★ Star", '*'), ("▲ Triangle up", '^'), ("▼ Triangle down", 'v'),
           ("● Circle", 'o'), ("■ Square", 's'), ("◆ Diamond", 'D'),
           ("+ Plus", '+'), ("× Cross", 'x')]
UNFILLED_MARKERS = ('+', 'x')
CUSTOM_CMAP = 'custom'
FOLD_CMAPS = [("Rainbow (jet)", 'jet'), ("Rainbow, smoother (turbo)", 'turbo'),
              ("Purple → yellow (viridis)", 'viridis'),
              ("Purple → orange → yellow (plasma)", 'plasma'),
              ("Yellow → red", 'YlOrRd'), ("Yellow → blue", 'YlGnBu'),
              ("Red → green", 'RdYlGn'), ("Grey", 'Greys'),
              ("Custom colours…", CUSTOM_CMAP)]
SNAP_STEP = 5.0         # metres between the points a road is sampled at
SNAP_PIXELS = 15        # a click this close to a road on screen always snaps
ROAD_GAP = 10.0         # a road ending this close to another one is joined to it (m)
MAX_GRID_STATIONS = 100_000
DEFAULT_TEMPLATE_OFFSET = 1600.0   # metres: 4 line spacings of the default 3D grid
# 3D grid layouts: (label, source line slant in degrees away from orthogonal; None = typed)
GRID_LAYOUTS = [("Orthogonal (90° crossing)", 0.0),
                ("Slant 18.4° (1 across : 3 along)", float(np.degrees(np.arctan(1 / 3)))),
                ("Slant 26.6° (1 across : 2 along)", float(np.degrees(np.arctan(1 / 2)))),
                ("Slant 45° (1 across : 1 along)", 45.0),
                ("Slant, other angle…", None)]
DEFAULT_STYLE = {
    'src_marker': '*', 'src_size': 4.5,     # size = symbol diameter in points
    'rec_marker': '^', 'rec_size': 4.5,
    'fold_cmap': 'jet', 'fold_reverse': False,
    'fold_colors': ['#2c4bd8', '#ffe94a', '#d7191c'],   # custom low / middle / high
    'fold_opacity': 65,                     # percent
}

# ============================================================
# DATA MODEL
# ============================================================

@dataclass
class SurveyLine:
    """One digitized source or receiver line with all generated points."""
    line_id: int
    line_type: str          # 'source' or 'receiver'
    label: str
    vertices: list          # [(x,y)...] raw clicked vertices (unlimited)
    points_df: pd.DataFrame # cols: line_id, point_idx, sp, x, y, z
    interval: float         # spacing in meters
    snapped: bool
    color: str
    grid_id: int = 0        # lines of one 3D grid share an id; 0 = not in a grid


class SurveyData:
    """Central application data store."""

    def __init__(self):
        # GIS layers
        self.raster_dataset = None
        self.raster_epsg: int = DEFAULT_EPSG
        self.vector_layers: list = []       # [{'name': str, 'gdf': GeoDataFrame}]
        self.snap_gdf = None
        self.snap_tree = None
        self.snap_coords = None             # np.ndarray (N,2)
        self.snap_graph = None              # road network between snap_coords
        self.snap_roads = None              # stretch of road each of them is on

        # Loaded CSV survey points
        self.loaded_sources: Optional[pd.DataFrame] = None
        self.loaded_receivers: Optional[pd.DataFrame] = None

        # Digitized lines
        self.source_lines: list = []
        self.receiver_lines: list = []

        # Arbitrary single points
        _arb_cols = ['pt_id', 'sp', 'x', 'y', 'z']
        self.source_arb_pts: pd.DataFrame = pd.DataFrame(columns=_arb_cols)
        self.receiver_arb_pts: pd.DataFrame = pd.DataFrame(columns=_arb_cols)

        # Fold maps
        self.fold_full = None
        self.fold_near = None
        self.fold_mid = None
        self.fold_far = None
        self.fold_x_edges = None
        self.fold_y_edges = None
        self.fold_bin_size: float = DEFAULT_BIN_SIZE
        # Bins may be turned to follow a survey grid. The edges of a fold map are in
        # its own straight frame; rotate_clockwise(xy, turn, (0, 0)) leads to the map.
        self.fold_turn: float = 0.0     # degrees clockwise, see bin_turn()
        self.offset_thresholds: Optional[tuple] = None  # (near_max_m, far_min_m, far_max_m)

        # Loaded / stacked fold maps (Fold Map tab)
        # Each is {'fold': np.ndarray, 'x_edges': np.ndarray, 'y_edges': np.ndarray,
        #          'turn': float}   (no 'turn' = 0, as in older sessions)
        self.fold_map_A: Optional[dict] = None
        self.fold_map_B: Optional[dict] = None
        self.fold_stacked: Optional[dict] = None

    def all_source_points(self) -> pd.DataFrame:
        dfs = []
        if self.loaded_sources is not None and len(self.loaded_sources) > 0:
            tmp = self.loaded_sources.copy()
            tmp['line_id'] = 0
            tmp['point_idx'] = range(1, len(tmp) + 1)
            dfs.append(tmp[['line_id', 'point_idx', 'sp', 'x', 'y', 'z']])
        for sl in self.source_lines:
            dfs.append(sl.points_df[['line_id', 'point_idx', 'sp', 'x', 'y', 'z']])
        if len(self.source_arb_pts) > 0:
            tmp = self.source_arb_pts.copy()
            tmp['line_id'] = -1
            tmp = tmp.rename(columns={'pt_id': 'point_idx'})
            dfs.append(tmp[['line_id', 'point_idx', 'sp', 'x', 'y', 'z']])
        if not dfs:
            return pd.DataFrame(columns=['line_id', 'point_idx', 'sp', 'x', 'y', 'z'])
        return pd.concat(dfs, ignore_index=True)

    def all_receiver_points(self) -> pd.DataFrame:
        dfs = []
        if self.loaded_receivers is not None and len(self.loaded_receivers) > 0:
            tmp = self.loaded_receivers.copy()
            tmp['line_id'] = 0
            tmp['point_idx'] = range(1, len(tmp) + 1)
            dfs.append(tmp[['line_id', 'point_idx', 'sp', 'x', 'y', 'z']])
        for rl in self.receiver_lines:
            dfs.append(rl.points_df[['line_id', 'point_idx', 'sp', 'x', 'y', 'z']])
        if len(self.receiver_arb_pts) > 0:
            tmp = self.receiver_arb_pts.copy()
            tmp['line_id'] = -1
            tmp = tmp.rename(columns={'pt_id': 'point_idx'})
            dfs.append(tmp[['line_id', 'point_idx', 'sp', 'x', 'y', 'z']])
        if not dfs:
            return pd.DataFrame(columns=['line_id', 'point_idx', 'sp', 'x', 'y', 'z'])
        return pd.concat(dfs, ignore_index=True)

    def get_statistics(self) -> dict:
        src_loaded = len(self.loaded_sources) if self.loaded_sources is not None else 0
        rec_loaded = len(self.loaded_receivers) if self.loaded_receivers is not None else 0
        src_dig = sum(len(sl.points_df) for sl in self.source_lines)
        rec_dig = sum(len(rl.points_df) for rl in self.receiver_lines)
        src_arb = len(self.source_arb_pts)
        rec_arb = len(self.receiver_arb_pts)
        s = {
            'src_loaded': src_loaded, 'src_dig': src_dig, 'src_arb': src_arb,
            'src_total': src_loaded + src_dig + src_arb,
            'n_src_lines': len(self.source_lines),
            'rec_loaded': rec_loaded, 'rec_dig': rec_dig, 'rec_arb': rec_arb,
            'rec_total': rec_loaded + rec_dig + rec_arb,
            'n_rec_lines': len(self.receiver_lines),
            'fold_min': None, 'fold_max': None, 'fold_mean': None,
            'fold_median': None, 'fold_coverage': None,
            'near_max': None, 'far_min': None, 'far_max': None,
        }
        if self.fold_full is not None:
            nonzero = self.fold_full[self.fold_full > 0]
            total_bins = self.fold_full.size
            s.update({
                'fold_min': int(self.fold_full.min()),
                'fold_max': int(self.fold_full.max()),
                'fold_mean': float(np.mean(nonzero)) if len(nonzero) else 0.0,
                'fold_median': float(np.median(nonzero)) if len(nonzero) else 0.0,
                'fold_coverage': 100.0 * len(nonzero) / total_bins if total_bins > 0 else 0.0,
            })
        if self.offset_thresholds:
            s['near_max'], s['far_min'], s['far_max'] = self.offset_thresholds
        return s

    def next_src_sp(self) -> int:
        used = set(self.source_arb_pts['sp'].tolist()) if len(self.source_arb_pts) > 0 else set()
        sp = 9001
        while sp in used:
            sp += 1
        return sp

    def next_rec_sp(self) -> int:
        used = set(self.receiver_arb_pts['sp'].tolist()) if len(self.receiver_arb_pts) > 0 else set()
        sp = 19001
        while sp in used:
            sp += 1
        return sp


# ============================================================
# GEOMETRY ENGINE
# ============================================================

def interpolate_points_along_line(vertices: list, interval: float,
                                   start_sp: int = 1001,
                                   z_default: float = 0.0) -> pd.DataFrame:
    """
    Generate evenly spaced points along a multi-segment polyline.
    Supports unlimited vertices for tracing irregular roads/tracks.
    """
    if len(vertices) < 2:
        return pd.DataFrame(columns=['point_idx', 'sp', 'x', 'y', 'z'])
    line = LineString(vertices)
    total_len = line.length
    if total_len < 1e-6:
        return pd.DataFrame(columns=['point_idx', 'sp', 'x', 'y', 'z'])

    # Step in exact `interval` increments for as many full steps as fit on
    # the line. Any leftover distance (< interval) is left uncovered rather
    # than snapping a final point to the endpoint, which would otherwise
    # produce an irregular last segment shorter (or longer, pre-clamp) than
    # `interval`. The tiny epsilon guards against float round-off making an
    # exact multiple (e.g. 300.0 / 25.0) come out as 11.999999999997 steps.
    n_steps = int((total_len + 1e-6) // interval)
    distances = np.arange(n_steps + 1) * interval
    records = []
    for i, d in enumerate(distances):
        pt = line.interpolate(min(d, total_len))
        records.append({
            'point_idx': i + 1,
            'sp': start_sp + i,
            'x': pt.x,
            'y': pt.y,
            'z': z_default,
        })
    return pd.DataFrame(records)


def densify_polyline(vertices: list, step: float) -> np.ndarray:
    """Sample a polyline every *step* metres, returning an (N, 2) coord array.

    Used to snap a whole traced path to a road (snap the dense samples, then
    re-space at the target interval along the snapped path) rather than
    snapping only the interval points, which distorts along-road spacing.
    """
    if len(vertices) < 2:
        return np.array(vertices, dtype=np.float64).reshape(-1, 2)
    line = LineString(vertices)
    total = line.length
    if total < 1e-6:
        return np.array(vertices, dtype=np.float64).reshape(-1, 2)
    dists = np.arange(0.0, total + step * 0.5, step)
    coords = [(line.interpolate(min(d, total)).x,
               line.interpolate(min(d, total)).y) for d in dists]
    return np.array(coords, dtype=np.float64)


def smooth_polyline(vertices: list, iterations: int = 2) -> list:
    """Smooth a polyline with Chaikin's corner-cutting algorithm.

    Endpoints are preserved; each iteration replaces every interior corner
    with two points at the 1/4 and 3/4 positions of its adjacent segments,
    rounding sharp mouse-clicked corners without overshoot. A straight 2-point
    line is returned unchanged in shape.
    """
    pts = [(float(x), float(y)) for x, y in vertices]
    if len(pts) < 3 or iterations < 1:
        return pts
    for _ in range(iterations):
        new_pts = [pts[0]]
        for i in range(len(pts) - 1):
            (px, py), (qx, qy) = pts[i], pts[i + 1]
            new_pts.append((0.75 * px + 0.25 * qx, 0.75 * py + 0.25 * qy))
            new_pts.append((0.25 * px + 0.75 * qx, 0.25 * py + 0.75 * qy))
        new_pts.append(pts[-1])
        pts = new_pts
    return pts


def _dedupe_consecutive(coords: np.ndarray, tol: float = 1e-6) -> np.ndarray:
    """Drop consecutive near-duplicate points.

    Snapping many dense samples to a coarse road grid can map several in a row
    onto the same vertex; those duplicates would otherwise create a degenerate
    or zero-length LineString segment when re-spacing.
    """
    if len(coords) == 0:
        return coords
    keep = [coords[0]]
    for p in coords[1:]:
        if np.hypot(p[0] - keep[-1][0], p[1] - keep[-1][1]) > tol:
            keep.append(p)
    return np.array(keep, dtype=np.float64)


def build_snap_network(snap_gdf: gpd.GeoDataFrame, step: float = SNAP_STEP) -> tuple:
    """Turn the shapes of a layer into (tree, coords, graph, roads) for snapping.

    *coords* holds the original vertices plus extra points, at most *step* metres
    apart, so any place along a road can be snapped to. *graph* links neighbouring
    points with their distance; *roads* numbers the stretch of road each point is on
    (-1 = none). Roads are joined where they cross, and where one
    ends within ROAD_GAP of another, so a route can turn from road to road.
    Point shapes can be snapped to, but have no links. Returns four times
    None if there is nothing to snap to.
    """
    shapes = shapely.get_parts(np.array([g for g in snap_gdf.geometry
                                         if g is not None and not g.is_empty], dtype=object))
    kind = shapely.get_type_id(shapes)
    polygons = shapes[kind == 3]
    lines = np.concatenate([shapes[(kind == 1) | (kind == 2)], shapely.get_rings(polygons)])
    points = shapely.get_coordinates(shapes[kind == 0])

    # Cut the roads where they cross, then sample them
    if len(lines):
        lines = shapely.get_parts(shapely.node(shapely.multilinestrings(
            [shapely.linestrings(shapely.get_coordinates(q)) for q in lines])))
        xy, road = shapely.get_coordinates(shapely.segmentize(lines, step), return_index=True)
    else:
        xy, road = np.empty((0, 2)), np.empty(0, dtype=int)
    if len(xy) + len(points) == 0:
        return None, None, None, None

    _, first, node = np.unique(np.round(np.vstack([xy, points]), 2), axis=0,
                               return_index=True, return_inverse=True)
    node = node.ravel()
    coords = np.vstack([xy, points])[first]
    tree = cKDTree(coords)
    if not len(xy):
        return tree, coords, None, None

    same = road[1:] == road[:-1]
    a, b = node[:len(xy) - 1][same], node[1:len(xy)][same]
    a, b = a[a != b], b[a != b]
    # Join loose road ends to another road close by
    loose = np.flatnonzero(np.bincount(np.concatenate([a, b]), minlength=len(coords)) == 1)
    road_of = np.full(len(coords), -1)
    road_of[node[:len(xy)]] = road
    joins = []
    for end, near in zip(loose, tree.query_ball_point(coords[loose], ROAD_GAP, workers=1)):
        near = [k for k in near if road_of[k] not in (-1, road_of[end])]
        if near:
            joins.append((end, min(near, key=lambda k: np.hypot(*(coords[k] - coords[end])))))
    if joins:
        a, b = (np.concatenate([q, extra]) for q, extra in zip((a, b), np.array(joins).T))
    # One entry per pair: the matrix would add up repeated ones
    a, b = np.unique(np.sort(np.column_stack([a, b]), axis=1), axis=0).T
    length = np.hypot(*(coords[a] - coords[b]).T)
    graph = coo_matrix((length, (a, b)), shape=(len(coords),) * 2).tocsr()
    return tree, coords, graph, road_of


def follow_roads(vertices: list, tree, coords: np.ndarray, graph, roads,
                 max_dist: float) -> np.ndarray:
    """Path through the clicked *vertices* that follows the roads between them.

    A click within *max_dist* of a road moves onto it, and the path runs along the
    roads from each such click to the next. Where several roads are that close, the
    one that gives the most direct route wins, unless the click was clearly on
    another. A click farther away stays where it is, joined by straight lines. If two
    clicks lie on roads that do not connect, the straight line between them is
    snapped wherever a road is close enough.
    """
    clicks = np.asarray(vertices, dtype=np.float64).reshape(-1, 2)

    # Road points each click may move to: the nearest one of every road close by
    options = []
    for click in clicks:
        dist, k = tree.query(click, k=1, workers=1)      # workers=1 required on Windows
        near = [int(k)] if dist <= max_dist else []
        if near and graph is not None:
            close = np.array(tree.query_ball_point(click, max_dist, workers=1))
            close = close[np.argsort(np.hypot(*(coords[close] - click).T), kind='stable')]
            near = close[np.sort(np.unique(roads[close], return_index=True)[1])][:6].tolist()
        options.append(near)

    def away(i):         # moving a click costs more than a detour of the same length
        return 3 * np.hypot(*(coords[options[i]] - clicks[i]).T) if options[i] else np.zeros(1)

    # Cheapest way to each option of each click, coming from the options of the one before
    cost, steps = away(0), []
    for i in range(len(clicks) - 1):
        a, b = options[i], options[i + 1]
        straight = float(np.hypot(*(clicks[i + 1] - clicks[i])))
        limit = 3 * straight + 200 + 6 * max_dist        # a longer detour is no route
        length = np.full((max(len(a), 1), max(len(b), 1)), limit)
        before = None
        if a and b and graph is not None:
            found, before = dijkstra(graph, directed=False, indices=a, limit=limit,
                                     return_predecessors=True)
            length = np.minimum(found[:, b], limit)
        total = cost[:, None] + length
        steps.append((total.argmin(axis=0), length < limit, before))
        cost = total.min(axis=0) + away(i + 1)

    # Walk back from the last click to find the choice made at each click
    pick = [int(cost.argmin())]
    for came_from, _, _ in steps[::-1]:
        pick.append(int(came_from[pick[-1]]))
    pick.reverse()
    ends = np.array([coords[o[p]] if o else c for o, p, c in zip(options, pick, clicks)])

    path = [ends[:1]]
    last = None                      # road points of the previous stretch, if it followed roads
    for i, (_, connected, before) in enumerate(steps):
        route = None
        if connected[pick[i], pick[i + 1]]:
            route = [options[i + 1][pick[i + 1]]]
            while route[-1] != options[i][pick[i]]:
                route.append(int(before[pick[i], route[-1]]))
            route.reverse()
            # A click just beside a junction lands on the side road: leave out that
            # short way in and back
            if last:
                n = 0
                while n + 1 < min(len(last), len(route)) and last[-2 - n] == route[n + 1]:
                    n += 1
                if n and np.hypot(*np.diff(coords[route[:n + 1]], axis=0).T).sum() <= max_dist:
                    path[-1] = path[-1][:-n]
                    route = route[n:]
            path.append(coords[route])
        elif options[i] and options[i + 1]:
            fine = densify_polyline([ends[i], ends[i + 1]], SNAP_STEP)
            d, k = tree.query(fine, k=1, workers=1)
            path.append(np.where((d <= max_dist)[:, None], coords[k], fine))
        else:
            path.append(ends[i:i + 2])
        last = route
    return _dedupe_consecutive(np.vstack(path))


# ============================================================
# FOLD ENGINE
# ============================================================

def bin_turn(direction: float) -> float:
    """Clockwise turn of square bins that lines them up with a compass direction.
    Square bins look the same every 90 degrees, so -45 <= turn < 45 is enough."""
    turn = round((direction - 90.0 + 45.0) % 90.0 - 45.0, 4)
    return turn if abs(turn) > 1e-3 else 0.0


def live_pairs(src_xy: np.ndarray, rec_xy: np.ndarray, live: tuple) -> np.ndarray:
    """(sources, receivers) mask: which receivers record which source.

    *live* = (max offset along the receiver lines, max offset across them, direction
    of the receiver lines in degrees from north). In regular geometry these two
    offsets fully define the shot template that is rolled one line at a time
    (Vermeer 2012, sections 2.3.3.5 and 4.1.2). One edge of the template is left
    out, so that templates side by side share no receiver and the fold is regular.
    """
    max_along, max_across, direction = live
    az = np.radians(direction)
    dx = rec_xy[:, 0].reshape(1, -1) - src_xy[:, 0:1]
    dy = rec_xy[:, 1].reshape(1, -1) - src_xy[:, 1:2]
    along = dx * np.sin(az) + dy * np.cos(az)
    across = dy * np.sin(az) - dx * np.cos(az)
    eps = 0.001
    return ((along > eps - max_along) & (along <= max_along + eps)
            & (across > eps - max_across) & (across <= max_across + eps))


def calculate_fold_map(src_xy: np.ndarray, rec_xy: np.ndarray,
                        bin_size: float = 25.0,
                        x_edges: np.ndarray = None,
                        y_edges: np.ndarray = None,
                        nudge: float = 0.0, live: tuple = None):
    """
    Compute full-offset CMP fold map using chunked vectorized broadcasting.
    CMP = midpoint between each source-receiver pair.
    *nudge* shifts the automatic bin edges a hair down. Turned coordinates carry
    round-off, which would scatter midpoints lying exactly on an edge.
    *live* limits the receivers of each source, see live_pairs(); None = all live.
    """
    n_src, n_rec = len(src_xy), len(rec_xy)
    if n_src == 0 or n_rec == 0:
        return None, x_edges, y_edges

    if x_edges is None:
        x_min = min(src_xy[:, 0].min(), rec_xy[:, 0].min()) - bin_size - nudge
        x_max = max(src_xy[:, 0].max(), rec_xy[:, 0].max()) + bin_size
        y_min = min(src_xy[:, 1].min(), rec_xy[:, 1].min()) - bin_size - nudge
        y_max = max(src_xy[:, 1].max(), rec_xy[:, 1].max()) + bin_size
        x_edges = np.arange(x_min, x_max + bin_size, bin_size)
        y_edges = np.arange(y_min, y_max + bin_size, bin_size)

    ny = len(y_edges) - 1
    nx = len(x_edges) - 1
    fold = np.zeros((ny, nx), dtype=np.float32)

    CHUNK = 500
    for i in range(0, n_src, CHUNK):
        src_chunk = src_xy[i:i + CHUNK]                       # (chunk, 2)
        cmp_x = (src_chunk[:, 0:1] + rec_xy[:, 0].reshape(1, -1)) / 2.0
        cmp_y = (src_chunk[:, 1:2] + rec_xy[:, 1].reshape(1, -1)) / 2.0
        if live:
            on = live_pairs(src_chunk, rec_xy, live)
            cmp_x, cmp_y = cmp_x[on], cmp_y[on]
        h, _, _ = np.histogram2d(cmp_x.ravel(), cmp_y.ravel(),
                                  bins=[x_edges, y_edges])
        fold += h.T.astype(np.float32)
    return fold, x_edges, y_edges


def calculate_offset_fold_maps(src_xy: np.ndarray, rec_xy: np.ndarray,
                                 x_edges: np.ndarray, y_edges: np.ndarray,
                                 mode: str = 'auto',
                                 near_threshold=None,
                                 far_threshold=None,
                                 far_max=None, live: tuple = None):
    """
    Compute near/mid/far offset fold maps.
    Auto mode: split at 33rd and 66th percentile; far_max = max offset.
    Manual mode: use supplied near_threshold, far_threshold, and far_max.
    Far offset is value-bounded: far_threshold <= off <= far_max.
    *live* limits the receivers of each source, see live_pairs(); None = all live.
    """
    n_src, n_rec = len(src_xy), len(rec_xy)
    if n_src == 0 or n_rec == 0:
        return None, None, None, None, None, None

    if mode == 'auto':
        # Sample up to 5000 sources for percentile estimation
        sample = src_xy[::max(1, n_src // 5000)]
        off_x = sample[:, 0:1] - rec_xy[:, 0].reshape(1, -1)
        off_y = sample[:, 1:2] - rec_xy[:, 1].reshape(1, -1)
        all_off = np.sqrt(off_x ** 2 + off_y ** 2)
        all_off = all_off[live_pairs(sample, rec_xy, live)] if live else all_off.ravel()
        if not len(all_off):
            return None, None, None, None, None, None
        near_max = float(np.percentile(all_off, 33))
        far_min  = float(np.percentile(all_off, 66))
        far_max  = float(np.max(all_off))
    else:
        near_max = near_threshold
        far_min  = far_threshold
        if far_max is None:
            far_max = float('inf')

    ny, nx = len(y_edges) - 1, len(x_edges) - 1
    fold_near = np.zeros((ny, nx), dtype=np.float32)
    fold_mid  = np.zeros((ny, nx), dtype=np.float32)
    fold_far  = np.zeros((ny, nx), dtype=np.float32)

    CHUNK = 500
    for i in range(0, n_src, CHUNK):
        src_chunk = src_xy[i:i + CHUNK]
        cmp_x = (src_chunk[:, 0:1] + rec_xy[:, 0].reshape(1, -1)) / 2.0
        cmp_y = (src_chunk[:, 1:2] + rec_xy[:, 1].reshape(1, -1)) / 2.0
        off = np.sqrt((src_chunk[:, 0:1] - rec_xy[:, 0].reshape(1, -1)) ** 2 +
                      (src_chunk[:, 1:2] - rec_xy[:, 1].reshape(1, -1)) ** 2)

        if live:
            on = live_pairs(src_chunk, rec_xy, live)
            cmp_x, cmp_y, off = cmp_x[on], cmp_y[on], off[on]
        for fold_arr, mask in [
            (fold_near, off < near_max),
            (fold_mid,  (off >= near_max) & (off < far_min)),
            (fold_far,  (off >= far_min) & (off <= far_max)),
        ]:
            cx, cy = cmp_x[mask], cmp_y[mask]
            if len(cx) > 0:
                h, _, _ = np.histogram2d(cx, cy, bins=[x_edges, y_edges])
                fold_arr += h.T.astype(np.float32)

    return fold_near, fold_mid, fold_far, near_max, far_min, far_max


# ============================================================
# FOLD MAP I/O HELPERS
# ============================================================

def export_fold_to_csv(fold: np.ndarray, x_edges: np.ndarray,
                       y_edges: np.ndarray, filepath: str, turn: float = 0.0) -> None:
    """Export a 2-D fold array as a CSV with columns x_center, y_center, fold.

    Only non-zero bins are written (zeros are masked for display anyway).
    Centres are real map coordinates. Turned bins add the columns bin_direction
    (degrees from north) and bin_size, which are needed to load the map again.
    """
    x_centers = (x_edges[:-1] + x_edges[1:]) / 2.0
    y_centers = (y_edges[:-1] + y_edges[1:]) / 2.0
    rows = []
    for iy in range(fold.shape[0]):
        for ix in range(fold.shape[1]):
            v = fold[iy, ix]
            if v > 0:
                rows.append((x_centers[ix], y_centers[iy], float(v)))
    df = pd.DataFrame(rows, columns=['x_center', 'y_center', 'fold'])
    if turn and len(df):
        df[['x_center', 'y_center']] = rotate_clockwise(
            df[['x_center', 'y_center']].to_numpy(), turn, (0.0, 0.0))
        df['bin_direction'] = round(90.0 + turn, 4)
        df['bin_size'] = round(float(x_edges[1] - x_edges[0]), 4)
    df['x_center'] = df['x_center'].round(3)
    df['y_center'] = df['y_center'].round(3)
    df['fold'] = df['fold'].astype(int)
    df.to_csv(filepath, index=False)


def _load_turned_fold(df: pd.DataFrame) -> dict:
    """Rebuild a fold map whose bins are turned (see export_fold_to_csv)."""
    if 'bin_size' not in df.columns:
        raise ValueError("CSV with a bin_direction column must also have a bin_size column.")
    turn, size = bin_turn(float(df['bin_direction'].iloc[0])), float(df['bin_size'].iloc[0])
    xy = rotate_clockwise(df[['x_center', 'y_center']].to_numpy(), -turn, (0.0, 0.0))
    low = xy.min(axis=0)
    cell = np.round((xy - low) / size).astype(int)
    low = low + (xy - low - cell * size).mean(axis=0)      # average out rounding in the file
    nx, ny = cell.max(axis=0) + 1
    fold = np.zeros((ny, nx), dtype=np.float32)
    fold[cell[:, 1], cell[:, 0]] = df['fold']
    return {'fold': fold, 'turn': turn,
            'x_edges': low[0] + (np.arange(nx + 1) - 0.5) * size,
            'y_edges': low[1] + (np.arange(ny + 1) - 0.5) * size}


def load_fold_from_csv(filepath: str) -> dict:
    """Load a fold map CSV (x_center, y_center, fold) and reconstruct the grid.

    Bin size is inferred from the minimum spacing between unique x-center values.
    Returns {'fold': np.ndarray, 'x_edges': np.ndarray, 'y_edges': np.ndarray}.
    """
    df = pd.read_csv(filepath)
    df.columns = [c.strip().lower() for c in df.columns]
    required = {'x_center', 'y_center', 'fold'}
    if not required.issubset(df.columns):
        raise ValueError(f"CSV must contain columns: {required}. Found: {list(df.columns)}")

    if 'bin_direction' in df.columns and len(df) and bin_turn(df['bin_direction'].iloc[0]):
        return _load_turned_fold(df)

    xs = np.sort(df['x_center'].unique())
    ys = np.sort(df['y_center'].unique())

    if len(xs) < 2 or len(ys) < 2:
        # Single row/col – bin size cannot be inferred; fall back to difference
        if len(xs) == 1 and len(ys) >= 2:
            bin_size = float(np.min(np.diff(ys)))
        elif len(ys) == 1 and len(xs) >= 2:
            bin_size = float(np.min(np.diff(xs)))
        else:
            raise ValueError("Not enough distinct bin positions to infer bin size.")
    else:
        bin_size = float(min(np.min(np.diff(xs)), np.min(np.diff(ys))))

    half = bin_size / 2.0
    x_edges = np.arange(xs[0] - half, xs[-1] + half + bin_size * 0.01, bin_size)
    y_edges = np.arange(ys[0] - half, ys[-1] + half + bin_size * 0.01, bin_size)

    nx = len(x_edges) - 1
    ny = len(y_edges) - 1
    fold = np.zeros((ny, nx), dtype=np.float32)

    for _, row in df.iterrows():
        ix = int(round((row['x_center'] - xs[0]) / bin_size))
        iy = int(round((row['y_center'] - ys[0]) / bin_size))
        if 0 <= ix < nx and 0 <= iy < ny:
            fold[iy, ix] = float(row['fold'])

    return {'fold': fold, 'x_edges': x_edges, 'y_edges': y_edges}


def stack_fold_maps(map_a: dict, map_b: dict) -> dict:
    """Stack two fold maps by summing values in matching bins onto a union grid.

    Both maps must share the same bin size (within 0.1 m).
    Different spatial extents are handled by expanding to the union bounding box.
    Bins must have the same direction. Map B moves to the nearest bin of map A,
    by at most half a bin each way; 'shift' reports that distance.
    Returns a fold map dict plus 'shift' (metres).
    """
    turn_a, turn_b = map_a.get('turn', 0.0), map_b.get('turn', 0.0)
    if abs(turn_a - turn_b) > 1e-3:
        raise ValueError(
            f"Bin directions differ: Map A = {90 + turn_a:g}°, Map B = {90 + turn_b:g}° from north. "
            "Calculate both maps with the same bin direction (Fold Map > Calculate Fold Map) to stack them.")

    xa, ya, fa = map_a['x_edges'], map_a['y_edges'], map_a['fold']
    xb, yb, fb = map_b['x_edges'], map_b['y_edges'], map_b['fold']

    dx_a = xa[1] - xa[0]
    dx_b = xb[1] - xb[0]
    if abs(dx_a - dx_b) > 0.1:
        raise ValueError(
            f"Bin sizes differ: Map A = {dx_a:.2f} m, Map B = {dx_b:.2f} m. "
            "Both surveys must use the same bin size to stack.")

    bin_size = dx_a

    x_min = min(xa[0], xb[0])
    x_max = max(xa[-1], xb[-1])
    y_min = min(ya[0], yb[0])
    y_max = max(ya[-1], yb[-1])

    x_edges = np.arange(x_min, x_max + bin_size * 0.01, bin_size)
    y_edges = np.arange(y_min, y_max + bin_size * 0.01, bin_size)

    stacked = np.zeros((len(y_edges) - 1, len(x_edges) - 1), dtype=np.float32)

    def _place(fmap, x_e, y_e):
        ix0 = int(round((x_e[0] - x_min) / bin_size))
        iy0 = int(round((y_e[0] - y_min) / bin_size))
        ny_f, nx_f = fmap.shape
        stacked[iy0:iy0 + ny_f, ix0:ix0 + nx_f] += fmap

    _place(fa, xa, ya)
    _place(fb, xb, yb)

    off = [(b - a) / bin_size for a, b in ((xa[0], xb[0]), (ya[0], yb[0]))]
    shift = float(np.hypot(*[(o - round(o)) * bin_size for o in off]))
    return {'fold': stacked, 'x_edges': x_edges, 'y_edges': y_edges,
            'turn': turn_a, 'shift': shift}


# ============================================================
# POINT SEARCH HELPER
# ============================================================

def _find_nearest_point(mx, my, data, tolerance, include_src=True, include_rec=True):
    """Return dict describing the closest survey point within *tolerance*,
    or None if nothing qualifies. include_src / include_rec restrict the search.

    Returned keys: collection, x, y, sp, line_obj, df_index
    collection values: 'loaded_src', 'loaded_rec', 'arb_src', 'arb_rec',
                       'line_src', 'line_rec'
    """
    best_d2 = tolerance ** 2
    best = None

    def _check(df, collection, line_obj=None):
        nonlocal best_d2, best
        if df is None or len(df) == 0:
            return
        xs, ys = df['x'].values, df['y'].values
        d2 = (xs - mx) ** 2 + (ys - my) ** 2
        i = int(np.argmin(d2))
        if d2[i] < best_d2:
            best_d2 = d2[i]
            best = {
                'collection': collection,
                'x': float(xs[i]),
                'y': float(ys[i]),
                'sp': int(df['sp'].iloc[i]) if 'sp' in df.columns else 0,
                'line_obj': line_obj,
                'df_index': df.index[i],
            }

    if include_src:
        _check(data.loaded_sources, 'loaded_src')
        _check(data.source_arb_pts, 'arb_src')
        for sl in data.source_lines:
            _check(sl.points_df, 'line_src', sl)
    if include_rec:
        _check(data.loaded_receivers, 'loaded_rec')
        _check(data.receiver_arb_pts, 'arb_rec')
        for rl in data.receiver_lines:
            _check(rl.points_df, 'line_rec', rl)
    return best


def _loaded_line_values(df: pd.DataFrame) -> np.ndarray:
    """Per-point CSV line number of a loaded station table (0 when the CSV had none)."""
    if 'line' in df.columns:
        return pd.to_numeric(df['line'], errors='coerce').fillna(0).astype(int).values
    return np.zeros(len(df), dtype=int)


def _find_nearest_line(mx, my, data, tolerance, include_src=True, include_rec=True):
    """Return the whole line that owns the survey point nearest the cursor.

    Digitized lines are returned as their SurveyLine; CSV-loaded stations are
    grouped by their Line column (the whole CSV if it had none). Arbitrary
    points belong to no line, so they return None.

    Returned keys: collection, line_obj, mask, label, x, y
    """
    pt = _find_nearest_point(mx, my, data, tolerance, include_src, include_rec)
    if pt is None or pt['collection'] in ('arb_src', 'arb_rec'):
        return None
    col = pt['collection']
    if col in ('line_src', 'line_rec'):
        lo = pt['line_obj']
        return {'collection': col, 'line_obj': lo, 'mask': None, 'label': lo.label,
                'x': lo.points_df['x'].values, 'y': lo.points_df['y'].values}

    df = data.loaded_sources if col == 'loaded_src' else data.loaded_receivers
    vals = _loaded_line_values(df)
    line_val = int(vals[df.index.get_loc(pt['df_index'])])
    mask = vals == line_val
    kind = 'source' if col == 'loaded_src' else 'receiver'
    label = (f"loaded {kind} CSV line {line_val}" if len(np.unique(vals)) > 1
             else f"all loaded {kind} CSV points")
    return {'collection': col, 'line_obj': None, 'mask': mask, 'label': label,
            'x': df['x'].values[mask], 'y': df['y'].values[mask]}


def _find_nearest_grid(mx, my, data, tolerance, include_src=True, include_rec=True):
    """Return the 3D grid that owns the grid station nearest the cursor, or None.

    Only the included kinds are searched and returned. Infill made on a grid's
    receiver lines belongs to the grid. Returned keys: grid_id, label, x, y
    """
    lines = [l for l in (data.source_lines if include_src else [])
             + (data.receiver_lines if include_rec else [])
             if l.grid_id and len(l.points_df)]
    if not lines:
        return None
    xy = [l.points_df[['x', 'y']].to_numpy(dtype=np.float64) for l in lines]
    owner = np.repeat([l.grid_id for l in lines], [len(q) for q in xy])
    xy = np.vstack(xy)
    dist = np.hypot(xy[:, 0] - mx, xy[:, 1] - my)
    i = int(dist.argmin())
    if dist[i] > tolerance:
        return None
    grid_id = int(owner[i])
    mine = owner == grid_id
    return {'grid_id': grid_id, 'label': f"grid {grid_id}", 'x': xy[mine, 0], 'y': xy[mine, 1]}


def receiver_interval(rec_xyz: np.ndarray) -> float:
    """Usual distance between neighbouring receivers (0 for fewer than two)."""
    gaps = np.hypot(np.diff(rec_xyz[:, 0]), np.diff(rec_xyz[:, 1]))
    gaps = gaps[gaps > 0]
    return max(round(float(np.median(gaps)), 1), 0.1) if len(gaps) else 0.0


def infill_step(spacing: float, interval: float) -> tuple:
    """(source spacing in receiver intervals, whether it is a whole multiple or
    fraction). Within 2 % of one counts as exact: receivers on a bend are
    slightly closer in a straight line than along the road."""
    step = spacing / interval
    exact = float(round(step)) if step >= 1 else 1.0 / round(1.0 / step)
    return (exact, True) if abs(step - exact) <= 0.02 * exact else (step, False)


def infill_points_on_line(rec_xyz: np.ndarray, spacing: float, mode: str = 'between',
                          max_gap_factor: float = 3.0) -> np.ndarray:
    """Source positions every *spacing* metres along one receiver line.

    rec_xyz : (N, 3) receiver x, y, z ordered along the line.
    mode    : 'same'    - start on the first receiver
              'between' - start midway between receivers
    A whole multiple of the receiver interval therefore stays on (or midway
    between) receivers all along the line. A gap where receivers are missing is
    filled at the same spacing, unless it is longer than max_gap_factor x the
    receiver interval (a line break, or two lines in one CSV without a Line column).
    Returns an (M, 3) array.
    """
    rec = np.asarray(rec_xyz, dtype=np.float64).reshape(-1, 3)
    if len(rec) > 1:                      # ignore repeated receivers
        moved = np.hypot(np.diff(rec[:, 0]), np.diff(rec[:, 1])) > 0
        rec = rec[np.concatenate([[True], moved])]
    if len(rec) < 2:
        return rec.copy() if mode == 'same' else np.empty((0, 3))

    interval = receiver_interval(rec)
    step, _ = infill_step(spacing, interval)
    gaps = np.hypot(np.diff(rec[:, 0]), np.diff(rec[:, 1]))
    # Station number of every receiver: 0, 1, 2 ... counting missing ones too
    stations = np.concatenate([[0.0], np.cumsum(np.maximum(1, np.round(gaps / interval)))])
    start = 0.0 if mode == 'same' else min(step, 1.0) / 2.0
    n = int(np.floor((stations[-1] - start) / step + 1e-9)) + 1
    at = np.minimum(start + np.arange(max(n, 0)) * step, stations[-1])

    seg = np.clip(np.searchsorted(stations, at + 1e-9, side='right') - 1, 0, len(gaps) - 1)
    on_receiver = np.abs(at - np.round(at)) < 1e-6
    on_receiver &= np.isin(np.round(at), stations)
    keep = on_receiver | (gaps[seg] <= max_gap_factor * interval)
    at = at[keep]
    return np.column_stack([np.interp(at, stations, rec[:, k]) for k in range(3)])


def rotate_clockwise(xy: np.ndarray, degrees: float, centre) -> np.ndarray:
    """Turn (N, 2) points about *centre*; clockwise, like a compass direction."""
    a = np.radians(degrees)
    turn = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
    return (np.asarray(xy, dtype=np.float64) - centre) @ turn + centre


def grid_station_estimate(p: dict) -> float:
    """Approximate number of stations grid_lines() would return."""
    return (p['length'] / p['rec_spacing'] + 1) * (p['width'] / p['rec_line_spacing'] + 1) \
        + (p['length'] / p['src_line_spacing'] + 1) * (p['width'] / p['src_spacing'] + 1)


def grid_lines(p: dict) -> tuple:
    """Station positions of a 3D grid: (receiver lines, source lines), each a
    list of (N, 2) arrays.

    'u' runs along the receiver lines and 'v' across them. Receivers form a
    regular lattice centred in the area. Sources sit half a station away from it,
    both along and across, so a source never falls on a receiver. A slanted source
    line moves tan(slant) metres along u for every metre across, and lines are cut
    at the edge of the area. Source line spacing is measured along the receiver
    lines and source spacing across them, whatever the slant.
    """
    half_l, half_w, eps = p['length'] / 2, p['width'] / 2, 1e-6
    ri, rli, si, sli = (p['rec_spacing'], p['rec_line_spacing'],
                        p['src_spacing'], p['src_line_spacing'])

    def centred(size, step):
        n = int((size + eps) // step) + 1
        return (np.arange(n) - (n - 1) / 2) * step

    rec_u, rec_v = centred(p['length'], ri), centred(p['width'], rli)
    receivers = [np.column_stack([rec_u, np.full(len(rec_u), v)]) for v in rec_v]

    # Source rows, on a lattice that starts half a station from a receiver line
    k = np.arange(np.ceil((-half_w - rec_v[0] - eps) / si - 0.5),
                  np.floor((half_w - rec_v[0] + eps) / si - 0.5) + 1)
    src_v = rec_v[0] + (k + 0.5) * si
    shift = k * si * np.tan(np.radians(p['slant']))
    # First line: midway between receivers, with the leftover length shared evenly
    first = rec_u[0] + ri / 2
    left_over = (half_l - first) % sli
    first += (left_over / 2 // ri) * ri
    sources = []
    if len(k):
        m0 = int(np.floor((-half_l - first - shift.max()) / sli))
        m1 = int(np.ceil((half_l - first - shift.min()) / sli))
        for m in range(m0, m1 + 1):
            u = first + m * sli + shift
            inside = np.abs(u) <= half_l + eps
            if inside.any():
                sources.append(np.column_stack([u[inside], src_v[inside]]))

    az = np.radians(p['azimuth'])
    along, across = (np.sin(az), np.cos(az)), (-np.cos(az), np.sin(az))
    turn = np.array([along, across])
    centre = np.array([p['centre_x'], p['centre_y']])
    return ([q @ turn + centre for q in receivers], [q @ turn + centre for q in sources])


def grid_midpoints_centred(p: dict) -> bool:
    """True if all midpoints fall on one regular lattice, i.e. can sit in the
    centre of natural bins (half the receiver by half the source spacing): each
    source row must shift by whole receiver stations, and receiver lines must be
    a whole number of source rows apart."""
    shift = p['src_spacing'] * np.tan(np.radians(p['slant'])) / p['rec_spacing']
    rows = p['rec_line_spacing'] / p['src_spacing']
    return all(abs(q - round(q)) < 1e-3 for q in (shift, rows))


# ============================================================
# MAP CANVAS
# ============================================================

class MapCanvas(FigureCanvasQTAgg):
    """
    Embedded matplotlib canvas with interactive digitizing support.

    Modes:
        'pan'            - drag to move the map (matplotlib handles the drag)
        'zoom_box'       - drag a box to zoom in (matplotlib handles the drag)
        'source_line'    - click many vertices, right-click / double-click to finish
        'receiver_line'  - same as source_line
        'source_point'   - each left-click places one source point immediately
        'receiver_point' - each left-click places one receiver point immediately
        'delete_point'   - left-click removes the nearest point
        'delete_line'    - left-click removes the whole line under the cursor
        'delete_grid'    - left-click removes the whole 3D grid under the cursor
        'delete_rect'    - drag a rectangle; points inside are removed
        'grid_area'      - drag a rectangle; it becomes the area of the 3D grid
        'move_grid'      - drag a 3D grid to another place
        'rotate_grid'    - drag around the centre of a 3D grid to turn it
        'delete_poly'    - click polygon vertices, right-click / double-click to close
    """

    # Qt signals
    point_added       = pyqtSignal(float, float)  # vertex added to in-progress line
    line_finished     = pyqtSignal()              # line digitizing completed
    arb_point_placed  = pyqtSignal(float, float)  # arbitrary single point placed
    mouse_moved       = pyqtSignal(float, float)  # cursor moved (for status bar)
    point_delete_requested = pyqtSignal(float, float)  # left-click in delete_point mode
    line_delete_requested  = pyqtSignal(float, float)  # left-click in delete_line mode
    grid_delete_requested  = pyqtSignal(float, float)  # left-click in delete_grid mode
    area_selected          = pyqtSignal(object)        # [(x, y), ...] rectangle / polygon
    move_started           = pyqtSignal(float, float)  # press in move / rotate_grid mode
    move_finished          = pyqtSignal(float, float)  # dx, dy of the drag
    rotating               = pyqtSignal(float)         # degrees clockwise, while dragging
    rotate_finished        = pyqtSignal(float)         # degrees clockwise

    def __init__(self, parent=None):
        self.fig = Figure(figsize=(14, 14), dpi=100)
        self.ax = self.fig.add_subplot(111)
        self.ax.set_aspect('equal')
        super().__init__(self.fig)
        self._raster_dpi: int = DEFAULT_RASTER_DPI
        self.setParent(parent)
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)

        # Digitize state
        self.mode: str = 'pan'
        self.temp_vertices: list = []
        self._temp_line = None
        self._temp_scatter = None
        self._last_click_time: float = 0.0

        # Delete-mode hover state
        self._hover_artist = None
        self._hover_data = None   # SurveyData reference set by main window
        self._del_src: bool = True   # delete target, set in Survey Design > Delete
        self._del_rec: bool = True

        # delete_rect drag state
        self._rect_start = None
        self._rect_patch = None

        # Snapping while drawing, set by the main window
        self.snap_point = lambda x, y: None      # -> (x, y) on a road, or None
        self.snap_path = lambda vertices: None   # -> (N, 2) path along the roads, or None
        self._snap_ring = None                   # shows where a click will snap

        # move_grid / rotate_grid drag state
        self._move_from = None       # (x, y) of the press
        self._move_delta = (0.0, 0.0)
        self._turn_centre = None     # set while rotating, None while moving
        self._turn_deg = 0.0
        self._move_pts = None        # stations being moved (thinned out)
        self._move_ghost = None

        # Display flags (controlled by MainWindow)
        self._show_fold: bool = False
        self._fold_type: str = 'full'       # 'full', 'near', 'mid', 'far'
        self._fold_source: str = 'survey'   # 'survey' | 'loaded_A' | 'loaded_B' | 'stacked'
        self._show_sources: bool = True
        self._show_receivers: bool = True
        self._show_raster: bool = True
        self._show_vectors: bool = True
        self._fold_vmin: int = 0      # fold at the lowest colour
        self._fold_vmax: int = 100    # fold at the highest colour
        self.style: dict = dict(DEFAULT_STYLE)   # symbols and fold colours (Display tab)
        self._colorbar = None
        self._preview_pts = None      # planned sources, (M, 2 or 3) array or None
        self._preview_rec = None      # planned receivers, likewise
        self._preview_artists = []

        # Home extent (user-saved view)
        self._home_xlim = None
        self._home_ylim = None

        # Bin grid
        self._show_bin_grid: bool = False
        self.bin_turn: float = 0.0    # for the bin grid while no fold map exists

        # Raster zoom-refresh state
        self._raster_im = None      # current AxesImage artist for the raster
        self._last_data = None      # SurveyData ref, for the debounced refresh
        self._raster_refresh_timer = QTimer(self)
        self._raster_refresh_timer.setSingleShot(True)
        self._raster_refresh_timer.timeout.connect(self._refresh_raster_for_view)
        self.ax.callbacks.connect('xlim_changed', self._on_view_changed)
        self.ax.callbacks.connect('ylim_changed', self._on_view_changed)

        # Connect matplotlib mouse events
        self.mpl_connect('button_press_event',   self._on_mouse_press)
        self.mpl_connect('button_release_event', self._on_mouse_release)
        self.mpl_connect('motion_notify_event',  self._on_mouse_move)
        self.mpl_connect('scroll_event',         self._on_scroll)

    def set_cursor(self, cursor):
        # matplotlib may only pick the cursor while it handles the mouse
        if getattr(self, 'mode', 'pan') in NAV_MODES:
            super().set_cursor(cursor)

    def set_mode(self, mode: str):
        self.mode = mode
        if mode == 'pan':
            self.setCursor(Qt.OpenHandCursor)
        elif mode in ('source_point', 'receiver_point'):
            self.setCursor(Qt.PointingHandCursor)
        elif mode in HOVER_MODES:
            self.setCursor(Qt.ForbiddenCursor)
        else:
            self.setCursor(Qt.CrossCursor)
        # Clear in-progress line / polygon when switching to another mode
        if mode not in ('source_line', 'receiver_line', 'delete_poly'):
            self.temp_vertices.clear()
            self._clear_temp_drawing()
        self._clear_rect_drag()
        self._clear_move_drag()
        self._show_snap_ring(None)
        # Clear hover highlight when leaving delete mode
        if mode not in HOVER_MODES:
            self._clear_hover_marker()
            self._hover_data = None

    def _finish_temp(self):
        """Finish the in-progress line, or close the delete polygon."""
        if self.mode == 'delete_poly':
            if len(self.temp_vertices) >= 3:
                verts = list(self.temp_vertices)
                self.temp_vertices.clear()
                self._clear_temp_drawing()
                self.draw_idle()
                self.area_selected.emit(verts)
        else:
            self.line_finished.emit()

    def _on_mouse_press(self, event):
        if event.inaxes != self.ax or event.xdata is None:
            return
        if self.mode in NAV_MODES:
            return

        x, y = event.xdata, event.ydata
        now = time.time()

        if event.button == 1:  # Left click
            if self.mode == 'delete_point':
                self.point_delete_requested.emit(x, y)
                return

            if self.mode == 'delete_line':
                self.line_delete_requested.emit(x, y)
                return

            if self.mode == 'delete_grid':
                self.grid_delete_requested.emit(x, y)
                return

            if self.mode in RECT_MODES:
                self._rect_start = (x, y)
                return

            if self.mode in ('move_grid', 'rotate_grid'):
                self.move_started.emit(x, y)      # answered by begin_move()
                return

            if self.mode in ('source_point', 'receiver_point'):
                self.arb_point_placed.emit(x, y)
                return

            # Line / polygon mode: double-click (< 350ms) finishes
            if (now - self._last_click_time) < 0.35:
                if len(self.temp_vertices) >= 1:
                    self._finish_temp()
                self._last_click_time = 0.0
                return

            self._last_click_time = now
            self.temp_vertices.append((x, y))
            self._update_temp_drawing()
            self.point_added.emit(x, y)

        elif event.button == 3:  # Right click → finish line / close polygon
            if self.mode in ('source_line', 'receiver_line', 'delete_poly'):
                if len(self.temp_vertices) >= 2:
                    self._finish_temp()

    def _on_mouse_release(self, event):
        if self._move_from is not None:
            dx, dy = self._move_delta
            turning, degrees = self._turn_centre is not None, self._turn_deg
            self._clear_move_drag()
            if turning:
                if degrees:
                    self.rotate_finished.emit(degrees)
            elif dx or dy:
                self.move_finished.emit(dx, dy)
            return
        if self.mode not in RECT_MODES or self._rect_start is None:
            return
        x0, y0 = self._rect_start
        x1, y1 = (event.xdata, event.ydata) if event.xdata is not None else (x0, y0)
        self._clear_rect_drag()
        if x0 != x1 and y0 != y1:
            self.area_selected.emit([(x0, y0), (x1, y0), (x1, y1), (x0, y1)])

    def begin_move(self, x: float, y: float, pts: np.ndarray, turn_centre=None):
        """Start dragging *pts*; they follow the mouse until it is released.
        With a *turn_centre* they turn about it instead."""
        self._turn_centre = turn_centre
        self._turn_deg = 0.0
        self._move_from = (x, y)
        self._move_delta = (0.0, 0.0)
        self._move_pts = pts[::max(1, len(pts) // 3000)]

    def _drag_move(self, x: float, y: float):
        if self._turn_centre is None:
            self._move_delta = (x - self._move_from[0], y - self._move_from[1])
            at = self._move_pts + self._move_delta
        else:
            cx, cy = self._turn_centre
            bearing = [np.degrees(np.arctan2(px - cx, py - cy))
                       for px, py in (self._move_from, (x, y))]
            self._turn_deg = round(float((bearing[1] - bearing[0] + 180) % 360 - 180), 1)
            at = rotate_clockwise(self._move_pts, self._turn_deg, self._turn_centre)
            self.rotating.emit(self._turn_deg)
        if self._move_ghost is None:
            self._move_ghost = self.ax.scatter(at[:, 0], at[:, 1], s=6, c='magenta', zorder=23)
        else:
            self._move_ghost.set_offsets(at)
        self.draw_idle()

    def _clear_move_drag(self):
        self._move_from = self._move_pts = self._turn_centre = None
        if self._move_ghost is not None:
            try:
                self._move_ghost.remove()
            except Exception:
                pass
            self._move_ghost = None
            self.draw_idle()

    def _clear_rect_drag(self):
        self._rect_start = None
        if self._rect_patch is not None:
            try:
                self._rect_patch.remove()
            except Exception:
                pass
            self._rect_patch = None
            self.draw_idle()

    def _on_mouse_move(self, event):
        if event.inaxes == self.ax and event.xdata is not None:
            self.mouse_moved.emit(event.xdata, event.ydata)
            if self.mode in HOVER_MODES:
                self._update_hover_marker(event.xdata, event.ydata)
            elif self.mode in DRAW_MODES:
                self._show_snap_ring(self.snap_point(event.xdata, event.ydata))
            elif self._move_from is not None:
                self._drag_move(event.xdata, event.ydata)
            elif self.mode in RECT_MODES and self._rect_start is not None:
                x0, y0 = self._rect_start
                if self._rect_patch is None:
                    self._rect_patch = self.ax.add_patch(Rectangle(
                        (x0, y0), 0, 0, fill=True, fc='magenta', alpha=0.15,
                        ec='magenta', lw=1.5, ls='--', zorder=22))
                self._rect_patch.set_bounds(x0, y0, event.xdata - x0, event.ydata - y0)
                self.draw_idle()

    def _on_scroll(self, event):
        """Zoom in/out centred on the cursor using the mouse wheel."""
        if event.inaxes != self.ax:
            return
        factor = 0.85 if event.button == 'up' else (1.0 / 0.85)
        cx, cy = event.xdata, event.ydata
        xlim = self.ax.get_xlim()
        ylim = self.ax.get_ylim()
        self.ax.set_xlim(cx + (xlim[0] - cx) * factor,
                         cx + (xlim[1] - cx) * factor)
        self.ax.set_ylim(cy + (ylim[0] - cy) * factor,
                         cy + (ylim[1] - cy) * factor)
        self.draw_idle()

    def _update_temp_drawing(self):
        """Draw rubber-band preview of in-progress line."""
        self._clear_temp_drawing()
        verts = self.temp_vertices
        if not verts:
            return
        color = {'source_line': '#e41a1c', 'delete_poly': 'magenta'}.get(self.mode, '#377eb8')
        xs = [v[0] for v in verts]
        ys = [v[1] for v in verts]
        if self.mode == 'delete_poly' and len(verts) >= 3:
            xs.append(xs[0]); ys.append(ys[0])   # preview the closed polygon
        if len(xs) > 1:
            self._temp_line, = self.ax.plot(xs, ys, '--', color=color,
                                             lw=1.5, alpha=0.75, zorder=20)
        path = self.snap_path(verts) if self.mode in ('source_line', 'receiver_line') else None
        if path is not None and len(path):
            if self._temp_line is not None:
                self._temp_line.set_data(path[:, 0], path[:, 1])
                self._temp_line.set(linestyle='-', lw=2.5)
            xs, ys = zip(*[path[np.hypot(*(path - v).T).argmin()] for v in verts])
        self._temp_scatter = self.ax.scatter(xs, ys, c=color, s=25,
                                              zorder=21, marker='o')
        self.draw_idle()

    def _show_snap_ring(self, at):
        """Mark the place on the road where a click will snap (None = hide)."""
        now = None if self._snap_ring is None else tuple(self._snap_ring.get_offsets()[0])
        if at == now:
            return
        if self._snap_ring is not None:
            try:
                self._snap_ring.remove()
            except Exception:
                pass
            self._snap_ring = None
        if at is not None:
            self._snap_ring = self.ax.scatter([at[0]], [at[1]], s=130, facecolors='none',
                                              edgecolors='magenta', linewidths=2, zorder=24)
        self.draw_idle()

    def _clear_temp_drawing(self):
        for artist in [self._temp_line, self._temp_scatter]:
            if artist is not None:
                try:
                    artist.remove()
                except Exception:
                    pass
        self._temp_line = None
        self._temp_scatter = None

    # ------------------------------------------------------------------
    # Delete-mode hover helpers
    # ------------------------------------------------------------------

    def _clear_hover_marker(self):
        """Remove the yellow hover-highlight marker used in delete_point mode."""
        if self._hover_artist is not None:
            try:
                self._hover_artist.remove()
            except Exception:
                pass
            self._hover_artist = None
            self.draw_idle()

    def _px_to_data(self, n_px: int = 10) -> float:
        """Convert *n_px* screen pixels to a data-coordinate distance."""
        bb = self.ax.get_window_extent()
        w = bb.width if bb.width > 0 else (self.fig.get_figwidth() * self.fig.dpi)
        xlim = self.ax.get_xlim()
        return n_px * abs(xlim[1] - xlim[0]) / w

    def _update_hover_marker(self, mx: float, my: float):
        """Highlight the nearest survey point, line or 3D grid, whichever a click deletes."""
        if self._hover_data is None:
            return
        finder = {'delete_line': _find_nearest_line,
                  'delete_grid': _find_nearest_grid}.get(self.mode, _find_nearest_point)
        result = finder(mx, my, self._hover_data, self._px_to_data(10),
                        self._del_src, self._del_rec)
        self._clear_hover_marker()
        if result is not None:
            xs, ys = np.atleast_1d(result['x']), np.atleast_1d(result['y'])
            biggest = max(self.style['src_size'], self.style['rec_size'])
            self._hover_artist = self.ax.scatter(
                xs, ys, s=max(140 if len(xs) == 1 else 60, (1.5 * biggest) ** 2),
                facecolors='none',
                edgecolors='yellow', linewidths=2.5 if len(xs) == 1 else 1.5, zorder=25,
            )
            self.draw_idle()

    def redraw_all(self, data: 'SurveyData'):
        """Full canvas redraw. Saves and restores pan/zoom state."""
        self._last_data = data

        # Save current view
        xlim = self.ax.get_xlim()
        ylim = self.ax.get_ylim()
        had_view = not (xlim == (0.0, 1.0) and ylim == (0.0, 1.0))

        # Remove old colorbar before clearing axes
        if self._colorbar is not None:
            try:
                self._colorbar.remove()
            except Exception:
                pass
            self._colorbar = None

        self.ax.cla()
        self._raster_im = None
        self.ax.set_aspect('equal')
        self.ax.set_xlabel('X (m)', fontsize=11)
        self.ax.set_ylabel('Y (m)', fontsize=11)
        self.ax.tick_params(labelsize=10)

        # --- 1. Raster background ---
        if self._show_raster and data.raster_dataset is not None:
            self._render_raster(data.raster_dataset,
                                 xlim if had_view else None,
                                 ylim if had_view else None)

        # --- 1.5. Bin grid (drawn on top of the fold map when one is shown) ---
        fold_map = self._resolve_fold_map(data) if self._show_fold else None
        if self._show_bin_grid:
            self._render_bin_grid(data, fold_map)

        # --- 2. Vector overlays ---
        if self._show_vectors:
            for layer in data.vector_layers:
                gdf = layer['gdf']
                try:
                    gdf.plot(ax=self.ax, color='#666666', linewidth=0.7,
                             alpha=0.55, zorder=2)
                except Exception:
                    pass
            # Snap layer highlighted in orange
            if data.snap_gdf is not None:
                try:
                    data.snap_gdf.plot(ax=self.ax, color='orange',
                                       linewidth=1.3, alpha=0.7, zorder=3)
                except Exception:
                    pass

        # --- 3. Fold map ---
        if fold_map is not None:
            self._render_fold(fold_map)

        src_kw, rec_kw = self._marker_kw('src'), self._marker_kw('rec')

        # --- 4. Loaded CSV sources ---
        if self._show_sources and data.loaded_sources is not None and len(data.loaded_sources) > 0:
            self.ax.scatter(data.loaded_sources['x'], data.loaded_sources['y'],
                            c='red', **src_kw, alpha=0.5, zorder=5,
                            label=f"Src CSV ({len(data.loaded_sources)})")

        # --- 5. Loaded CSV receivers ---
        if self._show_receivers and data.loaded_receivers is not None and len(data.loaded_receivers) > 0:
            self.ax.scatter(data.loaded_receivers['x'], data.loaded_receivers['y'],
                            c='royalblue', **rec_kw, alpha=0.5, zorder=5,
                            label=f"Rec CSV ({len(data.loaded_receivers)})")

        # --- 6. Digitized source lines ---
        source_lines = data.source_lines if self._show_sources else []
        self._draw_grid_lines(source_lines, src_kw)
        for sl in source_lines:
            if sl.grid_id:
                continue
            vx = [v[0] for v in sl.vertices]
            vy = [v[1] for v in sl.vertices]
            self.ax.plot(vx, vy, '--', color=sl.color, lw=0.7, alpha=0.35, zorder=6)
            if len(sl.points_df) > 0:
                self.ax.scatter(sl.points_df['x'], sl.points_df['y'],
                                c=sl.color, **src_kw, zorder=7, alpha=0.9)
                mid = len(sl.points_df) // 2
                self.ax.text(sl.points_df['x'].iloc[mid],
                             sl.points_df['y'].iloc[mid],
                             sl.label, fontsize=9, color=sl.color, zorder=8,
                             ha='center', va='bottom', clip_on=True,
                             bbox=dict(boxstyle='round,pad=0.1', fc='white', alpha=0.6))

        # --- 7. Digitized receiver lines ---
        receiver_lines = data.receiver_lines if self._show_receivers else []
        self._draw_grid_lines(receiver_lines, rec_kw)
        for rl in receiver_lines:
            if rl.grid_id:
                continue
            vx = [v[0] for v in rl.vertices]
            vy = [v[1] for v in rl.vertices]
            self.ax.plot(vx, vy, '--', color=rl.color, lw=0.7, alpha=0.35, zorder=6)
            if len(rl.points_df) > 0:
                self.ax.scatter(rl.points_df['x'], rl.points_df['y'],
                                c=rl.color, **rec_kw, zorder=7, alpha=0.9)
                mid = len(rl.points_df) // 2
                self.ax.text(rl.points_df['x'].iloc[mid],
                             rl.points_df['y'].iloc[mid],
                             rl.label, fontsize=9, color=rl.color, zorder=8,
                             ha='center', va='bottom', clip_on=True,
                             bbox=dict(boxstyle='round,pad=0.1', fc='white', alpha=0.6))

        # --- 8. Arbitrary source points ---
        if self._show_sources and len(data.source_arb_pts) > 0:
            self.ax.scatter(data.source_arb_pts['x'], data.source_arb_pts['y'],
                            c='darkred', zorder=9, alpha=0.95,
                            **self._marker_kw('src', single=True))

        # --- 9. Arbitrary receiver points ---
        if self._show_receivers and len(data.receiver_arb_pts) > 0:
            self.ax.scatter(data.receiver_arb_pts['x'], data.receiver_arb_pts['y'],
                            c='darkblue', zorder=9, alpha=0.95,
                            **self._marker_kw('rec', single=True))

        # --- 10. Infill preview, in-progress rubber-band ---
        self._preview_artists = []       # cleared with the axes
        self._move_ghost = None
        self._snap_ring = None
        self._draw_preview()
        self._update_temp_drawing()

        # Restore view
        if had_view:
            self.ax.set_xlim(xlim)
            self.ax.set_ylim(ylim)

        self.draw_idle()

    def set_preview(self, sources=None, receivers=None):
        """Show planned stations as hollow symbols (None or empty = hide)."""
        for artist in self._preview_artists:
            artist.remove()
        self._preview_artists = []
        self._preview_pts, self._preview_rec = sources, receivers
        self._draw_preview()
        self.draw_idle()

    def _draw_preview(self):
        for pts, kind, color in [(self._preview_rec, 'rec', 'blue'),
                                 (self._preview_pts, 'src', 'red')]:
            if pts is None or len(pts) == 0:
                continue
            kw = self._marker_kw(kind)
            kw['s'] = (1.5 * self.style[f'{kind}_size']) ** 2
            look = (dict(color=color) if kw['marker'] in UNFILLED_MARKERS
                    else dict(facecolors='white', edgecolors=color))
            self._preview_artists.append(self.ax.scatter(
                pts[:, 0], pts[:, 1], linewidths=1.0, zorder=10, **kw, **look))

    def _draw_grid_lines(self, lines: list, kw: dict):
        """Draw the lines of 3D grids in one go: a grid has too many lines for
        one artist and one full label each."""
        from matplotlib.collections import LineCollection
        lines = [l for l in lines if l.grid_id and len(l.points_df)]
        if not lines:
            return
        color = lines[0].color
        self.ax.add_collection(LineCollection([l.vertices for l in lines], colors=color,
                                              linewidths=0.7, alpha=0.35, zorder=6))
        xy = np.vstack([l.points_df[['x', 'y']].to_numpy(dtype=np.float64) for l in lines])
        self.ax.scatter(xy[:, 0], xy[:, 1], c=color, **kw, zorder=7, alpha=0.9)
        for l in lines:
            x, y = l.points_df[['x', 'y']].iloc[0]
            self.ax.text(x, y, f"{'S' if l.line_type == 'source' else 'R'}{l.line_id}",
                         fontsize=8, color=color, zorder=8, ha='right', va='top', clip_on=True)

    def _marker_kw(self, kind: str, single: bool = False) -> dict:
        """scatter() symbol arguments for 'src' or 'rec' stations. Points placed
        one by one (*single*) are drawn larger, with a black outline."""
        marker = self.style[f'{kind}_marker']
        size = self.style[f'{kind}_size'] * (1.8 if single else 1.0)
        kw = {'marker': marker, 's': size ** 2}      # scatter wants an area
        if single and marker not in UNFILLED_MARKERS:
            kw.update(edgecolors='black', linewidths=0.4)
        return kw

    def _fold_cmap(self):
        """Colour map chosen in the Display tab (a name, or a custom blend)."""
        name, rev = self.style['fold_cmap'], self.style['fold_reverse']
        if name == CUSTOM_CMAP:
            colors = self.style['fold_colors']
            return LinearSegmentedColormap.from_list(
                'custom_fold', colors[::-1] if rev else colors)
        return matplotlib.colormaps[name + ('_r' if rev else '')]

    def _read_raster_window(self, dataset, xlim, ylim):
        """Read the portion of *dataset* visible in xlim/ylim at display
        resolution, using rasterio windowed reads.

        If xlim/ylim is None (no view established yet), falls back to a
        full-extent read capped at self._raster_dpi resolution — same
        behavior as before zoom-aware rendering existed.

        Returns (data, extent) where data is the raw band array as read
        from rasterio, or (None, None) if nothing to draw.
        """
        H, W = dataset.height, dataset.width
        cap_px = self._raster_dpi * max(self.fig.get_figwidth(), self.fig.get_figheight())

        if xlim is None or ylim is None:
            scale = min(1.0, cap_px / max(H, W))
            out_h = max(1, int(H * scale))
            out_w = max(1, int(W * scale))
            data = dataset.read(
                out_shape=(dataset.count, out_h, out_w),
                resampling=rasterio.enums.Resampling.average
            )
            t = dataset.transform
            extent = [t.c, t.c + t.a * W,
                      t.f + t.e * H, t.f]    # [left, right, bottom, top]
            return data, extent

        left, right = min(xlim), max(xlim)
        bottom, top = min(ylim), max(ylim)
        window = rasterio.windows.from_bounds(left, bottom, right, top,
                                               transform=dataset.transform)
        full_window = rasterio.windows.Window(0, 0, W, H)
        window = window.intersection(full_window)
        if window.width <= 0 or window.height <= 0:
            return None, None

        bb = self.ax.get_window_extent()
        target_w = bb.width if bb.width > 0 else (self.fig.get_figwidth() * self.fig.dpi)
        target_h = bb.height if bb.height > 0 else (self.fig.get_figheight() * self.fig.dpi)
        target_w = min(target_w, cap_px)
        target_h = min(target_h, cap_px)
        out_w = max(1, int(round(target_w)))
        out_h = max(1, int(round(target_h)))

        upsampling = window.width < out_w or window.height < out_h
        resampling = (rasterio.enums.Resampling.bilinear if upsampling
                      else rasterio.enums.Resampling.average)

        data = dataset.read(
            window=window,
            out_shape=(dataset.count, out_h, out_w),
            resampling=resampling
        )
        left, bottom, right, top = rasterio.windows.bounds(window, dataset.transform)
        extent = [left, right, bottom, top]
        return data, extent

    def _raster_array_to_image(self, data, count):
        """Convert a rasterio-read band array into an imshow-ready array."""
        if count >= 3:
            rgb = np.dstack([data[0], data[1], data[2]])
            if rgb.dtype != np.uint8:
                rmin, rmax = rgb.min(), rgb.max()
                if rmax > rmin:
                    rgb = ((rgb.astype(np.float32) - rmin) /
                           (rmax - rmin) * 255).astype(np.uint8)
                else:
                    rgb = np.zeros_like(rgb, dtype=np.uint8)
            return rgb
        return data[0].astype(np.float32)

    def _render_raster(self, dataset, xlim=None, ylim=None):
        """Display GeoTIFF raster as background, windowed/downsampled for performance."""
        try:
            data, extent = self._read_raster_window(dataset, xlim, ylim)
            if data is None:
                self._raster_im = None
                return
            img = self._raster_array_to_image(data, dataset.count)
            cmap = None if dataset.count >= 3 else 'gray'
            self._raster_im = self.ax.imshow(img, extent=extent, origin='upper',
                                              cmap=cmap, zorder=0)
        except Exception as e:
            print(f"[Raster render] {e}")

    def _on_view_changed(self, ax):
        """Debounce pan/zoom: refresh the raster at the new view's resolution
        shortly after the view stops changing, instead of on every frame."""
        if self._last_data is not None and self._last_data.raster_dataset is not None \
                and self._show_raster:
            self._raster_refresh_timer.start(150)

    def _refresh_raster_for_view(self):
        """Re-read only the raster (not the full canvas) for the current view."""
        if self._last_data is None or self._last_data.raster_dataset is None:
            return
        if not self._show_raster or self._raster_im is None:
            return
        dataset = self._last_data.raster_dataset
        data, extent = self._read_raster_window(dataset, self.ax.get_xlim(), self.ax.get_ylim())
        if data is None:
            return
        img = self._raster_array_to_image(data, dataset.count)
        self._raster_im.set_data(img)
        self._raster_im.set_extent(extent)
        self.draw_idle()

    def _resolve_fold_map(self, data: 'SurveyData') -> Optional[dict]:
        """Return the fold map dict to display based on _fold_source.

        For 'survey' source the four offset variants are respected via _fold_type.
        Returns None when the requested map is not yet available.
        """
        if self._fold_source == 'survey':
            if data.fold_full is None:
                return None
            arr = {'full': data.fold_full, 'near': data.fold_near,
                   'mid':  data.fold_mid,  'far':  data.fold_far
                   }.get(self._fold_type, data.fold_full)
            if arr is None:
                return None
            return {'fold': arr, 'x_edges': data.fold_x_edges, 'y_edges': data.fold_y_edges,
                    'turn': data.fold_turn}
        elif self._fold_source == 'loaded_A':
            return data.fold_map_A
        elif self._fold_source == 'loaded_B':
            return data.fold_map_B
        elif self._fold_source == 'stacked':
            return data.fold_stacked
        return None

    def _render_fold(self, fold_map: dict):
        """Render fold map as pcolormesh with masked zeros."""
        fold_array, x_edges, y_edges = (fold_map[k] for k in ('fold', 'x_edges', 'y_edges'))
        turn = fold_map.get('turn', 0.0)
        if fold_array is None or x_edges is None:
            return
        try:
            X, Y = np.meshgrid(x_edges, y_edges)
            if turn:
                corners = rotate_clockwise(np.column_stack([X.ravel(), Y.ravel()]), turn, (0, 0))
                X, Y = corners[:, 0].reshape(X.shape), corners[:, 1].reshape(Y.shape)
            fold_masked = np.ma.masked_where(fold_array == 0, fold_array)
            mesh = self.ax.pcolormesh(X, Y, fold_masked, cmap=self._fold_cmap(),
                                       vmin=self._fold_vmin, vmax=self._fold_vmax,
                                       alpha=self.style['fold_opacity'] / 100.0,
                                       shading='flat', zorder=4)
            self._colorbar = self.fig.colorbar(mesh, ax=self.ax,
                                                label='Fold Count', shrink=0.7)
        except Exception as e:
            print(f"[Fold render] {e}")

    def has_view(self) -> bool:
        """False while the map is still empty."""
        return not (self.ax.get_xlim() == (0.0, 1.0) and self.ax.get_ylim() == (0.0, 1.0))

    def fit_to_data(self, data: 'SurveyData'):
        """Auto-fit view extent to all loaded data."""
        xs, ys = [], []
        if data.raster_dataset is not None:
            t = data.raster_dataset.transform
            xs += [t.c, t.c + t.a * data.raster_dataset.width]
            ys += [t.f, t.f + t.e * data.raster_dataset.height]
        for df in [data.loaded_sources, data.loaded_receivers]:
            if df is not None and len(df) > 0:
                xs += [df['x'].min(), df['x'].max()]
                ys += [df['y'].min(), df['y'].max()]
        for df in ([l.points_df for l in data.source_lines + data.receiver_lines]
                   + [data.source_arb_pts, data.receiver_arb_pts]):
            if len(df) > 0:
                xs += [df['x'].min(), df['x'].max()]
                ys += [df['y'].min(), df['y'].max()]
        for pts in [self._preview_pts, self._preview_rec]:
            if pts is not None and len(pts) > 0:
                xs += [pts[:, 0].min(), pts[:, 0].max()]
                ys += [pts[:, 1].min(), pts[:, 1].max()]
        if xs and ys:
            pad_x = max((max(xs) - min(xs)) * 0.05, 200)
            pad_y = max((max(ys) - min(ys)) * 0.05, 200)
            self.ax.set_xlim(min(xs) - pad_x, max(xs) + pad_x)
            self.ax.set_ylim(min(ys) - pad_y, max(ys) + pad_y)
            self.draw_idle()

    def zoom_out_step(self, factor: float = 1.30):
        """Expand current view limits around their centre by factor."""
        xlim = self.ax.get_xlim()
        ylim = self.ax.get_ylim()
        cx = (xlim[0] + xlim[1]) / 2
        cy = (ylim[0] + ylim[1]) / 2
        hw = (xlim[1] - xlim[0]) / 2 * factor
        hh = (ylim[1] - ylim[0]) / 2 * factor
        self.ax.set_xlim(cx - hw, cx + hw)
        self.ax.set_ylim(cy - hh, cy + hh)
        self.draw_idle()

    def set_home(self):
        """Snapshot current axes limits as the user-defined Home extent."""
        self._home_xlim = self.ax.get_xlim()
        self._home_ylim = self.ax.get_ylim()

    def go_home(self):
        """Restore the previously saved Home extent (no-op if not yet set)."""
        if self._home_xlim is None:
            return
        self.ax.set_xlim(self._home_xlim)
        self.ax.set_ylim(self._home_ylim)
        self.draw_idle()

    def _render_bin_grid(self, data: 'SurveyData', fold_map: Optional[dict] = None):
        """Render the CMP bin grid as a LineCollection overlay.

        With a *fold_map* on display, its own bin edges are drawn faintly above
        it (below the stations); otherwise the grid sits just above the raster.
        """
        from matplotlib.collections import LineCollection
        bin_size = data.fold_bin_size

        # Prefer already-computed fold edges; otherwise derive from data extent
        if fold_map is not None:
            x_edges = fold_map['x_edges']
            y_edges = fold_map['y_edges']
            turn = fold_map.get('turn', 0.0)
        elif data.fold_x_edges is not None and data.fold_y_edges is not None:
            x_edges = data.fold_x_edges
            y_edges = data.fold_y_edges
            turn = data.fold_turn
        else:
            turn = self.bin_turn
            xs, ys = [], []
            for df in [data.loaded_sources, data.loaded_receivers]:
                if df is not None and len(df) > 0:
                    xs += [df['x'].min(), df['x'].max()]
                    ys += [df['y'].min(), df['y'].max()]
            for sl in data.source_lines + data.receiver_lines:
                if len(sl.points_df) > 0:
                    xs += [sl.points_df['x'].min(), sl.points_df['x'].max()]
                    ys += [sl.points_df['y'].min(), sl.points_df['y'].max()]
            if data.raster_dataset is not None:
                t = data.raster_dataset.transform
                xs += [t.c, t.c + t.a * data.raster_dataset.width]
                ys += [t.f, t.f + t.e * data.raster_dataset.height]
            if not xs:
                return
            if turn:      # extent of the same area in the turned frame
                box = rotate_clockwise([(x, y) for x in (min(xs), max(xs))
                                        for y in (min(ys), max(ys))], -turn, (0, 0))
                xs, ys = list(box[:, 0]), list(box[:, 1])
            x_edges = np.arange(min(xs) - bin_size, max(xs) + 2 * bin_size, bin_size)
            y_edges = np.arange(min(ys) - bin_size, max(ys) + 2 * bin_size, bin_size)

        y_min, y_max = float(y_edges[0]), float(y_edges[-1])
        x_min, x_max = float(x_edges[0]), float(x_edges[-1])
        segs = []
        for x in x_edges:
            segs.append([(float(x), y_min), (float(x), y_max)])
        for y in y_edges:
            segs.append([(x_min, float(y)), (x_max, float(y))])
        if turn:
            segs = rotate_clockwise(np.reshape(segs, (-1, 2)), turn, (0, 0)).reshape(-1, 2, 2)

        if fold_map is not None:
            look = dict(colors='black', alpha=0.25, zorder=4.5)   # fold map is zorder 4
        else:
            look = dict(colors='#888888', alpha=0.45, zorder=1)
        lc = LineCollection(segs, linewidths=0.4, **look)
        self.ax.add_collection(lc)


# ============================================================
# MAIN WINDOW
# ============================================================

class SeismicSurveyDesigner(QMainWindow):
    """Main application window for seismic survey design."""

    def __init__(self):
        super().__init__()
        font = QApplication.font()
        font.setPointSize(max(MIN_UI_FONT_PT, font.pointSize() + 1))
        QApplication.setFont(font)
        self.data = SurveyData()
        self._raster_path: Optional[str] = None
        self._shapefile_paths: list = []
        self._build_ui()
        self._connect_signals()
        self._reset_history()
        self._update_fold_state()
        self._update_preview()
        self.setWindowTitle("wvl_SeisCouture")
        self.resize(1500, 950)

    # ----------------------------------------------------------
    # UI CONSTRUCTION
    # ----------------------------------------------------------

    def _build_ui(self):
        self._build_actions()

        central = QWidget()
        self.setCentralWidget(central)
        root = QVBoxLayout(central)
        root.setContentsMargins(4, 4, 4, 4)

        self._main_tabs = QTabBar()
        self._main_tabs.setExpanding(False)
        self._main_tabs.setDrawBase(False)
        self._main_tabs.setStyleSheet(
            "QTabBar::tab {padding:7px 20px; margin-right:2px; border-radius:3px;"
            " background:#dbe5f1; color:#223;}"
            "QTabBar::tab:selected {background:#3d6ea5; color:white;}")
        root.addWidget(self._main_tabs)

        splitter = QSplitter(Qt.Horizontal)
        self._sidebar = self._build_sidebar()
        self._sidebar.setMaximumWidth(560)
        splitter.addWidget(self._sidebar)

        map_container = QWidget()
        map_layout = QVBoxLayout(map_container)
        map_layout.setContentsMargins(0, 0, 0, 0)
        map_layout.setSpacing(0)
        self.canvas = MapCanvas()
        # Never shown: it does the pan / zoom-box / save work for our own buttons
        self._mpl_toolbar = NavigationToolbar2QT(self.canvas, map_container)
        self._mpl_toolbar.hide()
        map_layout.addWidget(self._build_map_strip())
        map_layout.addWidget(self.canvas, 1)
        # Floats on the map, so showing it does not resize the map
        self._btn_stale = QPushButton("⚠ Fold map is out of date: click to recalculate", self.canvas)
        self._btn_stale.setStyleSheet("background:#ffe3b0; color:#7a3d00; padding:5px 10px;"
                                      " border:1px solid #d08a2e; border-radius:3px;")
        self._btn_stale.move(8, 8)
        self._btn_stale.hide()
        # The Help tab shows its page in place of the map
        right = QStackedWidget()
        right.addWidget(map_container)
        right.addWidget(self._help_view)
        self._main_tabs.currentChanged.connect(
            lambda tab: right.setCurrentIndex(int(tab == TAB_HELP)))
        splitter.addWidget(right)

        splitter.setCollapsible(0, False)
        splitter.setStretchFactor(1, 1)     # extra width goes to the map
        splitter.setSizes([350, 1150])
        root.addWidget(splitter, 1)

        # Status bar
        self._status_lbl = QLabel("Ready — import maps or survey points in the File tab to begin")
        self._coord_lbl = QLabel("X: ---  Y: ---")
        self._coord_lbl.setMinimumWidth(180)
        self.statusBar().addWidget(self._status_lbl, 1)
        self.statusBar().addPermanentWidget(self._coord_lbl)

        self._set_nav_tool('pan')

    def _build_actions(self):
        """Create every tool action. They belong to the window, so the keyboard
        shortcuts work whichever tab is open."""
        self._action_group = QActionGroup(self)
        self._action_group.setExclusive(True)

        def make(text, key, tip, mode=False):
            act = QAction(text, self)
            act.setToolTip(f"{tip}  [{key}]" if key else tip)
            if key:
                act.setShortcut(key)
            if mode:
                act.setCheckable(True)
                self._action_group.addAction(act)
            self.addAction(act)
            return act

        # Map tools
        self._act_pan = make("✋ Pan", "P", "Drag the map to move it", mode=True)
        self._act_pan.setChecked(True)
        self._act_zoom_box = make("🔍 Zoom box", "Z", "Drag a box to zoom in", mode=True)
        self._act_zoom_out = make("🔍- Zoom out", "-", "Zoom out one step")
        self._act_zoom_full = make("⛶ Fit all", "F", "Fit the view to all data")
        self._act_undo = make("↩ Undo", "Ctrl+Z", "")
        self._act_redo = make("↪ Redo", "Ctrl+Y", "")
        self._act_redo.setShortcuts(["Ctrl+Y", "Ctrl+Shift+Z"])
        self._act_save_img = make("💾 Save image", "", "Save the map as a picture")

        # Survey Design: add
        self._act_src_line = make("✦ Source line", "S",
                                  "Click along the line, right-click to finish", mode=True)
        self._act_rec_line = make("▲ Receiver line", "R",
                                  "Click along the line, right-click to finish", mode=True)
        self._act_src_pt = make("✦ Single source", "Shift+S",
                                "Each click places one source", mode=True)
        self._act_rec_pt = make("▲ Single receiver", "Shift+R",
                                "Each click places one receiver", mode=True)

        # Survey Design: 3D grid
        self._act_grid_area = make("⬚ Draw area on map", "",
                                   "Drag a box on the map; the grid fills it", mode=True)
        self._act_move_grid = make("✥ Drag to move", "M",
                                   "Grab a grid (or its preview) on the map and drag it", mode=True)
        self._act_rotate_grid = make("↻ Drag to rotate", "T",
                                     "Grab a grid (or its preview) on the map and drag it "
                                     "around its centre", mode=True)

        # Survey Design: delete
        self._act_del_pt = make("✕ One point", "D", "Click a point to delete it", mode=True)
        self._act_del_line = make("✂ Whole line", "L",
                                  "Click any point of a line to delete the whole line", mode=True)
        self._act_del_grid = make("▦ Whole 3D grid", "Shift+G",
                                  "Click any point of a 3D grid to delete the whole grid", mode=True)
        self._act_del_rect = make("⬚ In a box", "B",
                                  "Drag a box; the points inside are deleted", mode=True)
        self._act_del_poly = make("⬠ In a polygon", "Shift+B",
                                  "Click the corners, right-click to close; "
                                  "the points inside are deleted", mode=True)
        self._act_del_selected = make("Delete Selected", "Del",
                                      "Delete the item selected in the lines list")

        # Display
        self._act_set_home = make("📌 Set Home", "", "Remember the current view")
        self._act_go_home = make("🏠 Go to Home", "H", "Return to the remembered view")
        self._act_bin_grid = make("Bin grid", "G", "Show or hide the bin grid")
        self._act_bin_grid.setCheckable(True)
        self._act_help = make("Help", "F1", "Help about the tool you are using")

    def _build_map_strip(self) -> QToolBar:
        """Small bar above the map with the tools needed in every tab."""
        tb = QToolBar()
        for group in [(self._act_pan, self._act_zoom_box, self._act_zoom_out, self._act_zoom_full),
                      (self._act_undo, self._act_redo),
                      (self._act_save_img,)]:
            if tb.actions():
                tb.addSeparator()
            tb.addActions(group)
        tb.setStyleSheet("QToolButton {padding:4px 8px;}" + self._CHECKED_STYLE)
        return tb

    _CHECKED_STYLE = "QToolButton:checked {background:#3d6ea5; color:white; border-radius:3px;}"

    def _tool_button(self, act: QAction) -> QToolButton:
        """Full-width sidebar button for a toolbar-style action."""
        b = QToolButton()
        b.setDefaultAction(act)
        b.setToolButtonStyle(Qt.ToolButtonTextOnly)
        b.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
        b.setMinimumHeight(self.fontMetrics().height() + 12)
        if act.isCheckable():
            b.setStyleSheet(self._CHECKED_STYLE)
        return b

    def _build_sidebar(self) -> QStackedWidget:
        """One sidebar page per general tab."""
        self._make_room = {}      # section page -> function that fits its box to it
        stack = QStackedWidget()
        for name, page, tip in [
            ("File",          self._build_file_tab(),    "Sessions, import, export"),
            ("Display",       self._build_display_tab(), "Layers, symbols, colours, saved view"),
            ("Survey Design", self._build_design_tab(),  "Add, infill and delete sources and receivers"),
            ("Fold Map",      self._build_fold_tab(),    "Calculate, compare and summarise fold"),
            ("Help",          self._build_help_tab(),    "How to use the app  [F1]"),
        ]:
            self._main_tabs.setTabToolTip(self._main_tabs.addTab(name), tip)
            stack.addWidget(self._scrollable(page))
        self._main_tabs.currentChanged.connect(stack.setCurrentIndex)
        return stack

    def _open_section(self, tab: int, section: Optional[int] = None, sub: Optional[int] = None):
        """Show a general tab and, in Survey Design, one of its sections and subtabs."""
        self._main_tabs.setCurrentIndex(tab)
        if sub is not None:
            self._add_tabs.setCurrentIndex(sub)
        if section is not None:
            self._design_box.setCurrentIndex(section)

    def _make_sections(self, pages: list) -> QToolBox:
        """Fold-out sections from [(title, page), ...]; one is open at a time."""
        box = QToolBox()
        box.setStyleSheet(
            "QToolBox::tab {background:#dbe5f1; color:#223; border:1px solid #b8c6d8;"
            " border-radius:3px; padding-left:6px;}"
            "QToolBox::tab:selected {background:#3d6ea5; color:white; font-weight:bold;}")
        for title, page in pages:
            box.addItem(page, title)
        # Room for the open page, so only the tab scrolls and never a page inside it.
        # Pages also change height themselves (subtabs, options): see eventFilter().
        box.setMinimumWidth(max(max(p.minimumSizeHint().width(), p.minimumWidth())
                                for _, p in pages))

        def make_room(*_):
            box.setMinimumHeight(pages[box.currentIndex()][1].sizeHint().height()
                                 + len(pages) * (self.fontMetrics().height() + 16))
        box.currentChanged.connect(make_room)
        for _, page in pages:
            self._make_room[page] = make_room
            page.installEventFilter(self)
        make_room()
        return box

    def _scrollable(self, page: QWidget) -> QScrollArea:
        """Wrap a tab page so it scrolls on small screens."""
        area = QScrollArea()
        area.setWidgetResizable(True)
        area.setFrameShape(QScrollArea.NoFrame)
        area.setWidget(page)
        area.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        area.installEventFilter(self)
        # Scrolling the page must not change a value that happens to be under the cursor
        for child in page.findChildren((QAbstractSpinBox, QComboBox)):
            child.setFocusPolicy(Qt.StrongFocus)
            child.installEventFilter(self)
        return area

    def eventFilter(self, obj, event):
        if isinstance(obj, QScrollArea):
            # Keep the sidebar wide enough for its pages: nothing scrolls sideways
            if event.type() in (QEvent.Show, QEvent.Resize, QEvent.LayoutRequest):
                obj.setMinimumWidth(obj.widget().minimumSizeHint().width()
                                    + obj.verticalScrollBar().sizeHint().width())
            return False
        if obj in self._make_room:
            if event.type() == QEvent.LayoutRequest:
                self._make_room[obj]()
            return False
        if event.type() == QEvent.Wheel and not obj.hasFocus():
            event.ignore()
            return True
        return super().eventFilter(obj, event)

    # ---------- Help Tab ----------

    def _build_help_tab(self) -> QWidget:
        """Topic list. The page itself is shown in place of the map."""
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(6, 6, 6, 6)
        lay.setSpacing(5)
        lay.addWidget(QLabel("Choose a topic:"))
        self._help_list = QListWidget()
        self._help_list.setStyleSheet("QListWidget::item {padding:6px;}")
        for _, title, _ in HELP_TOPICS:
            self._help_list.addItem(title)
        lay.addWidget(self._help_list, 1)
        self._btn_help_goto = QPushButton("Go to This Tool")
        self._btn_help_goto.setToolTip("Leave Help and open the part of the app this page is about")
        lay.addWidget(self._btn_help_goto)
        self._btn_help_browser = QPushButton("Open in Web Browser")
        self._btn_help_browser.setToolTip("Read the page beside the app, or print it")
        lay.addWidget(self._btn_help_browser)
        hint = QLabel("Press F1 anywhere in the app to open the page about the tool you are using.")
        hint.setWordWrap(True)
        hint.setStyleSheet("color:gray;font-size:9pt;")
        lay.addWidget(hint)

        self._help_view = QTextBrowser()
        self._help_view.setOpenExternalLinks(True)      # web links go to the web browser
        self._help_view.document().setDocumentMargin(18)
        self._help_list.currentRowChanged.connect(self._show_help_topic)
        self._help_view.sourceChanged.connect(self._on_help_page_changed)
        self._btn_help_goto.clicked.connect(self._on_help_goto)
        self._btn_help_browser.clicked.connect(
            lambda: QDesktopServices.openUrl(self._help_view.source()))
        self._help_list.setCurrentRow(0)
        return w

    def _show_help_topic(self, row: int):
        url = QUrl.fromLocalFile(os.path.join(HELP_DIR, HELP_TOPICS[row][0]))
        if row >= 0 and url != self._help_view.source():
            self._help_view.setSource(url)

    def _on_help_page_changed(self, url: QUrl):
        """Follow the links inside the pages in the topic list."""
        row = [t[0] for t in HELP_TOPICS].index(url.fileName())
        self._help_list.setCurrentRow(row)
        self._btn_help_goto.setEnabled(HELP_TOPICS[row][2] is not None)

    def _on_help_goto(self):
        self._open_section(*HELP_TOPICS[self._help_list.currentRow()][2])

    def _on_help_key(self):
        """F1: open the page about the tab, section or subtab that is open."""
        tab = self._main_tabs.currentIndex()
        if tab == TAB_HELP:
            return
        here = (tab,)
        if tab == TAB_DESIGN:
            here += (self._design_box.currentIndex(),)
            if here[1] == SEC_ADD:
                here += (self._add_tabs.currentIndex(),)
        elif tab == TAB_DISPLAY:
            here = (TAB_FOLD,)                          # its colours are explained there
        if here == (TAB_DESIGN, SEC_TEMPLATE):
            here = (TAB_FOLD,)
        # Last match: File is Load data rather than Quick start
        row = max(i for i, t in enumerate(HELP_TOPICS) if t[2] == here)
        self._help_list.setCurrentRow(row)
        self._main_tabs.setCurrentIndex(TAB_HELP)

    # ---------- File Tab ----------

    def _build_file_tab(self) -> QWidget:
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(6, 6, 6, 6)
        lay.setSpacing(5)

        ses = QGroupBox("Session")
        sr = QHBoxLayout(ses)
        self._btn_save_session = QPushButton("Save Session")
        self._btn_load_session = QPushButton("Load Session")
        sr.addWidget(self._btn_save_session); sr.addWidget(self._btn_load_session)
        lay.addWidget(ses)

        imp = QGroupBox("Import")
        gl = QVBoxLayout(imp)
        r1 = QHBoxLayout()
        self._btn_load_tiff = QPushButton("Load GeoTIFF")
        self._btn_clear_tiff = QPushButton("Clear")
        r1.addWidget(self._btn_load_tiff); r1.addWidget(self._btn_clear_tiff)
        gl.addLayout(r1)

        self._tiff_label = QLabel("No raster loaded")
        self._tiff_label.setWordWrap(True)
        self._tiff_label.setStyleSheet("color:gray;font-size:9pt;")
        gl.addWidget(self._tiff_label)

        r2 = QHBoxLayout()
        self._btn_load_shp = QPushButton("Load Shapefile")
        self._btn_clear_shp = QPushButton("Clear All")
        r2.addWidget(self._btn_load_shp); r2.addWidget(self._btn_clear_shp)
        gl.addLayout(r2)

        self._shp_label = QLabel("No shapefiles loaded")
        self._shp_label.setWordWrap(True)
        self._shp_label.setStyleSheet("color:gray;font-size:9pt;")
        gl.addWidget(self._shp_label)

        self._btn_load_src = QPushButton("Load Source CSV")
        self._btn_load_src.setToolTip("Replaces the sources loaded from CSV before")
        self._btn_append_src = QPushButton("Append")
        self._btn_append_src.setToolTip("Add the stations of another CSV to the ones already loaded")
        row = QHBoxLayout()
        row.addWidget(self._btn_load_src, 1); row.addWidget(self._btn_append_src)
        gl.addLayout(row)
        self._src_csv_lbl = QLabel("No source CSV loaded")
        self._src_csv_lbl.setWordWrap(True)
        self._src_csv_lbl.setStyleSheet("color:gray;font-size:9pt;")
        gl.addWidget(self._src_csv_lbl)

        self._btn_load_rec = QPushButton("Load Receiver CSV")
        self._btn_load_rec.setToolTip("Replaces the receivers loaded from CSV before")
        self._btn_append_rec = QPushButton("Append")
        self._btn_append_rec.setToolTip("Add the stations of another CSV to the ones already loaded")
        row = QHBoxLayout()
        row.addWidget(self._btn_load_rec, 1); row.addWidget(self._btn_append_rec)
        gl.addLayout(row)
        self._rec_csv_lbl = QLabel("No receiver CSV loaded")
        self._rec_csv_lbl.setWordWrap(True)
        self._rec_csv_lbl.setStyleSheet("color:gray;font-size:9pt;")
        gl.addWidget(self._rec_csv_lbl)
        lay.addWidget(imp)

        ms = QGroupBox("Map Settings")
        ml = QVBoxLayout(ms)
        epsg_row = QHBoxLayout()
        epsg_row.addWidget(QLabel("Coordinate system (EPSG):"))
        self._epsg_edit = QLineEdit(str(DEFAULT_EPSG))
        self._epsg_edit.setMaximumWidth(90)
        self._epsg_edit.setToolTip("EPSG code for the project coordinate system")
        epsg_row.addWidget(self._epsg_edit)
        epsg_row.addStretch()
        ml.addLayout(epsg_row)

        dpi_row = QHBoxLayout()
        dpi_row.addWidget(QLabel("Raster detail (DPI):"))
        self._raster_dpi_spin = QSpinBox()
        self._raster_dpi_spin.setRange(50, 600)
        self._raster_dpi_spin.setSingleStep(50)
        self._raster_dpi_spin.setValue(DEFAULT_RASTER_DPI)
        self._raster_dpi_spin.setMaximumWidth(80)
        self._raster_dpi_spin.setToolTip(
            "Max raster resolution cap (DPI × figsize = max pixels sampled).\n"
            "The raster re-reads at native/near-native detail as you zoom in;\n"
            "this only caps memory/speed when zoomed out. Default ≈143 (2000 px).")
        dpi_row.addWidget(self._raster_dpi_spin)
        self._btn_apply_raster_dpi = QPushButton("Apply")
        dpi_row.addWidget(self._btn_apply_raster_dpi)
        dpi_row.addStretch()
        ml.addLayout(dpi_row)
        lay.addWidget(ms)

        exp = QGroupBox("Export (CSV)")
        el = QVBoxLayout(exp)
        er = QHBoxLayout()
        self._btn_exp_src = QPushButton("Sources")
        self._btn_exp_rec = QPushButton("Receivers")
        er.addWidget(self._btn_exp_src); er.addWidget(self._btn_exp_rec)
        el.addLayout(er)
        fr = QHBoxLayout()
        self._export_fold_combo = QComboBox()
        self._export_fold_combo.addItems(["Full Offset", "Near Offset", "Mid Offset", "Far Offset"])
        self._btn_export_fold = QPushButton("Fold Map")
        fr.addWidget(self._export_fold_combo); fr.addWidget(self._btn_export_fold)
        el.addLayout(fr)
        lay.addWidget(exp)

        self._btn_exit = QPushButton("Exit")
        lay.addWidget(self._btn_exit)

        lay.addStretch()
        return w

    # ---------- Survey Design Tab ----------

    def _build_design_tab(self) -> QWidget:
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(6, 6, 6, 6)
        lay.setSpacing(5)

        self._design_box = self._make_sections([      # order = SEC_* constants
            ("Add sources and receivers", self._build_add_page()),
            ("Shot template / swath",     self._build_template_page()),
            ("Delete",                    self._build_delete_page()),
        ])
        lay.addWidget(self._design_box, 1)
        lay.addWidget(self._build_lines_group())
        return w

    def _build_add_page(self) -> QWidget:
        """The ways to add stations, one subtab each (order = SUB_* constants)."""
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(0, 4, 0, 0)
        lay.setSpacing(0)
        self._add_tabs = QTabBar()
        self._add_tabs.setExpanding(True)
        self._add_tabs.setStyleSheet(
            "QTabBar::tab {padding:5px 8px; border:1px solid #b8c6d8; background:#eef3f9;}"
            "QTabBar::tab:selected {background:#ffffff; font-weight:bold;"
            " border-bottom:3px solid #3d6ea5;}")
        lay.addWidget(self._add_tabs)
        pages = []
        for name, page, tip in [
            ("Draw",           self._build_draw_page(),   "Draw lines and points on the map"),
            ("Add 3D Grid",    self._build_grid_page(),   "Create, move or rotate a 3D grid"),
            ("Infill Sources", self._build_infill_page(),
             "Fill receiver lines with regularly spaced sources"),
        ]:
            self._add_tabs.setTabToolTip(self._add_tabs.addTab(name), tip)
            lay.addWidget(page)
            pages.append(page)
        lay.addStretch()
        w.setMinimumWidth(max(p.minimumSizeHint().width() for p in pages))

        def show(i):
            for k, page in enumerate(pages):
                page.setVisible(k == i)
        self._add_tabs.currentChanged.connect(show)
        show(SUB_DRAW)
        return w

    def _build_draw_page(self) -> QWidget:
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(6, 6, 6, 6)
        lay.setSpacing(5)

        add = QGroupBox("Add")
        pl = QVBoxLayout(add)
        ag = QGridLayout()
        for i, act in enumerate([self._act_src_line, self._act_rec_line,
                                 self._act_src_pt, self._act_rec_pt]):
            ag.addWidget(self._tool_button(act), i // 2, i % 2)
        pl.addLayout(ag)
        self._vtx_lbl = QLabel("Vertices: 0")
        pl.addWidget(self._vtx_lbl)
        hint = QLabel("Left-click: add vertex  |  Right-click or double-click: finish")
        hint.setWordWrap(True)
        hint.setStyleSheet("color:gray;font-size:9pt;")
        pl.addWidget(hint)
        pr = QHBoxLayout()
        self._btn_finish = QPushButton("Finish Line")
        self._btn_cancel = QPushButton("Cancel")
        pr.addWidget(self._btn_finish); pr.addWidget(self._btn_cancel)
        pl.addLayout(pr)
        lay.addWidget(add)

        # Separate intervals for source and receiver
        intv = QGroupBox("Line Settings")
        il = QVBoxLayout(intv)

        sr = QHBoxLayout()
        sr.addWidget(QLabel("Source Interval (m):"))
        self._src_intv = QDoubleSpinBox()
        self._src_intv.setRange(1.0, 10000.0)
        self._src_intv.setValue(DEFAULT_SRC_INTERVAL)
        self._src_intv.setSingleStep(1.0); self._src_intv.setDecimals(1)
        self._src_intv.setToolTip("Spacing between generated source points along the digitized line")
        sr.addWidget(self._src_intv)
        il.addLayout(sr)

        rr = QHBoxLayout()
        rr.addWidget(QLabel("Receiver Interval (m):"))
        self._rec_intv = QDoubleSpinBox()
        self._rec_intv.setRange(1.0, 10000.0)
        self._rec_intv.setValue(DEFAULT_REC_INTERVAL)
        self._rec_intv.setSingleStep(1.0); self._rec_intv.setDecimals(1)
        self._rec_intv.setToolTip("Spacing between generated receiver points along the digitized line")
        rr.addWidget(self._rec_intv)
        il.addLayout(rr)

        self._chk_smooth = QCheckBox("Smooth free-hand line before spacing")
        self._chk_smooth.setChecked(True)
        self._chk_smooth.setToolTip(
            "When snap is OFF, round sharp mouse-clicked corners before placing\n"
            "points so the line follows a smooth curve. Ignored when snapping.")
        il.addWidget(self._chk_smooth)
        lay.addWidget(intv)

        # Optional snapping; its settings appear only while it is on
        snap = QGroupBox("Snap to Shapefile")
        sl = QVBoxLayout(snap)
        self._chk_snap = QCheckBox("Snap new lines and points to a shapefile")
        self._chk_snap.setToolTip("On: lines follow the roads or tracks of the chosen shapefile.\n"
                                  "Off: lines stay where you draw them.")
        sl.addWidget(self._chk_snap)
        self._snap_opts = QWidget()
        so = QGridLayout(self._snap_opts)
        so.setContentsMargins(0, 0, 0, 0)
        so.addWidget(QLabel("Snap layer:"), 0, 0)
        self._snap_combo = QComboBox()
        self._snap_combo.addItem("(none)")
        so.addWidget(self._snap_combo, 0, 1)
        so.addWidget(QLabel("Max snap distance (m):"), 1, 0)
        self._snap_dist = QDoubleSpinBox()
        self._snap_dist.setRange(1.0, 5000.0)
        self._snap_dist.setValue(DEFAULT_SNAP_DIST)
        self._snap_dist.setSingleStep(10.0); self._snap_dist.setDecimals(1)
        so.addWidget(self._snap_dist, 1, 1)
        self._snap_dist.setToolTip(
            "How far from a road a click may be and still snap to it.\n"
            f"When zoomed out, a click within {SNAP_PIXELS} pixels of a road always snaps.")
        self._snap_note = QLabel()
        self._snap_note.setWordWrap(True)
        so.addWidget(self._snap_note, 2, 0, 1, 2)
        self._snap_opts.setVisible(False)
        sl.addWidget(self._snap_opts)
        lay.addWidget(snap)

        lay.addStretch()
        return w

    def _build_grid_page(self) -> QWidget:
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(6, 6, 6, 6)
        lay.setSpacing(5)

        def spin(value, low, high, tip, step=25.0, arrows=True):
            sb = QDoubleSpinBox()
            sb.setRange(low, high); sb.setDecimals(1); sb.setSingleStep(step)
            sb.setValue(value)
            sb.setToolTip(tip)
            sb.setKeyboardTracking(False)      # react to finished numbers only
            if not arrows:
                sb.setButtonSymbols(QAbstractSpinBox.NoButtons)
            return sb

        gg = QGroupBox("Layout")
        gl = QGridLayout(gg)
        self._grid_layout_combo = QComboBox()
        for label, slant in GRID_LAYOUTS:
            self._grid_layout_combo.addItem(label, slant)
        self._grid_layout_combo.setToolTip("How the source lines cross the receiver lines")
        gl.addWidget(self._grid_layout_combo, 0, 0, 1, 3)
        self._grid_slant_lbl = QLabel("Slant angle (°):")
        self._grid_slant = spin(30.0, -75.0, 75.0, "Degrees away from the 90° crossing. "
                                "A negative angle leans the other way.", 1.0)
        gl.addWidget(self._grid_slant_lbl, 1, 0)
        gl.addWidget(self._grid_slant, 1, 1, 1, 2)
        gl.addWidget(QLabel("Receivers"), 2, 1); gl.addWidget(QLabel("Sources"), 2, 2)
        gl.addWidget(QLabel("Between lines (m):"), 3, 0)
        self._grid_rli = spin(400.0, 5.0, 10000.0, "Distance between receiver lines")
        self._grid_sli = spin(400.0, 5.0, 10000.0,
                              "Distance between source lines, measured along a receiver line")
        gl.addWidget(self._grid_rli, 3, 1); gl.addWidget(self._grid_sli, 3, 2)
        gl.addWidget(QLabel("Along line (m):"), 4, 0)
        self._grid_ri = spin(DEFAULT_REC_INTERVAL, 1.0, 10000.0,
                             "Distance between receivers on a line", 5.0)
        self._grid_si = spin(DEFAULT_SRC_INTERVAL, 1.0, 10000.0,
                             "Distance between sources, measured across the receiver lines", 5.0)
        gl.addWidget(self._grid_ri, 4, 1); gl.addWidget(self._grid_si, 4, 2)
        lay.addWidget(gg)

        ag = QGroupBox("Area")
        al = QGridLayout(ag)
        al.addWidget(self._tool_button(self._act_grid_area), 0, 0, 1, 3)
        al.addWidget(QLabel("Length, width (m):"), 1, 0)
        self._grid_length = spin(2000.0, 10.0, 200000.0, "Length along the receiver lines", arrows=False)
        self._grid_width = spin(2000.0, 10.0, 200000.0, "Width across the receiver lines", arrows=False)
        al.addWidget(self._grid_length, 1, 1); al.addWidget(self._grid_width, 1, 2)
        al.addWidget(QLabel("Centre X, Y:"), 2, 0)
        self._grid_cx = spin(0.0, -99999999.0, 99999999.0, "Centre of the grid, X", arrows=False)
        self._grid_cy = spin(0.0, -99999999.0, 99999999.0, "Centre of the grid, Y", arrows=False)
        al.addWidget(self._grid_cx, 2, 1); al.addWidget(self._grid_cy, 2, 2)
        al.addWidget(QLabel("Direction (°):"), 3, 0)
        self._grid_az = spin(90.0, 0.0, 360.0, "Direction of the receiver lines, clockwise from north.\n"
                             "90 = east-west, 0 = north-south", 5.0)
        al.addWidget(self._grid_az, 3, 1)
        al.addWidget(QLabel("from north"), 3, 2)
        lay.addWidget(ag)

        self._grid_info = QLabel()
        self._grid_info.setWordWrap(True)
        self._grid_info.setAlignment(Qt.AlignLeft | Qt.AlignTop)
        self._grid_info.setMinimumHeight(8 * self.fontMetrics().height())
        lay.addWidget(self._grid_info)
        self._btn_create_grid = QPushButton("Create Grid")
        lay.addWidget(self._btn_create_grid)

        mg = QGroupBox("Move or Rotate Grid")
        ml = QGridLayout(mg)
        tr = QHBoxLayout()
        tr.addWidget(self._tool_button(self._act_move_grid))
        tr.addWidget(self._tool_button(self._act_rotate_grid))
        ml.addLayout(tr, 0, 0, 1, 3)
        self._grid_dx = spin(0.0, -999999.0, 999999.0, "Metres east (negative = west)", arrows=False)
        self._grid_dy = spin(0.0, -999999.0, 999999.0, "Metres north (negative = south)", arrows=False)
        self._grid_dx.setPrefix("E "); self._grid_dy.setPrefix("N ")
        self._btn_move_grid = QPushButton("Move by (m)")
        self._btn_move_grid.setToolTip("Move the newest grid by an exact distance")
        ml.addWidget(self._grid_dx, 1, 0); ml.addWidget(self._grid_dy, 1, 1)
        ml.addWidget(self._btn_move_grid, 1, 2)
        ml.addWidget(QLabel("Clockwise:"), 2, 0)
        self._grid_turn = spin(0.0, -360.0, 360.0,
                               "Degrees clockwise (negative = counter-clockwise)", arrows=False)
        self._btn_rotate_grid = QPushButton("Rotate by (°)")
        self._btn_rotate_grid.setToolTip("Rotate the newest grid about its centre")
        ml.addWidget(self._grid_turn, 2, 1)
        ml.addWidget(self._btn_rotate_grid, 2, 2)
        lay.addWidget(mg)

        # Settings that make up a grid: name -> widget (the slant is separate)
        self._grid_spins = {
            'rec_line_spacing': self._grid_rli, 'src_line_spacing': self._grid_sli,
            'rec_spacing': self._grid_ri, 'src_spacing': self._grid_si,
            'length': self._grid_length, 'width': self._grid_width,
            'centre_x': self._grid_cx, 'centre_y': self._grid_cy, 'azimuth': self._grid_az,
        }
        self._grid_area_known = False     # becomes True once the area has been chosen
        self._grid_made = None            # (settings, grid id) of the newest grid
        lay.addStretch()
        return w

    @staticmethod
    def _maintenance_note(text: str) -> QLabel:
        note = QLabel(f"🚧 <b>Under maintenance</b><br>{text}")
        note.setWordWrap(True)
        note.setStyleSheet("background:#ffe3b0; color:#7a3d00; padding:6px;"
                           " border:1px solid #d08a2e; border-radius:3px;")
        return note

    def _build_template_page(self) -> QWidget:
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(6, 6, 6, 6)
        lay.setSpacing(5)

        about = QLabel("In the field, each shot is recorded only by the <b>live receivers</b> "
                       "around it: the shot template. The template moves along with the shots. "
                       "The map shows it for one shot in the middle of the survey.")
        about.setWordWrap(True)
        lay.addWidget(about)
        self._chk_template = QCheckBox("Use a shot template for the fold map")
        self._chk_template.setToolTip("Off: every receiver is live for every shot, "
                                      "so the fold is higher than in a real survey")
        lay.addWidget(self._chk_template)

        self._template_group = QGroupBox("Live Receivers Around a Shot")
        gl = QGridLayout(self._template_group)
        self._tmpl_along, self._tmpl_across = QDoubleSpinBox(), QDoubleSpinBox()
        for row, (sb, text, tip) in enumerate([
                (self._tmpl_along, "Along the lines, ± (m):",
                 "Largest distance from shot to live receiver along the receiver lines.\n"
                 "Use a multiple of the distance between source lines."),
                (self._tmpl_across, "Across the lines, ± (m):",
                 "Largest distance from shot to live receiver across the receiver lines.\n"
                 "Use a multiple of the distance between receiver lines.")]):
            sb.setRange(1.0, 100000.0); sb.setDecimals(1); sb.setSingleStep(100.0)
            sb.setValue(DEFAULT_TEMPLATE_OFFSET)
            sb.setKeyboardTracking(False)
            sb.setToolTip(tip)
            gl.addWidget(QLabel(text), row, 0)
            gl.addWidget(sb, row, 1)
        self._template_group.setEnabled(False)
        lay.addWidget(self._template_group)

        self._template_info = QLabel()
        self._template_info.setWordWrap(True)
        self._template_info.setAlignment(Qt.AlignLeft | Qt.AlignTop)
        self._template_info.setMinimumHeight(12 * self.fontMetrics().height())
        lay.addWidget(self._template_info)
        lay.addStretch()
        return w

    def _build_lines_group(self) -> QGroupBox:
        """List of digitized lines and points, always visible in Survey Design."""
        lst = QGroupBox("Digitized Lines && Points")
        ll = QVBoxLayout(lst)
        self._lines_list = QListWidget()
        self._lines_list.setMaximumHeight(130)
        self._lines_list.setToolTip("Click to select  |  Double-click to delete")
        ll.addWidget(self._lines_list)
        del_row = QHBoxLayout()
        self._btn_del_selected = QPushButton("Delete Selected")
        self._btn_del_selected.setToolTip("Delete the selected line or point  [Del]")
        self._btn_clear_all = QPushButton("Clear All")
        self._btn_clear_all.setToolTip("Delete ALL digitized lines and arbitrary points")
        del_row.addWidget(self._btn_del_selected)
        del_row.addWidget(self._btn_clear_all)
        ll.addLayout(del_row)
        return lst

    def _build_infill_page(self) -> QWidget:
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(6, 6, 6, 6)
        lay.setSpacing(5)

        about = QLabel("Fills a receiver line with <b>regularly spaced sources</b>. Choose the "
                       "receiver line and the spacing; the hollow symbols on the map show the "
                       "new sources before you create them.")
        about.setWordWrap(True)
        lay.addWidget(about)

        # Source infill on receiver lines
        ig = QGroupBox("Source Infill on Receiver Line")
        il = QVBoxLayout(ig)
        il.addWidget(QLabel("Receiver line:"))
        self._infill_line_combo = QComboBox()
        il.addWidget(self._infill_line_combo)

        fr = QHBoxLayout()
        fr.addWidget(QLabel("Source spacing (m):"))
        self._infill_spacing = QDoubleSpinBox()
        self._infill_spacing.setRange(1.0, 10000.0)
        self._infill_spacing.setDecimals(1); self._infill_spacing.setSingleStep(5.0)
        self._infill_spacing.setValue(DEFAULT_SRC_INTERVAL)
        self._infill_spacing.setToolTip("Distance between new sources along the receiver line")
        fr.addWidget(self._infill_spacing)
        il.addLayout(fr)

        self._rad_infill_between = QRadioButton("In between receivers")
        self._rad_infill_same    = QRadioButton("On receivers")
        self._rad_infill_between.setChecked(True)
        il.addWidget(self._rad_infill_between)
        il.addWidget(self._rad_infill_same)

        self._infill_info = QLabel()
        self._infill_info.setWordWrap(True)
        self._infill_info.setAlignment(Qt.AlignLeft | Qt.AlignTop)
        self._infill_info.setMinimumHeight(6 * self.fontMetrics().height())
        il.addWidget(self._infill_info)

        self._btn_infill = QPushButton("Create Infill Sources")
        self._btn_infill.setToolTip("Adds one new source line per receiver line")
        il.addWidget(self._btn_infill)
        lay.addWidget(ig)

        lay.addStretch()
        return w

    def _build_delete_page(self) -> QWidget:
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(6, 6, 6, 6)
        lay.setSpacing(5)

        # Delete tools
        dg = QGroupBox("Delete Tools")
        dl = QVBoxLayout(dg)
        dl.addWidget(QLabel("What to delete:"))
        tr = QHBoxLayout()
        self._rad_del_src  = QRadioButton("Sources")
        self._rad_del_rec  = QRadioButton("Receivers")
        self._rad_del_both = QRadioButton("Both")
        self._rad_del_both.setChecked(True)
        for rb in [self._rad_del_src, self._rad_del_rec, self._rad_del_both]:
            tr.addWidget(rb)
        dl.addLayout(tr)
        dl.addWidget(QLabel("How to delete:"))
        br = QGridLayout()
        for i, act in enumerate([self._act_del_pt, self._act_del_line,
                                 self._act_del_rect, self._act_del_poly]):
            br.addWidget(self._tool_button(act), i // 2, i % 2)
        br.addWidget(self._tool_button(self._act_del_grid), 2, 0, 1, 2)
        dl.addLayout(br)
        hint = QLabel("Point / line / grid: click it on the map.  Box: drag.  "
                      "Polygon: click the corners, right-click to close.\n"
                      "Only the chosen target is affected. Area deletes ask for confirmation.")
        hint.setWordWrap(True)
        hint.setStyleSheet("color:gray;font-size:9pt;")
        dl.addWidget(hint)
        lay.addWidget(dg)

        lay.addStretch()
        return w

    # ---------- Fold Map Tab ----------

    def _build_fold_tab(self) -> QWidget:
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(6, 6, 6, 6)
        lay.setSpacing(5)

        self._fold_box = self._make_sections([
            ("Calculate Fold Map", self._build_fold_page()),
            ("Compare maps",       self._build_compare_page()),
            ("Statistics",         self._build_stats_page()),
        ])
        lay.addWidget(self._fold_box, 1)
        return w

    def _build_fold_page(self) -> QWidget:
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(6, 6, 6, 6)
        lay.setSpacing(5)

        fs = QGroupBox("Bins")
        fl = QVBoxLayout(fs)
        br = QHBoxLayout()
        br.addWidget(QLabel("Bin Size (m):"))
        self._bin_spin = QDoubleSpinBox()
        self._bin_spin.setRange(1.0, 500.0)
        self._bin_spin.setValue(DEFAULT_BIN_SIZE)
        self._bin_spin.setKeyboardTracking(False)
        self._bin_spin.setSingleStep(5.0); self._bin_spin.setDecimals(1)
        br.addWidget(self._bin_spin)
        fl.addLayout(br)
        self._chk_fold_auto = QCheckBox("Bins follow the 3D grid direction")
        self._chk_fold_auto.setChecked(True)
        self._chk_fold_auto.setToolTip("Untick to type the direction, e.g. for a rotated survey "
                                       "imported from CSV")
        fl.addWidget(self._chk_fold_auto)
        dr = QHBoxLayout()
        dr.addWidget(QLabel("Bin direction (° from north):"))
        self._fold_dir = QDoubleSpinBox()
        self._fold_dir.setRange(0.0, 360.0); self._fold_dir.setDecimals(1)
        self._fold_dir.setValue(90.0)
        self._fold_dir.setKeyboardTracking(False)
        self._fold_dir.setEnabled(False)
        dr.addWidget(self._fold_dir)
        fl.addLayout(dr)
        self._fold_dir_info = QLabel()
        self._fold_dir_info.setWordWrap(True)
        fl.addWidget(self._fold_dir_info)
        lay.addWidget(fs)

        oc = QGroupBox("Offset Classes")
        ol = QVBoxLayout(oc)
        self._rad_auto   = QRadioButton("Auto  (split offsets into thirds)")
        self._rad_manual = QRadioButton("Manual thresholds")
        self._rad_auto.setChecked(True)
        ol.addWidget(self._rad_auto)
        ol.addWidget(self._rad_manual)

        self._manual_w = QWidget()
        ml = QVBoxLayout(self._manual_w)
        ml.setContentsMargins(0, 0, 0, 0)
        nr = QHBoxLayout()
        nr.addWidget(QLabel("Near offset  <"))
        self._near_spin = QDoubleSpinBox()
        self._near_spin.setKeyboardTracking(False)
        self._near_spin.setRange(1.0, 999999.0)
        self._near_spin.setValue(2000.0); self._near_spin.setSingleStep(100.0)
        nr.addWidget(self._near_spin); nr.addWidget(QLabel("m"))
        ml.addLayout(nr)
        fr = QHBoxLayout()
        fr.addWidget(QLabel("Far offset min  >="))
        self._far_spin = QDoubleSpinBox()
        self._far_spin.setKeyboardTracking(False)
        self._far_spin.setRange(1.0, 999999.0)
        self._far_spin.setValue(4000.0); self._far_spin.setSingleStep(100.0)
        fr.addWidget(self._far_spin); fr.addWidget(QLabel("m"))
        ml.addLayout(fr)
        fmr = QHBoxLayout()
        fmr.addWidget(QLabel("Far offset max  <="))
        self._far_max_spin = QDoubleSpinBox()
        self._far_max_spin.setKeyboardTracking(False)
        self._far_max_spin.setRange(1.0, 999999.0)
        self._far_max_spin.setValue(6000.0); self._far_max_spin.setSingleStep(100.0)
        fmr.addWidget(self._far_max_spin); fmr.addWidget(QLabel("m"))
        ml.addLayout(fmr)
        self._manual_w.setEnabled(False)
        ol.addWidget(self._manual_w)

        self._offset_info = QLabel()
        self._offset_info.setWordWrap(True)
        self._offset_info.setStyleSheet("color:gray;font-size:9pt;")
        ol.addWidget(self._offset_info)
        lay.addWidget(oc)

        self._live_info = QLabel()
        self._live_info.setWordWrap(True)
        lay.addWidget(self._live_info)
        self._btn_calc = QPushButton("Calculate")
        self._btn_calc.setToolTip("Calculates the full fold map and its near, mid and far classes")
        self._btn_calc.setStyleSheet("font-weight:bold; padding:6px;")
        lay.addWidget(self._btn_calc)

        rs = QGroupBox("Result")
        rl = QVBoxLayout(rs)
        ofr = QHBoxLayout()
        ofr.addWidget(QLabel("Show offsets:"))
        self._fold_type_combo = QComboBox()
        self._fold_type_combo.addItems(["Full Offset", "Near Offset", "Mid Offset", "Far Offset"])
        self._fold_type_combo.setToolTip("Applies to the calculated survey fold")
        ofr.addWidget(self._fold_type_combo, 1)
        rl.addLayout(ofr)
        hint = QLabel("Show/hide and colours are in the Display tab.")
        hint.setWordWrap(True)
        hint.setStyleSheet("color:gray;font-size:9pt;")
        rl.addWidget(hint)
        lay.addWidget(rs)

        lay.addStretch()
        return w

    def _build_compare_page(self) -> QWidget:
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(6, 6, 6, 6)
        lay.setSpacing(5)

        lg = QGroupBox("Load and Stack")
        ll = QVBoxLayout(lg)
        la_row = QHBoxLayout()
        self._btn_load_fold_A = QPushButton("Load Map A")
        la_row.addWidget(self._btn_load_fold_A)
        self._lbl_fold_A = QLabel("(none)")
        self._lbl_fold_A.setWordWrap(True)
        self._lbl_fold_A.setStyleSheet("color: grey; font-size:9pt;")
        la_row.addWidget(self._lbl_fold_A, 1)
        ll.addLayout(la_row)

        lb_row = QHBoxLayout()
        self._btn_load_fold_B = QPushButton("Load Map B")
        lb_row.addWidget(self._btn_load_fold_B)
        self._lbl_fold_B = QLabel("(none)")
        self._lbl_fold_B.setWordWrap(True)
        self._lbl_fold_B.setStyleSheet("color: grey; font-size:9pt;")
        lb_row.addWidget(self._lbl_fold_B, 1)
        ll.addLayout(lb_row)

        self._btn_stack_folds = QPushButton("Stack A + B")
        ll.addWidget(self._btn_stack_folds)
        if not STACKING_ENABLED:
            self._btn_stack_folds.setEnabled(False)
            ll.addWidget(self._maintenance_note(
                "Stacking is switched off for now. You can still load and view maps A and B."))
        lay.addWidget(lg)

        fd = QGroupBox("Map to Show")
        fdl = QVBoxLayout(fd)
        self._rad_src_survey   = QRadioButton("Survey Fold (calculated)")
        self._rad_src_A        = QRadioButton("Map A")
        self._rad_src_B        = QRadioButton("Map B")
        self._rad_src_stacked  = QRadioButton("Stacked A + B")
        self._rad_src_survey.setChecked(True)
        for rb in [self._rad_src_survey, self._rad_src_A,
                   self._rad_src_B, self._rad_src_stacked]:
            fdl.addWidget(rb)
        self._rad_src_stacked.setEnabled(STACKING_ENABLED)
        lay.addWidget(fd)

        lay.addStretch()
        return w

    def _build_stats_page(self) -> QWidget:
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(6, 6, 6, 6)
        lay.setSpacing(5)

        self._stats_text = QTextEdit()
        self._stats_text.setReadOnly(True)
        self._stats_text.setFont(QFont("Courier New", 10))
        self._stats_text.setLineWrapMode(QTextEdit.NoWrap)
        self._stats_text.setMinimumHeight(300)
        lay.addWidget(self._stats_text, 1)

        self._btn_refresh = QPushButton("Refresh Statistics")
        lay.addWidget(self._btn_refresh)
        return w

    # ---------- Display Tab ----------

    def _build_display_tab(self) -> QWidget:
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(6, 6, 6, 6)
        lay.setSpacing(5)

        disp = QGroupBox("Show on Map")
        dl = QVBoxLayout(disp)
        self._chk_src      = QCheckBox("Sources");   self._chk_src.setChecked(True)
        self._chk_rec      = QCheckBox("Receivers"); self._chk_rec.setChecked(True)
        self._chk_rast     = QCheckBox("Raster (GeoTIFF)");           self._chk_rast.setChecked(True)
        self._chk_vec      = QCheckBox("Vectors (shapefiles)");          self._chk_vec.setChecked(True)
        self._chk_bin_grid = QCheckBox("Bin grid");         self._chk_bin_grid.setChecked(False)
        self._chk_fold     = QCheckBox("Fold map")
        self._chk_fold.setToolTip("Calculate or load a fold map in the Fold Map tab first")
        for c in [self._chk_src, self._chk_rec, self._chk_rast, self._chk_vec,
                  self._chk_bin_grid, self._chk_fold]:
            dl.addWidget(c)
        lay.addWidget(disp)

        # Station symbols
        sym = QGroupBox("Symbols")
        gl = QGridLayout(sym)
        gl.addWidget(QLabel("Symbol"), 0, 1)
        gl.addWidget(QLabel("Size"), 0, 2)
        gl.setColumnStretch(1, 1)
        self._src_marker, self._src_size = self._add_symbol_row(gl, 1, "Sources")
        self._rec_marker, self._rec_size = self._add_symbol_row(gl, 2, "Receivers")
        lay.addWidget(sym)

        # Fold colours
        fc = QGroupBox("Fold Map Colours")
        fcl = QVBoxLayout(fc)
        self._fold_cmap_combo = QComboBox()
        for label, name in FOLD_CMAPS:
            self._fold_cmap_combo.addItem(label, name)
        fcl.addWidget(self._fold_cmap_combo)

        self._custom_colors_w = QWidget()
        cr = QHBoxLayout(self._custom_colors_w)
        cr.setContentsMargins(0, 0, 0, 0)
        self._fold_color_btns = []
        for i, text in enumerate(["Low", "Middle", "High"]):
            b = QPushButton(text)
            b.setToolTip(f"Choose the colour for {text.lower()} fold")
            b.clicked.connect(lambda _, i=i: self._on_pick_fold_color(i))
            cr.addWidget(b)
            self._fold_color_btns.append(b)
        fcl.addWidget(self._custom_colors_w)

        self._chk_fold_reverse = QCheckBox("Reverse colours")
        fcl.addWidget(self._chk_fold_reverse)

        vr = QHBoxLayout()
        vr.addWidget(QLabel("Colour range, min:"))
        self._vmin_spin, self._vmax_spin = QSpinBox(), QSpinBox()
        self._vmin_spin.setRange(0, 9998); self._vmin_spin.setValue(0)
        self._vmin_spin.setToolTip("Fold shown in the lowest colour; lower fold gets the same colour")
        self._vmax_spin.setRange(1, 9999); self._vmax_spin.setValue(100)
        self._vmax_spin.setToolTip("Fold shown in the highest colour; higher fold gets the same colour")
        for spin in (self._vmin_spin, self._vmax_spin):
            spin.setKeyboardTracking(False)
        vr.addWidget(self._vmin_spin)
        vr.addWidget(QLabel("max:"))
        vr.addWidget(self._vmax_spin)
        fcl.addLayout(vr)

        opr = QHBoxLayout()
        opr.addWidget(QLabel("Opacity:"))
        self._fold_opacity = QSpinBox()
        self._fold_opacity.setRange(10, 100); self._fold_opacity.setSingleStep(5)
        self._fold_opacity.setSuffix(" %")
        opr.addWidget(self._fold_opacity)
        fcl.addLayout(opr)
        lay.addWidget(fc)

        self._btn_reset_style = QPushButton("Reset Symbols and Colours")
        lay.addWidget(self._btn_reset_style)

        hv = QGroupBox("Saved View")
        hr = QHBoxLayout(hv)
        hr.addWidget(self._tool_button(self._act_set_home))
        hr.addWidget(self._tool_button(self._act_go_home))
        lay.addWidget(hv)

        self._set_style_widgets(DEFAULT_STYLE)
        lay.addStretch()
        return w

    @staticmethod
    def _add_symbol_row(grid: QGridLayout, row: int, name: str) -> tuple:
        combo = QComboBox()
        for label, marker in MARKERS:
            combo.addItem(label, marker)
        size = QDoubleSpinBox()
        size.setRange(1.0, 30.0); size.setSingleStep(0.5); size.setDecimals(1)
        grid.addWidget(QLabel(name), row, 0)
        grid.addWidget(combo, row, 1)
        grid.addWidget(size, row, 2)
        return combo, size

    # ----------------------------------------------------------
    # SIGNAL CONNECTIONS
    # ----------------------------------------------------------

    def _connect_signals(self):
        # Tool modes
        self._act_pan.triggered.connect(      lambda: self.on_mode_changed('pan'))
        self._act_zoom_box.triggered.connect( lambda: self.on_mode_changed('zoom_box'))
        self._act_src_line.triggered.connect( lambda: self.on_mode_changed('source_line'))
        self._act_rec_line.triggered.connect( lambda: self.on_mode_changed('receiver_line'))
        self._act_src_pt.triggered.connect(   lambda: self.on_mode_changed('source_point'))
        self._act_rec_pt.triggered.connect(   lambda: self.on_mode_changed('receiver_point'))
        self._act_grid_area.triggered.connect(lambda: self.on_mode_changed('grid_area'))
        self._act_move_grid.triggered.connect(lambda: self.on_mode_changed('move_grid'))
        self._act_rotate_grid.triggered.connect(lambda: self.on_mode_changed('rotate_grid'))
        self._act_del_pt.triggered.connect(   lambda: self.on_mode_changed('delete_point'))
        self._act_del_line.triggered.connect( lambda: self.on_mode_changed('delete_line'))
        self._act_del_grid.triggered.connect( lambda: self.on_mode_changed('delete_grid'))
        self._act_del_rect.triggered.connect( lambda: self.on_mode_changed('delete_rect'))
        self._act_del_poly.triggered.connect( lambda: self.on_mode_changed('delete_poly'))
        self._act_undo.triggered.connect(     self.on_undo)
        self._act_redo.triggered.connect(     self.on_redo)
        self._act_save_img.triggered.connect( lambda: self._mpl_toolbar.save_figure())
        self._act_del_selected.triggered.connect(self.on_delete_selected_item)

        # Canvas signals
        self.canvas.point_added.connect(           self.on_point_added)
        self.canvas.line_finished.connect(         self.on_line_finished)
        self.canvas.arb_point_placed.connect(      self.on_arb_point_placed)
        self.canvas.mouse_moved.connect(           self._on_mouse_moved)
        self.canvas.point_delete_requested.connect(self.on_delete_point_at)
        self.canvas.line_delete_requested.connect( self.on_delete_line_at)
        self.canvas.grid_delete_requested.connect( self.on_delete_grid_at)
        self.canvas.area_selected.connect(         self.on_area_selected)
        self.canvas.move_started.connect(          self.on_grid_grabbed)
        self.canvas.move_finished.connect(         self.on_grid_dragged)
        self.canvas.rotating.connect(
            lambda deg: self._status_lbl.setText(f"Rotating {deg:+.1f}°  (+ = clockwise)"))
        self.canvas.rotate_finished.connect(       self.on_grid_turned)

        # Survey Design: infill and delete
        for rb in [self._rad_del_src, self._rad_del_rec, self._rad_del_both]:
            rb.toggled.connect(self._on_delete_target_changed)
        self._btn_infill.clicked.connect(self.on_create_infill)
        for signal in [self._infill_line_combo.currentIndexChanged,
                       self._infill_spacing.valueChanged,
                       self._rad_infill_same.toggled,
                       self._design_box.currentChanged,
                       self._add_tabs.currentChanged,
                       self._main_tabs.currentChanged]:
            signal.connect(lambda *_: self._update_preview())
        self._grid_layout_combo.currentIndexChanged.connect(lambda *_: self._update_preview())
        for spin in [self._grid_slant, *self._grid_spins.values()]:
            spin.valueChanged.connect(lambda *_: self._update_preview())
        self._chk_template.toggled.connect(self._template_group.setEnabled)
        for signal in [self._chk_template.toggled, self._tmpl_along.valueChanged,
                       self._tmpl_across.valueChanged]:
            signal.connect(lambda *_: (self._update_fold_state(), self._update_preview()))
        self._act_help.triggered.connect(self._on_help_key)
        self._btn_create_grid.clicked.connect(self.on_create_grid)
        self._btn_move_grid.clicked.connect(self.on_move_grid_by)
        self._btn_rotate_grid.clicked.connect(self.on_rotate_grid_by)

        # File tab
        self._btn_save_session.clicked.connect(self.on_save_session)
        self._btn_load_session.clicked.connect(self.on_load_session)
        self._btn_exit.clicked.connect(self.close)
        self._btn_load_tiff.clicked.connect(       self.on_load_geotiff)
        self._btn_clear_tiff.clicked.connect(      self.on_clear_tiff)
        self._btn_apply_raster_dpi.clicked.connect(self.on_apply_raster_dpi)
        self._btn_load_shp.clicked.connect(   self.on_load_shapefile)
        self._btn_clear_shp.clicked.connect(  self.on_clear_shapefiles)
        self._snap_combo.activated.connect(   self.on_set_snap_layer)
        self._chk_snap.toggled.connect(       self._on_snap_toggled)
        self.canvas.snap_point = self._snap_click
        self.canvas.snap_path = self._snap_path
        self._update_snap_note()
        self._btn_load_src.clicked.connect(   self.on_load_source_csv)
        self._btn_append_src.clicked.connect( lambda: self._load_stations('source', append=True))
        self._btn_load_rec.clicked.connect(   self.on_load_receiver_csv)
        self._btn_append_rec.clicked.connect( lambda: self._load_stations('receiver', append=True))
        # Display tab
        self._chk_fold.toggled.connect(       self._set_fold_visible)
        self._chk_src.toggled.connect(        self._on_display_toggle)
        self._chk_rec.toggled.connect(        self._on_display_toggle)
        self._chk_rast.toggled.connect(       self._on_display_toggle)
        self._chk_vec.toggled.connect(        self._on_display_toggle)

        for combo in [self._src_marker, self._rec_marker, self._fold_cmap_combo]:
            combo.currentIndexChanged.connect(self._on_style_changed)
        for spin in [self._src_size, self._rec_size, self._fold_opacity]:
            spin.valueChanged.connect(self._on_style_changed)
        self._chk_fold_reverse.toggled.connect(self._on_style_changed)
        self._btn_reset_style.clicked.connect(self._on_reset_style)

        # Navigation toolbar
        self._act_zoom_full.triggered.connect(self.on_zoom_out_full)
        self._act_zoom_out.triggered.connect( self.on_zoom_out_step)
        self._act_set_home.triggered.connect( self.on_set_home)
        self._act_go_home.triggered.connect(  self.on_go_home)

        # Bin grid — toolbar and sidebar checkbox kept in sync
        self._act_bin_grid.toggled.connect(   self.on_bin_grid_toggled)
        self._chk_bin_grid.toggled.connect(   self.on_bin_grid_toggled)

        # Survey Design: add and list
        self._btn_finish.clicked.connect(         self.on_line_finished)
        self._btn_cancel.clicked.connect(          self.on_cancel_line)
        self._btn_del_selected.clicked.connect(    self.on_delete_selected_item)
        self._btn_clear_all.clicked.connect(       self.on_clear_all)
        self._lines_list.itemDoubleClicked.connect(self._on_list_double_clicked)

        # Fold Map tab
        self._btn_stale.clicked.connect(self.on_calculate_fold)
        self._chk_fold_auto.toggled.connect(self._on_fold_direction_changed)
        self._fold_dir.valueChanged.connect(self._on_fold_direction_changed)
        self._bin_spin.valueChanged.connect(lambda *_: self._update_fold_state())
        self._btn_calc.clicked.connect(           self.on_calculate_fold)
        self._rad_manual.toggled.connect(
            lambda checked: self._manual_w.setEnabled(checked))
        self._rad_manual.toggled.connect(lambda *_: self._update_fold_state())
        for spin in [self._near_spin, self._far_spin, self._far_max_spin]:
            spin.valueChanged.connect(lambda *_: self._update_fold_state())
        self._fold_type_combo.currentIndexChanged.connect(self.on_fold_type_changed)
        self._vmin_spin.valueChanged.connect(     self._on_fold_range_changed)
        self._vmax_spin.valueChanged.connect(     self._on_fold_range_changed)

        # Statistics and export
        self._btn_refresh.clicked.connect(    self._update_statistics)
        self._btn_exp_src.clicked.connect(    self.on_export_sources)
        self._btn_exp_rec.clicked.connect(    self.on_export_receivers)

        self._btn_export_fold.clicked.connect(  self.on_export_fold_map)
        self._btn_load_fold_A.clicked.connect(  self.on_load_fold_A)
        self._btn_load_fold_B.clicked.connect(  self.on_load_fold_B)
        self._btn_stack_folds.clicked.connect(  self.on_stack_folds)
        for rb in [self._rad_src_survey, self._rad_src_A,
                   self._rad_src_B, self._rad_src_stacked]:
            rb.toggled.connect(lambda on: on and self.on_fold_source_changed())

    # ----------------------------------------------------------
    # MODE MANAGEMENT
    # ----------------------------------------------------------

    _MODE_NAMES = {
        'pan':            'Pan  (drag the map, mouse wheel to zoom)',
        'zoom_box':       'Zoom Box  (drag a box to zoom in)',
        'source_line':    'Add Source Line  (right-click to finish)',
        'receiver_line':  'Add Receiver Line  (right-click to finish)',
        'source_point':   'Add Source Point  (each click places one point)',
        'receiver_point': 'Add Receiver Point  (each click places one point)',
        'grid_area':      'Grid Area  (drag a box; the grid fills it)',
        'move_grid':      'Move Grid  (grab a grid and drag it)',
        'rotate_grid':    'Rotate Grid  (grab a grid and drag it around its centre)',
        'delete_point':   'Delete Point  (click any point to remove it)',
        'delete_line':    'Delete Line  (click a line to remove the whole line)',
        'delete_grid':    'Delete Grid  (click a 3D grid to remove the whole grid)',
        'delete_rect':    'Delete by Rectangle  (drag a box around points)',
        'delete_poly':    'Delete by Polygon  (click vertices, right-click to close)',
    }

    def _set_nav_tool(self, mode: str):
        """Switch matplotlib's own pan / zoom-box tool on or off to match *mode*."""
        nav = self._mpl_toolbar
        toggles = {'PAN': nav.pan, 'ZOOM': nav.zoom}
        current = nav.mode.name
        wanted = {'pan': 'PAN', 'zoom_box': 'ZOOM'}.get(mode, 'NONE')
        if wanted != current:
            toggles[current if wanted == 'NONE' else wanted]()

    def on_mode_changed(self, mode: str):
        # Offer to finish in-progress line before switching
        if self.canvas.mode in ('source_line', 'receiver_line'):
            if len(self.canvas.temp_vertices) >= 2:
                reply = QMessageBox.question(
                    self, "In-Progress Line",
                    "Finish the current in-progress line?",
                    QMessageBox.Yes | QMessageBox.No | QMessageBox.Cancel
                )
                if reply == QMessageBox.Cancel:
                    # Restore toolbar button
                    old = self.canvas.mode
                    btn = {
                        'source_line': self._act_src_line,
                        'receiver_line': self._act_rec_line,
                    }.get(old)
                    if btn:
                        btn.setChecked(True)
                    return
                if reply == QMessageBox.Yes:
                    self.on_line_finished()
                else:
                    self.canvas.temp_vertices.clear()
                    self.canvas._clear_temp_drawing()
                    self.canvas.draw_idle()

        self.canvas.set_mode(mode)
        self._status_lbl.setText(f"Mode: {self._MODE_NAMES.get(mode, mode)}")
        self._vtx_lbl.setText("Vertices: 0")
        # Bring up the settings of the chosen tool (e.g. what a delete will affect)
        if mode not in NAV_MODES:
            self._open_section(TAB_DESIGN, *MODE_SECTION.get(mode, (SEC_ADD, SUB_DRAW)))
        self._show_stations(sources=mode in ('source_line', 'source_point'),
                            receivers=mode in ('receiver_line', 'receiver_point'))
        self._set_nav_tool(mode)
        self._update_history_buttons()
        # Provide canvas with data reference for delete-mode hover highlighting
        self.canvas._hover_data = self.data if mode in HOVER_MODES else None

    # ----------------------------------------------------------
    # CANVAS SLOTS
    # ----------------------------------------------------------

    def on_point_added(self, x: float, y: float):
        n = len(self.canvas.temp_vertices)
        self._vtx_lbl.setText(f"Vertices: {n}")
        self._update_history_buttons()
        self._status_lbl.setText(
            f"Vertex {n} added at ({x:.1f}, {y:.1f})  |  Right-click or double-click to finish")

    def on_line_finished(self):
        vertices = self.canvas.temp_vertices.copy()
        if len(vertices) < 2:
            if len(vertices) == 1:
                QMessageBox.information(self, "Info",
                                        "Need at least 2 vertices to create a line.\n"
                                        "For a single point, use Single source / Single receiver.")
            return

        mode = self.canvas.mode
        if mode not in ('source_line', 'receiver_line'):
            return

        is_src = (mode == 'source_line')

        # Read settings
        interval = self._src_intv.value() if is_src else self._rec_intv.value()

        # Line id / starting SP number. Ids continue after the highest existing
        # one, so deleting a line never makes the next line reuse an id.
        if is_src:
            n = len(self.data.source_lines)
            line_id = self._next_line_id(self.data.source_lines)
            start_sp = 1000 * line_id + 1
        else:
            n = len(self.data.receiver_lines)
            line_id = self._next_line_id(self.data.receiver_lines)
            start_sp = 5000 + 1000 * (line_id - 1) + 1

        # Generate points. Spacing is always measured ALONG the final path so
        # every interval comes out at the set distance (e.g. 25 m).
        path = self._snap_path(vertices)
        if path is None:         # not snapping: optionally smooth the hand-drawn line
            pts = interpolate_points_along_line(
                smooth_polyline(vertices) if self._chk_smooth.isChecked() else vertices,
                interval, start_sp)
            snapped, snap_str = False, "no snap"
            if self._chk_snap.isChecked():
                snap_str = "NOT snapped: no snap layer is chosen"
        else:
            pts = interpolate_points_along_line(path.tolist(), interval, start_sp)
            vertices = [tuple(v) for v in path.tolist()]
            # Honest report: how many stations really are on a road
            off = self.data.snap_tree.query(pts[['x', 'y']].to_numpy(), k=1, workers=1)[0]
            on_road = int((off <= SNAP_STEP).sum())
            snapped = on_road > 0
            snap_str = ("snapped" if on_road == len(pts) else
                        f"only {on_road} of {len(pts)} points are on a road; "
                        "undo and click closer to it" if snapped else
                        "NOT snapped: no road near your clicks")

        if len(pts) == 0:
            QMessageBox.warning(self, "Warning", "Could not generate points from line.")
            return
        pts['line_id'] = line_id

        color = (SRC_LINE_COLORS[n % len(SRC_LINE_COLORS)] if is_src
                 else REC_LINE_COLORS[n % len(REC_LINE_COLORS)])
        label = f"SrcLine {line_id}" if is_src else f"RecLine {line_id}"

        sl = SurveyLine(line_id=line_id,
                        line_type='source' if is_src else 'receiver',
                        label=label,
                        vertices=vertices,
                        points_df=pts,
                        interval=interval,
                        snapped=snapped,
                        color=color)

        if is_src:
            self.data.source_lines.append(sl)
        else:
            self.data.receiver_lines.append(sl)

        self.canvas.temp_vertices.clear()
        self.canvas._clear_temp_drawing()

        self._after_edit(
            f"{label} added — {len(pts)} pts @ {interval:.1f} m  ({snap_str})")
        self._vtx_lbl.setText("Vertices: 0")

    def on_cancel_line(self):
        self.canvas.temp_vertices.clear()
        self.canvas._clear_temp_drawing()
        self.canvas.draw_idle()
        self._vtx_lbl.setText("Vertices: 0")
        self._update_history_buttons()
        self._status_lbl.setText("Line cancelled")

    def on_arb_point_placed(self, x: float, y: float):
        mode = self.canvas.mode
        is_src = (mode == 'source_point')
        snapped = self._snap_click(x, y)
        x, y = snapped or (x, y)

        if is_src:
            sp = self.data.next_src_sp()
            row = pd.DataFrame([{'pt_id': sp, 'sp': sp, 'x': x, 'y': y, 'z': 0.0}])
            self.data.source_arb_pts = pd.concat(
                [self.data.source_arb_pts, row], ignore_index=True)
            label = f"SrcPt SP={sp}"
        else:
            sp = self.data.next_rec_sp()
            row = pd.DataFrame([{'pt_id': sp, 'sp': sp, 'x': x, 'y': y, 'z': 0.0}])
            self.data.receiver_arb_pts = pd.concat(
                [self.data.receiver_arb_pts, row], ignore_index=True)
            label = f"RecPt SP={sp}"

        self._after_edit(f"{label} placed at ({x:.1f}, {y:.1f})")

    def on_delete_point_at(self, mx: float, my: float):
        """Remove the nearest survey point within click tolerance.

        Covers: loaded CSV sources/receivers, arbitrary placed points,
        and individual points within digitized lines.
        """
        tol = self.canvas._px_to_data(10)
        result = _find_nearest_point(mx, my, self.data, tol,
                                     self.canvas._del_src, self.canvas._del_rec)

        if result is None:
            self._status_lbl.setText("No point within click tolerance")
            return

        col = result['collection']
        sp  = result['sp']
        idx = result['df_index']

        if col == 'loaded_src':
            self.data.loaded_sources = (
                self.data.loaded_sources.drop(index=idx).reset_index(drop=True))
            n = len(self.data.loaded_sources)
            msg = f"Loaded source SP={sp} removed  ({n} remaining)"

        elif col == 'loaded_rec':
            self.data.loaded_receivers = (
                self.data.loaded_receivers.drop(index=idx).reset_index(drop=True))
            n = len(self.data.loaded_receivers)
            msg = f"Loaded receiver SP={sp} removed  ({n} remaining)"

        elif col == 'arb_src':
            self.data.source_arb_pts = (
                self.data.source_arb_pts[self.data.source_arb_pts['sp'] != sp]
                .reset_index(drop=True))
            msg = f"Arbitrary source SP={sp} removed"

        elif col == 'arb_rec':
            self.data.receiver_arb_pts = (
                self.data.receiver_arb_pts[self.data.receiver_arb_pts['sp'] != sp]
                .reset_index(drop=True))
            msg = f"Arbitrary receiver SP={sp} removed"

        elif col == 'line_src':
            lo = result['line_obj']
            lo.points_df = lo.points_df.drop(index=idx).reset_index(drop=True)
            msg = f"Source line '{lo.label}' point SP={sp} removed  ({len(lo.points_df)} remain)"

        elif col == 'line_rec':
            lo = result['line_obj']
            lo.points_df = lo.points_df.drop(index=idx).reset_index(drop=True)
            msg = f"Receiver line '{lo.label}' point SP={sp} removed  ({len(lo.points_df)} remain)"

        else:
            return

        self._after_edit(msg)

    def _on_delete_target_changed(self):
        self.canvas._del_src = not self._rad_del_rec.isChecked()
        self.canvas._del_rec = not self._rad_del_src.isChecked()
        self.canvas._clear_hover_marker()
        target = ("sources" if self._rad_del_src.isChecked() else
                  "receivers" if self._rad_del_rec.isChecked() else "sources and receivers")
        self._status_lbl.setText(f"Delete tools now affect {target}")

    def _show_stations(self, sources: bool = False, receivers: bool = False):
        """Switch hidden stations back on, so that newly added ones are visible."""
        if sources:
            self._chk_src.setChecked(True)
        if receivers:
            self._chk_rec.setChecked(True)

    def _refresh_csv_count_labels(self):
        for df, lbl in [(self.data.loaded_sources, self._src_csv_lbl),
                        (self.data.loaded_receivers, self._rec_csv_lbl)]:
            if df is not None:
                lbl.setText(re.sub(r'\(\d+ pts\)', f'({len(df)} pts)', lbl.text()))

    def _after_edit(self, msg: str):
        """Finish any change to the survey: record it for undo and refresh."""
        self._refresh_after_change(msg)
        self._record_edit(msg)

    def _refresh_after_change(self, msg: str):
        self.canvas.bin_turn = bin_turn(self._fold_direction()[0])
        self.canvas._clear_hover_marker()
        self._refresh_csv_count_labels()
        self.canvas.redraw_all(self.data)
        self._update_lines_list()
        self._update_statistics()
        self._status_lbl.setText(msg)

    def on_delete_line_at(self, mx: float, my: float):
        """Remove the whole line (digitized, or a CSV Line group) nearest the click."""
        tol = self.canvas._px_to_data(10)
        res = _find_nearest_line(mx, my, self.data, tol,
                                 self.canvas._del_src, self.canvas._del_rec)
        if res is None:
            self._status_lbl.setText("No line within click tolerance")
            return
        n = len(res['x'])
        reply = QMessageBox.question(self, "Delete Line",
                                     f"Delete {res['label']}  ({n} points)?",
                                     QMessageBox.Yes | QMessageBox.No)
        if reply != QMessageBox.Yes:
            return

        col = res['collection']
        if col == 'line_src':
            self.data.source_lines.remove(res['line_obj'])
        elif col == 'line_rec':
            self.data.receiver_lines.remove(res['line_obj'])
        elif col == 'loaded_src':
            self.data.loaded_sources = (
                self.data.loaded_sources[~res['mask']].reset_index(drop=True))
        elif col == 'loaded_rec':
            self.data.loaded_receivers = (
                self.data.loaded_receivers[~res['mask']].reset_index(drop=True))
        self._after_edit(f"Deleted {res['label']}  ({n} points)")

    def on_delete_grid_at(self, mx: float, my: float):
        """Remove the 3D grid nearest the click, with the infill made on its lines."""
        res = _find_nearest_grid(mx, my, self.data, self.canvas._px_to_data(10),
                                 self.canvas._del_src, self.canvas._del_rec)
        if res is None:
            self._status_lbl.setText("No 3D grid within click tolerance")
            return
        parts, keep = [], {}
        for name, wanted in [('source_lines', self.canvas._del_src),
                             ('receiver_lines', self.canvas._del_rec)]:
            lines = getattr(self.data, name)
            gone = [l for l in lines if wanted and l.grid_id == res['grid_id']]
            if gone:
                parts.append(f"{len(gone)} {name.replace('_', ' ')} "
                             f"({sum(len(l.points_df) for l in gone)} points)")
                keep[name] = [l for l in lines if l.grid_id != res['grid_id']]
        what = f"{res['label']}: {' and '.join(parts)}"
        if QMessageBox.question(self, "Delete Grid", f"Delete {what}?",
                                QMessageBox.Yes | QMessageBox.No) != QMessageBox.Yes:
            return
        for name, lines in keep.items():
            setattr(self.data, name, lines)
        self._after_edit(f"Deleted {what}")

    def on_area_selected(self, verts: list):
        """A rectangle or polygon was drawn: grid area or delete area."""
        if self.canvas.mode == 'grid_area':
            self._set_grid_area(verts)
        else:
            self.on_delete_area(verts)

    def on_delete_area(self, verts: list):
        """Remove every targeted point inside a rectangle / polygon."""
        self._update_history_buttons()     # the polygon corners are gone
        path = MplPath(np.asarray(verts, dtype=np.float64))

        def _inside(df):
            if df is None or len(df) == 0:
                return np.zeros(0, dtype=bool)
            return path.contains_points(df[['x', 'y']].to_numpy(dtype=np.float64))

        groups = []   # (kind, loaded-CSV attr, arbitrary-points attr, digitized lines)
        if self.canvas._del_src:
            groups.append(('src', 'loaded_sources', 'source_arb_pts', self.data.source_lines))
        if self.canvas._del_rec:
            groups.append(('rec', 'loaded_receivers', 'receiver_arb_pts', self.data.receiver_lines))

        counts = {'src': 0, 'rec': 0}
        for kind, loaded_attr, arb_attr, lines in groups:
            counts[kind] += int(_inside(getattr(self.data, loaded_attr)).sum())
            counts[kind] += int(_inside(getattr(self.data, arb_attr)).sum())
            counts[kind] += sum(int(_inside(l.points_df).sum()) for l in lines)

        if counts['src'] + counts['rec'] == 0:
            self._status_lbl.setText("No targeted points inside the selected area")
            return
        reply = QMessageBox.question(
            self, "Delete Points in Area",
            f"Delete {counts['src']} source and {counts['rec']} receiver points "
            f"inside the selected area?",
            QMessageBox.Yes | QMessageBox.No)
        if reply != QMessageBox.Yes:
            return

        removed_lines = []
        for kind, loaded_attr, arb_attr, lines in groups:
            df = getattr(self.data, loaded_attr)
            if df is not None and len(df):
                setattr(self.data, loaded_attr, df[~_inside(df)].reset_index(drop=True))
            df = getattr(self.data, arb_attr)
            if len(df):
                setattr(self.data, arb_attr, df[~_inside(df)].reset_index(drop=True))
            for line in list(lines):
                line.points_df = line.points_df[~_inside(line.points_df)].reset_index(drop=True)
                if len(line.points_df) == 0:
                    lines.remove(line)
                    removed_lines.append(line.label)

        msg = f"Deleted {counts['src']} sources and {counts['rec']} receivers"
        if removed_lines:
            msg += f"  (emptied lines removed: {', '.join(removed_lines)})"
        self._after_edit(msg)

    # ----------------------------------------------------------
    # 3D GRID
    # ----------------------------------------------------------

    def _grid_settings(self) -> dict:
        p = {k: w.value() for k, w in self._grid_spins.items()}
        slant = self._grid_layout_combo.currentData()
        p['slant'] = self._grid_slant.value() if slant is None else slant
        return p

    def _put_grid_values(self, values: dict):
        """Set grid spin boxes without refreshing the preview for each one."""
        for k, v in values.items():
            w = self._grid_spins[k]
            w.blockSignals(True)
            w.setValue(v)
            w.blockSignals(False)

    def _grid_ids(self) -> list:
        return sorted({l.grid_id for l in self.data.source_lines + self.data.receiver_lines
                       if l.grid_id})

    def _set_grid_area(self, verts: list):
        """Make the grid cover a box drawn on the map."""
        v = np.asarray(verts, dtype=np.float64)
        (x0, y0), (x1, y1) = v.min(axis=0), v.max(axis=0)
        az = np.radians(self._grid_az.value())
        sin, cos = abs(np.sin(az)), abs(np.cos(az))
        self._put_grid_values({
            'centre_x': (x0 + x1) / 2, 'centre_y': (y0 + y1) / 2,
            'length': (x1 - x0) * sin + (y1 - y0) * cos,
            'width':  (x1 - x0) * cos + (y1 - y0) * sin})
        self._grid_area_known = True
        self._act_pan.trigger()
        self._update_preview()
        self._status_lbl.setText("Grid area set. Adjust the settings, then click Create Grid")

    def _guess_grid_area(self):
        """First use: put the grid in the middle of the current view."""
        self._grid_area_known = True
        if not self.canvas.has_view():
            return
        xlim, ylim = self.canvas.ax.get_xlim(), self.canvas.ax.get_ylim()
        az = np.radians(self._grid_az.value())
        dx, dy = 0.6 * abs(xlim[1] - xlim[0]), 0.6 * abs(ylim[1] - ylim[0])
        length = dx * abs(np.sin(az)) + dy * abs(np.cos(az))
        width = dx * abs(np.cos(az)) + dy * abs(np.sin(az))
        self._put_grid_values({
            'centre_x': round(sum(xlim) / 2), 'centre_y': round(sum(ylim) / 2),
            'length': max(100, round(length, -2)), 'width': max(100, round(width, -2))})

    def _update_grid_preview(self):
        if not self._grid_area_known:
            self._guess_grid_area()
        custom = self._grid_layout_combo.currentData() is None
        self._grid_slant_lbl.setVisible(custom)
        self._grid_slant.setVisible(custom)
        ids = self._grid_ids()
        self._btn_move_grid.setEnabled(bool(ids))
        self._btn_rotate_grid.setEnabled(bool(ids))

        p = self._grid_settings()
        self._btn_create_grid.setEnabled(False)
        if self._grid_made is not None and self._grid_made[0] == p and self._grid_made[1] in ids:
            self.canvas.set_preview()
            self._grid_info.setText(f"<b>Grid {self._grid_made[1]} is created.</b> You can move or "
                                    "rotate it below. Change a setting to plan another grid.")
            return
        if grid_station_estimate(p) > MAX_GRID_STATIONS:
            self.canvas.set_preview()
            self._grid_info.setText("<span style='color:#b35900'>Too many stations "
                                    f"(more than {MAX_GRID_STATIONS:,}). Use a smaller area or "
                                    "wider spacing.</span>")
            return

        rec, src = grid_lines(p)
        first_view = not self.canvas.has_view()
        self.canvas.set_preview(np.vstack(src) if src else None, np.vstack(rec))
        if first_view:
            self.canvas.fit_to_data(self.data)
        self._btn_create_grid.setEnabled(bool(src))
        if not src:
            self._grid_info.setText("<span style='color:#b35900'>The area is too small for a "
                                    "source line.</span>")
            return
        text = (f"<b>Preview:</b> {len(rec)} receiver lines, {sum(map(len, rec))} receivers<br>"
                f"{len(src)} source lines, {sum(map(len, src))} sources")
        if p['slant']:
            along = p['src_spacing'] / np.cos(np.radians(p['slant']))
            text += f"<br>Sources are {along:.1f} m apart along the slanted line"
        if not grid_midpoints_centred(p):
            text += ("<br><span style='color:#b35900'>With these spacings, midpoints are not "
                     "all centred in their bins</span>")
        # Checks from Vermeer (2012): sections 2.4.2, 2.4.6.2, 4.1.2 and 4.4.8
        rli, sli = p['rec_line_spacing'], p['src_line_spacing']
        text += (f"<br>Shortest offset in the worst bin: about {np.hypot(rli, sli):.0f} m "
                 "(smaller is better for shallow targets)")
        if abs(sli / p['rec_spacing'] - round(sli / p['rec_spacing'])) > 1e-3:
            text += ("<br><span style='color:#b35900'>Source lines should be a whole number of "
                     "receiver spacings apart</span>")
        if not 0.75 <= rli / sli <= 1.34:
            text += ("<br><span style='color:#b35900'>Receiver and source lines have very "
                     "different spacings: shallow fold will be uneven</span>")
        self._grid_info.setText(text)

    def on_create_grid(self):
        p = self._grid_settings()
        if grid_station_estimate(p) > MAX_GRID_STATIONS:
            return
        rec, src = grid_lines(p)
        if not src:
            return
        grid_id = max(self._grid_ids(), default=0) + 1
        slant_spacing = p['src_spacing'] / float(np.cos(np.radians(p['slant'])))
        for kind, groups, lines, interval, color, name, sp_base in [
                ('receiver', rec, self.data.receiver_lines, p['rec_spacing'],
                 REC_LINE_COLORS[0], 'RecLine', 4001),
                ('source', src, self.data.source_lines, slant_spacing,
                 SRC_LINE_COLORS[0], 'SrcLine', 1)]:
            line_id = self._next_line_id(lines)
            for pts in groups:
                points_df = pd.DataFrame({
                    'point_idx': np.arange(1, len(pts) + 1),
                    'sp': sp_base + 1000 * line_id + np.arange(len(pts)),
                    'x': pts[:, 0], 'y': pts[:, 1], 'z': 0.0, 'line_id': line_id})
                lines.append(SurveyLine(
                    line_id=line_id, line_type=kind,
                    label=f"{name} {line_id} (grid {grid_id})",
                    vertices=[tuple(pts[0]), tuple(pts[-1])], points_df=points_df,
                    interval=interval, snapped=False, color=color, grid_id=grid_id))
                line_id += 1
        self._grid_made = (p, grid_id)
        self._show_stations(sources=True, receivers=True)
        self._after_edit(f"Grid {grid_id} created: {sum(map(len, rec))} receivers, "
                         f"{sum(map(len, src))} sources")

    def _grid_points(self, grid_id: int) -> np.ndarray:
        dfs = [l.points_df for l in self.data.source_lines + self.data.receiver_lines
               if l.grid_id == grid_id]
        return pd.concat(dfs)[['x', 'y']].to_numpy(dtype=np.float64)

    def on_grid_grabbed(self, x: float, y: float):
        """Mouse pressed in Move or Rotate mode: take the nearest grid, or the preview."""
        candidates = []
        shown = [q[:, :2] for q in (self.canvas._preview_pts, self.canvas._preview_rec)
                 if q is not None and len(q)]
        if shown:
            candidates.append((0, np.vstack(shown)))
        candidates += [(g, self._grid_points(g)) for g in self._grid_ids()]
        candidates = [(g, q) for g, q in candidates if len(q)]
        if not candidates:
            self._status_lbl.setText("There is no grid yet")
            return
        self._moving_grid, pts = min(
            candidates, key=lambda c: np.hypot(c[1][:, 0] - x, c[1][:, 1] - y).min())
        turning = self.canvas.mode == 'rotate_grid'
        self.canvas.begin_move(x, y, pts, self._grid_centre(self._moving_grid) if turning else None)
        what = f"grid {self._moving_grid}" if self._moving_grid else "the preview"
        self._status_lbl.setText(f"{'Rotating' if turning else 'Moving'} {what}: "
                                 "release the mouse to place it")

    def _grid_centre(self, grid_id: int) -> np.ndarray:
        """Centre of a grid, or of the preview for id 0. Uses the ends of the
        receiver lines, which deleted stations and infill do not affect."""
        if not grid_id:
            return np.array([self._grid_cx.value(), self._grid_cy.value()])
        ends = [xy for l in self.data.receiver_lines if l.grid_id == grid_id for xy in l.vertices]
        return np.mean(ends if ends else self._grid_points(grid_id), axis=0)

    def on_grid_turned(self, degrees: float):
        if self._moving_grid:
            self._rotate_grid(self._moving_grid, degrees)
        else:
            self._put_grid_values({'azimuth': (self._grid_az.value() + degrees) % 360})
            self._update_preview()
            self._status_lbl.setText(f"Preview rotated {degrees:+.1f}° (+ = clockwise)")

    def on_rotate_grid_by(self):
        degrees, ids = self._grid_turn.value(), self._grid_ids()
        if ids and degrees % 360:
            self._rotate_grid(ids[-1], degrees)

    def _rotate_grid(self, grid_id: int, degrees: float):
        centre = self._grid_centre(grid_id)
        self._transform_grid(
            grid_id, lambda xy: rotate_clockwise(xy, degrees, centre),
            lambda p: {'azimuth': (p['azimuth'] + degrees) % 360},
            f"Grid {grid_id} rotated {degrees:+.1f}° (+ = clockwise)")

    def on_grid_dragged(self, dx: float, dy: float):
        if self._moving_grid:
            self._move_grid(self._moving_grid, dx, dy)
        else:
            self._put_grid_values({'centre_x': self._grid_cx.value() + dx,
                                   'centre_y': self._grid_cy.value() + dy})
            self._update_preview()
            self._status_lbl.setText(f"Preview moved {dx:.0f} m east, {dy:.0f} m north")

    def on_move_grid_by(self):
        dx, dy = self._grid_dx.value(), self._grid_dy.value()
        ids = self._grid_ids()
        if ids and (dx or dy):
            self._move_grid(ids[-1], dx, dy)

    def _move_grid(self, grid_id: int, dx: float, dy: float):
        self._transform_grid(
            grid_id, lambda xy: np.asarray(xy, dtype=np.float64) + (dx, dy),
            lambda p: {'centre_x': p['centre_x'] + dx, 'centre_y': p['centre_y'] + dy},
            f"Grid {grid_id} moved {dx:.1f} m east, {dy:.1f} m north")

    def _transform_grid(self, grid_id: int, transform, new_settings, msg: str):
        """Apply *transform* to every line of a grid, including infill made on its
        receiver lines. *new_settings* gives the grid settings that change with it."""
        for l in self.data.source_lines + self.data.receiver_lines:
            if l.grid_id == grid_id:
                xy = transform(l.points_df[['x', 'y']].to_numpy(dtype=np.float64))
                l.points_df = l.points_df.assign(x=xy[:, 0], y=xy[:, 1])
                l.vertices = [tuple(v) for v in transform(l.vertices).tolist()]
        if (self._grid_made is not None and self._grid_made[1] == grid_id
                and self._grid_made[0] == self._grid_settings()):
            # Keep the settings in step, so the next preview starts from here
            self._put_grid_values(new_settings(self._grid_made[0]))
            self._grid_made = (self._grid_settings(), grid_id)
        self._after_edit(msg)

    # ----------------------------------------------------------
    # SOURCE INFILL
    # ----------------------------------------------------------

    @staticmethod
    def _next_line_id(lines: list) -> int:
        return max((l.line_id for l in lines), default=0) + 1

    def _receiver_line_choices(self) -> list:
        """[(label, rec_df ordered along the line, grid id), ...] for every receiver line."""
        choices = [(rl.label, rl.points_df, rl.grid_id) for rl in self.data.receiver_lines]
        df = self.data.loaded_receivers
        if df is not None and len(df):
            vals = _loaded_line_values(df)
            uniq = np.unique(vals)
            for v in uniq:
                grp = df[vals == v].sort_values('sp', kind='mergesort')
                label = f"CSV RecLine {v}" if len(uniq) > 1 else "CSV receivers"
                choices.append((label, grp, 0))
        return choices

    def _update_infill_combo(self):
        current = self._infill_line_combo.currentText()
        self._infill_line_combo.blockSignals(True)
        self._infill_line_combo.clear()
        choices = self._receiver_line_choices()
        if choices:
            self._infill_line_combo.addItem(f"(all receiver lines: {len(choices)})")
        for label, df, _ in choices:
            self._infill_line_combo.addItem(f"{label}  ({len(df)} pts)")
        idx = self._infill_line_combo.findText(current)
        if idx >= 0:
            self._infill_line_combo.setCurrentIndex(idx)
        self._infill_line_combo.blockSignals(False)
        self._update_preview()

    def _plan_infill(self) -> list:
        """What *Create* would add with the current settings, one entry per chosen
        receiver line. The map preview and the created lines both come from here."""
        choices = self._receiver_line_choices()
        sel = self._infill_line_combo.currentIndex()
        targets = choices if sel <= 0 else choices[sel - 1:sel]
        spacing = self._infill_spacing.value()
        mode = 'same' if self._rad_infill_same.isChecked() else 'between'
        existing = self.data.all_source_points()[['x', 'y']].to_numpy(dtype=np.float64)
        tree = cKDTree(existing) if len(existing) else None

        plan = []
        for label, rec_df, grid_id in targets:
            rec_xyz = rec_df[['x', 'y', 'z']].to_numpy(dtype=np.float64)
            pts = infill_points_on_line(rec_xyz, spacing, mode)
            n_all = len(pts)
            if tree is not None and n_all:
                pts = pts[tree.query(pts[:, :2])[0] > INFILL_MIN_DIST]
            interval = receiver_interval(rec_xyz)
            plan.append({
                'label': label, 'grid_id': grid_id, 'rec_xyz': rec_xyz, 'pts': pts,
                'skipped': n_all - len(pts), 'interval': interval,
                'aligned': interval == 0 or infill_step(spacing, interval)[1],
            })
        return plan

    def _update_preview(self):
        """Refresh the map preview and summary of the open subtab. A preview
        exists only while Add 3D Grid, Infill Sources or Shot template is open."""
        section = (self._design_box.currentIndex()
                   if self._main_tabs.currentIndex() == TAB_DESIGN else None)
        sub = self._add_tabs.currentIndex() if section == SEC_ADD else None
        if sub == SUB_GRID:
            self._update_grid_preview()
        elif sub == SUB_INFILL:
            self._update_infill_preview()
        elif section == SEC_TEMPLATE:
            self._update_template_preview()
        elif self.canvas._preview_pts is not None or self.canvas._preview_rec is not None:
            self.canvas.set_preview()

    def _template_settings(self) -> tuple:
        """live_pairs() setting of the shot template, or () if all receivers are live."""
        if not self._chk_template.isChecked():
            return ()
        return self._tmpl_along.value(), self._tmpl_across.value(), self._fold_direction()[0]

    def _update_template_preview(self):
        """Show the live receivers of one shot, and what the template means for the
        newest 3D grid (formulas: Vermeer 2012, table 4.4)."""
        live = self._template_settings()
        src, rec = (df[['x', 'y']].to_numpy(dtype=np.float64) for df in
                    (self.data.all_source_points(), self.data.all_receiver_points()))
        if not live or not len(src) or not len(rec):
            self.canvas.set_preview()
            self._template_info.setText(
                "Every receiver is live for every shot." if not live else
                "Add sources and receivers first, for example with <b>Add 3D Grid</b>.")
            return
        middle = (src.min(axis=0) + src.max(axis=0)) / 2
        shot = src[[np.hypot(*(src - middle).T).argmin()]]
        on = live_pairs(shot, rec, live)[0]
        self.canvas.set_preview(shot, rec[on])
        text = f"<b>This shot:</b> {on.sum():,} live receivers"

        def warn(message):
            return f"<br><span style='color:#b35900'>{message}</span>"

        along, across, direction = live
        if self._grid_made is None or self._grid_made[1] not in self._grid_ids():
            text += (f"<br>Receiver lines are taken to run {direction:.0f}° from north. Change it "
                     "with the bin direction in the Fold Map tab.<br>"
                     "The expected fold is shown for 3D grids only.")
            self._template_info.setText(text)
            return
        p, grid_id = self._grid_made
        rli, sli, ri, si = (p[k] for k in ('rec_line_spacing', 'src_line_spacing',
                                           'rec_spacing', 'src_spacing'))
        fold_along, fold_across = along / sli, across / rli
        fold = fold_along * fold_across
        in_bins = fold * self._bin_spin.value() ** 2 / (ri / 2 * si / 2)
        text += (f"<br><b>Grid {grid_id}, full template:</b> {2 * across / rli:g} lines × "
                 f"{2 * along / ri:g} receivers"
                 f"<br><b>Expected fold:</b> {fold_along:.3g} along × {fold_across:.3g} across = "
                 f"{fold:.3g} in {ri / 2:g} × {si / 2:g} m bins"
                 f"<br>That is about <b>{in_bins:.0f}</b> in your "
                 f"{self._bin_spin.value():g} m bins")
        for value, step, where in [(along, sli, 'along'), (across, rli, 'across')]:
            if abs(value / step - round(value / step)) > 1e-3 or value < step - 1e-3:
                text += warn(f"Uneven fold: make the distance {where} a multiple of {step:g} m")
        taper = max(along - sli, 0) / 2, max(across - rli, 0) / 2
        if 2 * taper[0] >= p['length'] or 2 * taper[1] >= p['width']:
            text += warn("The grid is too small to reach this fold")
        elif max(taper) > 0:
            text += (f"<br>Full fold starts about {taper[0]:.0f} m (along) and {taper[1]:.0f} m "
                     "(across) inside the edge of the grid")
        self._template_info.setText(text)

    def _update_infill_preview(self):
        plan = self._plan_infill()
        n = sum(len(p['pts']) for p in plan)
        skipped = sum(p['skipped'] for p in plan)
        self.canvas.set_preview(np.vstack([p['pts'] for p in plan]) if n else None)
        self._btn_infill.setEnabled(n > 0)

        if not plan:
            self._infill_info.setText("No receiver lines yet. Import a receiver CSV "
                                      "or draw a receiver line first.")
            return
        n_lines = sum(len(p['pts']) > 0 for p in plan)
        text = (f"<b>Preview: {n} new source{'s' * (n != 1)}</b> on {n_lines} "
                f"line{'s' * (n_lines != 1)}" if n else "<b>Preview: nothing to add</b>")
        rec = sorted({p['interval'] for p in plan if p['interval'] > 0})
        if rec:
            text += "<br>Receivers are every " + (
                f"{rec[0]:g} m" if len(rec) == 1 else f"{rec[0]:g}–{rec[-1]:g} m")
        if skipped:
            text += f"<br>{skipped} skipped: a source is already there"
        if not all(p['aligned'] for p in plan):
            text += ("<br><span style='color:#b35900'>Not a multiple of the receiver "
                     "spacing, so positions will shift along the line</span>")
        self._infill_info.setText(text)

    def on_create_infill(self):
        """Create one source line per chosen receiver line, as previewed."""
        plan = self._plan_infill()
        if not plan:
            QMessageBox.warning(self, "Warning",
                                "No receiver lines. Load a receiver CSV or digitize receiver lines first.")
            return
        spacing = self._infill_spacing.value()
        self._show_stations(sources=True)

        made, n_pts = [], 0
        for p in plan:
            pts, rec_xyz, rec_label = p['pts'], p['rec_xyz'], p['label']
            if len(pts) == 0:
                continue

            line_id = self._next_line_id(self.data.source_lines)
            start_sp = 1000 * line_id + 1
            points_df = pd.DataFrame({
                'point_idx': np.arange(1, len(pts) + 1),
                'sp':        start_sp + np.arange(len(pts)),
                'x': pts[:, 0], 'y': pts[:, 1], 'z': pts[:, 2],
            })
            points_df['line_id'] = line_id
            n = len(self.data.source_lines)
            self.data.source_lines.append(SurveyLine(
                line_id=line_id, line_type='source',
                label=f"SrcLine {line_id} (infill {rec_label})",
                vertices=[tuple(p) for p in rec_xyz[:, :2]],
                points_df=points_df,
                interval=spacing,
                snapped=False,
                color=SRC_LINE_COLORS[0 if p['grid_id'] else n % len(SRC_LINE_COLORS)],
                grid_id=p['grid_id']))      # infill moves together with its grid
            made.append(line_id)
            n_pts += len(pts)

        if not made:
            self._status_lbl.setText("Infill: nothing to add (sources already there, or line too short)")
            return
        self._after_edit(
            f"Infill: {len(made)} source line(s), {n_pts} sources every {spacing:g} m")

    # ----------------------------------------------------------
    # UNDO / REDO
    # ----------------------------------------------------------

    _SURVEY_TABLES = ('loaded_sources', 'loaded_receivers', 'source_arb_pts', 'receiver_arb_pts')
    _SURVEY_LINES = ('source_lines', 'receiver_lines')

    def _snapshot(self) -> dict:
        """The survey as it is now. Edits always replace DataFrames rather than
        change them in place, so sharing them with the snapshot is safe and cheap;
        line objects do change, so they are copied."""
        snap = {k: getattr(self.data, k) for k in self._SURVEY_TABLES}
        snap.update({k: [copy.copy(l) for l in getattr(self.data, k)]
                     for k in self._SURVEY_LINES})
        snap['grid_made'] = self._grid_made
        snap['csv_labels'] = [(lbl.text(), lbl.styleSheet())
                              for lbl in (self._src_csv_lbl, self._rec_csv_lbl)]
        return snap

    def _restore_snapshot(self, snap: dict):
        made, before = self._grid_made, snap['grid_made']
        if made and before and made[1] == before[1] and made[0] == self._grid_settings():
            # The grid goes back to where it was; let its settings follow
            self._put_grid_values({k: before[0][k] for k in self._grid_spins})
        self._grid_made = before
        for k in self._SURVEY_TABLES:
            setattr(self.data, k, snap[k])
        for k in self._SURVEY_LINES:
            setattr(self.data, k, [copy.copy(l) for l in snap[k]])
        for lbl, (text, style) in zip((self._src_csv_lbl, self._rec_csv_lbl), snap['csv_labels']):
            lbl.setText(text)
            lbl.setStyleSheet(style)

    def _reset_history(self):
        """Forget all edits (at start-up and after loading a session)."""
        self._undo_stack: list = []     # [(description, survey before the edit), ...]
        self._redo_stack: list = []     # [(description, survey after the edit), ...]
        self._current_snap = self._snapshot()
        self._fold_snap = self._current_snap     # survey the fold map belongs to
        self._fold_offsets = self._offset_settings()     # offset classes likewise
        self._fold_template = self._template_settings()  # and the shot template
        self._update_history_buttons()

    def _record_edit(self, description: str):
        self._undo_stack.append((description, self._current_snap))
        del self._undo_stack[:-UNDO_LIMIT]
        self._redo_stack.clear()
        self._current_snap = self._snapshot()
        self._update_history_buttons()
        self._update_fold_state()

    def _update_history_buttons(self):
        drawing = bool(self.canvas.temp_vertices)
        self._act_undo.setEnabled(drawing or bool(self._undo_stack))
        self._act_redo.setEnabled(bool(self._redo_stack))
        what = ("last clicked vertex" if drawing else
                self._undo_stack[-1][0] if self._undo_stack else "nothing to undo")
        self._act_undo.setToolTip(f"Undo: {what}  [Ctrl+Z]")
        what = self._redo_stack[-1][0] if self._redo_stack else "nothing to redo"
        self._act_redo.setToolTip(f"Redo: {what}  [Ctrl+Y]")

    def on_undo(self):
        """While drawing, take back the last vertex; otherwise the last edit."""
        if self.canvas.temp_vertices:
            self.canvas.temp_vertices.pop()
            self.canvas._update_temp_drawing()
            self.canvas.draw_idle()
            self._vtx_lbl.setText(f"Vertices: {len(self.canvas.temp_vertices)}")
            self._update_history_buttons()
        else:
            self._step_history(self._undo_stack, self._redo_stack, "Undone")

    def on_redo(self):
        self._step_history(self._redo_stack, self._undo_stack, "Redone")

    def _step_history(self, source: list, target: list, verb: str):
        if not source:
            return
        description, snap = source.pop()
        target.append((description, self._current_snap))
        self._current_snap = snap
        self._restore_snapshot(snap)
        self._refresh_after_change(f"{verb}: {description}")
        self._update_history_buttons()
        self._update_fold_state()

    def on_clear_all(self):
        reply = QMessageBox.question(self, "Clear All",
                                     "Delete ALL digitized lines and arbitrary points?",
                                     QMessageBox.Yes | QMessageBox.No)
        if reply == QMessageBox.Yes:
            self.data.source_lines.clear()
            self.data.receiver_lines.clear()
            _c = ['pt_id', 'sp', 'x', 'y', 'z']
            self.data.source_arb_pts = pd.DataFrame(columns=_c)
            self.data.receiver_arb_pts = pd.DataFrame(columns=_c)
            self._after_edit("Cleared all drawn lines and points")

    def _on_mouse_moved(self, x: float, y: float):
        self._coord_lbl.setText(f"X: {x:.1f}  Y: {y:.1f}")

    # ----------------------------------------------------------
    # FILE SLOTS
    # ----------------------------------------------------------

    def on_load_geotiff(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "Load GeoTIFF", "", "GeoTIFF (*.tif *.tiff);;All Files (*)")
        if not path:
            return
        try:
            ds = rasterio.open(path)
            self.data.raster_dataset = ds
            self._raster_path = path
            if ds.crs is not None:
                epsg = ds.crs.to_epsg()
                if epsg:
                    self.data.raster_epsg = epsg
                    self._epsg_edit.setText(str(epsg))
            self._tiff_label.setText(os.path.basename(path))
            self._tiff_label.setStyleSheet("color:green;font-size:9pt;")
            self.canvas.redraw_all(self.data)
            self.canvas.fit_to_data(self.data)
            self._status_lbl.setText(f"Raster loaded: {os.path.basename(path)}")
        except Exception as e:
            QMessageBox.critical(self, "Error", f"Failed to load GeoTIFF:\n{e}")

    def on_clear_tiff(self):
        if self.data.raster_dataset:
            self.data.raster_dataset.close()
        self.data.raster_dataset = None
        self._raster_path = None
        self._tiff_label.setText("No raster loaded")
        self._tiff_label.setStyleSheet("color:gray;font-size:9pt;")
        self.canvas.redraw_all(self.data)

    def on_apply_raster_dpi(self):
        self.canvas._raster_dpi = self._raster_dpi_spin.value()
        if self.data.raster_dataset is not None:
            self.canvas.redraw_all(self.data)

    def on_load_shapefile(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "Load Shapefile", "", "Shapefile (*.shp);;All Files (*)")
        if not path:
            return
        try:
            # Try encodings in order; many Japanese/legacy shapefiles use cp932 or latin-1
            _encodings = ['utf-8', 'cp932', 'shift_jis', 'latin-1', 'cp1252']
            gdf = None
            last_err = None
            for enc in _encodings:
                try:
                    gdf = gpd.read_file(path, encoding=enc)
                    break
                except (UnicodeDecodeError, UnicodeError):
                    last_err = enc
                    continue
            if gdf is None:
                raise UnicodeDecodeError(
                    last_err, b'', 0, 1,
                    f"Could not decode shapefile with any of: {_encodings}")
            target = int(self._epsg_edit.text()) if self._epsg_edit.text().isdigit() else DEFAULT_EPSG
            if gdf.crs is None:
                gdf = gdf.set_crs(epsg=target)
            elif gdf.crs.to_epsg() != target:
                gdf = gdf.to_crs(epsg=target)

            name = os.path.basename(path)
            self.data.vector_layers.append({'name': name, 'gdf': gdf})
            self._shapefile_paths.append(path)
            self._snap_combo.addItem(name)
            self._choose_snap_layer()
            self._update_snap_note()
            names = ", ".join(l['name'] for l in self.data.vector_layers)
            self._shp_label.setText(names)
            self._shp_label.setStyleSheet("color:green;font-size:9pt;")
            self.canvas.redraw_all(self.data)
            self._status_lbl.setText(f"Shapefile loaded: {name}  ({len(gdf)} features)")
        except Exception as e:
            QMessageBox.critical(self, "Error", f"Failed to load shapefile:\n{e}")

    def on_clear_shapefiles(self):
        self.data.vector_layers.clear()
        self._shapefile_paths.clear()
        self._snap_combo.clear()
        self._snap_combo.addItem("(none)")
        self._use_snap_layer(None)
        self._shp_label.setText("No shapefiles loaded")
        self._shp_label.setStyleSheet("color:gray;font-size:9pt;")
        self.canvas.redraw_all(self.data)

    def _on_snap_toggled(self, on: bool):
        self._snap_opts.setVisible(on)
        self._choose_snap_layer()
        self._update_snap_note()
        self.canvas._show_snap_ring(None)
        self.canvas._update_temp_drawing()

    def _choose_snap_layer(self):
        """Snapping is on but no layer is chosen: take the first shapefile."""
        if (self._chk_snap.isChecked() and self.data.snap_tree is None
                and self._snap_combo.count() > 1):
            self._snap_combo.setCurrentIndex(1)
            self.on_set_snap_layer()

    def _update_snap_note(self):
        """Say in the snap options whether snapping works, and what is missing if not."""
        if self.data.snap_tree is not None:
            text = ("Click along the road: the line follows it from click to click. "
                    "The ring shows where a click will snap.")
        elif self._snap_combo.count() > 1:
            text = "⚠ Not snapping yet: choose a snap layer above."
        else:
            text = "⚠ Not snapping yet: import a road shapefile in the File tab first."
        self._snap_note.setText(text)
        self._snap_note.setStyleSheet("font-size:9pt; color:" + (
            "gray;" if self.data.snap_tree is not None else "#b35900; font-weight:bold;"))

    def _use_snap_layer(self, gdf):
        """Snap to *gdf* from now on (None = no snap layer)."""
        self.data.snap_gdf = gdf
        (self.data.snap_tree, self.data.snap_coords, self.data.snap_graph,
         self.data.snap_roads) = build_snap_network(gdf) if gdf is not None else (None,) * 4
        self._update_snap_note()

    def _snap_tolerance(self) -> float:
        return max(self._snap_dist.value(), self.canvas._px_to_data(SNAP_PIXELS))

    def _snap_click(self, x: float, y: float):
        """Place on a road where a click at (x, y) lands, or None if it does not snap."""
        if not self._chk_snap.isChecked() or self.data.snap_tree is None:
            return None
        dist, i = self.data.snap_tree.query([x, y], k=1, workers=1)
        return tuple(map(float, self.data.snap_coords[i])) if dist <= self._snap_tolerance() else None

    def _snap_path(self, vertices: list):
        """Path along the roads through *vertices*, or None while snapping is off."""
        if not self._chk_snap.isChecked() or self.data.snap_tree is None:
            return None
        return follow_roads(vertices, self.data.snap_tree, self.data.snap_coords,
                            self.data.snap_graph, self.data.snap_roads, self._snap_tolerance())

    def on_set_snap_layer(self):
        i = self._snap_combo.currentIndex() - 1      # "(none)" comes first
        if 0 <= i < len(self.data.vector_layers):
            self._use_snap_layer(self.data.vector_layers[i]['gdf'])
            self._status_lbl.setText(f"Snap layer: {self._snap_combo.currentText()}")
        else:
            self._use_snap_layer(None)
            self._status_lbl.setText("Snap layer cleared")
        self.canvas.redraw_all(self.data)

    def _load_csv_points(self, path: str) -> pd.DataFrame:
        """Load comma-delimited CSV. Required columns: X, Y. Optional: Z, SP, LINE."""
        df = pd.read_csv(path, sep=',')
        # Normalize column names to uppercase, stripped
        df.columns = [c.strip().upper() for c in df.columns]
        cols = list(df.columns)

        x_col = next((c for c in cols if c == 'X'), None)
        y_col = next((c for c in cols if c == 'Y'), None)
        if x_col is None or y_col is None:
            raise ValueError(
                f"Required columns X and/or Y not found.\n"
                f"Found columns: {cols}\n"
                f"Ensure CSV uses comma delimiter with X, Y, Z, SP headers.")

        z_col = next((c for c in cols if c == 'Z'), None)
        # SP: check in priority order
        sp_col = next((c for c in ['SP', 'SHOTPOINT', 'RECNO'] if c in cols), None)

        result = pd.DataFrame()
        result['x'] = pd.to_numeric(df[x_col], errors='coerce')
        result['y'] = pd.to_numeric(df[y_col], errors='coerce')
        result['z'] = pd.to_numeric(df[z_col], errors='coerce') if z_col else 0.0
        if sp_col:
            result['sp'] = pd.to_numeric(df[sp_col], errors='coerce').fillna(0).astype(int)
        else:
            result['sp'] = range(1, len(df) + 1)
        # Line number groups the stations for Delete Line and Source Infill
        if 'LINE' in cols:
            result['line'] = pd.to_numeric(df['LINE'], errors='coerce').fillna(0).astype(int)
        else:
            result['line'] = 0

        result = result.dropna(subset=['x', 'y']).reset_index(drop=True)
        return result

    def on_load_source_csv(self):
        self._load_stations('source')

    def on_load_receiver_csv(self):
        self._load_stations('receiver')

    def _load_stations(self, kind: str, append: bool = False):
        """Load source or receiver stations from a CSV, in place of the loaded
        ones or added to them (*append*)."""
        path, _ = QFileDialog.getOpenFileName(
            self, f"{'Append' if append else 'Load'} {kind.capitalize()} CSV", "",
            "CSV (*.csv *.txt);;All Files (*)")
        if not path:
            return
        name, attr = os.path.basename(path), f'loaded_{kind}s'
        label = self._src_csv_lbl if kind == 'source' else self._rec_csv_lbl
        try:
            df = self._load_csv_points(path)
        except Exception as e:
            QMessageBox.critical(self, "Error", f"Failed to load {kind} CSV:\n{e}")
            return
        old = getattr(self.data, attr)
        files, notes = name, []
        if append and old is not None and len(old):
            # The same station twice would count double in the fold
            twice = df[['x', 'y']].round(2).apply(tuple, axis=1).isin(
                set(old[['x', 'y']].round(2).itertuples(index=False, name=None))).to_numpy()
            if twice.any():
                answer = QMessageBox.question(
                    self, "Append CSV",
                    f"{twice.sum()} of the {len(df)} stations in {name} are at the same place as "
                    f"{kind}s that are already loaded. Leave them out?\n\n"
                    "Choose No to add them anyway; they then count double in the fold.",
                    QMessageBox.Yes | QMessageBox.No | QMessageBox.Cancel, QMessageBox.Yes)
                if answer not in (QMessageBox.Yes, QMessageBox.No):
                    return
                if answer == QMessageBox.Yes:
                    df = df[~twice]
                    notes.append(f"{twice.sum()} already loaded, left out")
            if not len(df):
                self._status_lbl.setText(f"Nothing added: all stations of {name} are already loaded")
                return
            # Line 1 of this file is not line 1 of the other: keep them apart, or
            # Delete Line and Infill would treat them as one line
            have, new = _loaded_line_values(old), _loaded_line_values(df)
            if np.isin(new, have).any():
                shift = 1000 * (int(max(have.max() - new.min(), 0)) // 1000 + 1)
                df = df.assign(line=new + shift)
                notes.append(f"its line numbers were already used, so {shift} was added to them")
            n_new = len(df)
            df = pd.concat([old, df], ignore_index=True)
            files = f"{label.text().rsplit('  (', 1)[0]} + {name}"
            msg = f"{n_new} {kind}s added from {name}, {len(df)} in total"
        else:
            msg = f"{kind.capitalize()} CSV loaded: {len(df)} points from {name}"
        setattr(self.data, attr, df)
        label.setText(f"{files}  ({len(df)} pts)")
        label.setStyleSheet("color:green;font-size:9pt;")
        self._show_stations(sources=kind == 'source', receivers=kind == 'receiver')
        self.canvas.fit_to_data(self.data)
        self._after_edit(msg + (f"  ({'; '.join(notes)})" if notes else ""))

    def on_zoom_out_full(self):
        self.canvas.fit_to_data(self.data)
        self.canvas.redraw_all(self.data)
        self._status_lbl.setText("View fitted to all data")

    def on_zoom_out_step(self):
        self.canvas.zoom_out_step(factor=1.30)
        self._status_lbl.setText("Zoomed out")

    def on_set_home(self):
        self.canvas.set_home()
        self._status_lbl.setText("Home extent saved")

    def on_go_home(self):
        if self.canvas._home_xlim is None:
            self._status_lbl.setText("No Home extent set — use 'Set Home' first")
            return
        self.canvas.go_home()
        self._status_lbl.setText("Restored Home extent")

    def on_bin_grid_toggled(self, checked: bool):
        # Prevent recursive signal loops while syncing the two controls
        self._act_bin_grid.blockSignals(True)
        self._chk_bin_grid.blockSignals(True)
        self._act_bin_grid.setChecked(checked)
        self._chk_bin_grid.setChecked(checked)
        self._act_bin_grid.blockSignals(False)
        self._chk_bin_grid.blockSignals(False)
        self.canvas._show_bin_grid = checked
        self.canvas.redraw_all(self.data)
        self._status_lbl.setText("Bin grid " + ("shown" if checked else "hidden"))

    def _on_display_toggle(self):
        self.canvas._show_sources   = self._chk_src.isChecked()
        self.canvas._show_receivers = self._chk_rec.isChecked()
        self.canvas._show_raster    = self._chk_rast.isChecked()
        self.canvas._show_vectors   = self._chk_vec.isChecked()
        self.canvas.redraw_all(self.data)

    def _set_style_widgets(self, style: dict):
        """Put *style* into the Display tab widgets without triggering redraws."""
        def put(widget, setter, value):
            widget.blockSignals(True)
            setter(value)
            widget.blockSignals(False)

        for combo, key in [(self._src_marker, 'src_marker'), (self._rec_marker, 'rec_marker'),
                           (self._fold_cmap_combo, 'fold_cmap')]:
            put(combo, combo.setCurrentIndex, max(0, combo.findData(style[key])))
        for spin, key in [(self._src_size, 'src_size'), (self._rec_size, 'rec_size'),
                          (self._fold_opacity, 'fold_opacity')]:
            put(spin, spin.setValue, style[key])
        put(self._chk_fold_reverse, self._chk_fold_reverse.setChecked, style['fold_reverse'])
        self._fold_colors = list(style['fold_colors'])
        self._refresh_color_buttons()

    def _refresh_color_buttons(self):
        for b, color in zip(self._fold_color_btns, self._fold_colors):
            text = 'black' if QColor(color).lightness() > 127 else 'white'
            b.setStyleSheet(f"background-color:{color};color:{text};")
        self._custom_colors_w.setVisible(self._fold_cmap_combo.currentData() == CUSTOM_CMAP)

    def _read_style_widgets(self) -> dict:
        return {
            'src_marker': self._src_marker.currentData(), 'src_size': self._src_size.value(),
            'rec_marker': self._rec_marker.currentData(), 'rec_size': self._rec_size.value(),
            'fold_cmap': self._fold_cmap_combo.currentData(),
            'fold_reverse': self._chk_fold_reverse.isChecked(),
            'fold_colors': list(self._fold_colors),
            'fold_opacity': self._fold_opacity.value(),
        }

    def _on_style_changed(self, *_):
        self._refresh_color_buttons()
        self.canvas.style = self._read_style_widgets()
        self.canvas.redraw_all(self.data)

    def _on_reset_style(self):
        self._set_style_widgets(DEFAULT_STYLE)
        self._on_style_changed()

    def _on_pick_fold_color(self, i: int):
        color = QColorDialog.getColor(QColor(self._fold_colors[i]), self, "Fold Map Colour")
        if color.isValid():
            self._fold_colors[i] = color.name()
            self._on_style_changed()

    # ----------------------------------------------------------
    # FOLD SLOTS
    # ----------------------------------------------------------

    def _fold_direction(self) -> tuple:
        """(direction in degrees from north, id of the grid it comes from or 0)."""
        if not self._chk_fold_auto.isChecked():
            return self._fold_dir.value(), 0
        for grid_id in reversed(self._grid_ids()):
            for l in self.data.receiver_lines:
                if l.grid_id == grid_id and l.vertices[0] != l.vertices[-1]:
                    (x0, y0), (x1, y1) = l.vertices[0], l.vertices[-1]
                    return round(float(np.degrees(np.arctan2(x1 - x0, y1 - y0))) % 360, 4), grid_id
        return 90.0, 0

    def _fold_is_stale(self) -> bool:
        """True if the survey, bins or offset classes changed since the fold map
        was calculated. Undoing the change makes the map valid again."""
        return self.data.fold_full is not None and (
            self._current_snap is not self._fold_snap
            or self._bin_spin.value() != self.data.fold_bin_size
            or bin_turn(self._fold_direction()[0]) != self.data.fold_turn
            or self._offset_settings() != self._fold_offsets
            or self._template_settings() != self._fold_template)

    def _offset_settings(self) -> tuple:
        """(near, far min, far max) typed by the user, or () for automatic classes."""
        if not self._rad_manual.isChecked():
            return ()
        return self._near_spin.value(), self._far_spin.value(), self._far_max_spin.value()

    def _update_fold_state(self):
        """Refresh the direction text and the out-of-date warning."""
        direction, grid_id = self._fold_direction()
        auto = self._chk_fold_auto.isChecked()
        self._fold_dir.setEnabled(not auto)
        if auto:
            self._fold_dir.blockSignals(True)
            self._fold_dir.setValue(direction)
            self._fold_dir.blockSignals(False)
        self._fold_dir_info.setText(f"Direction from grid {grid_id}" if grid_id else
                                    "No 3D grid: bins run north-south" if auto else
                                    "Direction typed by you")
        live = self._template_settings()
        self._live_info.setText(
            f"Shot template: ±{live[0]:g} m along, ±{live[1]:g} m across the receiver lines" if live
            else "No shot template: every receiver is live for every shot, so the fold is higher "
                 "than in a real survey. Set one in Survey Design.")
        self._live_info.setStyleSheet("font-size:9pt; color:" + ("gray;" if live else "#b35900;"))
        limits = self.data.offset_thresholds
        self._offset_info.setText(
            "Last result: near < {0:.0f} m, mid {0:.0f}–{1:.0f} m, far {1:.0f}–{2:.0f} m"
            .format(*limits) if limits and len(limits) == 3 else "")
        stale = self._fold_is_stale()
        self._btn_stale.setVisible(stale and self.canvas._show_fold
                                   and self.canvas._fold_source == 'survey')
        self._btn_stale.adjustSize()
        self._update_statistics()

    def _on_fold_direction_changed(self, *_):
        self.canvas.bin_turn = bin_turn(self._fold_direction()[0])
        self._update_fold_state()
        if self.canvas._show_bin_grid and self.data.fold_full is None:
            self.canvas.redraw_all(self.data)

    def on_calculate_fold(self):
        src_all = self.data.all_source_points()
        rec_all = self.data.all_receiver_points()

        if len(src_all) == 0 or len(rec_all) == 0:
            QMessageBox.warning(self, "Warning",
                                "Need at least one source AND one receiver point.\n"
                                "Load CSVs or digitize lines first.")
            return

        offsets = self._offset_settings()
        if offsets and not offsets[0] < offsets[1] < offsets[2]:
            QMessageBox.warning(self, "Warning",
                                "Offset classes: the near limit must be less than the far minimum, "
                                "and the far minimum less than the far maximum.")
            return

        bin_size = self._bin_spin.value()
        self.data.fold_bin_size = bin_size
        src_xy = src_all[['x', 'y']].values.astype(np.float64)
        rec_xy = rec_all[['x', 'y']].values.astype(np.float64)
        n_pairs = len(src_xy) * len(rec_xy)
        # Work in the straight frame of the bins; offsets are the same in both
        turn = bin_turn(self._fold_direction()[0])
        if turn:
            src_xy, rec_xy = (rotate_clockwise(q, -turn, (0, 0)) for q in (src_xy, rec_xy))

        template = self._template_settings()
        live = (*template[:2], template[2] - turn) if template else None

        self._status_lbl.setText(
            f"Calculating fold map…  "
            f"({len(src_xy)} src × {len(rec_xy)} rec = {n_pairs:,} pairs,  bin={bin_size:.0f} m)")
        QApplication.processEvents()

        try:
            fold, x_edges, y_edges = calculate_fold_map(
                src_xy, rec_xy, bin_size, nudge=0.001 if turn else 0.0, live=live)
            if not fold.any():
                self._status_lbl.setText("Fold map not calculated: no receiver is live")
                QMessageBox.warning(self, "Warning",
                                    "No receiver is live for any source. Make the shot template "
                                    "larger (Survey Design > Shot template / swath).")
                return
            self.data.fold_full = fold
            self.data.fold_turn = turn
            self._fold_snap = self._current_snap
            self._fold_offsets = offsets
            self._fold_template = template
            self.data.fold_x_edges = x_edges
            self.data.fold_y_edges = y_edges

            near_t, far_t, far_max_t = offsets or (None, None, None)
            fn, fm, ff, nmax, fmin, fmax = calculate_offset_fold_maps(
                src_xy, rec_xy, x_edges, y_edges, mode='manual' if offsets else 'auto',
                near_threshold=near_t, far_threshold=far_t, far_max=far_max_t,
                live=live)
            self.data.fold_near, self.data.fold_mid, self.data.fold_far = fn, fm, ff
            self.data.offset_thresholds = (nmax, fmin, fmax)
            self._mark_fold_visible(True)
            self._update_fold_state()
            self.canvas.redraw_all(self.data)

            max_fold = int(fold.max()) if fold is not None else 0
            if self.data.offset_thresholds:
                near, far, fmax = self.data.offset_thresholds
                self._status_lbl.setText(
                    f"Fold done. Bin={bin_size:.0f}m  Max fold={max_fold}  "
                    f"Near<{near:.0f}m  Far {far:.0f}–{fmax:.0f}m")
            else:
                self._status_lbl.setText(
                    f"Fold calculated. Bin={bin_size:.0f}m  Max fold={max_fold}")
        except Exception as e:
            QMessageBox.critical(self, "Error", f"Fold calculation failed:\n{e}")

    def on_fold_type_changed(self, index: int):
        types = ['full', 'near', 'mid', 'far']
        if index < len(types):
            self.canvas._fold_type = types[index]
            if self.data.fold_full is not None:
                self._set_fold_visible(True)

    def _mark_fold_visible(self, show: bool):
        """Set the fold flag and its Display checkbox, without redrawing."""
        self.canvas._show_fold = show
        self._chk_fold.blockSignals(True)
        self._chk_fold.setChecked(show)
        self._chk_fold.blockSignals(False)
        self._update_fold_state()

    def _set_fold_visible(self, show: bool):
        self._mark_fold_visible(show)
        self.canvas.redraw_all(self.data)
        if show and self.canvas._resolve_fold_map(self.data) is None:
            self._status_lbl.setText("No fold map yet — calculate one in the Fold Map tab")

    def _on_fold_range_changed(self, *_):
        """Colour range typed: keep the minimum below the maximum."""
        low, high = self._vmin_spin.value(), self._vmax_spin.value()
        if low >= high:      # the box just edited wins, the other one follows
            if self.sender() is self._vmin_spin:
                self._vmax_spin.setValue(low + 1)
            else:
                self._vmin_spin.setValue(high - 1)
            return           # that change came back here
        self.canvas._fold_vmin, self.canvas._fold_vmax = low, high
        if self.canvas._show_fold:
            self.canvas.redraw_all(self.data)

    # ----------------------------------------------------------
    # FOLD MAP I/O SLOTS
    # ----------------------------------------------------------

    def on_export_fold_map(self):
        """Export the current survey fold map (selected type) to a CSV file."""
        type_map = {0: 'full', 1: 'near', 2: 'mid', 3: 'far'}
        fold_type = type_map.get(self._export_fold_combo.currentIndex(), 'full')

        arr_map = {
            'full': self.data.fold_full,
            'near': self.data.fold_near,
            'mid':  self.data.fold_mid,
            'far':  self.data.fold_far,
        }
        fold_arr = arr_map[fold_type]

        if (fold_arr is None or self.data.fold_x_edges is None
                or self.data.fold_y_edges is None):
            QMessageBox.warning(self, "Warning",
                                "No fold map to export. Calculate the fold map first.")
            return
        if self._fold_is_stale() and QMessageBox.question(
                self, "Export Fold Map", "The fold map is out of date. Export it anyway?",
                QMessageBox.Yes | QMessageBox.No) != QMessageBox.Yes:
            return

        path, _ = QFileDialog.getSaveFileName(
            self, "Export Fold Map CSV", f"fold_{fold_type}.csv",
            "CSV Files (*.csv)")
        if not path:
            return
        try:
            export_fold_to_csv(fold_arr, self.data.fold_x_edges,
                               self.data.fold_y_edges, path, self.data.fold_turn)
            self._status_lbl.setText(f"Fold map exported: {path}")
        except Exception as e:
            QMessageBox.critical(self, "Export Error", str(e))

    def _load_fold_map(self) -> Optional[tuple]:
        """Open a file dialog and load a fold map CSV. Returns (map_dict, path) or None."""
        path, _ = QFileDialog.getOpenFileName(
            self, "Load Fold Map CSV", "", "CSV Files (*.csv);;All Files (*)")
        if not path:
            return None
        try:
            fm = load_fold_from_csv(path)
            return fm, path
        except Exception as e:
            QMessageBox.critical(self, "Load Error", str(e))
            return None

    def on_load_fold_A(self):
        result = self._load_fold_map()
        if result is None:
            return
        fm, path = result
        self.data.fold_map_A = fm
        self._lbl_fold_A.setText(path.split('/')[-1].split('\\')[-1])
        shape = fm['fold'].shape
        self._status_lbl.setText(
            f"Map A loaded: {path}  ({shape[1]}×{shape[0]} bins)")

    def on_load_fold_B(self):
        result = self._load_fold_map()
        if result is None:
            return
        fm, path = result
        self.data.fold_map_B = fm
        self._lbl_fold_B.setText(path.split('/')[-1].split('\\')[-1])
        shape = fm['fold'].shape
        self._status_lbl.setText(
            f"Map B loaded: {path}  ({shape[1]}×{shape[0]} bins)")

    def on_stack_folds(self):
        if self.data.fold_map_A is None or self.data.fold_map_B is None:
            QMessageBox.warning(self, "Warning",
                                "Load both Map A and Map B before stacking.")
            return
        try:
            stacked = stack_fold_maps(self.data.fold_map_A, self.data.fold_map_B)
        except ValueError as e:
            QMessageBox.critical(self, "Stack Error", str(e))
            return
        self.data.fold_stacked = stacked
        self._rad_src_stacked.setChecked(True)
        self.canvas._fold_source = 'stacked'
        self._mark_fold_visible(True)
        self.canvas.redraw_all(self.data)
        max_fold = int(stacked['fold'].max())
        self._status_lbl.setText(
            f"Stacked A+B complete. Max fold = {max_fold}"
            + (f"  (Map B moved {stacked['shift']:.1f} m to line up with the bins of Map A)"
               if stacked['shift'] > 0.1 else ""))

    def on_fold_source_changed(self):
        """Called when any display-source radio button is toggled."""
        if self._rad_src_survey.isChecked():
            src = 'survey'
        elif self._rad_src_A.isChecked():
            src = 'loaded_A'
        elif self._rad_src_B.isChecked():
            src = 'loaded_B'
        else:
            src = 'stacked'

        # Warn if the requested map is not available
        check = {
            'survey':   self.data.fold_full,
            'loaded_A': self.data.fold_map_A,
            'loaded_B': self.data.fold_map_B,
            'stacked':  self.data.fold_stacked,
        }
        if check[src] is None and src != 'survey':
            label = {'loaded_A': 'Map A',
                     'loaded_B': 'Map B', 'stacked': 'Stacked A+B'}[src]
            QMessageBox.warning(self, "Warning",
                                f"{label} is not yet available.")
            self._rad_src_survey.setChecked(True)
            return

        self.canvas._fold_source = src
        self._update_fold_state()
        if check[src] is not None:
            self._set_fold_visible(True)
        elif self.canvas._show_fold:
            self.canvas.redraw_all(self.data)

    # ----------------------------------------------------------
    # LINES LIST
    # ----------------------------------------------------------

    def _update_lines_list(self):
        self._lines_list.clear()
        for i, sl in enumerate(self.data.source_lines):
            n = len(sl.points_df)
            snap = "snapped" if sl.snapped else "no snap"
            item = QListWidgetItem(
                f"[SRC]  {sl.label}  —  {n} pts @ {sl.interval:.1f} m  ({snap})")
            item.setData(Qt.UserRole, {'type': 'src_line', 'idx': i})
            self._lines_list.addItem(item)
        for i, rl in enumerate(self.data.receiver_lines):
            n = len(rl.points_df)
            snap = "snapped" if rl.snapped else "no snap"
            item = QListWidgetItem(
                f"[REC]  {rl.label}  —  {n} pts @ {rl.interval:.1f} m  ({snap})")
            item.setData(Qt.UserRole, {'type': 'rec_line', 'idx': i})
            self._lines_list.addItem(item)
        for _, row in self.data.source_arb_pts.iterrows():
            sp = int(row['sp'])
            item = QListWidgetItem(
                f"[SRC-PT]  SP={sp}  ({row['x']:.1f}, {row['y']:.1f})")
            item.setData(Qt.UserRole, {'type': 'src_pt', 'sp': sp})
            self._lines_list.addItem(item)
        for _, row in self.data.receiver_arb_pts.iterrows():
            sp = int(row['sp'])
            item = QListWidgetItem(
                f"[REC-PT]  SP={sp}  ({row['x']:.1f}, {row['y']:.1f})")
            item.setData(Qt.UserRole, {'type': 'rec_pt', 'sp': sp})
            self._lines_list.addItem(item)
        self._update_infill_combo()

    def on_delete_selected_item(self):
        """Delete whichever line or point is currently selected in the list."""
        item = self._lines_list.currentItem()
        if item is None:
            self._status_lbl.setText("Select an item in the lines list first (Survey Design)")
            return
        meta = item.data(Qt.UserRole)
        if meta is None:
            return

        kind = meta['type']
        msg = None

        if kind == 'src_line':
            idx = meta['idx']
            if 0 <= idx < len(self.data.source_lines):
                removed = self.data.source_lines.pop(idx)
                msg = f"Deleted: {removed.label}"
        elif kind == 'rec_line':
            idx = meta['idx']
            if 0 <= idx < len(self.data.receiver_lines):
                removed = self.data.receiver_lines.pop(idx)
                msg = f"Deleted: {removed.label}"
        elif kind == 'src_pt':
            sp = meta['sp']
            self.data.source_arb_pts = (
                self.data.source_arb_pts[self.data.source_arb_pts['sp'] != sp]
                .reset_index(drop=True))
            msg = f"Deleted source point SP={sp}"
        elif kind == 'rec_pt':
            sp = meta['sp']
            self.data.receiver_arb_pts = (
                self.data.receiver_arb_pts[self.data.receiver_arb_pts['sp'] != sp]
                .reset_index(drop=True))
            msg = f"Deleted receiver point SP={sp}"

        if msg:
            self._after_edit(msg)

    def _on_list_double_clicked(self, item: QListWidgetItem):
        """Double-click a list item to delete it immediately."""
        meta = item.data(Qt.UserRole)
        if meta is None:
            return
        name = item.text()
        reply = QMessageBox.question(
            self, "Delete Item", f"Delete  {name} ?",
            QMessageBox.Yes | QMessageBox.No)
        if reply == QMessageBox.Yes:
            self.on_delete_selected_item()

    # ----------------------------------------------------------
    # STATISTICS
    # ----------------------------------------------------------

    def _update_statistics(self):
        s = self.data.get_statistics()
        lines = [
            "SURVEY STATISTICS",
            "=" * 28,
            "",
            "SOURCES",
            f"  Loaded CSV    : {s['src_loaded']:>6d} pts",
            f"  Digitized     : {s['src_dig']:>6d} pts ({s['n_src_lines']} lines)",
            f"  Arbitrary pts : {s['src_arb']:>6d} pts",
            f"  {'─'*28}",
            f"  TOTAL         : {s['src_total']:>6d} pts",
            "",
            "RECEIVERS",
            f"  Loaded CSV    : {s['rec_loaded']:>6d} pts",
            f"  Digitized     : {s['rec_dig']:>6d} pts ({s['n_rec_lines']} lines)",
            f"  Arbitrary pts : {s['rec_arb']:>6d} pts",
            f"  {'─'*28}",
            f"  TOTAL         : {s['rec_total']:>6d} pts",
        ]
        if s['fold_max'] is not None:
            lines += [
                "",
                f"FOLD MAP  (bin = {self.data.fold_bin_size:.0f} m)",
                *(["  ** OUT OF DATE: recalculate **"] if self._fold_is_stale() else []),
                f"  Direction   : {90 + self.data.fold_turn:>8.1f} deg",
                "  Live        : " + ("{0:g} x {1:g} m".format(*self._fold_template)
                                      if self._fold_template else "all receivers"),
                f"  Min fold    : {s['fold_min']:>8d}",
                f"  Max fold    : {s['fold_max']:>8d}",
                f"  Mean fold   : {s['fold_mean']:>8.2f}",
                f"  Median fold : {s['fold_median']:>8.2f}",
                f"  Coverage    : {s['fold_coverage']:>7.1f} %",
            ]
        if s['near_max'] is not None:
            lines += [
                "",
                "OFFSET THRESHOLDS",
                f"  Near  <  {s['near_max']:.0f} m",
                f"  Mid   {s['near_max']:.0f} – {s['far_min']:.0f} m",
                f"  Far   {s['far_min']:.0f} – {s['far_max']:.0f} m",
            ]
        self._stats_text.setText("\n".join(lines))

    # ----------------------------------------------------------
    # EXPORT
    # ----------------------------------------------------------

    def on_export_sources(self):
        df = self.data.all_source_points()
        if len(df) == 0:
            QMessageBox.warning(self, "Warning", "No source points to export.")
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Sources CSV", "sources_export.csv", "CSV Files (*.csv)")
        if not path:
            return
        try:
            out = df.rename(columns={
                'line_id': 'Line', 'point_idx': 'Point',
                'sp': 'SP', 'x': 'X', 'y': 'Y', 'z': 'Z'
            })[['Line', 'Point', 'SP', 'X', 'Y', 'Z']]
            out['X'] = out['X'].round(2)
            out['Y'] = out['Y'].round(2)
            out['Z'] = out['Z'].round(1)
            out.to_csv(path, index=False)
            self._status_lbl.setText(
                f"Exported {len(out)} source points → {os.path.basename(path)}")
        except Exception as e:
            QMessageBox.critical(self, "Error", f"Export failed:\n{e}")

    def on_export_receivers(self):
        df = self.data.all_receiver_points()
        if len(df) == 0:
            QMessageBox.warning(self, "Warning", "No receiver points to export.")
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Receivers CSV", "receivers_export.csv", "CSV Files (*.csv)")
        if not path:
            return
        try:
            out = df.rename(columns={
                'line_id': 'Line', 'point_idx': 'Point',
                'sp': 'SP', 'x': 'X', 'y': 'Y', 'z': 'Z'
            })[['Line', 'Point', 'SP', 'X', 'Y', 'Z']]
            out['X'] = out['X'].round(2)
            out['Y'] = out['Y'].round(2)
            out['Z'] = out['Z'].round(1)
            out.to_csv(path, index=False)
            self._status_lbl.setText(
                f"Exported {len(out)} receiver points → {os.path.basename(path)}")
        except Exception as e:
            QMessageBox.critical(self, "Error", f"Export failed:\n{e}")

    # ----------------------------------------------------------
    # SESSION SAVE / LOAD
    # ----------------------------------------------------------

    def on_save_session(self):
        path, _ = QFileDialog.getSaveFileName(
            self, "Save Session", "survey_session.ssd",
            "Survey Session (*.ssd);;All Files (*)")
        if not path:
            return
        try:
            state = self._collect_state()
            with open(path, 'wb') as f:
                pickle.dump(state, f, protocol=pickle.HIGHEST_PROTOCOL)
            self._status_lbl.setText(f"Session saved: {os.path.basename(path)}")
        except Exception as e:
            QMessageBox.critical(self, "Error", f"Failed to save session:\n{e}")

    def on_load_session(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "Load Session", "",
            "Survey Session (*.ssd);;All Files (*)")
        if not path:
            return
        try:
            with open(path, 'rb') as f:
                state = pickle.load(f)
            self._apply_state(state, os.path.dirname(os.path.abspath(path)))
            self._reset_history()
            if state.get('fold_stale'):
                self._fold_snap = None
            self.canvas.bin_turn = bin_turn(self._fold_direction()[0])
            self._update_fold_state()
            self.canvas.redraw_all(self.data)
            self._update_lines_list()
            self._update_statistics()
            self._status_lbl.setText(f"Session loaded: {os.path.basename(path)}")
        except Exception as e:
            QMessageBox.critical(self, "Error", f"Failed to load session:\n{e}")

    def _collect_state(self) -> dict:
        """Serialize all application state into a pickleable dict."""
        def _line_to_dict(sl):
            return {
                'line_id':   sl.line_id,
                'line_type': sl.line_type,
                'label':     sl.label,
                'vertices':  sl.vertices,
                'points_df': sl.points_df.to_dict('list'),
                'interval':  sl.interval,
                'snapped':   sl.snapped,
                'color':     sl.color,
                'grid_id':   sl.grid_id,
            }

        xlim = self.canvas.ax.get_xlim()
        ylim = self.canvas.ax.get_ylim()
        had_view = not (xlim == (0.0, 1.0) and ylim == (0.0, 1.0))

        return {
            'version': 1,
            # File paths (re-opened on load)
            'raster_path':      self._raster_path,
            'shapefile_paths':  list(self._shapefile_paths),
            'snap_layer_name':  self._snap_combo.currentText(),
            # EPSG / CRS
            'raster_epsg':  self.data.raster_epsg,
            'epsg_text':    self._epsg_edit.text(),
            # Loaded CSV data (serialized as dict-of-lists)
            'loaded_sources':   (self.data.loaded_sources.to_dict('list')
                                 if self.data.loaded_sources is not None else None),
            'loaded_receivers': (self.data.loaded_receivers.to_dict('list')
                                 if self.data.loaded_receivers is not None else None),
            # Digitized geometry
            'source_lines':    [_line_to_dict(sl) for sl in self.data.source_lines],
            'receiver_lines':  [_line_to_dict(rl) for rl in self.data.receiver_lines],
            'source_arb_pts':  self.data.source_arb_pts.to_dict('list'),
            'receiver_arb_pts':self.data.receiver_arb_pts.to_dict('list'),
            # Fold (numpy arrays stored natively by pickle)
            'fold_bin_size':       self.data.fold_bin_size,
            'fold_full':           self.data.fold_full,
            'fold_turn':           self.data.fold_turn,
            'fold_auto_direction': self._chk_fold_auto.isChecked(),
            'fold_direction':      self._fold_dir.value(),
            'fold_stale':          self._fold_is_stale(),
            'template_on':         self._chk_template.isChecked(),
            'template_along':      self._tmpl_along.value(),
            'template_across':     self._tmpl_across.value(),
            'fold_near':           self.data.fold_near,
            'fold_mid':            self.data.fold_mid,
            'fold_far':            self.data.fold_far,
            'fold_x_edges':        self.data.fold_x_edges,
            'fold_y_edges':        self.data.fold_y_edges,
            'offset_thresholds':   self.data.offset_thresholds,
            # Fold Map I/O
            'fold_map_A':          self.data.fold_map_A,
            'fold_map_B':          self.data.fold_map_B,
            'fold_stacked':        self.data.fold_stacked,
            'fold_source':         self.canvas._fold_source,
            # View
            'view_xlim':  list(xlim) if had_view else None,
            'view_ylim':  list(ylim) if had_view else None,
            'home_xlim':  (list(self.canvas._home_xlim)
                           if self.canvas._home_xlim is not None else None),
            'home_ylim':  (list(self.canvas._home_ylim)
                           if self.canvas._home_ylim is not None else None),
            # UI settings
            'src_interval':   self._src_intv.value(),
            'rec_interval':   self._rec_intv.value(),
            'snap_enabled':   self._chk_snap.isChecked(),
            'snap_dist':      self._snap_dist.value(),
            'smooth_enabled': self._chk_smooth.isChecked(),
            'show_sources':   self._chk_src.isChecked(),
            'show_receivers': self._chk_rec.isChecked(),
            'show_raster':    self._chk_rast.isChecked(),
            'show_vectors':   self._chk_vec.isChecked(),
            'show_bin_grid':  self._chk_bin_grid.isChecked(),
            'show_fold':      self.canvas._show_fold,
            'fold_type':      self.canvas._fold_type,
            'fold_vmin':      self._vmin_spin.value(),
            'fold_vmax':      self._vmax_spin.value(),
            'offset_mode':    'manual' if self._rad_manual.isChecked() else 'auto',
            'near_threshold':    self._near_spin.value(),
            'far_threshold':     self._far_spin.value(),
            'far_max_threshold': self._far_max_spin.value(),
            'raster_dpi':        self._raster_dpi_spin.value(),
            'style':             self._read_style_widgets(),
            'grid':              {'settings': self._grid_settings(),
                                  'layout': self._grid_layout_combo.currentIndex(),
                                  'area_known': self._grid_area_known,
                                  'made': self._grid_made},
        }

    @staticmethod
    def _find_gis_file(saved_path, session_dir):
        """The saved path or, if it is gone, a file of that name beside the session."""
        if saved_path and session_dir and not os.path.isfile(saved_path):
            # ntpath splits Windows and POSIX paths alike
            beside = os.path.join(session_dir, ntpath.basename(saved_path))
            if os.path.isfile(beside):
                return beside
        return saved_path

    def _apply_state(self, state: dict, session_dir: str = ''):
        """Restore application state from a saved session dict."""
        if state.get('version') != 1:
            raise ValueError("Incompatible session file version.")

        def _dict_to_line(d) -> SurveyLine:
            return SurveyLine(
                line_id=d['line_id'],
                line_type=d['line_type'],
                label=d['label'],
                vertices=d['vertices'],
                points_df=pd.DataFrame(d['points_df']),
                interval=d['interval'],
                snapped=d['snapped'],
                color=d['color'],
                grid_id=d.get('grid_id', 0),
            )

        # Close existing raster
        if self.data.raster_dataset is not None:
            try:
                self.data.raster_dataset.close()
            except Exception:
                pass

        # Fresh data store
        self.data = SurveyData()
        self._raster_path = None
        self._shapefile_paths = []

        # --- EPSG ---
        self.data.raster_epsg = state.get('raster_epsg', DEFAULT_EPSG)
        self._epsg_edit.setText(state.get('epsg_text', str(DEFAULT_EPSG)))

        # --- Raster ---
        raster_path = self._find_gis_file(state.get('raster_path'), session_dir)
        if raster_path and os.path.isfile(raster_path):
            try:
                ds = rasterio.open(raster_path)
                self.data.raster_dataset = ds
                self._raster_path = raster_path
                self._tiff_label.setText(os.path.basename(raster_path))
                self._tiff_label.setStyleSheet("color:green;font-size:9pt;")
            except Exception:
                self._tiff_label.setText(f"Could not reopen: {os.path.basename(raster_path)}")
                self._tiff_label.setStyleSheet("color:orange;font-size:9pt;")
        else:
            self._tiff_label.setText("No raster loaded")
            self._tiff_label.setStyleSheet("color:gray;font-size:9pt;")

        # --- Shapefiles ---
        self._snap_combo.clear()
        self._snap_combo.addItem("(none)")
        shp_names = []
        target_epsg = (int(self._epsg_edit.text())
                       if self._epsg_edit.text().isdigit() else DEFAULT_EPSG)
        _enc = ['utf-8', 'cp932', 'shift_jis', 'latin-1', 'cp1252']
        for shp_path in state.get('shapefile_paths', []):
            shp_path = self._find_gis_file(shp_path, session_dir)
            if not os.path.isfile(shp_path):
                continue
            try:
                gdf = None
                for enc in _enc:
                    try:
                        gdf = gpd.read_file(shp_path, encoding=enc)
                        break
                    except (UnicodeDecodeError, UnicodeError):
                        continue
                if gdf is None:
                    continue
                if gdf.crs is None:
                    gdf = gdf.set_crs(epsg=target_epsg)
                elif gdf.crs.to_epsg() != target_epsg:
                    gdf = gdf.to_crs(epsg=target_epsg)
                name = os.path.basename(shp_path)
                self.data.vector_layers.append({'name': name, 'gdf': gdf})
                self._shapefile_paths.append(shp_path)
                self._snap_combo.addItem(name)
                shp_names.append(name)
            except Exception:
                pass
        if shp_names:
            self._shp_label.setText(", ".join(shp_names))
            self._shp_label.setStyleSheet("color:green;font-size:9pt;")
        else:
            self._shp_label.setText("No shapefiles loaded")
            self._shp_label.setStyleSheet("color:gray;font-size:9pt;")

        # --- Restore snap layer ---
        snap_name = state.get('snap_layer_name', '(none)')
        if snap_name != '(none)':
            for i in range(self._snap_combo.count()):
                if self._snap_combo.itemText(i) == snap_name:
                    self._snap_combo.setCurrentIndex(i)
                    layer_idx = i - 1
                    if 0 <= layer_idx < len(self.data.vector_layers):
                        gdf = self.data.vector_layers[layer_idx]['gdf']
                        self._use_snap_layer(gdf)
                    break

        # --- CSV survey points ---
        _c = ['pt_id', 'sp', 'x', 'y', 'z']
        src_dict = state.get('loaded_sources')
        self.data.loaded_sources = pd.DataFrame(src_dict) if src_dict else None
        if self.data.loaded_sources is not None and len(self.data.loaded_sources):
            self._src_csv_lbl.setText(f"(session)  ({len(self.data.loaded_sources)} pts)")
            self._src_csv_lbl.setStyleSheet("color:green;font-size:9pt;")
        else:
            self._src_csv_lbl.setText("No source CSV loaded")
            self._src_csv_lbl.setStyleSheet("color:gray;font-size:9pt;")

        rec_dict = state.get('loaded_receivers')
        self.data.loaded_receivers = pd.DataFrame(rec_dict) if rec_dict else None
        if self.data.loaded_receivers is not None and len(self.data.loaded_receivers):
            self._rec_csv_lbl.setText(f"(session)  ({len(self.data.loaded_receivers)} pts)")
            self._rec_csv_lbl.setStyleSheet("color:green;font-size:9pt;")
        else:
            self._rec_csv_lbl.setText("No receiver CSV loaded")
            self._rec_csv_lbl.setStyleSheet("color:gray;font-size:9pt;")

        # --- Digitized lines ---
        self.data.source_lines   = [_dict_to_line(d) for d in state.get('source_lines', [])]
        self.data.receiver_lines = [_dict_to_line(d) for d in state.get('receiver_lines', [])]

        # --- Arbitrary points ---
        src_arb = state.get('source_arb_pts')
        self.data.source_arb_pts = (pd.DataFrame(src_arb)
                                    if src_arb else pd.DataFrame(columns=_c))
        rec_arb = state.get('receiver_arb_pts')
        self.data.receiver_arb_pts = (pd.DataFrame(rec_arb)
                                      if rec_arb else pd.DataFrame(columns=_c))

        # --- Fold ---
        self.data.fold_bin_size      = state.get('fold_bin_size', DEFAULT_BIN_SIZE)
        self.data.fold_full          = state.get('fold_full')
        self.data.fold_turn          = state.get('fold_turn', 0.0)
        self._fold_dir.setValue(state.get('fold_direction', 90.0))
        self._chk_fold_auto.setChecked(state.get('fold_auto_direction', True))
        self.data.fold_near          = state.get('fold_near')
        self.data.fold_mid           = state.get('fold_mid')
        self.data.fold_far           = state.get('fold_far')
        self.data.fold_x_edges       = state.get('fold_x_edges')
        self.data.fold_y_edges       = state.get('fold_y_edges')
        self.data.offset_thresholds  = state.get('offset_thresholds')
        # Fold Map I/O
        self.data.fold_map_A         = state.get('fold_map_A')
        self.data.fold_map_B         = state.get('fold_map_B')
        self.data.fold_stacked       = state.get('fold_stacked')
        fold_source = state.get('fold_source', 'survey')
        if fold_source == 'stacked' and not STACKING_ENABLED:
            fold_source = 'survey'
        self.canvas._fold_source = fold_source
        # Restore radio button selection
        rb_map = {'survey':   self._rad_src_survey,
                  'loaded_A': self._rad_src_A,
                  'loaded_B': self._rad_src_B,
                  'stacked':  self._rad_src_stacked}
        rb_map.get(fold_source, self._rad_src_survey).setChecked(True)
        # Restore filename labels
        if self.data.fold_map_A is not None:
            self._lbl_fold_A.setText("(restored from session)")
        if self.data.fold_map_B is not None:
            self._lbl_fold_B.setText("(restored from session)")
        self._bin_spin.setValue(self.data.fold_bin_size)
        if self.data.offset_thresholds:
            t = self.data.offset_thresholds
            if len(t) == 3:
                n, f, fmax = t
                self._near_spin.setValue(n)
                self._far_spin.setValue(f)
                self._far_max_spin.setValue(fmax)
            elif len(t) == 2:          # backwards-compat: old state without far_max
                n, f = t
                self._near_spin.setValue(n)
                self._far_spin.setValue(f)

        # --- UI settings ---
        self._src_intv.setValue(state.get('src_interval', DEFAULT_SRC_INTERVAL))
        self._rec_intv.setValue(state.get('rec_interval', DEFAULT_REC_INTERVAL))
        self._chk_snap.setChecked(state.get('snap_enabled', False))
        self._snap_dist.setValue(state.get('snap_dist', DEFAULT_SNAP_DIST))
        self._chk_smooth.setChecked(state.get('smooth_enabled', True))
        grid = state.get('grid')
        self._grid_made = grid['made'] if grid else None
        self._grid_area_known = grid['area_known'] if grid else False
        if grid:
            self._put_grid_values({k: v for k, v in grid['settings'].items() if k != 'slant'})
            self._grid_layout_combo.setCurrentIndex(grid['layout'])
            if self._grid_layout_combo.currentData() is None:
                self._grid_slant.setValue(grid['settings']['slant'])
        self._set_style_widgets({**DEFAULT_STYLE, **state.get('style', {})})
        self.canvas.style = self._read_style_widgets()
        self._chk_src.setChecked(state.get('show_sources', True))
        self._chk_rec.setChecked(state.get('show_receivers', True))
        self._chk_rast.setChecked(state.get('show_raster', True))
        raster_dpi = state.get('raster_dpi', DEFAULT_RASTER_DPI)
        self._raster_dpi_spin.setValue(raster_dpi)
        self.canvas._raster_dpi = raster_dpi
        self._chk_vec.setChecked(state.get('show_vectors', True))
        self._chk_bin_grid.setChecked(state.get('show_bin_grid', False))
        self._vmin_spin.setValue(0)      # so that any maximum is accepted
        self._vmax_spin.setValue(state.get('fold_vmax', 100))
        self._vmin_spin.setValue(state.get('fold_vmin', 0))
        if state.get('offset_mode') == 'manual':
            self._rad_manual.setChecked(True)
        else:
            self._rad_auto.setChecked(True)
        for spin, key in [(self._near_spin, 'near_threshold'), (self._far_spin, 'far_threshold'),
                          (self._far_max_spin, 'far_max_threshold')]:
            if key in state:
                spin.setValue(state[key])
        self._tmpl_along.setValue(state.get('template_along', DEFAULT_TEMPLATE_OFFSET))
        self._tmpl_across.setValue(state.get('template_across', DEFAULT_TEMPLATE_OFFSET))
        self._chk_template.setChecked(state.get('template_on', False))
        self._fold_offsets = self._offset_settings()
        self._fold_template = self._template_settings()

        # --- Canvas display flags ---
        self.canvas._show_sources   = state.get('show_sources', True)
        self.canvas._show_receivers = state.get('show_receivers', True)
        self.canvas._show_raster    = state.get('show_raster', True)
        self.canvas._show_vectors   = state.get('show_vectors', True)
        self.canvas._show_bin_grid  = state.get('show_bin_grid', False)
        self._mark_fold_visible(state.get('show_fold', False))
        self.canvas._fold_type      = state.get('fold_type', 'full')
        self._fold_type_combo.blockSignals(True)
        self._fold_type_combo.setCurrentIndex(
            ['full', 'near', 'mid', 'far'].index(self.canvas._fold_type))
        self._fold_type_combo.blockSignals(False)

        # --- View extent (set before redraw_all so it gets preserved) ---
        view_xlim = state.get('view_xlim')
        view_ylim = state.get('view_ylim')
        if view_xlim and view_ylim:
            self.canvas.ax.set_xlim(view_xlim)
            self.canvas.ax.set_ylim(view_ylim)
        home_xlim = state.get('home_xlim')
        home_ylim = state.get('home_ylim')
        if home_xlim and home_ylim:
            self.canvas._home_xlim = tuple(home_xlim)
            self.canvas._home_ylim = tuple(home_ylim)

    # ----------------------------------------------------------
    # CLOSE
    # ----------------------------------------------------------

    def closeEvent(self, event):
        if self.data.raster_dataset is not None:
            try:
                self.data.raster_dataset.close()
            except Exception:
                pass
        event.accept()


# ============================================================
# ENTRY POINT
# ============================================================

def main():
    app = QApplication(sys.argv)
    app.setStyle('Fusion')
    window = SeismicSurveyDesigner()
    window.show()
    sys.exit(app.exec_())


if __name__ == '__main__':
    main()
