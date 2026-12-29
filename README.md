# wvl_SeisCouture

An interactive desktop tool for planning land seismic surveys. Load a GeoTIFF basemap and road/track shapefiles, digitize source and receiver lines (optionally snapped to roads), and compute CMP fold maps (full, near, mid and far offset) to check coverage before going to the field. Export station lists as CSV for the field crew or for downstream optimization.

Built with PyQt5 + matplotlib, and runs on Windows, Linux and macOS.

![Digitizing source lines snapped to tracks over a basemap](docs/screenshots/01_digitize.png)

---

## Features

**GIS layers**
- Load a **GeoTIFF** basemap (RGB or single band). Reads are windowed, so multi-GB rasters pan and zoom smoothly, and detail is re-read at native resolution as you zoom in.
- Load any number of **shapefiles** (roads, tracks, boundaries, target areas). They are reprojected to the project CRS automatically. Japanese and other legacy encodings (`cp932`, `shift_jis`, `latin-1`) are detected.
- The project CRS is taken from the GeoTIFF, or set by EPSG code.

**Digitizing**
- **Source and receiver lines** with any number of vertices. Points are generated at an exact interval measured *along* the line (defaults: 50 m sources, 25 m receivers).
- **Optional snapping to a road/track shapefile.** Click along a road and the line follows it from click to click, through bends and junctions. Stations are spaced along the road, so the spacing stays correct on winding roads. The line is previewed while you click.
- **Smoothing** of free-hand lines (Chaikin) when snapping is off.
- **Single arbitrary source/receiver points**, point deletion, and deletion of a selected line.
- **Undo / redo** of every survey change (drawing, 3D grids, infill, deletes, CSV imports), up to 50 steps. While drawing, undo takes back the last vertex.
- Automatic SP numbering: source line *n* starts at `1000·n + 1`, receiver line *n* at `5000 + 1000·(n−1) + 1`, and arbitrary points at 9001 (sources) or 19001 (receivers). Line ids are never reused after a line is deleted.

**3D grids**
- **Orthogonal** or **slant** layouts (18.4°, 26.6°, 45° or any angle), with their own line and station spacings.
- Draw the area on the map or type its size, centre and direction. A live preview shows the grid and its station counts before you create it.
- **Move or rotate a grid later** by dragging it on the map, or by an exact distance or angle. Infill sources made on its receiver lines follow.
- Sources sit half a station away from the receivers. The preview tells you when the spacings do not keep all midpoints centred in their bins, when they give uneven fold, and how short the shortest offset is in the worst bin.

![Add 3D Grid: preview of a slanted grid over the basemap](docs/screenshots/08_grid_slant.png)

**Editing**
- **Delete target toggle** (Sources / Receivers / Both). It applies to every delete tool, so you can clear receivers in an area without touching the sources on top of them.
- **Delete a whole line** by clicking it on the map. The line under the cursor is highlighted. This works for digitized lines and for CSV-loaded lines (grouped by their `Line` column).
- **Delete a whole 3D grid** by clicking any of its points. Infill made on its receiver lines is deleted with it.
- **Delete by rectangle** (drag a box) or **by polygon** (click vertices, then right-click to close). You confirm before anything is removed.
- **Source infill on receiver lines**: generates a source line along one receiver line, or along all of them at once.
  - Set the **source spacing in metres**. It can be wider or closer than the receiver spacing.
  - **In between receivers** starts midway between two receivers; **On receivers** starts on the first receiver. A whole multiple of the receiver spacing keeps that position along the whole line.
  - A **live preview** shows the planned sources as hollow symbols, with their number, before you create them.
  - Positions within 1 m of an existing source are skipped, so repeating an infill never makes duplicates.
  - Missing receivers are bridged at the same spacing, but no source is placed across a gap of more than 3× the normal receiver spacing (line breaks).

![Infill section: preview of 86 new sources every 50 m along one receiver line](docs/screenshots/07_infill_preview.png)

![Survey Design tab: infill sources every 50 m between receivers, with a receiver delete polygon being drawn](docs/screenshots/05_edit_infill_delete.png)

**Fold analysis**
- **Bins follow the 3D grid**: after rotating a grid, recalculate and the bins take the direction of the newest grid. You can also type the direction, for example for a rotated survey imported from CSV.
- An **out-of-date warning** on the map after any change to the survey or bin settings. Click it to recalculate.
- **CMP fold map** at a user-defined bin size (default 25 m), computed with vectorized NumPy in chunks so large surveys stay fast.
- **Offset classes (near / mid / far)**: either automatic (33rd/66th percentile of all offsets) or manual thresholds. Offset is the full source–receiver distance. One **Calculate** click makes the full, near, mid and far maps.
- A choice of colour maps (or your own three colours), adjustable minimum, maximum and opacity, and a CMP **bin grid** that is drawn faintly over the fold map.
- **Fold map files**: export any fold map to CSV, and load two fold maps (A and B) to view them. 🚧 **Stacking A + B is under maintenance** and switched off for now.

**Shot template / swath**
- Set how far the **live receivers** reach from each shot, along and across the receiver lines. The fold map then counts only those receivers, as in a real survey rolled one receiver line at a time.
- The map shows the live receivers of one shot. For a 3D grid you also see the number of lines and receivers, the expected fold, and where full fold starts.
- Without a template, the fold map counts **every receiver as live for every shot**, which is much higher than the fold of a real survey. The Fold Map tab tells you which one is used.

![Shot template: live receivers of one shot in the middle of a 3D grid](docs/screenshots/09_shot_template.png)

**Data in and out**
- Import existing source/receiver stations from CSV, and **append** more CSV files to them.
- Export all stations (loaded + digitized + arbitrary) as `Line, Point, SP, X, Y, Z` CSV.
- Save and restore the whole working session (`.ssd`).
- A live statistics panel shows point counts per category and fold min/max/mean/median/coverage.

| Full-offset fold | Far-offset fold |
|---|---|
| ![Full-offset fold map](docs/screenshots/02_fold_full.png) | ![Far-offset fold map](docs/screenshots/03_fold_far_offset.png) |

![Statistics in the Fold Map tab and a zoomed view of 25 m CMP bins at a line crossing](docs/screenshots/04_statistics_bingrid.png)

---

## Installation

The project is managed with [uv](https://docs.astral.sh/uv/). uv installs the right Python version (3.12, pinned in `.python-version`) and the exact package versions in `uv.lock`. All dependencies, including GDAL (through `rasterio`/`pyogrio`) and Qt, come as prebuilt wheels, so you don't need conda or a compiler.

The lockfile is tested on Windows x64. It is also resolved for Linux x86-64 and macOS Apple Silicon.

### 1. Install uv (once per machine)

```powershell
# Windows (PowerShell)
powershell -ExecutionPolicy ByPass -c "irm https://astral.sh/uv/install.ps1 | iex"
```

```bash
# Linux / macOS
curl -LsSf https://astral.sh/uv/install.sh | sh
```

Then open a new terminal so `uv` is on your PATH.

### 2. Clone and install

```bash
git clone https://github.com/<your-account>/wvl_SeisCouture.git
cd wvl_SeisCouture
uv sync
```

`uv sync` creates a `.venv/` folder in the project, downloads Python 3.12 if needed, and installs the locked dependencies plus the app itself. The first run downloads about 200 MB.

### Without uv

You can also install with plain pip (Python 3.10+). Versions are not locked this way:

```bash
python -m venv .venv
# Windows: .venv\Scripts\activate    Linux/macOS: source .venv/bin/activate
pip install .
```

---

## Running

```bash
uv run wvl_SeisCouture
```

Or run the script directly with `uv run python wvl_SeisCouture.py`. If you have activated `.venv`, the command is just `wvl_SeisCouture`.

### Updating

```bash
git pull
uv sync            # installs whatever uv.lock now specifies
```

Maintainers can bump dependency versions with `uv lock --upgrade`, test, and then commit the new `uv.lock`.

---

## Quick start with the Kuju example

The `examples/kuju/` folder holds a survey design for the Kuju area (Japan) in JGD2011 / Japan Plane Rectangular CS II (EPSG:6670):

| File | Contents |
|---|---|
| `survey_session_Kuju_example.ssd` | The finished session: all stations below, one digitized receiver line with infill sources, and the fold maps |
| `Kuju_TOPO_JGD2011_HR.tif` | Topographic basemap, 20 × 15 km at 2 m per pixel (48 MB) |
| `Roads_Tracks_Acess_Kuju.shp` | 1,485 roads and tracks, from OpenStreetMap (© OpenStreetMap contributors, [ODbL](https://www.openstreetmap.org/copyright)) |
| `sources_contributing.csv`, `receivers_contributing.csv` | 167 contributing sources and 223 contributing receivers |
| `new_sources.csv`, `new_receivers.csv` | 193 new sources and 137 new receivers |

### Open the finished session

**File tab → Load Session** → `examples/kuju/survey_session_Kuju_example.ssd`. The basemap, the roads, 379 sources, 400 receivers and the fold map (25 m bins, maximum fold 115) appear. Keep the `.ssd` in the same folder as the `.tif` and `.shp`, so that the app finds them.

![Kuju example: full-offset fold map over the topographic basemap](docs/screenshots/10_kuju_example.png)

### Or build it step by step

1. **File tab → Load GeoTIFF** → `Kuju_TOPO_JGD2011_HR.tif`. The EPSG field switches to `6670`.
2. **File tab → Load Shapefile** → `Roads_Tracks_Acess_Kuju.shp`.
3. **File tab → Load Source CSV** → `sources_contributing.csv`, then **Append** next to it → `new_sources.csv`. You now have 360 sources.
4. **File tab → Load Receiver CSV** → `receivers_contributing.csv`, then **Append** next to it → `new_receivers.csv`. You now have 360 receivers.
5. **Fold Map tab → Calculate**. The maximum fold is 94. Use the *Show offsets* list to switch between *Full / Near / Mid / Far*. Colours are set in the **Display** tab.
6. To add a line: **Survey Design tab → Add sources and receivers → Draw**, tick **Snap new lines and points to a shapefile** and choose `Roads_Tracks_Acess_Kuju.shp`. Press **R** (receivers) or **S** (sources), left-click along a road, then **right-click** to finish. Calculate the fold map again to see the difference.
7. **File tab → Export → Sources / Receivers** to save the design.

### Small synthetic dataset

`examples/dummy/` holds a small made-up dataset in WGS 84 / UTM 54N (EPSG:32654): a 4 × 3 km hillshade basemap, five roads, 507 receivers and 130 sources. The Help tab and most screenshots in this README use it. Load `example_basemap.tif`, `example_roads.shp`, `example_receivers.csv` and `example_sources.csv` in the same way.

---

## How to use

The window has five general tabs along the top. The sidebar shows all the tools of the chosen tab. A small bar above the map holds the tools you need everywhere, and the status bar shows the cursor's map coordinates.

### General tabs

- **File**: save and load sessions; import and clear the GeoTIFF and shapefiles; load source/receiver CSVs, or **Append** another CSV to the stations already loaded; set the project EPSG and the raster detail cap (DPI); export sources, receivers and fold maps to CSV.
- **Display**: show or hide each layer (including the fold map and bin grid), choose the symbol and size of sources and receivers, set the fold map colours, their minimum and maximum fold, and the opacity, and save a Home view. Symbols and colours are saved with the session.
- **Survey Design**: has three sections, with the list of digitized lines and points below them (double-click an item to delete it).
  - *Add sources and receivers* has three subtabs:
    - *Draw*: the four drawing tools, *Finish* / *Cancel* for the line in progress, the source and receiver intervals, and smoothing. Tick **Snap new lines and points to a shapefile** to make them follow roads; the snap layer and max snap distance (default 25 m) appear while it is on.
    - *Add 3D Grid*: the layout, the spacings, the area, and moving or rotating a grid. Source line spacing is measured along the receiver lines and source spacing across them. *Move by* and *Rotate by* act on the newest grid; dragging acts on the grid you grab. Rotation is clockwise about the grid centre.
    - *Infill Sources*: fills a receiver line with regularly spaced sources. Pick a receiver line (or all of them), the source spacing in metres, and where to start (*In between receivers* or *On receivers*). Check the preview on the map, then click **Create Infill Sources**. Each receiver line produces one new source line, labelled e.g. `SrcLine 3 (infill CSV RecLine 1)`. You can undo it, or delete it like any other line.
  - *Shot template / swath*: tick **Use a shot template for the fold map** and set the distances along and across the receiver lines. Use multiples of the line spacings for an even fold. Then calculate the fold map again.
  - *Delete*: what to delete (Sources / Receivers / Both) and how (one point, whole line, whole 3D grid, in a box, in a polygon).
- **Fold Map**: *Calculate Fold Map* (bin size and direction, the shot template in use, automatic or manual offset classes, **Calculate**, and which offsets to show), *Compare maps* (load and choose between maps A and B; stacking is under maintenance) and *Statistics*.
- **Help**: short how-to pages with pictures, shown in place of the map; they work without internet. Press **F1** anywhere to open the page about the tool you are using. **Go to This Tool** takes you back to it.

### Tools and keyboard shortcuts

The shortcuts work from any tab. A drawing or delete shortcut also opens its section.

| Tool | Key | Action |
|---|---|---|
| ✋ Pan | `P` | Drag the map to move it. The mouse wheel zooms in every mode. |
| 🔍 Zoom box | `Z` | Drag a box to zoom in. |
| 🔍- Zoom out | `-` | Zoom out one step. |
| ⛶ Fit all | `F` | Zoom to the extent of all data. |
| ↩ Undo / ↪ Redo | `Ctrl+Z` / `Ctrl+Y` | Undo or redo the last survey change. While drawing, undo removes the last vertex. The fold map is not recalculated, but a warning shows when it is out of date. |
| 💾 Save image | | Save the map as a picture. |
| ✦ Source line | `S` | Left-click vertices, then right-click or double-click to finish. |
| ▲ Receiver line | `R` | The same, for a receiver line. |
| ✦ Single source | `Shift+S` | Each click places one source. |
| ▲ Single receiver | `Shift+R` | Each click places one receiver. |
| ✕ One point | `D` | Click a point to delete it. The nearest point is highlighted on hover. |
| ✂ Whole line | `L` | Click any point of a line to delete the whole line. The line is highlighted on hover. |
| ▦ Whole 3D grid | `Shift+G` | Click any point of a 3D grid to delete the whole grid. The grid is highlighted on hover. |
| ⬚ In a box | `B` | Drag a rectangle; the targeted points inside are deleted after you confirm. |
| ⬠ In a polygon | `Shift+B` | Click the corners, then right-click (or double-click) to close; the targeted points inside are deleted after you confirm. |
| ✥ Drag to move | `M` | Grab a 3D grid, or its preview, and drag it. |
| ↻ Drag to rotate | `T` | Grab a 3D grid, or its preview, and drag it around its centre. |
| Delete Selected | `Del` | Delete the item selected in the lines list. |
| 🏠 Go to Home | `H` | Return to the view saved with 📌 Set Home. |
| Bin grid | `G` | Show or hide the bin grid. |

![Display tab: larger symbols, custom fold colours and the bin grid over the fold map](docs/screenshots/06_display.png)

### Snapping tips

- Two clicks are enough for a whole road: the line follows it between them. Click again where the road splits, to choose the way.
- A magenta ring shows where the next click will snap. No ring means that no road is close enough.
- A click snaps if it is within **Max snap distance** of a road, or within 15 pixels of it on screen when you are zoomed out.
- A click farther away stays where it is, joined by straight lines. The status bar then says how many points are on a road.
- Roads are joined where they cross, and where one ends within 10 m of another. Between roads that do not connect, the line goes straight.

---

## File formats

### Station CSV (import)

The file must be comma-delimited with a header row. Column names are case-insensitive.

| Column | Required | Notes |
|---|---|---|
| `X`, `Y` | yes | Projected coordinates in the project CRS (metres) |
| `Z` | no | Elevation. Defaults to 0. |
| `SP` | no | Station number. `SHOTPOINT` or `RECNO` are also accepted. If absent, stations are numbered 1…N. |
| `Line` | no | Line number. Used to group the stations for *Delete Line* and *Source Infill*; stations within a line are ordered by `SP`. If absent, the whole file counts as one line. |

Any other columns are ignored.

**Load** replaces the stations loaded from CSV before; **Append** adds to them. When appending:

- Stations at the same place (to 1 cm) as loaded ones would count double in the fold, so the app asks whether to leave them out.
- If the new file uses line numbers that are already loaded, all its line numbers are raised by 1000 (or 2000, …), so that lines of different files stay separate.

### Station CSV (export)

```csv
Line,Point,SP,X,Y,Z
1,1,1001,481150.0,4730000.0,0.0
1,2,1002,481174.31,4730043.69,0.0
```

`Line` is `0` for stations loaded from CSV, `1…n` for digitized lines, and `-1` for arbitrary points.

### Fold map CSV

```csv
x_center,y_center,fold
480012.5,4730012.5,3
```

Only non-zero bins are written. On load, the bin size is inferred from the spacing of the bin centres. If the bins are turned, two more columns are written, `bin_direction` (degrees from north) and `bin_size`; the centres are always real map coordinates. Stacking is under maintenance; two maps can only be stacked if they have the same bin size and bin direction. Map B then moves to the nearest bin of map A, by at most half a bin each way.

### Session file (`.ssd`)

A session stores the CSV-loaded stations, the digitized lines and points, the settings, the fold maps, and the *paths* to the loaded GeoTIFF and shapefiles. If a file is no longer at its saved path, the app looks for the same file name in the folder of the session file. To share a session, keep the GIS files next to it. Otherwise, reload them after opening the session.

> ⚠️ Session files are Python **pickles**. Only open `.ssd` files that you or someone you trust created, because loading a pickle can run arbitrary code.

---

## Using it as a library

The geometry and fold functions don't depend on the GUI and can be imported:

```python
import numpy as np
from wvl_SeisCouture import (
    interpolate_points_along_line, calculate_fold_map,
    calculate_offset_fold_maps, export_fold_to_csv,
)

pts = interpolate_points_along_line([(0, 0), (1000, 0), (1500, 500)], interval=25.0)
src = np.array([[500, -500], [500, 500]], dtype=float)
rec = pts[['x', 'y']].to_numpy()

fold, xe, ye = calculate_fold_map(src, rec, bin_size=25.0)
near, mid, far, near_max, far_min, far_max = calculate_offset_fold_maps(src, rec, xe, ye)
export_fold_to_csv(fold, xe, ye, "fold_full.csv")
```

Importing the module sets the matplotlib backend to `Qt5Agg`, so PyQt5 must be installed.

---

## Troubleshooting

**uv warns ``VIRTUAL_ENV=... does not match the project environment path `.venv` ``.**
Another environment (for example a conda env) is active in that terminal. uv ignores it and uses the project's `.venv`, so the warning is harmless. Run `conda deactivate` to silence it.

**`uv sync` says a package "doesn't have a source distribution or wheel for the current platform".**
The lock covers Windows x64, Linux x86-64 and macOS arm64. For another platform (for example an Intel Mac), add it to `required-environments` in `pyproject.toml`, then run `uv lock`.

**The app crashes silently on the first draw (conda environments on Windows).**
This doesn't happen with the uv setup. If you run the app from a conda env instead, NumPy may be linked to MKL without a working Intel OpenMP runtime. You'll see `Windows fatal exception: code 0xc06d007f` under `python -X faulthandler`. Either run `conda install -c conda-forge intel-openmp`, or set `$env:MKL_THREADING_LAYER = "SEQUENTIAL"` before you launch.

**A shapefile loaded before any GeoTIFF lands in the wrong place, or fails to load.**
Shapefiles are reprojected to the EPSG code in the *File* tab. Without a raster, set that field to your project CRS first (for example `32654` for UTM 54N).

**Fold calculation is slow.**
The cost scales with *sources × receivers*. Use a larger bin size while iterating on the layout.

---

See [CHANGELOG.md](CHANGELOG.md) for what changed recently.

## Repository layout

```
wvl_SeisCouture/
├── wvl_SeisCouture.py           # the application (single module)
├── CHANGELOG.md                 # what changed, by date
├── pyproject.toml               # dependencies + the wvl_SeisCouture command
├── uv.lock                      # exact, cross-platform dependency versions (commit it)
├── .python-version              # Python version uv uses (3.12)
├── examples/
│   ├── kuju/                    # Kuju survey example (EPSG:6670)
│   │   ├── survey_session_Kuju_example.ssd
│   │   ├── Kuju_TOPO_JGD2011_HR.tif
│   │   ├── Roads_Tracks_Acess_Kuju.shp (+ .dbf .shx .prj .cpg)
│   │   ├── sources_contributing.csv, receivers_contributing.csv
│   │   └── new_sources.csv, new_receivers.csv
│   └── dummy/                   # small synthetic dataset (EPSG:32654)
│       ├── example_basemap.tif
│       ├── example_roads.shp (+ .dbf .shx .prj .cpg)
│       ├── example_sources.csv
│       └── example_receivers.csv
├── wvl_SeisCouture_help/        # HTML pages and pictures of the Help tab
├── docs/
│   ├── knowledge_base.md        # 3D survey design explained, with book references
│   └── screenshots/             # images used in this README
└── tools/
    ├── make_example_data.py     # regenerates examples/dummy/
    └── make_screenshots.py      # regenerates docs/screenshots/ by driving the GUI
```

To regenerate the synthetic data and the screenshots made with it (all except `10_kuju_example.png`):

```bash
uv run python tools/make_example_data.py
uv run python tools/make_screenshots.py
```

---

## Knowledge base and reference

New to 3D survey design? [**docs/knowledge_base.md**](docs/knowledge_base.md) explains the topics behind this app in simple words: grid layouts, spacings, shot templates, fold maps, offset classes and obstacles, with formulas, examples and a checklist.

It is based on, and gives page numbers of:

> Vermeer, G. J. O., 2012, *3D Seismic Survey Design*, 2nd edition: Geophysical References Series No. 12, Society of Exploration Geophysicists. ISBN 978-1-56080-303-4. <https://doi.org/10.1190/1.9781560803041>

The shot template and the grid checks in the app follow this book. The book is copyrighted by SEG, so its PDF is not included here.

---

## License

<!-- TODO: choose a license (e.g. MIT, Apache-2.0) and add a LICENSE file before publishing. -->
No license has been chosen yet. Until a `LICENSE` file is added, all rights are reserved.
