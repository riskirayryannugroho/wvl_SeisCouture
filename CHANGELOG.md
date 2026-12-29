# Changelog

## 2026-12-29

### Kuju example
- New example in `examples/kuju/`: a finished session with its basemap, roads and station CSVs. The README quick start uses it. The synthetic example data moved to `examples/dummy/`.
- **Load Session** finds the GeoTIFF and shapefiles in the folder of the session file when they are not at their saved paths, so a session can be shared together with its files.

### Help
- The **Help** tab now has eight how-to pages in simple English: quick start, loading data, drawing and snapping, 3D grids, infill, shot template and fold map, delete/undo/save/export, and a word list with common problems. They are HTML files inside the app and work without internet.
- **F1** opens the page about the tool you are using. The pages can also be opened in a web browser, for reading beside the app or printing.
- `tools/make_help_images.py` makes the pictures again after a change in the app.

### Shot template and knowledge base
- **Shot template / swath** now works; it was under maintenance. Set how far the live receivers reach along and across the receiver lines, and the fold map counts only those. The map shows the live receivers of one shot, and the panel shows the expected fold. It is off by default, so existing fold maps do not change.
- The Fold Map tab and the statistics say whether a shot template is used. Changing it marks the fold map as out of date. It is saved with the session.
- **Add 3D Grid** shows the shortest offset in the worst bin, and warns about source lines that are not a whole number of receiver spacings apart and about very different line spacings.
- New [knowledge base](docs/knowledge_base.md) on 3D survey design, based on Vermeer (2012), *3D Seismic Survey Design*, 2nd edition. The README lists the book as reference.

### Fixed
- **Snapping to a shapefile**: lines now follow the road between your clicks. Before, the straight line between two clicks was snapped only where it happened to pass within 25 m of a road, so most of a winding road was missed, or the line jumped to another road, and the app still said "snapped".
- When zoomed out, a click within 15 pixels of a road snaps, even if that is more than the max snap distance.
- The status bar says so when a line is not snapped, or only partly.
- With snapping on and no snap layer chosen, the first shapefile is used. The snap options say what is missing if there is none.

### Added
- While drawing with snapping on, a ring shows where the next click will snap, and the line is previewed along the road.
- **Append** buttons for source and receiver CSVs, which add a file to the stations already loaded. Stations that are already there can be left out, and line numbers of different files are kept apart.

## 2026-12-28

### Changed
- **Display**
  - *Sources (from CSV)* and *Receivers (from CSV)* are now **Sources** and **Receivers**. They show or hide all stations: CSV, drawn lines, single points and 3D grids. Adding new stations switches them back on.
  - The fold map colours have a **minimum and a maximum** value, instead of a maximum only.
- **Survey Design**: *Add sources and receivers* now has three subtabs, which replace three separate sections.
  - **Draw**: lines and single points. Snapping to a shapefile is an on/off option here, and its settings appear only while it is on. If exactly one shapefile is loaded, it is chosen automatically.
  - **Add 3D Grid**: was *Create 3D grid*.
  - **Infill Sources**: now starts with a description of what it does.
- The **Tools** tab is now called **Fold Map**.
  - *Fold map* is now *Calculate Fold Map*, and its button is **Calculate**.
  - *Offset classes* is part of *Calculate Fold Map*. One click calculates the full, near, mid and far maps, so the *Apply Offset Classification* button is gone.
  - Changing the offset classes marks the fold map as out of date.
  - Calculating again keeps the chosen offset view, instead of going back to *Full Offset*.

### Added
- **Delete a whole 3D grid** (`Shift+G`): click any of its points. The whole grid is highlighted first, and you confirm before it is removed. It follows the *Sources / Receivers / Both* choice and can be undone. Infill made on the grid's receiver lines is deleted with it.

### Notes
- Older session files still open. Their colour minimum is 0, as before.
