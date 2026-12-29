# Changelog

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
