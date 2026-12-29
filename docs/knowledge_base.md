# Knowledge base: 3D survey design for wvl_SeisCouture

What the features of the app mean, and how to choose their settings. It covers only topics that the app has a tool for.

**Source:** G. J. O. Vermeer, *3D Seismic Survey Design*, 2nd edition, Society of Exploration Geophysicists, 2012 ([full reference](#reference)). Section and page numbers in brackets, such as (§4.4.8, p. 110), are the printed page numbers of that book. This page is a summary in our own words. Paragraphs marked **In the app** describe this program, not the book.

**Contents**

1. [Words you need](#1-words-you-need)
2. [Survey grids: which layout?](#2-survey-grids-which-layout)
3. [Choosing the grid spacings](#3-choosing-the-grid-spacings)
4. [Shot template](#4-shot-template)
5. [Fold map](#5-fold-map)
6. [Offset classes](#6-offset-classes)
7. [Size of the survey area](#7-size-of-the-survey-area)
8. [Roads, obstacles, moved and extra sources](#8-roads-obstacles-moved-and-extra-sources)
9. [Checklist](#9-checklist)
10. [Where the app differs from the book](#10-where-the-app-differs-from-the-book)

---

## 1. Words you need

| Word | Meaning | Symbol in the book |
|---|---|---|
| Source, shot | The place where energy is put into the ground | S |
| Receiver, station, channel | The place where the ground motion is recorded | R |
| Receiver spacing, source spacing | Distance between neighbours on one line | Δr, Δs |
| Receiver line spacing, source line spacing | Distance between two neighbouring lines | RLI, SLI |
| Inline / crossline | Along / across the receiver lines | i / c |
| Offset | Distance from a source to a receiver | X |
| Midpoint (CMP) | The point halfway between a source and a receiver | M |
| Bin | A small square or rectangle on the map that collects midpoints | b |
| Fold | The number of source–receiver pairs with their midpoint in a bin | M |
| Template | The receivers that are live for a group of shots | |
| Unit cell | The area between two neighbouring receiver lines and two neighbouring source lines. The pattern of the survey repeats every unit cell. | |

---

## 2. Survey grids: which layout?

In most land surveys, receivers are close together along lines, sources are close together along other lines, and the lines themselves are far apart (§2.2, p. 16–18).

| Layout | Source lines | Judgement in the book | In the app |
|---|---|---|---|
| **Orthogonal** | At 90° to the receiver lines | The first choice for land surveys (§4.3, p. 90) | Yes |
| **Slanted** (slash) | At another angle | Better than brick-wall, because source lines stay continuous. It can spread the offsets better at low fold. No real advantage over orthogonal, and source lines get longer (§4.3.3, p. 92; §4.8, p. 141) | Yes |
| Brick-wall | At 90°, but shifted between each pair of receiver lines | Advised against: the source lines are broken up (§4.8, p. 141) | No |
| Zigzag | At ±45° | Efficient in open desert. Otherwise not recommended (§4.3.2, p. 91; §4.8, p. 142) | No |
| Parallel | Parallel to the receiver lines | Good data, but usually too expensive on land (§4.3.1, p. 90) | Only by drawing lines |

**Advice:** start with *Orthogonal*. Use a slant only for a clear reason, and compare the fold maps.

**Slant angle.** The book gives a rule for the best spread of offsets: tan α = SLI / (RLI × crossline fold) (§4.3.3, p. 92). Example: SLI = RLI = 400 m and crossline fold 4 give tan α = 0.25, so α = 14°. The advantage gets smaller with dipping layers and with wide templates.

**In the app:** *Survey Design → Add sources and receivers → Add 3D Grid*. The slant angle is measured away from the 90° crossing, so 0° is orthogonal. We use α in the rule above in the same way. The book often describes slanted lines by the crossing angle itself: its tan α = 2 is our 26.6°, and its tan α = 1 is our 45° (§2.2.1, p. 16).

---

## 3. Choosing the grid spacings

A regular orthogonal survey is fully described by **six numbers** (Table 4.1, p. 88): two station spacings, two line spacings, and two maximum offsets. The first four are in *Add 3D Grid*. The last two are in *Shot template / swath*.

### Rules for a regular survey

| Rule | Why |
|---|---|
| Receiver line spacing = whole number × source spacing | Midpoints fall in the centres of the bins |
| Source line spacing = whole number × receiver spacing | The same |
| Maximum offset along = whole number × source line spacing | The fold is the same everywhere |
| Maximum offset across = whole number × receiver line spacing | The same |

(Table 4.1, p. 88)

The book also recommends **symmetric** surveys, where the two directions are treated the same (§2.4.6.2, p. 36):

- Source spacing equal to receiver spacing. In practice sources are often twice as far apart because they cost more. The book advises against this, because the data is then sampled less well in one direction.
- The two line spacings equal, or at least 0.75 < RLI / SLI < 1.3 (§4.4.8, p. 111). A survey in Algeria with 200 m and 600 m had strongly uneven shallow fold and a visible acquisition footprint (§4.5.2.3, p. 118–119).
- Maximum offsets along and across equal, or nearly.

### Station spacing

Station spacing sets the **bin size**: a natural bin is half the receiver spacing by half the source spacing (§2.4.1, p. 31). To avoid aliasing (§4.4.5.3, p. 102):

> bin size ≤ V / (4 × f × sin θ)

- V = interval velocity at the target (m/s)
- f = highest frequency you need (Hz)
- θ = migration aperture angle: larger than the steepest dip, and at least 30°

*Example:* V = 3000 m/s, f = 60 Hz, θ = 30° → bin ≤ 25 m, so stations ≤ 50 m apart. Calculate it for every target and take the smallest result.

The book calls station spacing the setting that most often limits data quality, and prefers 20–25 m to 50–60 m (§4.8, p. 142).

### Line spacing

Line spacing decides how well **shallow** layers are seen. In the middle of a unit cell, even the shortest offset is long. This **largest minimum offset** is about (§4.4.8, p. 110):

> LMOS = √(RLI² + SLI²)

*Example:* 400 m × 400 m lines give 566 m. A shallow layer where only offsets below 566 m are useful is not fully covered.

To get a wanted fold M at a target where offsets up to X are useful (equation 4.20, p. 111):

> line spacing ≈ (X / 2) × √(π / M)

*Example:* X = 2400 m and M = 30 → about 390 m. Do this for every target, take the smallest result, and round it down to a multiple of the station spacing.

**In the app:** the grid preview shows the shortest offset in the worst bin. It warns when midpoints are not centred, when source lines are not a whole number of receiver spacings apart, and when the two line spacings are very different.

---

## 4. Shot template

In the field, a shot is not recorded by all receivers of the survey. A **template** is a block of live receivers on several receiver lines, with a short row of shots in its centre (a **salvo**). After the salvo, the template moves ("rolls") by one source line. At the end of the row of templates, called a **swath**, it moves across to the next receiver lines (§2.3.3.5, p. 26; §4.5, p. 113).

### Size of the template

With maximum offsets X<sub>along</sub> and X<sub>across</sub> (Table 4.4, p. 113):

| Quantity | Formula | Example from the book |
|---|---|---|
| Settings | Δr = Δs, SLI, RLI, X<sub>along</sub>, X<sub>across</sub> | 25 m, 250 m, 175 m, 3000 m, 2975 m |
| Receiver lines | 2 × X<sub>across</sub> / RLI | 34 |
| Receivers per line | 2 × X<sub>along</sub> / Δr | 240 |
| Live receivers | lines × receivers per line | 8160 |
| Fold along | X<sub>along</sub> / SLI | 12 |
| Fold across | X<sub>across</sub> / RLI | 17 |
| Total fold | fold along × fold across | 204 |

**Aspect ratio** = X<sub>across</sub> / X<sub>along</sub>. A survey is often called *wide* above 0.5, and some people use 0.8 (§2.4.6.2, p. 36). Wide surveys see the target from all directions. For weakening multiples in the stack, use 0.6 or more (§3.4.4, p. 84).

**How large?** It depends on the deepest target. As a rule of thumb, the maximum offset equals the target depth (§4.4.6.2, p. 106). Check it against processing tests or older data in the area.

### Ways to roll the template across

| Method | What happens | Judgement (§4.5.2, p. 114–121) |
|---|---|---|
| **One-line roll** | Moves across by one receiver line | The reference. The fold is regular. |
| Shots outside the template | Fewer receiver lines, shots on both sides | Good when receivers are scarce. Shot points are visited twice. |
| Full-swath roll | All receiver lines move at once | Efficient. Good if the shot lines are long enough and extra traces are removed later. |
| Multiline roll with extra receiver lines | Moves several lines, with spare lines laid out | Good. Needs more equipment. |
| Multiline roll *without* extra lines | Moves several lines | Advised against: the coverage becomes striped, which can leave a footprint in the data. |

All the acceptable methods deliver at least the data of the one-line roll.

**In the app:** *Survey Design → Shot template / swath*. Tick **Use a shot template** and type the two maximum offsets. The map shows the live receivers of one shot in the middle of the survey, and the panel shows the number of lines, receivers and the expected fold. The app calculates the one-line roll: a receiver is live when it is within both distances of the shot. For the other acceptable methods, this is the fold that remains after the extra traces are removed.

---

## 5. Fold map

### What fold is

Fold is the number of traces in a bin. More fold means a better signal-to-noise ratio. For a regular survey (equation 2.3, p. 29):

> fold = (X<sub>along</sub> / SLI) × (X<sub>across</sub> / RLI)

So fold depends on the **line** spacings and the template. It does **not** depend on the station spacings, as long as you count in natural bins (§2.3.4.2, p. 29–30).

### Bin size changes the number you see

The formula above is for natural bins (half the receiver spacing by half the source spacing). In a larger bin you count more traces:

> fold in your bin = fold × (your bin area / natural bin area)

*Example:* receivers every 25 m and sources every 50 m have natural bins of 12.5 × 25 m. A 16-fold design shows about 32 in 25 × 25 m bins. The survey is not better; the bin is twice as large. **Compare fold maps only at the same bin size.**

### How much fold is enough?

The book gives no single number (§4.4.7.3, p. 108–109):

- Use what worked, or failed, in nearby surveys with similar ground.
- 12 to 15 was normal in the 1980s. Values above 100 are common since the 2000s.
- If you have a good 2D line, a starting point is 3D fold ≈ 2D fold × peak frequency / 50. This holds for equal bin sizes and the typical case in the book (velocity 2500 m/s; equation 4.19, p. 109). *Example:* 60-fold 2D data at 35 Hz → about 42.
- The surest way is a small high-fold test survey, from which data is then left out.

### Reading the map

- **Fold falls towards the edge.** This is normal. See [section 7](#7-size-of-the-survey-area).
- **A regular pattern of high and low fold** in the near offsets repeats with the line spacing. It can show up in the data as an *acquisition footprint*. Closer lines make it weaker (§4.7.3, p. 140).
- **Fold is not everything.** The book puts more weight on *spatial continuity*: regular, unbroken lines without gaps or lone shots (§2.4.4, p. 34; §4.1.1, p. 87). Moving shots just to keep the fold map even can make the data worse.
- Midpoint fold is also not the same as *illumination*, which depends on the geology (§2.3.4.3, p. 30). The app does not calculate illumination.

**In the app:** *Fold Map → Calculate Fold Map*. Bins are square and follow the direction of the newest 3D grid. Without a shot template, every receiver is counted for every shot, and the fold is much too high for a real survey.

---

## 6. Offset classes

Near, mid and far maps show where each range of offsets is covered.

- **Near offsets** show shallow layers. Shallow, only short offsets are useful, because long ones are stretched and muted (cut) in processing. So the fold at a shallow target is lower than the total fold (§4.4.7.2, p. 108).
- **Far offsets** help to find velocities, weaken multiples, and study how amplitude changes with offset (AVO) (§4.4.9, p. 111–112). They lower the resolution.
- **Long offsets are the most common ones** in a wide survey (§2.4.6.2, p. 37). A far map with higher values than the near map is normal.

To see the fold at one target, find the largest useful offset at its depth (the mute offset). About (§4.4.6.2, p. 105):

> X = depth × 2 × √(S² − 1), where S is the allowed stretch

S = 1.12 gives X ≈ depth. S = 1.15 gives X ≈ 1.14 × depth.

**In the app:** choose *Manual thresholds* and set *Near offset <* to the useful offset of the shallow target. The near map is then its fold map. *Auto* splits the offsets into three equal parts, which is good for a first look but has no link to your targets.

---

## 7. Size of the survey area

The survey must be larger than the area you want to map (§4.5.3, p. 121–123):

> survey area = area to map + migration rim + fold taper

- **Migration rim:** dipping layers are recorded away from where they are. The rim depends on the depth and the steepest dip, and comes from modelling or a test on a 2D line.
- **Fold taper:** the strip along the edge where fold is still building up. Its width is (X<sub>along</sub> − SLI) / 2 along, and (X<sub>across</sub> − RLI) / 2 across (Table 4.4, p. 113). *Example:* 1600 m offsets with 400 m lines give 600 m.
- If low fold (about 4) is enough for good migration in your area, the fold taper can be left out. If you need full fold everywhere, for example to study fractures, include all of it.

**In the app:** the shot template panel shows the width of the fold taper, and warns when the grid is too small to reach full fold. The app does not calculate the migration rim.

---

## 8. Roads, obstacles, moved and extra sources

- **Lines may curve; they should not break.** Smooth, continuous lines matter more than straight ones. Following roads, rivers and canals is a good start (§4.5.4, p. 123). This is what **Snap new lines to a shapefile** does.
- **Avoid sharp bends.** For source lines around an obstacle, the book suggests bends of at most 26.6° (Figure 4.31, p. 124). Check this after snapping to a road with sharp corners.
- **Do not jump single shots sideways.** It keeps the fold map even but breaks the line. Bend the whole line around the obstacle, and keep the bend small (§4.5.4, p. 124–125).
- **Two or three missing shots:** put the make-up shots on the same line, a little closer together than normal (p. 127).
- **Four or more missing shots:** do the same, and consider a short extra source line (p. 127).
- **No shots allowed, but receivers are:** swap them. Put receivers where the shots should be and shots where the receivers should be (Figure 4.36, p. 126–127).
- **Avoid lone shots** away from a line (§4.8, p. 142). Use *Single source* with care.

**Infill sources on receiver lines.** The book has no section on this. This is our own advice. Together with their own receiver line, such sources form a 2D line; together with the other receiver lines, they add midpoints between the lines. Compare the fold map before and after to see where the fold really increases. They do not repair missing shots on a source line that crosses the receiver lines. For that, add shots on the source line itself.

---

## 9. Checklist

1. Write down the shallowest and the deepest target, the steepest dip and the highest frequency.
2. Station spacing from the bin size formula ([section 3](#3-choosing-the-grid-spacings)).
3. Largest useful offset at each target ([section 6](#6-offset-classes)).
4. Line spacing from the wanted fold at each target; take the smallest.
5. *Add 3D Grid*: orthogonal, with the spacings above. Solve the orange warnings.
6. *Shot template*: maximum offsets from the deepest target, as multiples of the line spacings.
7. *Calculate* the fold map. Compare the middle of the survey with the expected fold.
8. Check that the area to map lies inside the full-fold zone, with the migration rim.
9. Fit the lines to roads and obstacles, then calculate again and compare.

---

## 10. Where the app differs from the book

| Topic | Book | App |
|---|---|---|
| Bin shape | Half receiver spacing × half source spacing, so it can be a rectangle | Always square; you choose the size |
| Template roll | Several methods | One-line roll only |
| Curved or drawn lines | The template is a set of live stations on the receiver lines | The template is a rectangle in metres around each shot |
| Fold at a target | Uses a mute function that changes with time | One offset limit at a time, with manual offset classes |
| Migration rim, resolution, noise, field arrays, source type | Covered | Not in the app |

---

## Reference

Vermeer, G. J. O., 2012, *3D Seismic Survey Design*, 2nd edition (C. J. Beasley, volume editor): Geophysical References Series No. 12, Society of Exploration Geophysicists, Tulsa. ISBN 978-1-56080-303-4. <https://doi.org/10.1190/1.9781560803041>

The book is copyrighted by SEG, so the PDF is not part of this repository.
