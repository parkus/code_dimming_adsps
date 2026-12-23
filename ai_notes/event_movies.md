# Event figure set: stills and movies

**Purpose:** compare the coronagraph CME, the spatially resolved dimming, and the
Sun-as-a-star Fe XIII dimming of an M16 event on one clock.

**Scripts** (in `paper dimming validation/scripts/`):
- `make_event_movie.py N`: makes the still and movie for event N (`--download-only` just
  fetches images; `--package` writes the figure set markup and zip).
- `fexiii_depth.py`: recovers the Fe XIII pre-flare and minimum times. Run it alone to
  print them for all 38 events.

**Inputs:** Event Details sheet (times, grades); James's irradiance CSV and EVE line
`.sav` in `data/`; CDAW C2 images; Helioviewer AIA 193 Å JP2 images.

**Method**
- The still is the movie frame at the time of the Fe XIII depth measurement.
- Events 9 and 25 have no depth in the sheet because M16 list none. Their figures are timed on
  the lowest flux in the 4 h after the pre-flare time, but no depth is marked or quoted.
- The movie runs from 4 h before to 6 h after the Fe XIII depth measurement, in 6 min steps.
- The lightcurve extends past the movie where needed to show every marked time (event, CDAW,
  pre-flare, depth, density window), plus 15 min. The part outside the movie is shaded light gray.
- C2 (CDAW running difference): the latest image at or before each step.
- AIA: the image nearest each step, or "no image" if none is within 5 min.
- AIA base: mean of the images from 3 h to 2 h before the event time in the sheet.
- Blue band: the window the mass script used for the Fe XIII density and quiescent flux.
  Read from `density window start`/`end` in `mason16_EM_masses.ecsv`: 3 h to 2 h before the
  event time in the sheet. No band if there is no density.
- Lightcurve: 2-min means, as used for the depth, in percent change from the pre-flare value.

**Caveats**
- Event 7: the depth measurement (14:46) falls inside the AIA base window (14:30 to 15:30),
  so its still shows almost no difference signal.
- AIA images are Helioviewer's 8-bit display-scaled versions, so differences are qualitative.
- Solar rotation is not corrected. It leaves black/white pairs on the disk that grow with
  time from the base.
- CDAW drops rapid or parallel connections, so C2 images are fetched one at a time.

**AAS format** (https://journals.aas.org/graphics-guide/, checked 2026-12-23)
- Movies: H.264 MP4, over 15 fps, under 15 MB. Encoded at 20 fps, with each step shown twice.
- `FIGSET_NUMBER` in the script must match the figure's number in the paper (1 for now, a
  placeholder). Component numbers count the events in the set, so they differ from event numbers.
- Captions in the markup are generated drafts.
- The guide does not say how to attach a movie to each component of a figure set. The markup
  uses the stills as components and the example event's movie as the animation.

**Outputs** (in `paper dimming validation/figures/`), for the 24 events with a CDAW time:
- `fig01set/fig01_CC_eventEE.pdf` and `.mp4` (CC = component, EE = M16 event number)
- `fig01set/fig01set.tex`: figure set markup and example figure
- `fig01set.zip`: all of the above, for submission

Downloaded images are kept in `data/event_movie_images/` (about 1.5 GB) and reused.
