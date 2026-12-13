# GFS weather map

**Live demo:** https://vonique.github.io/gfs-weather-map/

An interactive forecast map built from real NOAA GFS 0.25° data (run 2026-11-02 00 UTC, +3 to +72 h every 3 h, continental US).

![overview](screenshots/01_conus_overview.png)

What it does:
- shows temperature and precipitation layers, with opacity control;
- animates wind particles on a Canvas 2D layer;
- has a timeline with play/pause and arrow keys;
- shows the value under the cursor, checked against the raw GRIB values;
- works on mobile.

How it is built:
- `scripts/process.py` reads GRIB2 subsets from NOMADS with rasterio/GDAL and resamples them to Web Mercator. It writes palette PNG overlays and an Int16 grid used for the readout and the wind.
- `site/index.html` is a single static page using MapLibre GL JS and the OpenFreeMap basemap. No API key is needed.

## Run

    cd site
    python -m http.server 8765

Then open http://127.0.0.1:8765.

## Rebuild the data

Download TMP 2 m, PRATE and UGRD/VGRD 10 m for the run you want from the NOMADS GRIB filter into `raw/`, then run:

    python scripts/process.py raw site
