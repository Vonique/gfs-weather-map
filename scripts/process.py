"""GFS 0.25 GRIB2 subsets -> Web Mercator PNG overlays + Int16 grid for the browser.
Usage: python process.py <raw_dir> <site_dir>
"""
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import rasterio
from PIL import Image

RAW = Path(sys.argv[1])
SITE = Path(sys.argv[2])
DATA = SITE / "data"
DATA.mkdir(parents=True, exist_ok=True)

TEMP_STOPS = [(-30, (49, 54, 149)), (-15, (69, 117, 180)), (-5, (116, 173, 209)), (0, (171, 217, 233)),
              (8, (224, 243, 248)), (15, (254, 224, 144)), (22, (253, 174, 97)), (30, (244, 109, 67)),
              (38, (215, 48, 39)), (45, (165, 0, 38))]
PRECIP_STOPS = [(0.1, (134, 239, 172, 150)), (0.5, (34, 197, 94, 210)), (1.5, (21, 128, 61, 235)),
                (4, (250, 204, 21, 245)), (8, (239, 68, 68, 250)), (16, (217, 70, 239, 255))]


def ramp(v, stops, alpha=None):
    xs = np.array([s[0] for s in stops], float)
    cols = np.array([s[1] for s in stops], float)
    out = np.zeros(v.shape + (cols.shape[1],), float)
    for c in range(cols.shape[1]):
        out[..., c] = np.interp(v, xs, cols[:, c])
    if alpha is not None:
        out = np.concatenate([out, np.full(v.shape + (1,), alpha, float)], axis=-1)
    return out.clip(0, 255).astype(np.uint8)


def merc_y(lat):
    return np.log(np.tan(np.pi / 4 + np.radians(lat) / 2))


def to_mercator(grid, lats, lons, width):
    """Bilinear resample a lat/lon grid (rows north->south) onto rows uniform in Mercator y."""
    y0, y1 = merc_y(lats[0]), merc_y(lats[-1])
    h = int(round(width * (y0 - y1) / np.radians(lons[-1] - lons[0])))
    ys = np.linspace(y0, y1, h)
    lat_rows = np.degrees(2 * np.arctan(np.exp(ys)) - np.pi / 2)
    fr = (lats[0] - lat_rows) / (lats[0] - lats[-1]) * (len(lats) - 1)
    fc = np.linspace(0, len(lons) - 1, width)
    r0 = np.clip(np.floor(fr).astype(int), 0, len(lats) - 2)
    c0 = np.clip(np.floor(fc).astype(int), 0, len(lons) - 2)
    wr = (fr - r0)[:, None]
    wc = (fc - c0)[None, :]
    g = grid
    a = g[r0][:, c0] * (1 - wc) + g[r0][:, c0 + 1] * wc
    b = g[r0 + 1][:, c0] * (1 - wc) + g[r0 + 1][:, c0 + 1] * wc
    return a * (1 - wr) + b * wr


files = sorted(RAW.glob("gfs_f*.grib2"))
times, temps, precs, us, vs = [], [], [], [], []
for f in files:
    with rasterio.open(f) as r:
        bands = {}
        for i in range(1, r.count + 1):
            t = r.tags(i)
            key = (t["GRIB_ELEMENT"], t["GRIB_SHORT_NAME"])
            bands.setdefault(key, r.read(i).astype(float))
            valid = int(t["GRIB_VALID_TIME"])
        tr = r.transform
        h, w = r.height, r.width
    lons = tr.c + tr.a * (np.arange(w) + 0.5)
    lats = tr.f + tr.e * (np.arange(h) + 0.5)
    lons = np.where(lons > 180, lons - 360, lons)
    times.append(valid)
    temps.append(bands[("TMP", "2-HTGL")])
    precs.append(bands[("PRATE", "0-SFC")] * 3600.0)
    us.append(bands[("UGRD", "10-HTGL")])
    vs.append(bands[("VGRD", "10-HTGL")])

W = 1280
for k, t in enumerate(times):
    tm = to_mercator(temps[k], lats, lons, W)
    Image.fromarray(ramp(tm, TEMP_STOPS)).quantize(96, method=Image.Quantize.MEDIANCUT).save(DATA / f"temp_{k:02d}.png", optimize=True)
    pm = to_mercator(precs[k], lats, lons, W)
    rgba = ramp(pm, PRECIP_STOPS)
    rgba[..., 3] = np.where(pm < 0.1, 0, rgba[..., 3])
    Image.fromarray(rgba).quantize(64, method=Image.Quantize.FASTOCTREE).save(DATA / f"precip_{k:02d}.png", optimize=True)

stack = np.stack([np.stack(temps), np.stack(precs), np.stack(us), np.stack(vs)], axis=1)
scale = np.array([10.0, 100.0, 10.0, 10.0])
q = np.round(stack * scale[None, :, None, None]).clip(-32768, 32767).astype("<i2")
q.tofile(DATA / "grid.bin")

manifest = {
    "source": "NOAA NCEP GFS 0.25 deg, run 2026-11-02 00 UTC (NOMADS grib filter)",
    "times": [datetime.fromtimestamp(t, timezone.utc).strftime("%Y-%m-%dT%H:%MZ") for t in times],
    "lead_hours": [int(f.stem.split("_f")[1]) for f in files],
    "grid": {"nx": len(lons), "ny": len(lats), "lon0": float(lons[0]), "lat0": float(lats[0]),
             "dlon": float(lons[1] - lons[0]), "dlat": float(lats[1] - lats[0])},
    "fields": ["temp_c", "precip_mmh", "u10", "v10"],
    "scale": scale.tolist(),
    "image_bounds": [[float(lons[0]), float(lats[0])], [float(lons[-1]), float(lats[0])],
                     [float(lons[-1]), float(lats[-1])], [float(lons[0]), float(lats[-1])]],
    "legends": {"temp": TEMP_STOPS, "precip": PRECIP_STOPS},
}
(DATA / "manifest.json").write_text(json.dumps(manifest), encoding="utf8")
print(len(times), "timesteps", stack.shape, "grid.bin", q.nbytes // 1024, "KB")
