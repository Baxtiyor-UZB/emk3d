"""OpenStreetMap buildings -> height raster (CSV, geomet2.csv format: rows y, columns x, value = height, m).
Install:    pip install osmnx rasterio shapely pyproj
Usage:      python osm_to_csv.py --lat 41.3200 --lon 69.2200 --size 600 --dx 1 --out tashkent_600m.csv
            (--size: side length of the area, m; --dx: raster spacing, m; --levels-h 3.0: storey height)
Output: CSV + <out>.png for viewing + <out>.json (bbox, projection, statistics).
"""
import argparse, json, math, numpy as np
ap = argparse.ArgumentParser()
ap.add_argument("--lat", type=float, required=True); ap.add_argument("--lon", type=float, required=True)
ap.add_argument("--size", type=float, default=600.0); ap.add_argument("--dx", type=float, default=1.0)
ap.add_argument("--levels-h", type=float, default=3.0, help="height of one storey, m")
ap.add_argument("--default-h", type=float, default=9.0, help="for buildings of unknown height, m")
ap.add_argument("--out", default="osm_city.csv")
a = ap.parse_args()
import osmnx as ox, pyproj
from shapely.geometry import box
from shapely.ops import transform
from rasterio import features
from rasterio.transform import from_origin

# UTM projection (Tashkent: zone 42N, EPSG:32642)
zone = int(math.floor((a.lon + 180) / 6) + 1); epsg = 32600 + zone if a.lat >= 0 else 32700 + zone
to_utm = pyproj.Transformer.from_crs("EPSG:4326", f"EPSG:{epsg}", always_xy=True).transform
cx, cy = to_utm(a.lon, a.lat)
half = a.size / 2
x0, y0 = cx - half, cy - half
# buildings from OSM (slightly larger bbox)
dlat = (a.size / 2 + 50) / 111320.0; dlon = dlat / math.cos(math.radians(a.lat))
tags = {"building": True}
try:
    gdf = ox.features_from_bbox(bbox=(a.lon - dlon, a.lat - dlat, a.lon + dlon, a.lat + dlat), tags=tags)
except TypeError:
    gdf = ox.features_from_bbox(a.lat + dlat, a.lat - dlat, a.lon + dlon, a.lon - dlon, tags=tags)
gdf = gdf[gdf.geometry.type.isin(["Polygon", "MultiPolygon"])].copy()
print(f"OSM: {len(gdf)} building polygons")

def height_of(row):
    h = row.get("height", None)
    if isinstance(h, str):
        try:
            return float(h.replace("m", "").strip())
        except ValueError:
            pass
    lv = row.get("building:levels", None)
    if isinstance(lv, str):
        try:
            return float(lv.split(";")[0]) * a.levels_h
        except ValueError:
            pass
    return a.default_h

heights = [height_of(r) for _, r in gdf.iterrows()]
known = sum(1 for _, r in gdf.iterrows() if isinstance(r.get("height"), str) or isinstance(r.get("building:levels"), str))
geoms_utm = [transform(to_utm, geom) for geom in gdf.geometry]
clip = box(x0, y0, x0 + a.size, y0 + a.size)
shapes = []
for geom, h in zip(geoms_utm, heights):
    g2 = geom.intersection(clip)
    if not g2.is_empty:
        shapes.append((g2, float(h)))
n = int(round(a.size / a.dx))
# rasterio: row 0 = top (north). We need row 0 = south (y=0) -> flip afterwards
tr = from_origin(x0, y0 + a.size, a.dx, a.dx)
ras = features.rasterize(shapes, out_shape=(n, n), transform=tr, fill=0.0, dtype="float32", all_touched=False)
h_grid = ras[::-1, :]          # row 0 -> y = 0 (south), column 0 -> x = 0 (west)
np.savetxt(a.out, h_grid, delimiter=",", fmt="%.1f")
meta = dict(lat=a.lat, lon=a.lon, size_m=a.size, dx_m=a.dx, epsg=epsg, x0_utm=x0, y0_utm=y0,
            buildings=len(shapes), with_height_tag=int(known), covered_fraction=float((h_grid > 0).mean()),
            h_min=float(h_grid[h_grid > 0].min()) if (h_grid > 0).any() else 0, h_max=float(h_grid.max()),
            h_mean=float(h_grid[h_grid > 0].mean()) if (h_grid > 0).any() else 0)
json.dump(meta, open(a.out.rsplit(".", 1)[0] + ".json", "w"), indent=1)
print(json.dumps(meta, indent=1))
try:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    plt.figure(figsize=(7, 6), dpi=130); plt.imshow(h_grid, origin="lower", cmap="viridis", extent=[0, a.size, 0, a.size])
    plt.colorbar(label="height, m"); plt.title(f"OSM buildings: {a.lat:.4f}, {a.lon:.4f}, {a.size:.0f} m"); plt.xlabel("x, m"); plt.ylabel("y, m")
    plt.tight_layout(); plt.savefig(a.out.rsplit(".", 1)[0] + ".png"); print("figure saved")
except Exception as e:
    print("figure:", e)
