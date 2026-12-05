# Input data

| folder / file | content | used by |
|---|---|---|
| `tashkent_600m.csv` | building-height raster of the Tashkent district | `emc3d/tests/demo_city.py --csv` |
| `aij/caseA/` | AIJ benchmark Case A: approach flow and 186 measurement points | `emc3d/tests/aij_caseA.py --data` |
| `codasc/` | download script and description only; the CODASC data are not redistributed | `emc3d/tests/codasc3d_full.py --data` |

## Tashkent building raster (`tashkent_600m.csv`)

- 600 × 600 values, comma separated, 1 m spacing, covering 600 m × 600 m around the intersection of Mirzo Ulug'bek and
  Temur Malik streets (41°21′02″N, 69°21′01″E). Row 0 is the southern edge (y = 0), column 0 the western edge (x = 0); the value is
  the building height in metres, 0 for open ground. Heights are 3–51 m; buildings cut by the window edge are truncated.
- Derived from OpenStreetMap building footprints with `emc3d/tools/osm_to_csv.py`: footprints are projected to UTM zone 42N
  (EPSG:32642) and rasterised; the height is taken from the `height` tag, otherwise `building:levels` × 3 m, otherwise 9 m.
- **Licence:** contains information from OpenStreetMap, © OpenStreetMap contributors, made available under the
  [Open Database License (ODbL) 1.0](https://opendatacommons.org/licenses/odbl/1-0/). This derived raster is likewise
  available under the ODbL 1.0.
- The road axes used for the traffic sources were read from the raster (40 m wide open corridors):
  Mirzo Ulug'bek (197, 0) → (600, 480) m, Temur Malik (600, 208) → (133, 600) m, intersection centre (466, 320) m.

## AIJ Case A (`aij/caseA/`)

See `aij/README.md`. Licence CC BY 4.0, Zenodo [doi:10.5281/zenodo.15050147](https://doi.org/10.5281/zenodo.15050147).

## CODASC (`codasc/`)

See `codasc/README.md`. Run `bash data/codasc/download.sh` to fetch the data from KIT into `data/codasc/`, then pass
`--data data/codasc` to `codasc3d_full.py`. The terms of use of the CODASC database do not permit redistribution, so the
measurements are not part of this repository.
