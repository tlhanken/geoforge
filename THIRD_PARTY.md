# What geoforge carries that others made

Geoforge is under the MIT licence (`LICENSE`). These parts of the repository keep their own terms.
The Rust crates it builds on are listed in `Cargo.lock` and are not kept here.

## In the program

`packages/rust/bins/geoforge-viewer/web/three.js` is part of three.js 0.187.0, under the MIT licence:

```
Copyright © 2010-2026 three.js authors

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

## In the tests

Maps of the real Earth, in `packages/rust/libs/pipeline/pipeline/tests/fixtures/`, whose `README.md` lists
every file with its source. They are read only by the tests, never by the program.

| What | Whose | Terms |
|---|---|---|
| Heights and relief (`earth_etopo1_*`, `earth_relief_*`) | ETOPO1, NOAA (Amante & Eakins 2009) | public domain |
| Mountains (`earth_mountains_2048x1024.png`) | Terrain Tiles on AWS (Mapzen), averaged to 20 km | below |
| Plates (`pb2002_*`) | PB2002 (Bird 2003), as GeoJSON by Hugo Ahlenius | ODC-By 1.0: credit both |
| Crust thickness (`earth_crust_thickness_360x180.png`) | CRUST1.0 (Laske, Masters, Ma & Pasyanos 2013), binned to one thickness a cell | below |

**Terrain Tiles** (registry.opendata.aws/terrain-tiles) are made from open heights and ask that their sources be
credited: SRTM and GMTED2010, courtesy of the U.S. Geological Survey; ETOPO1, NOAA; ArcticDEM, Polar Geospatial Center;
and national surveys of Australia, Austria, Canada, Europe (EU-DEM, Copernicus), Mexico, New Zealand, Norway and the
United Kingdom, as github.com/tilezen/joerd/blob/master/docs/attribution.md lists them. Changed: averaged to cells of 20 km.

**CRUST1.0.** Its authors' page (igppweb.ucsd.edu/~gabi/crust1.html, read 26 December 2026) names no
licence and asks that the model be cited. EarthScope distributes it too
(doi:10.17611/DP/17992676), and licenses what it was given without a licence under CC BY 4.0 (its data
licence of 12 June 2025), though it does not name this model there. So the map is kept here, credited, as CC BY 4.0
asks: *Laske, G., Masters, G., Ma, Z. & Pasyanos, M. (2013), Update on CRUST1.0: a 1-degree global model of
Earth's crust, Geophys. Res. Abstracts 15, EGU2013-2658*; changed: its layers are summed to one thickness.
