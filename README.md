# Track DNA — what makes an F1 circuit fast?

**Live page:** https://gmsmruthi-bit.github.io/Track-DNA-/

I measured the shape of 40 Formula 1 circuits from their GPS outlines and tested how well shape alone explains race lap speed.

## Key finding

How much a track turns per kilometre explains about two thirds of the difference in lap speed between circuits (**r = −0.80**, n = 25 circuits raced in 2022–2025). Every extra 100° of turning per km costs about **23 km/h** of average lap speed.

A two-variable model, turning per km plus the share of the lap on near-straight road, reaches **R² = 0.83** (leave-one-out R² = 0.75, typical error 8.2 km/h on circuits it never saw).

| Measure | Correlation with lap speed |
|---|---|
| Turning per km (mean curvature) | −0.80 |
| Track length | 0.65 |
| Share of lap on straights | 0.47 |
| Longest straight | 0.41 |
| Altitude | −0.10 (not significant) |

Mexico City, the highest circuit at 2,232 m, lands almost exactly on the model line, so altitude shows no measurable effect in this data.

## Method

1. **Trace:** 40 GeoJSON track centrelines, projected to a local azimuthal equidistant grid in metres (pyproj).
2. **Resample:** a point every 5 m. Heading change over a 30 m window gives curvature, then smoothing.
3. **Classify:** radius > 300 m counts as straight; radius < 120 m counts as a corner (runs of at least 15 m).
4. **Join:** matched to f1db circuits by location and lap length (within 4%). Speed is lap length ÷ fastest race lap, averaged over 2022–2025 (one regulation era).
5. **Model:** Pearson correlations, then ordinary least squares with leave-one-out cross-validation.

## Files

| File | What it is |
|---|---|
| `index.html` | The interactive page: world map, scatter chart, model residuals, animated track grid (D3 + SVG) |
| `analysis.py` | The full Python analysis |
| `circuit_metrics.csv` | Shape metrics and lap speed for every circuit |

To rerun: download `circuits.geojson` from bacinger/f1-circuits and the CSV release of f1db into `data/`, then run `python analysis.py` (needs numpy, pandas, pyproj, shapely, scipy).

## Data

- [bacinger/f1-circuits](https://github.com/bacinger/f1-circuits): GeoJSON circuit outlines and altitude
- [f1db](https://github.com/f1db/f1db): race, layout and fastest-lap records, 1950–2026
- [Natural Earth](https://www.naturalearthdata.com/) 110m land, via world-atlas

## Limits

- Only 25 circuits had races in the period, so this is a strong pattern, not a law.
- Fastest laps also depend on tyres, fuel and strategy.
- The corner count uses a radius rule, so it differs from official turn numbers.
- Centrelines smooth out the racing line through chicanes.

## Next steps

Elevation profiles from a DEM, race-day weather, and qualifying laps as a cleaner speed measure.

---

Smruthi · MSc Geospatial Data Science & GeoAI, University of Glasgow
Independent analysis, not affiliated with Formula 1.
