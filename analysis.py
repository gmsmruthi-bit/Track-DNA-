"""F1 Circuits x Geography: track shape vs lap speed.

Data: bacinger/f1-circuits (GeoJSON track centrelines), f1db (results 1950-2026).
Speed metric: mean fastest-lap speed per circuit across 2022-2025 (one regulation era).
"""
import json, math
import numpy as np, pandas as pd
from pyproj import Transformer
from scipy import stats

D = "/home/claude/f1/data/"
gj = json.load(open(D + "circuits.geojson"))

def resample(xy, step=5.0):
    seg = np.hypot(*np.diff(xy, axis=0).T)
    s = np.concatenate([[0], np.cumsum(seg)])
    t = np.arange(0, s[-1], step)
    return np.c_[np.interp(t, s, xy[:, 0]), np.interp(t, s, xy[:, 1])], s[-1]

def geometry(coords, lat0, lon0):
    tr = Transformer.from_crs("EPSG:4326",
        f"+proj=aeqd +lat_0={lat0} +lon_0={lon0} +units=m", always_xy=True)
    x, y = tr.transform(*np.array(coords).T)
    xy = np.c_[x, y]
    if np.hypot(*(xy[0] - xy[-1])) > 1:
        xy = np.vstack([xy, xy[:1]])
    p, L = resample(xy, 5.0)
    n = len(p)
    # heading change over a 30 m window -> curvature (rad/m), smoothed
    w = 6
    a = p[(np.arange(n) + w) % n] - p
    b = p - p[(np.arange(n) - w) % n]
    ang = np.arctan2(a[:, 1], a[:, 0]) - np.arctan2(b[:, 1], b[:, 0])
    ang = (ang + np.pi) % (2 * np.pi) - np.pi
    k = np.abs(ang) / (w * 5.0)
    k = np.convolve(np.r_[k[-3:], k, k[:3]], np.ones(7) / 7, "valid")
    radius = 1 / np.maximum(k, 1e-6)
    straight = radius > 300            # gentler than ~300 m radius = flat-out
    corner = radius < 120              # tighter than 120 m radius = real corner
    # longest continuous straight (circular)
    s2 = np.r_[straight, straight]
    best = run = 0
    for v in s2:
        run = run + 1 if v else 0
        best = max(best, min(run, n))
    # count corners: contiguous corner runs >= 15 m
    c2 = corner.astype(int)
    starts = np.flatnonzero(np.diff(np.r_[c2[-1], c2]) == 1)
    ncorner = 0
    for s0 in starts:
        e = s0
        while c2[e % n]:
            e += 1
        if (e - s0) * 5 >= 15:
            ncorner += 1
    return dict(length_m=L, longest_straight_m=best * 5.0,
                straight_share=straight.mean(), corner_share=corner.mean(),
                corners=ncorner, corners_per_km=ncorner / (L / 1000),
                mean_curv=k.mean() * 1000,   # rad per km
                xy=p)

circ = pd.read_csv(D + "f1db/f1db-circuits.csv")
races = pd.read_csv(D + "f1db/f1db-races.csv")
fl = pd.read_csv(D + "f1db/f1db-races-fastest-laps.csv")
fl = fl[fl.positionNumber == 1][["raceId", "timeMillis", "driverId", "constructorId"]]
r = races.merge(fl, left_on="id", right_on="raceId")
r = r[(r.year >= 2022) & (r.year <= 2025)]
r["speed_kmh"] = r.courseLength / (r.timeMillis / 3.6e6)

rows, shapes = [], {}
for f in gj["features"]:
    pr = f["properties"]
    coords = f["geometry"]["coordinates"]
    lon0, lat0 = np.mean(coords, axis=0)
    # nearest f1db circuit
    d = np.hypot(circ.latitude - lat0, (circ.longitude - lon0) * math.cos(math.radians(lat0)))
    g = geometry(coords, lat0, lon0)
    cand = circ[d < 0.15]
    if not len(cand):
        print("skip", pr["Name"]); continue
    c = cand.iloc[(cand.length * 1000 - g["length_m"]).abs().argmin()]
    sub = r[(r.circuitId == c.id) & (abs(r.courseLength * 1000 - g["length_m"]) / g["length_m"] < 0.04)]
    row = dict(id=pr["id"], name=pr["Name"], place=pr["Location"], country=c.countryId,
               lat=lat0, lon=lon0, altitude=pr.get("altitude"), type=c.type,
               direction=c.direction, f1db_turns=c.turns, races_2022_25=len(sub),
               speed_kmh=sub.speed_kmh.mean() if len(sub) else np.nan,
               lap_s=(sub.timeMillis.mean() / 1000) if len(sub) else np.nan,
               total_gps=c.totalRacesHeld)
    row.update({k: v for k, v in g.items() if k != "xy"})
    rows.append(row)
    # simplified shape for the web page, normalised to a unit box
    xy = g["xy"][::4]
    xy = xy - xy.min(0); xy = xy / xy.max()
    shapes[pr["id"]] = np.round(xy, 4).tolist()

df = pd.DataFrame(rows)
df.to_csv("/home/claude/f1/circuit_metrics.csv", index=False)
m = df.dropna(subset=["speed_kmh"])
print(len(df), "circuits measured;", len(m), "with 2022-25 race data")

res = {}
for col in ["longest_straight_m", "straight_share", "corners_per_km", "mean_curv", "altitude", "length_m"]:
    rr, pv = stats.pearsonr(m[col], m.speed_kmh)
    sl = stats.linregress(m[col], m.speed_kmh)
    res[col] = dict(r=round(rr, 3), p=float(f"{pv:.2g}"), slope=sl.slope, intercept=sl.intercept)
    print(f"{col:20s} r={rr:+.2f} p={pv:.2g}")

# two-variable model: straight share + corners per km
X = np.c_[np.ones(len(m)), m.mean_curv, m.straight_share]
beta, *_ = np.linalg.lstsq(X, m.speed_kmh, rcond=None)
pred = X @ beta
r2 = 1 - ((m.speed_kmh - pred) ** 2).sum() / ((m.speed_kmh - m.speed_kmh.mean()) ** 2).sum()
loo = []
for i in range(len(m)):
    msk = np.arange(len(m)) != i
    bb, *_ = np.linalg.lstsq(X[msk], m.speed_kmh.values[msk], rcond=None)
    loo.append(X[i] @ bb)
loo = np.array(loo)
r2_loo = 1 - ((m.speed_kmh - loo) ** 2).sum() / ((m.speed_kmh - m.speed_kmh.mean()) ** 2).sum()
mae_loo = np.abs(m.speed_kmh - loo).mean()
print("model beta", beta, "R2", r2, "LOO R2", r2_loo, "LOO MAE", mae_loo)
m = m.assign(pred=pred, resid=m.speed_kmh - pred)
print(m.sort_values("resid")[["name", "speed_kmh", "pred", "resid", "altitude"]].to_string())

out = dict(
    circuits=[{k: (None if (isinstance(v, float) and np.isnan(v)) else (round(v, 4) if isinstance(v, float) else v))
               for k, v in row.items()} for row in df.to_dict("records")],
    shapes=shapes, corr=res,
    model=dict(beta=[round(b, 3) for b in beta], r2=round(r2, 3), r2_loo=round(r2_loo, 3), mae_loo=round(mae_loo, 1), n=len(m)),
    resid={rw["id"]: round(rw["resid"], 1) for rw in m.to_dict("records")},
)
json.dump(out, open("/home/claude/f1/f1_data.json", "w"), default=float)
