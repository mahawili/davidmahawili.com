"""Shared analysis for the surface drill: projection, obs, WPC fronts, computed dryline.

All positions are worked in a Lambert conformal projection in km (centred on the Plains),
so distances on the map are true to within about 1 percent.
"""
import csv, glob, json, math, os, re, datetime as dt
import numpy as np

# ---------- projection (Lambert conformal conic, spherical earth, km) ----------
R = 6371.0
LON0, LAT0, P1, P2 = -98.0, 38.0, 33.0, 45.0
_r = math.radians
_n = math.log(math.cos(_r(P1)) / math.cos(_r(P2))) / math.log(
    math.tan(math.pi / 4 + _r(P2) / 2) / math.tan(math.pi / 4 + _r(P1) / 2))
_F = math.cos(_r(P1)) * math.tan(math.pi / 4 + _r(P1) / 2) ** _n / _n
_rho0 = R * _F / math.tan(math.pi / 4 + _r(LAT0) / 2) ** _n

def proj(lon, lat):
    rho = R * _F / math.tan(math.pi / 4 + _r(lat) / 2) ** _n
    th = _n * _r(lon - LON0)
    return rho * math.sin(th), _rho0 - rho * math.cos(th)   # x east, y north (km)

def unproj(x, y):
    rho = math.copysign(math.hypot(x, _rho0 - y), _n)
    th = math.atan2(x, _rho0 - y)
    lat = math.degrees(2 * math.atan((R * _F / rho) ** (1 / _n)) - math.pi / 2)
    return LON0 + math.degrees(th / _n), lat

# Map frame (km). Covers about 109W-88W and 28N-49N.
VIEW = (-960.0, -1170.0, 880.0, 1170.0)      # x0, y0, x1, y1
def in_view(x, y, pad=0.0):
    return VIEW[0] - pad <= x <= VIEW[2] + pad and VIEW[1] - pad <= y <= VIEW[3] + pad

# ---------- observations ----------
def read_obs(path, day):
    """Nearest report to 15Z per station, inside the map frame."""
    target = dt.datetime(day.year, day.month, day.day, 15, 0)
    best = {}
    with open(path) as f:
        for r in csv.DictReader(f):
            try:
                lon, lat = float(r["lon"]), float(r["lat"])
            except ValueError:
                continue
            if not (-115 < lon < -80 and 22 < lat < 54):
                continue
            if r["tmpf"] == "M" or r["dwpf"] == "M":
                continue
            t = dt.datetime.strptime(r["valid"], "%Y-%m-%d %H:%M")
            dtm = abs((t - target).total_seconds()) / 60
            if dtm > 40:
                continue
            # routine hourly reports land near :53; favour them over specials
            score = dtm + (0 if 45 <= t.minute <= 59 else 8)
            sid = r["station"]
            if sid in best and best[sid][0] <= score:
                continue
            x, y = proj(lon, lat)
            if not in_view(x, y, 250):
                continue
            num = lambda k: None if r[k] == "M" else float(r[k])
            best[sid] = (score, {
                "id": sid, "lon": lon, "lat": lat, "x": x, "y": y,
                "elev": num("elevation"), "t": float(r["tmpf"]), "td": float(r["dwpf"]),
                "dir": num("drct"), "spd": num("sknt"), "mslp": num("mslp"), "alti": num("alti")})
    obs = [v[1] for v in best.values()]
    # drop bad dewpoints and duplicate sites
    obs = [o for o in obs if -40 < o["td"] <= o["t"] + 0.5 and -30 < o["t"] < 115 and o["t"] - o["td"] <= 55]
    seen, out = set(), []
    for o in sorted(obs, key=lambda o: len(o["id"])):
        k = (round(o["lon"], 2), round(o["lat"], 2))
        if k in seen:
            continue
        seen.add(k); out.append(o)
    return out

# ---------- WPC coded surface bulletin ----------
FRONT_TYPES = ("WARM", "COLD", "STNRY", "OCFNT", "TROF", "DRYLINE")

def _pt(tok):
    # 7 digits: lat in tenths (3), lon west in tenths (4)
    return -int(tok[3:]) / 10.0, int(tok[:3]) / 10.0

def read_codsus(path, day):
    """Features from the last 15Z coded bulletin: list of (type, [(lon,lat)...]), highs, lows."""
    txt = open(path).read()
    want = f"VALID {day:%m%d}15Z"
    # ASUS02 is the high-resolution bulletin (tenths of a degree); ASUS01 is whole degrees
    blocks = [b for b in re.split(r"(?=ASUS0\d KWBC)", txt) if b.startswith("ASUS02") and want in b]
    if not blocks:
        return None
    b = blocks[-1]
    b = b[b.index(want) + len(want):]
    toks = b.split()
    feats, highs, lows, cur = [], [], [], None
    i = 0
    while i < len(toks):
        tk = toks[i]
        if tk in ("HIGHS", "LOWS"):
            cur = tk
        elif tk in FRONT_TYPES:
            cur = None
            feats.append([tk, []])
        elif tk.isdigit() and cur in ("HIGHS", "LOWS") and i + 1 < len(toks) and len(toks[i + 1]) == 7:
            (highs if cur == "HIGHS" else lows).append((int(tk), *_pt(toks[i + 1])))
            i += 1
        elif tk.isdigit() and len(tk) == 7 and feats and cur is None:
            feats[-1][1].append(_pt(tk))
        elif tk in ("$$",):
            break
        i += 1
    return {"fronts": [(t, p) for t, p in feats if len(p) > 1], "highs": highs, "lows": lows}

# ---------- geometry helpers (km) ----------
def seg_dist(px, py, ax, ay, bx, by):
    dx, dy = bx - ax, by - ay
    L = dx * dx + dy * dy
    u = 0 if L == 0 else max(0, min(1, ((px - ax) * dx + (py - ay) * dy) / L))
    qx, qy = ax + u * dx, ay + u * dy
    return math.hypot(px - qx, py - qy), (qx, qy)

def line_dist(px, py, line):
    best = (1e9, None)
    for a, b in zip(line, line[1:]):
        d = seg_dist(px, py, *a, *b)
        if d[0] < best[0]:
            best = d
    return best

def resample(line, step):
    out = [line[0]]
    for a, b in zip(line, line[1:]):
        L = math.dist(a, b)
        n = max(1, int(L // step))
        for k in range(1, n + 1):
            out.append((a[0] + (b[0] - a[0]) * k / n, a[1] + (b[1] - a[1]) * k / n))
    return out

def length(line):
    return sum(math.dist(a, b) for a, b in zip(line, line[1:]))

def clip_to_view(line, pad=0.0):
    """Split a km polyline into the runs that fall inside the frame."""
    runs, cur = [], []
    for p in resample(line, 15):
        if in_view(*p, pad):
            cur.append(p)
        elif cur:
            runs.append(cur); cur = []
    if cur:
        runs.append(cur)
    return [r for r in runs if len(r) > 1]

# ---------- objective analysis ----------
GRID = 25.0
def barnes(obs, key, xs, ys, kappa=3500.0, radius=180.0):
    """Two-pass Barnes analysis of an obs field onto a grid (km)."""
    pts = np.array([[o["x"], o["y"]] for o in obs])
    val = np.array([o[key] for o in obs], float)
    X, Y = np.meshgrid(xs, ys)
    out = np.full(X.shape, np.nan)
    d2 = (X[..., None] - pts[:, 0]) ** 2 + (Y[..., None] - pts[:, 1]) ** 2
    near = d2 < radius ** 2
    w = np.where(near, np.exp(-d2 / kappa), 0.0)
    ws = w.sum(-1)
    first = np.where(ws > 0, (w * val).sum(-1) / np.where(ws > 0, ws, 1), np.nan)
    # second pass: correct with residuals at the stations, sharper weights
    resid = []
    for o, v in zip(pts, val):
        i = np.abs(ys - o[1]).argmin(); j = np.abs(xs - o[0]).argmin()
        resid.append(v - first[i, j] if not np.isnan(first[i, j]) else 0.0)
    resid = np.array(resid)
    w2 = np.where(near, np.exp(-d2 / (kappa * 0.35)), 0.0)
    ws2 = w2.sum(-1)
    corr = np.where(ws2 > 0, (w2 * resid).sum(-1) / np.where(ws2 > 0, ws2, 1), 0.0)
    out = first + corr
    # need at least 3 stations within the radius
    out[near.sum(-1) < 3] = np.nan
    return out

def uv(o):
    if o["dir"] is None or o["spd"] is None:
        return None
    a = math.radians(o["dir"])
    return -o["spd"] * math.sin(a), -o["spd"] * math.cos(a)

# Dryline search box (lon/lat): high Plains, west Texas to the Dakotas.
DL_LON = (-106.0, -95.5)
DL_LAT = (27.5, 46.5)

def find_dryline(obs, fronts):
    """Return the dryline as a km polyline, or None, plus diagnostics.

    Rule: along each east-west grid row, the dryline is where dewpoint climbs fastest going
    east (at least 10 F per 100 km over the next 100 km), with moist air east of it
    (dewpoint 50 F or more) and dry air west of it. Rows are chained into one line running
    north-south. Points sitting on a WPC front are left out, since that's a front's moisture edge.
    """
    xs = np.arange(VIEW[0] - 100, VIEW[2] + 100, GRID)
    ys = np.arange(VIEW[1] - 100, VIEW[3] + 100, GRID)
    td = barnes(obs, "td", xs, ys)
    wind = [o for o in obs if uv(o)]
    for o in wind:
        o["u"], o["v"] = uv(o)
    U = barnes(wind, "u", xs, ys)
    V = barnes(wind, "v", xs, ys)
    front_lines = [[proj(*p) for p in pts] for t, pts in fronts if t in ("WARM", "COLD", "STNRY", "OCFNT")]
    k4 = int(round(100 / GRID))   # 100 km in grid steps
    rows = []
    for i, y in enumerate(ys):
        best = None
        for j in range(k4, len(xs) - k4):
            x = xs[j]
            lon, lat = unproj(x, y)
            if not (DL_LON[0] <= lon <= DL_LON[1] and DL_LAT[0] <= lat <= DL_LAT[1]):
                continue
            w_, c_, e_ = td[i, j - k4 // 2], td[i, j], td[i, j + k4]
            if np.isnan(w_) or np.isnan(e_) or np.isnan(c_):
                continue
            grad = (td[i, j + k4 // 2] - td[i, j - k4 // 2]) if not np.isnan(td[i, j + k4 // 2]) else 0
            east, west = e_, td[i, j - k4] if not np.isnan(td[i, j - k4]) else w_
            if east < 50 or east - west < 12 or grad < 10:
                continue
            # gradient must point mostly east (not a north-south front)
            if 0 < i < len(ys) - 1:
                gy = (td[i + 1, j] - td[i - 1, j]) / 2
                gx = (td[i, j + 1] - td[i, j - 1]) / 2
                if np.isnan(gx) or np.isnan(gy) or gx <= 0 or abs(gy) > 1.0 * gx:
                    continue
            # winds: west side not blowing from the moist side (no easterly component there)
            uw, ue = U[i, j - k4 // 2], U[i, j + k4 // 2]
            if not np.isnan(uw) and uw < -4:
                continue
            if front_lines and min(line_dist(x, y, fl)[0] for fl in front_lines) < 90:
                continue
            if best is None or grad > best[2]:
                best = (x, y, grad, east, west)
        if best:
            rows.append(best)
    # chain rows: consecutive grid rows, x jumps no more than 100 km, gaps of up to 2 rows
    chains, cur = [], []
    for r in rows:
        if cur and (r[1] - cur[-1][1] <= GRID * 3 + 1) and abs(r[0] - cur[-1][0]) <= 100:
            cur.append(r)
        else:
            if cur:
                chains.append(cur)
            cur = [r]
    if cur:
        chains.append(cur)
    chains = [c for c in chains if c[-1][1] - c[0][1] >= 300]
    if not chains:
        return None, {"rows": len(rows)}
    c = max(chains, key=lambda c: (c[-1][1] - c[0][1]) * np.mean([r[2] for r in c]))
    # smooth x with a 5-row running mean, then thin to every 50 km
    xsm = np.convolve(np.pad([r[0] for r in c], 2, mode="edge"), np.ones(5) / 5, mode="valid")
    line = [(float(x), float(r[1])) for x, r in zip(xsm, c)]
    line = [p for k, p in enumerate(line) if k % 2 == 0 or k == len(line) - 1]
    line.reverse()       # north to south
    diag = {"rows": len(rows), "len": round(length(line)), "grad": round(float(np.mean([r[2] for r in c])), 1),
            "east": round(float(np.mean([r[3] for r in c]))), "west": round(float(np.mean([r[4] for r in c])))}
    return line, diag
