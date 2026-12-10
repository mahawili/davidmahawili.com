"""Build the surface drill case files from the fetch.py cache.

Usage: python3 build.py CACHE_DIR BORDERS_JSON OUT_DIR
Writes OUT_DIR/index.json (case list + map frame + borders) and OUT_DIR/<YYYYMMDD>.json per case.
"""
import csv, glob, json, math, os, sys, datetime as dt
from analyze import (proj, unproj, VIEW, in_view, read_obs, read_codsus, find_dryline, clip_to_view,
                     resample, line_dist, length, DL_LON, DL_LAT)

CACHE, BORDERS, OUT = sys.argv[1:4]
YEAR = int(os.environ.get("DRILL_YEAR", "2023"))
os.makedirs(OUT, exist_ok=True)
PLAINS = {"TX", "OK", "KS", "NE", "SD", "ND", "CO"}
KM_MI = 0.621371
r1 = lambda v: round(v, 1)
pl = lambda line: [[round(x), round(y)] for x, y in line]

# ---------- place names ----------
NAMES = []
for p in glob.glob(os.path.join(CACHE, "names_*.geojson")):
    for f in json.load(open(p))["features"]:
        pr = f["properties"]
        if not pr.get("online", True) and pr.get("archive_end"):
            continue
        lon, lat = f["geometry"]["coordinates"]
        name = pr["sname"].split("/")[0].strip().title()
        for junk in (" Muni", " Rgnl", " Regional", " Municipal", " Arpt", " Airport", " Intl", " Co ",
                     " Downtown", " Exec", " Lely", " Field", " Fld", " Memorial", " Mem", " Cnty", " County",
                     " Aaf", " Afb", " Ang", " Nas", " Airpark", " Air Park", " Aero", " Ap", " Rgn", " Wiley"):
            name = (name + " ").split(junk + " ")[0].split(junk)[0].strip() if junk.strip() else name
        name = name.split(" - ")[0].strip(" -,")
        name = {"Andews": "Andrews"}.get(name, name)
        if len(name) < 3:
            continue
        NAMES.append((name, pr["state"], *proj(lon, lat)))

def place(x, y):
    n = min(NAMES, key=lambda t: (t[2] - x) ** 2 + (t[3] - y) ** 2)
    d = math.hypot(n[2] - x, n[3] - y) * KM_MI
    if d < 15:
        return f"{n[0]}, {n[1]}"
    b = math.degrees(math.atan2(x - n[2], y - n[3])) % 360
    c = ["north", "northeast", "east", "southeast", "south", "southwest", "west", "northwest"][round(b / 45) % 8]
    return f"{round(d / 5) * 5} mi {c} of {n[0]}, {n[1]}"

FRONT_BOX = (-106.0, -91.0, 28.0, 48.5)
def clip_box(line):
    runs, cur = [], []
    for p in resample(line, 15):
        lon, lat = unproj(*p)
        if FRONT_BOX[0] <= lon <= FRONT_BOX[1] and FRONT_BOX[2] <= lat <= FRONT_BOX[3]:
            cur.append(p)
        elif cur:
            runs.append(cur); cur = []
    if cur:
        runs.append(cur)
    return [r for r in runs if len(r) > 1]

# ---------- storm reports, 15Z day D to 12Z day D+1 ----------
def reports(day):
    out = []
    path = os.path.join(CACHE, f"rpts_{day:%Y%m%d}.csv")
    kind = None
    for row in csv.reader(open(path, encoding="latin-1")):
        if not row:
            continue
        if row[0] == "Time":
            kind = {"F_Scale": "T", "Speed": "W", "Size": "H"}[row[1]]
            continue
        try:
            hhmm, lat, lon = int(row[0]), float(row[5]), float(row[6])
        except (ValueError, IndexError):
            continue
        if 1200 <= hhmm < 1500:
            continue
        x, y = proj(lon, lat)
        size = None
        if kind == "H":
            try: size = int(row[1]) / 100
            except ValueError: pass
        out.append({"k": kind, "x": x, "y": y, "st": row[4], "sz": size})
    return out

# ---------- checks ----------
def dryline_agrees(line, fronts):
    trofs = [[proj(*q) for q in p] for t, p in fronts if t in ("TROF", "DRYLINE")]
    pts = resample(line, 25)
    return sum(1 for p in pts if trofs and min(line_dist(*p, t)[0] for t in trofs) < 100) / len(pts)

def missed_wpc_dryline(obs, fronts):
    """A WPC trough in dryline country with a big dewpoint jump across it: WPC may have drawn a
    dryline that the rule didn't find. Such days are left out rather than taught as 'none'."""
    for t, p in fronts:
        if t not in ("TROF", "DRYLINE"):
            continue
        line = [proj(*q) for q in p]
        hits = 0
        for x, y in resample(line, 50):
            lon, lat = unproj(x, y)
            if not (DL_LON[0] <= lon <= DL_LON[1] and DL_LAT[0] <= lat <= DL_LAT[1]):
                continue
            west = [o["td"] for o in obs if math.hypot(o["x"] - (x - 90), o["y"] - y) < 60]
            east = [o["td"] for o in obs if math.hypot(o["x"] - (x + 90), o["y"] - y) < 60]
            if west and east and sum(east) / len(east) >= 50 and sum(east) / len(east) - sum(west) / len(west) >= 12:
                hits += 1
        if hits >= 4:
            return True
    return False

# ---------- coach note ----------
def note(c, rp):
    dl, wf, tp = c["dl"], c["wf"], c["tp"]
    s = []
    if dl:
        n, so = dl[0], dl[-1]
        s.append(f"The dryline ran from near {place(*n)} south to near {place(*so)}, "
                 f"with dewpoints around {c['dlE']}°F east of it and {c['dlW']}°F west of it.")
    if wf:
        if tp:
            k = min(range(len(wf)), key=lambda i: line_dist(*tp, wf[i])[0])
        else:
            busy = [sum(1 for r in rp if r["st"] in PLAINS and line_dist(r["x"], r["y"], l)[0] * KM_MI <= 100) for l in wf]
            k = max(range(len(wf)), key=lambda i: (busy[i], length(wf[i])))
        mid = wf[k][len(wf[k]) // 2]
        kind = "warm" if c["wft"][k] == "WARM" else "stationary"
        s.append(f"WPC had a {kind} front through {place(*mid)}" + (" among others." if len(wf) > 1 else "."))
    if tp:
        s.append(f"The dryline ran into that front near {place(*tp)}, the triple point.")
    if not (dl or wf):
        s.append("No dryline and no warm or stationary front in the Plains at 15Z. Finding nothing is a real answer on a surface map.")
    tor = [r for r in rp if r["k"] == "T" and r["st"] in PLAINS]
    sev = [r for r in rp if r["st"] in PLAINS]
    near = lambda r, mi: (tp and math.hypot(r["x"] - tp[0], r["y"] - tp[1]) * KM_MI <= mi)
    if tor:
        n = len(tor)
        where = []
        if tp:
            where.append((sum(1 for r in tor if math.hypot(r["x"] - tp[0], r["y"] - tp[1]) * KM_MI <= 100), "the triple point"))
        if wf:
            where.append((sum(1 for r in tor if min(line_dist(r["x"], r["y"], l)[0] for l in wf) * KM_MI <= 100), "a warm or stationary front"))
        if dl:
            where.append((sum(1 for r in tor if line_dist(r["x"], r["y"], dl)[0] * KM_MI <= 150), "the dryline"))
        lows = [proj(lon, lat) for mb, lon, lat in c["lows"] if in_view(*proj(lon, lat))]
        if lows:
            where.append((sum(1 for r in tor if min(math.hypot(r["x"] - x, r["y"] - y) for x, y in lows) * KM_MI <= 150), "low"))
        best = max(where, default=(0, ""))
        lead = f"There {'were' if n > 1 else 'was'} {n} tornado report{'s' if n > 1 else ''} in the Plains"
        k = "all" if best[0] == n and n > 1 else ("it" if n == 1 else str(best[0]))
        came = "came" if n > 1 else "was"
        if best[0] and best[0] >= max(1, n / 3):
            if best[1] == "low":
                s.append(f"{lead}, and {k} {came} within 150 mi of a WPC surface low. Turn on WPC's fronts to see it.")
            elif best[1] == "the dryline":
                s.append(f"{lead}, and {k} {came} within 150 mi of the dryline, which mixes east by afternoon.")
            else:
                s.append(f"{lead}, and {k} {came} within 100 mi of {best[1]}.")
            if best[1] == "the triple point":
                s.append("That corner, where moist air, lift and backed winds meet, is the classic target.")
        else:
            s.append(f"{lead}, mostly away from these features. Check WPC's other fronts and lows on the map.")
    elif sev:
        s.append(f"No tornadoes in the Plains, but {len(sev)} hail or wind report{'s' if len(sev) > 1 else ''}.")
        if dl and not tp:
            s.append("A dryline gives storms a place to start; turning them tornadic takes strong low-level winds, which a nearby front often supplies.")
    else:
        if dl or wf:
            s.append("Nothing severe in the Plains. A boundary on the map is a place storms can start, not a promise; check the cap and moisture depth.")
        else:
            s.append("Nothing severe in the Plains either. A quiet map usually means a quiet day.")
    return " ".join(s)

# ---------- build ----------
cases, dropped = [], {}
d = dt.date(YEAR, 4, 1)
while d <= dt.date(YEAR, 6, 30):
    day = d; d += dt.timedelta(days=1)
    wpc = read_codsus(os.path.join(CACHE, f"codsus_{day:%Y%m%d}.txt"), day)
    if not wpc:
        dropped[str(day)] = "no WPC 15Z bulletin"; continue
    obs = read_obs(os.path.join(CACHE, f"asos_{day:%Y%m%d}.csv"), day)
    dl_cache = os.path.join(CACHE, f"dryline_v1_{day:%Y%m%d}.json")
    if os.path.exists(dl_cache):
        line, diag = json.load(open(dl_cache))
        line = [tuple(p) for p in line] if line else None
    else:
        line, diag = find_dryline(obs, wpc["fronts"])
        json.dump([line, diag], open(dl_cache, "w"))
    if line and dryline_agrees(line, wpc["fronts"]) < 0.4:
        dropped[str(day)] = "computed dryline not backed by a WPC trough"; continue
    if not line and missed_wpc_dryline(obs, wpc["fronts"]):
        dropped[str(day)] = "WPC trough looks like a dryline the rule missed"; continue
    # The "front" to mark: warm or stationary fronts in the Plains (on spring mornings the
    # boundary the dryline runs into is as often stationary as warm). Each run keeps its type.
    wf, wft = [], []
    for t, p in wpc["fronts"]:
        if t not in ("WARM", "STNRY"):
            continue
        for r in clip_box([proj(*q) for q in p]):
            if length(r) >= 150:
                wf.append(r); wft.append(t)
    # Triple point: the dryline's north end runs into a WPC warm or stationary front.
    tp = None
    if line:
        near = [line_dist(*line[0], [proj(*q) for q in p]) for t, p in wpc["fronts"] if t in ("WARM", "STNRY")]
        if near:
            best = min(near, key=lambda t: t[0])
            if best[0] <= 150:
                tp = best[1]
                if math.dist(tp, line[0]) > 20:
                    line = [tp] + line
    rp = reports(day)
    plains = [r for r in rp if r["st"] in PLAINS]
    cat = "tor" if any(r["k"] == "T" for r in plains) else ("sev" if plains else "none")
    c = {"dl": line, "wf": wf or None, "wft": wft, "tp": tp, "lows": wpc["lows"],
         "dlE": diag.get("east"), "dlW": diag.get("west")}
    ob = []
    for o in obs:
        if not in_view(o["x"], o["y"], 40):
            continue
        p = o["mslp"]
        if p is None and o["alti"] is not None and (o["elev"] or 0) < 300:
            p = o["alti"] * 33.8639
        ob.append([round(o["x"]), round(o["y"]), round(o["t"]), round(o["td"]),
                   None if o["dir"] is None else round(o["dir"]), None if o["spd"] is None else round(o["spd"]),
                   None if p is None else round(p * 10) % 1000, o["id"]])
    fronts = []
    for t, p in wpc["fronts"]:
        for r in clip_to_view([proj(*q) for q in p], 0):
            fronts.append([t, pl(r)])
    hl = [[k, round(x), round(y), mb] for k, lst in (("H", wpc["highs"]), ("L", wpc["lows"]))
          for mb, lon, lat in lst for x, y in [proj(lon, lat)] if in_view(x, y)]
    case = {
        "id": f"{day:%Y%m%d}", "obs": ob,
        "truth": {"wft": wft, "dl": pl(line) if line else None, "wf": [pl(r[::2] + ([r[-1]] if len(r) % 2 == 0 else [])) for r in wf] if wf else None,
                  "tp": [round(tp[0]), round(tp[1])] if tp else None},
        "wpc": {"fronts": fronts, "hl": hl},
        "rp": [[r["k"], round(r["x"]), round(r["y"])] for r in rp if in_view(r["x"], r["y"])],
        "out": {"cat": cat, "ntor": sum(r["k"] == "T" for r in plains), "nhail": sum(r["k"] == "H" for r in plains),
                "nwind": sum(r["k"] == "W" for r in plains)},
        "note": note(c, rp),
    }
    json.dump(case, open(os.path.join(OUT, f"{case['id']}.json"), "w"), separators=(",", ":"))
    cases.append({"id": case["id"], "cat": cat, "dl": bool(line), "wf": bool(wf), "tp": bool(tp)})
    print(day, cat, "DL" if line else "--", "WF" if wf else "--", "TP" if tp else "--", len(ob))

# borders projected into the frame
B = json.load(open(BORDERS))
def bproj(lines):
    out = []
    for l in lines:
        for r in clip_to_view([proj(*p) for p in l], 60):
            out.append(pl(r))
    return out
index = {"year": YEAR, "view": VIEW, "valid": "15Z", "cases": cases,
         "borders": {"states": bproj(B["states"]), "nation": bproj(B["nation"])}, "dropped": dropped}
json.dump(index, open(os.path.join(OUT, "index.json"), "w"), separators=(",", ":"))
from collections import Counter
print(len(cases), "cases", Counter(c["cat"] for c in cases), "dryline", sum(c["dl"] for c in cases),
      "warm", sum(c["wf"] for c in cases), "triple", sum(c["tp"] for c in cases), "dropped", len(dropped))
for k, v in dropped.items():
    print("dropped", k, v)
