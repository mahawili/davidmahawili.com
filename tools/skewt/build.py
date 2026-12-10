"""Build the skew-T drill case library from the cache that fetch.py fills.

Usage: python3 build.py CACHE_DIR OUT_DIR   (writes YEAR-00z.json and YEAR-12z.json)

Each case is one real sounding from a Plains station, with:
  - the profile (pressure, height, temperature, dewpoint, wind)
  - derived numbers (CAPE, CIN, shear, helicity, LCL, lapse rate, ...)
  - what happened within 100 miles (SPC storm reports)
  - the SPC day 1 outlook at the station
  - a short coach note, written by the rules in coach_note()
"""
import csv, glob, json, math, os, sys, datetime as dt
from collections import defaultdict
import numpy as np
import warnings
warnings.filterwarnings("ignore")
import metpy.calc as mc
from metpy.units import units
from stations import STATIONS, YEAR

CACHE, OUT = sys.argv[1], sys.argv[2]
RADIUS_MI = 100.0
# Report windows, hours relative to the sounding time
WINDOW = {0: (-3, 6),    # evening sounding: storms are often already going by 7 pm
          12: (3, 15)}   # morning sounding: did storms fire 15Z to 03Z?


def miles(lat1, lon1, lat2, lon2):
    r = 3958.8
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp, dl = p2 - p1, math.radians(lon2 - lon1)
    a = math.sin(dp / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 2 * r * math.asin(math.sqrt(a))


def bearing(lat1, lon1, lat2, lon2):
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dl = math.radians(lon2 - lon1)
    x = math.sin(dl) * math.cos(p2)
    y = math.cos(p1) * math.sin(p2) - math.sin(p1) * math.cos(p2) * math.cos(dl)
    return (math.degrees(math.atan2(x, y)) + 360) % 360


def num(s):
    try:
        v = float(s)
    except ValueError:
        return None
    return None if v in (9999.9, -9999.0) else v


# ---------- soundings ----------
def read_soundings(sid):
    by_time = defaultdict(list)
    with open(os.path.join(CACHE, f"raob_{sid}.csv")) as f:
        for r in csv.DictReader(f):
            t = dt.datetime.strptime(r["validUTC"], "%Y-%m-%d %H:%M:%S")
            if t.hour not in (0, 12) or t.minute != 0:
                continue
            by_time[t].append(r)
    return by_time


def clean_profile(rows):
    """Return levels sorted by decreasing pressure: [p, z, T, Td, wdir, wspd].
    Wind-only levels carry height but no pressure; give them a pressure by
    interpolating log(p) against height from the levels that have both."""
    lv = []
    for r in rows:
        lv.append(dict(p=num(r["pressure_mb"]), z=num(r["height_m"]), T=num(r["tmpc"]),
                       Td=num(r["dwpc"]), wd=num(r["drct"]), ws=num(r["speed_kts"]),
                       code=r["levelcode"]))
    pz = sorted({(l["z"], l["p"]) for l in lv if l["p"] and l["z"] is not None})
    if len(pz) < 5:
        return None
    zs = np.array([a for a, _ in pz]); lps = np.log([b for _, b in pz])
    for l in lv:
        if l["p"] is None and l["z"] is not None and zs[0] <= l["z"] <= zs[-1]:
            l["p"] = float(np.exp(np.interp(l["z"], zs, lps)))
    # the surface level (code 9) sets the bottom; drop anything below it
    sfc = [l for l in lv if l["code"] == "9" and l["p"]]
    if not sfc:
        return None
    psfc = sfc[0]["p"]
    zsfc = sfc[0]["z"]
    lv = [l for l in lv if l["p"] and l["p"] <= psfc + 0.01 and l["p"] >= 100]
    # height for levels lacking it
    for l in lv:
        if l["z"] is None:
            l["z"] = float(np.interp(-math.log(l["p"]), -lps, zs))
    # merge duplicates by pressure (keep first value of each field)
    merged = {}
    for l in sorted(lv, key=lambda l: -l["p"]):
        k = round(l["p"], 1)
        m = merged.setdefault(k, dict(l))
        for f in ("T", "Td", "wd", "ws", "z"):
            if m.get(f) is None and l.get(f) is not None:
                m[f] = l[f]
    out = sorted(merged.values(), key=lambda l: -l["p"])
    return out, psfc, zsfc


def resample(levels, zsfc):
    """Keep the file small: all levels below 500 mb, every ~250 m of height
    above that, plus the 500/300/250/200/150/100 mb mandatory levels."""
    keep, lastz = [], -1e9
    mand = {500, 400, 300, 250, 200, 150, 100}
    for l in levels:
        if l["p"] >= 500 or round(l["p"]) in mand or l["z"] - lastz >= 250:
            keep.append(l)
            lastz = l["z"]
    return keep


# ---------- storm reports ----------
def read_reports():
    reps = []
    for path in sorted(glob.glob(os.path.join(CACHE, "rpts_*.csv"))):
        day = dt.datetime.strptime(os.path.basename(path)[5:13], "%Y%m%d")
        kind = None
        with open(path, newline="", encoding="latin-1") as f:
            for row in csv.reader(f):
                if not row:
                    continue
                if row[0] == "Time":
                    kind = {"F_Scale": "tor", "Speed": "wind", "Size": "hail"}[row[1]]
                    continue
                try:
                    hhmm = int(row[0]); lat = float(row[5]); lon = float(row[6])
                except (ValueError, IndexError):
                    continue
                t = day.replace(hour=hhmm // 100, minute=hhmm % 100)
                if hhmm < 1200:
                    t += dt.timedelta(days=1)
                size = None
                if kind == "hail":
                    try:
                        size = int(row[1]) / 100.0
                    except ValueError:
                        size = None
                reps.append(dict(t=t, k=kind, lat=lat, lon=lon, size=size, st=row[4]))
    return reps


# ---------- derived numbers ----------
def derive(levels, psfc, zsfc, hour):
    th = [l for l in levels if l["T"] is not None and l["Td"] is not None]
    if len(th) < 10 or th[0]["p"] < psfc - 5 or th[-1]["p"] > 250:
        return None
    p = np.array([l["p"] for l in th]) * units.hPa
    T = np.array([l["T"] for l in th]) * units.degC
    Td = np.array([min(l["Td"], l["T"]) for l in th]) * units.degC
    z = np.array([l["z"] for l in th]) * units.m
    ix = {}
    sb = mc.surface_based_cape_cin(p, T, Td)
    ml = mc.mixed_layer_cape_cin(p, T, Td, depth=100 * units.hPa)
    mu = mc.most_unstable_cape_cin(p, T, Td)
    ix["sbcape"], ix["sbcin"] = round(sb[0].m), round(sb[1].m)
    ix["mlcape"], ix["mlcin"] = round(ml[0].m), round(ml[1].m)
    ix["mucape"] = round(mu[0].m)
    for k in ("sbcape", "mlcape", "mucape"):
        ix[k] = max(0, ix[k])
    for k in ("sbcin", "mlcin"):
        ix[k] = min(0, ix[k])
    # mixed-layer parcel start, for the parcel trace on the page
    mlp, mlT, mlTd = mc.mixed_parcel(p, T, Td, depth=100 * units.hPa)
    ix["parcel"] = [round(mlp.m, 1), round(mlT.to("degC").m, 1), round(mlTd.to("degC").m, 1)]
    lclp, lclT = mc.lcl(mlp, mlT, mlTd)
    ix["lcl"] = round(float(np.interp(-lclp.m, -p.m, z.m)) - zsfc)
    sblclp, _ = mc.lcl(p[0], T[0], Td[0])
    sblcl_h = float(np.interp(-sblclp.m, -p.m, z.m)) - zsfc
    t700 = float(np.interp(-700, -p.m, T.m)); t500 = float(np.interp(-500, -p.m, T.m))
    z700 = float(np.interp(-700, -p.m, z.m)); z500 = float(np.interp(-500, -p.m, z.m))
    ix["lr75"] = round((t700 - t500) / ((z500 - z700) / 1000), 1) if psfc > 720 else None
    ix["t700"] = round(t700, 1) if psfc > 720 else None
    ix["sfcT"], ix["sfcTd"] = th[0]["T"], th[0]["Td"]
    try:
        _, _, tc = mc.ccl(p, T, Td)
        ix["tconv"] = round(tc.to("degC").m, 1)
    except Exception:
        ix["tconv"] = None
    # winds
    wl = [l for l in levels if l["wd"] is not None and l["ws"] is not None and l["z"] is not None]
    wl = sorted(wl, key=lambda l: l["z"])
    if not wl or wl[-1]["z"] - zsfc < 6200 or wl[0]["z"] - zsfc > 200:
        return None
    wp = np.array([l["p"] for l in wl]) * units.hPa
    wz = (np.array([l["z"] for l in wl]) - zsfc) * units.m
    u, v = mc.wind_components(np.array([l["ws"] for l in wl]) * units.knot,
                              np.array([l["wd"] for l in wl]) * units.degree)
    u, v = u.to("m/s"), v.to("m/s")
    rm, lm, mean = mc.bunkers_storm_motion(wp, u, v, wz)
    ix["rm"] = [round(rm[0].to("knot").m, 1), round(rm[1].to("knot").m, 1)]
    s6 = mc.bulk_shear(wp, u, v, height=wz, depth=6000 * units.m)
    ix["shear6"] = round(math.hypot(s6[0].to("knot").m, s6[1].to("knot").m))
    s1 = mc.bulk_shear(wp, u, v, height=wz, depth=1000 * units.m)
    ix["shear1"] = round(math.hypot(s1[0].to("knot").m, s1[1].to("knot").m))
    srh1 = mc.storm_relative_helicity(wz, u, v, depth=1000 * units.m,
                                      storm_u=rm[0], storm_v=rm[1])[2]
    srh3 = mc.storm_relative_helicity(wz, u, v, depth=3000 * units.m,
                                      storm_u=rm[0], storm_v=rm[1])[2]
    ix["srh1"], ix["srh3"] = round(srh1.m), round(srh3.m)
    stp = mc.significant_tornado(sb[0], sblcl_h * units.m, srh1,
                                 math.hypot(s6[0].m_as("m/s"), s6[1].m_as("m/s")) * units("m/s"))
    ix["stp"] = round(float(np.atleast_1d(stp.m)[0]), 1)
    return ix


# ---------- coach note ----------
def f_of(c):
    return round(c * 9 / 5 + 32)


def n(v):
    return f"{v:,}"


def join_and(items):
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1]


def coach_note(ix, out, hour):
    """2 to 3 plain sentences: what in the sounding mattered, and how it played out.
    Rules, not judgement calls; every number quoted comes from this sounding."""
    cape, cin, sh, srh, lcl = ix["mlcape"], ix["mlcin"], ix["shear6"], ix["srh1"], ix["lcl"]
    mu, lr = ix["mucape"], ix["lr75"]
    cat = out["cat"]
    s = []
    if hour == 12:
        tc = ix.get("tconv")
        fired = out["fired"]
        if mu < 250:
            s.append(f"There was almost no fuel in this morning sounding: MUCAPE only {n(mu)} J/kg."
                     if mu > 0 else "There was no fuel in this morning sounding: zero CAPE.")
            if fired:
                s.append("Severe storms still formed within 100 miles, so moisture and instability must have "
                         "arrived during the day. A morning sounding can't show what the afternoon brings in.")
            else:
                s.append("Nothing severe followed within 100 miles.")
            return " ".join(s)
        cap_txt = (f"Morning CIN was {n(abs(cin))} J/kg"
                   + (f" and 700 mb sat at {ix['t700']}°C" if ix["t700"] is not None else ""))
        need = (f" Heating alone needed about {f_of(tc)}°F at the surface to break it."
                if tc is not None and cin <= -50 else "")
        if cin <= -150:
            s.append(f"{cap_txt}, a strong cap.{need}")
        elif cin <= -50:
            s.append(f"{cap_txt}, a moderate cap that a warm afternoon or a boundary can break.{need}")
        else:
            s.append(f"{cap_txt}, so the cap was weak or absent. Once anything gave the air a nudge, storms could go.")
        if fired:
            if cin <= -150:
                s.append("It broke anyway. Strong morning caps erode with heating, moisture return and lift "
                         "along a front or dryline, so check the surface map before writing a day off.")
            else:
                s.append("Storms fired within 100 miles, as the sounding allowed.")
        else:
            if cin > -50:
                s.append("Still, nothing severe formed nearby. A weak cap isn't enough on its own; storms "
                         "also need a trigger and enough instability by afternoon.")
            else:
                s.append("It held: no severe reports within 100 miles that day.")
        return " ".join(s)

    # evening soundings: tornado / hail / nothing
    ingredients = (f"{n(cape)} J/kg of MLCAPE, {sh} kt of 0-6 km shear and "
                   f"{n(srh)} m²/s² of 0-1 km helicity")
    if cat == "tor":
        if ix["stp"] >= 1:
            s.append(f"Everything lined up: {ingredients}, with a cloud base near {n(lcl)} m. "
                     "That is a tornado sounding, and it delivered.")
        elif sh >= 40 and srh >= 150:
            s.append(f"The wind profile carried this one: {sh} kt of deep shear and {n(srh)} m²/s² near the ground, "
                     f"even though fuel was only {n(cape)} J/kg of MLCAPE. Strong shear can make up for modest instability.")
        elif sh < 30 and srh < 100:
            s.append(f"Nothing here pointed to tornadoes: {ingredients}. One still touched down within 100 miles, "
                     "probably a landspout or a storm on a boundary this balloon never sampled. "
                     "Don't chase this profile; treat it as the exception.")
        elif srh < 100:
            s.append(f"Low-level spin in this sounding was modest ({n(srh)} m²/s²), yet a tornado happened nearby. "
                     "Storms often pick up extra spin along an outflow or warm front that a balloon launched "
                     "miles away misses.")
        else:
            s.append(f"The ingredients were there but not stacked high: {ingredients}, cloud base near {n(lcl)} m. "
                     "Marginal soundings sometimes produce, and this was one of those days.")
        if lcl > 1500 and not (sh < 30 and srh < 100):
            s.append("Note the high cloud base: above about 1,500 m, tornadoes get less likely.")
    elif cat in ("hail2", "sev"):
        big = "2-inch-plus hail" if cat == "hail2" else "severe storms"
        if cat == "hail2" and lr is not None:
            fuel = (f"Big hail likes steep mid-level lapse rates ({lr}°C/km here) and strong updrafts "
                    f"({n(mu)} J/kg of MUCAPE).")
        else:
            fuel = f"There was {n(mu)} J/kg of MUCAPE and {sh} kt of deep shear to work with."
        s.append(f"This produced {big}, not tornadoes. {fuel}")
        why_not = []
        if srh < 100:
            why_not.append(f"low-level helicity was only {n(srh)} m²/s²")
        if lcl > 1500:
            why_not.append(f"the cloud base sat high, near {n(lcl)} m")
        if sh < 35:
            why_not.append(f"deep shear was just {sh} kt")
        if why_not:
            s.append("What held tornadoes back: " + join_and(why_not) + ".")
        else:
            s.append("On paper it could have done more. Storm mode, timing and boundaries decide the rest, "
                     "and those you read on radar and the surface map, not the sounding.")
    else:
        if mu < 250:
            s.append((f"Not enough fuel: only {n(mu)} J/kg of MUCAPE." if mu > 0 else "No fuel at all: zero CAPE.")
                     + " Without instability, shear has nothing to work with.")
        elif cin <= -150:
            s.append(f"The cap won: {n(abs(cin))} J/kg of CIN. Even with {n(mu)} J/kg of MUCAPE above it, "
                     "storms need a strong push from a front or dryline to get through that.")
        elif cape >= 1000 and sh >= 35:
            s.append(f"This one looked capable: {ingredients}. "
                     "But no severe reports came within 100 miles. Good soundings bust when there's no trigger "
                     "nearby; that's a surface question, not a sounding question.")
        else:
            weak = []
            if cape < 1000:
                weak.append(f"modest instability ({n(cape)} J/kg of MLCAPE)")
            if sh < 35:
                weak.append(f"weak deep shear ({sh} kt)")
            s.append("Nothing severe nearby, and the sounding said as much: "
                     + join_and(weak or ["no standout ingredient"]) + ".")
    return " ".join(s)


def outcome(st_lat, st_lon, t, hour, reports):
    a, b = WINDOW[hour]
    t0, t1 = t + dt.timedelta(hours=a), t + dt.timedelta(hours=b)
    near = []
    for r in reports:
        if t0 <= r["t"] <= t1:
            d = miles(st_lat, st_lon, r["lat"], r["lon"])
            if d <= RADIUS_MI:
                near.append((d, r))
    tor = [x for x in near if x[1]["k"] == "tor"]
    hail = [x for x in near if x[1]["k"] == "hail"]
    wind = [x for x in near if x[1]["k"] == "wind"]
    maxhail = max([r["size"] or 0 for _, r in hail], default=0)
    if tor:
        cat = "tor"
    elif maxhail >= 2.0:
        cat = "hail2"
    elif near:
        cat = "sev"
    else:
        cat = "none"
    rp = [[{"tor": "T", "hail": "H", "wind": "W"}[r["k"]], round(d), round(bearing(st_lat, st_lon, r["lat"], r["lon"])),
           int((r["t"] - t).total_seconds() // 60), r["size"]] for d, r in sorted(near, key=lambda x: x[0])]
    return dict(cat=cat, fired=bool(near), ntor=len(tor), nhail=len(hail), nwind=len(wind),
                maxhail=maxhail), rp


CAT_ORDER = ["TSTM", "MRGL", "SLGT", "ENH", "MDT", "HIGH"]
TOR_ORDER = ["0.02", "0.05", "0.10", "0.15", "0.30", "0.45", "0.60"]


def load_outlooks():
    """Day 1 outlook polygons, keyed by issue time (YYYYMMDDHHMM)."""
    import io, zipfile, shapefile
    from shapely.geometry import shape
    z = zipfile.ZipFile(os.path.join(CACHE, "otlk_season.zip"))
    base = [n for n in z.namelist() if n.endswith(".shp")][0][:-4]
    r = shapefile.Reader(shp=io.BytesIO(z.read(base + ".shp")), dbf=io.BytesIO(z.read(base + ".dbf")))
    out = defaultdict(list)
    for sr in r.iterShapeRecords():
        rec = sr.record.as_dict()
        if rec["DAY"] != 1 or rec["CATEGORY"] not in ("CATEGORICAL", "TORNADO"):
            continue
        out[rec["ISSUE"]].append((rec["CATEGORY"], rec["THRESHOLD"], shape(sr.shape.__geo_interface__)))
    return out


def outlook(OTLK, lat, lon, t, hour):
    """Highest category and tornado probability covering the station, from the
    2000Z outlook (evening soundings) or the 1300Z outlook (morning soundings)."""
    from shapely.geometry import Point
    day = (t - dt.timedelta(hours=12)).date() if hour == 0 else t.date()
    issue = day.strftime("%Y%m%d") + ("2000" if hour == 0 else "1300")
    pt = Point(lon, lat)
    res = {"day": day.strftime("%Y%m%d"), "issue": issue, "cat": None, "tor": None, "sig": False}
    for cat, thr, geom in OTLK.get(issue, []):
        if not geom.contains(pt):
            continue
        if cat == "CATEGORICAL" and thr in CAT_ORDER:
            if res["cat"] is None or CAT_ORDER.index(thr) > CAT_ORDER.index(res["cat"]):
                res["cat"] = thr
        elif cat == "TORNADO":
            if thr == "SIGN":
                res["sig"] = True
            elif thr in TOR_ORDER and (res["tor"] is None or TOR_ORDER.index(thr) > TOR_ORDER.index(res["tor"])):
                res["tor"] = thr
    if not OTLK.get(issue):
        res["missing"] = True
    return res


def main():
    reports = read_reports()
    OTLK = load_outlooks()
    cases, skipped = [], defaultdict(int)
    for sid, (name, lat, lon) in STATIONS.items():
        for t, rows in sorted(read_soundings(sid).items()):
            if t.year != YEAR or not (4 <= t.month <= 6 or (t.month == 7 and t.day == 1 and t.hour == 0)):
                skipped["outside season"] += 1
                continue
            cp = clean_profile(rows)
            if not cp:
                skipped["bad profile"] += 1
                continue
            levels, psfc, zsfc = cp
            try:
                ix = derive(levels, psfc, zsfc, t.hour)
            except Exception as e:
                ix = None
            if not ix:
                skipped["incomplete"] += 1
                continue
            out, rp = outcome(lat, lon, t, t.hour, reports)
            lev = [[round(l["p"], 1), round(l["z"]),
                    None if l["T"] is None else round(l["T"], 1),
                    None if l["Td"] is None else round(min(l["Td"], l["T"] if l["T"] is not None else 99), 1),
                    None if l["wd"] is None else round(l["wd"]),
                    None if l["ws"] is None else round(l["ws"])] for l in resample(levels, zsfc)]
            case = dict(id=f"{sid}-{t:%Y%m%d%H}", st=sid, t=t.strftime("%Y-%m-%dT%HZ"),
                        h=t.hour, lev=lev, zs=round(zsfc), ix=ix, out=out, rp=rp[:60],
                        spc=outlook(OTLK, lat, lon, t, t.hour))
            case["note"] = coach_note(ix, out, t.hour)
            cases.append(case)
    os.makedirs(OUT, exist_ok=True)
    meta = dict(year=YEAR, radius=RADIUS_MI, windows=WINDOW,
                stations={k: dict(name=v[0], lat=v[1], lon=v[2]) for k, v in STATIONS.items()})
    for h in (0, 12):
        data = dict(meta, cases=[c for c in cases if c["h"] == h])
        with open(os.path.join(OUT, f"{YEAR}-{h:02d}z.json"), "w") as f:
            json.dump(data, f, separators=(",", ":"))
    from collections import Counter
    print("cases", len(cases), "skipped", dict(skipped))
    for h in (0, 12):
        print(h, Counter(c["out"]["cat"] for c in cases if c["h"] == h),
              "fired", sum(c["out"]["fired"] for c in cases if c["h"] == h))
    print("outlook missing", sum(1 for c in cases if c["spc"].get("missing")))
    for h in (0, 12):
        print(f"{h:02d}z MB", round(os.path.getsize(os.path.join(OUT, f"{YEAR}-{h:02d}z.json")) / 1e6, 2))


if __name__ == "__main__":
    main()
