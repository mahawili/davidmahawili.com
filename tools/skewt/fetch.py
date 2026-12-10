"""Download raw data for the skew-T drill into a cache folder.

Sources (all real archives):
  - Upper-air soundings: Iowa Environmental Mesonet RAOB archive
  - Storm reports: SPC filtered daily storm reports
  - SPC day 1 outlooks: Iowa Environmental Mesonet SPC outlook archive

Usage: python3 fetch.py CACHE_DIR
"""
import json, os, sys, time, datetime as dt, urllib.request, urllib.parse
from stations import STATIONS, YEAR, START, END

CACHE = sys.argv[1]
os.makedirs(CACHE, exist_ok=True)
UA = {"User-Agent": "skewt-drill-builder"}

def get(url, path, tries=4):
    if os.path.exists(path) and os.path.getsize(path) > 0:
        return
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=60) as r:
                data = r.read()
            with open(path, "wb") as f:
                f.write(data)
            time.sleep(0.2)
            return
        except Exception as e:
            print("retry", url, e, file=sys.stderr)
            time.sleep(2 * (i + 1))
    raise SystemExit("failed " + url)

# Soundings, one request per station for the whole season
for sid in STATIONS:
    url = ("https://mesonet.agron.iastate.edu/cgi-bin/request/raob.py?" +
           urllib.parse.urlencode({"station": sid, "sts": f"{START}T00:00Z",
                                   "ets": f"{END}T13:00Z"}))
    get(url, os.path.join(CACHE, f"raob_{sid}.csv"))
    print("raob", sid)

# Storm reports: SPC day D covers 12Z D to 12Z D+1
d = dt.date.fromisoformat(START) - dt.timedelta(days=1)
while d <= dt.date.fromisoformat(END):
    url = f"https://www.spc.noaa.gov/climo/reports/{d:%y%m%d}_rpts_filtered.csv"
    get(url, os.path.join(CACHE, f"rpts_{d:%Y%m%d}.csv"))
    d += dt.timedelta(days=1)
print("reports done")

# SPC day 1 outlooks for the whole season, as one shapefile (layered polygons)
url = ("https://mesonet.agron.iastate.edu/cgi-bin/request/gis/spc_outlooks.py?" +
       urllib.parse.urlencode({"d": 1, "sts": f"{START}T00:00Z", "ets": f"{END}T23:59Z",
                               "geom": "geom_layers", "fmt": "shp"}))
get(url, os.path.join(CACHE, "otlk_season.zip"))
print("outlooks done")
