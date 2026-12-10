"""Download raw data for the surface analysis drill into a cache folder.

Sources (all real archives):
  - Surface observations near 15Z: Iowa Environmental Mesonet ASOS/METAR archive
  - WPC coded surface fronts (CODSUS): Iowa Environmental Mesonet text product archive
  - Storm reports: SPC filtered daily storm reports

Usage: python3 fetch.py CACHE_DIR
"""
import os, sys, time, datetime as dt, urllib.request, urllib.parse

YEAR = int(os.environ.get("DRILL_YEAR", "2023"))
START, END = dt.date(YEAR, 4, 1), dt.date(YEAR, 6, 30)
CACHE = sys.argv[1]
os.makedirs(CACHE, exist_ok=True)
UA = {"User-Agent": "surface-drill-builder"}

def get(url, path, tries=5):
    if os.path.exists(path) and os.path.getsize(path) > 0:
        return
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=120) as r:
                data = r.read()
            with open(path, "wb") as f:
                f.write(data)
            time.sleep(0.3)
            return
        except Exception as e:
            print("retry", url, e, file=sys.stderr)
            time.sleep(3 * (i + 1))
    raise SystemExit("failed " + url)

d = START
while d <= END:
    # every station's reports from 14:20Z to 15:10Z; the build keeps the one nearest 15Z
    url = ("https://mesonet.agron.iastate.edu/cgi-bin/request/asos.py?" + urllib.parse.urlencode(
        [("data", x) for x in ("tmpf", "dwpf", "drct", "sknt", "mslp", "alti")] +
        [("sts", f"{d}T14:20:00Z"), ("ets", f"{d}T15:10:00Z"), ("latlon", "yes"), ("elev", "yes"),
         ("report_type", "3"), ("report_type", "4"), ("format", "onlycomma"), ("missing", "M")]))
    get(url, os.path.join(CACHE, f"asos_{d:%Y%m%d}.csv"))
    # WPC coded fronts; the 15Z analysis is issued a bit after 16Z
    url = ("https://mesonet.agron.iastate.edu/cgi-bin/afos/retrieve.py?" + urllib.parse.urlencode(
        {"pil": "CODSUS", "sdate": f"{d}T14:00Z", "edate": f"{d}T19:00Z", "fmt": "text", "limit": 10}))
    get(url, os.path.join(CACHE, f"codsus_{d:%Y%m%d}.txt"))
    # SPC day D covers 12Z D to 12Z D+1
    get(f"https://www.spc.noaa.gov/climo/reports/{d:%y%m%d}_rpts_filtered.csv",
        os.path.join(CACHE, f"rpts_{d:%Y%m%d}.csv"))
    print(d, flush=True)
    d += dt.timedelta(days=1)

# Station names, used to describe where features were ("near Childress, TX")
for st in ("TX", "OK", "KS", "NE", "SD", "ND", "CO", "NM", "WY", "MT", "MN", "IA", "MO", "AR", "LA"):
    get(f"https://mesonet.agron.iastate.edu/geojson/network/{st}_ASOS.geojson",
        os.path.join(CACHE, f"names_{st}.geojson"))
print("names done")
