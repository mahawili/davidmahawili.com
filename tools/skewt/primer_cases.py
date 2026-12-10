"""Pull the handful of real soundings the primer uses out of the drill data.

Usage: python3 primer_cases.py DATA_DIR   (reads YEAR-00z/12z.json, writes primer.json beside them)
"""
import json, os, sys

DATA = sys.argv[1]
PICK = {
    "main": "KOUN-2023051200",   # Norman, evening of May 11 2023: tornadoes around Norman
    "morning": "KOUN-2023051112",  # Norman, same morning: overnight inversion that heated away
    "capped": "KOUN-2023062800",   # Norman, Jun 27 evening: huge CAPE under a cap, nothing
    "hail": "KTOP-2023050800",     # Topeka, May 7 evening: big hail, no tornadoes
    "weak": "KOUN-2023051000",     # Norman, May 9 evening: CAPE but almost no shear
    "bust": "KOUN-2023040500",     # Norman, Apr 4 evening: looked like a tornado sounding, nothing
}
cases, stations = {}, None
for name in ("2023-00z.json", "2023-12z.json"):
    d = json.load(open(os.path.join(DATA, name)))
    stations = d["stations"]
    for c in d["cases"]:
        cases[c["id"]] = c
out = {"stations": stations, "cases": {k: cases[v] for k, v in PICK.items()}}
with open(os.path.join(DATA, "primer.json"), "w") as f:
    json.dump(out, f, separators=(",", ":"))
print({k: (v["out"]["cat"], v["out"]["fired"]) for k, v in out["cases"].items()})
