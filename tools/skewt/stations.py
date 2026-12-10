import os
YEAR = int(os.environ.get("DRILL_YEAR", "2023"))
START = f"{YEAR}-04-01"
END = f"{YEAR}-06-30"
# Plains upper-air sites: id -> (name, lat, lon)
STATIONS = {
    "KMAF": ("Midland, TX", 31.95, -102.19),
    "KAMA": ("Amarillo, TX", 35.23, -101.71),
    "KFWD": ("Fort Worth, TX", 32.83, -97.30),
    "KOUN": ("Norman, OK", 35.18, -97.44),
    "KDDC": ("Dodge City, KS", 37.76, -99.97),
    "KTOP": ("Topeka, KS", 39.07, -95.63),
    "KLBF": ("North Platte, NE", 41.13, -100.68),
    "KOAX": ("Omaha, NE", 41.32, -96.37),
    "KABR": ("Aberdeen, SD", 45.46, -98.41),
    "KBIS": ("Bismarck, ND", 46.77, -100.76),
    "KDNR": ("Denver, CO", 39.77, -104.87),
}
