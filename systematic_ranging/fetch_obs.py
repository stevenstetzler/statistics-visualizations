"""Fetch 2008 TC3 astrometry from the MPC and write obs_2008TC3.csv (+ station table, ephemeris kernels).

Usage: python fetch_obs.py            (needs network)
"""
import json, os, sys, requests, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SIGMA_DEFAULT = {"G96": 0.5}          # paper Table 1; everything else 1.0"
N_USE = 7                             # first two Kowalski tracklets (G96 only)

def main():
    r = requests.get("https://data.minorplanetcenter.net/api/get-obs",
                     json={"desigs": ["2008 TC3"], "output_format": ["ADES_DF"]}, timeout=120)
    r.raise_for_status()
    ades = pd.DataFrame(r.json()[0]["ADES_DF"]).sort_values("obstime").reset_index(drop=True)
    print("ADES columns:", list(ades.columns))
    print("total observations:", len(ades))
    head = ades.head(10)[["obstime", "ra", "dec", "stn", "trkid", "astcat"]]
    print("earliest 10 obs (all stations):\n", head.to_string())
    # paper: Kowalski / Mt. Lemmon (G96) discovery data only
    g96 = ades[ades.stn == "G96"].head(N_USE).copy()
    out = pd.DataFrame({
        "utc": g96.obstime.str.replace("Z", "", regex=False),
        "ra_deg": g96.ra.astype(float), "dec_deg": g96.dec.astype(float),
        "station": g96.stn,
        "sigma_arcsec": [SIGMA_DEFAULT.get(s, 1.0) for s in g96.stn],
        "trkid": g96.trkid})
    out.to_csv(os.path.join(HERE, "obs_2008TC3.csv"), index=False)
    print("wrote obs_2008TC3.csv with", len(out), "rows")
    stn = {}
    for s in sorted(set(out.station)):
        j = requests.get("https://data.minorplanetcenter.net/api/obscodes", json={"obscode": s}, timeout=60).json()
        stn[s] = j
    json.dump(stn, open(os.path.join(HERE, "stations.json"), "w"), indent=1)
    print(json.dumps(stn, indent=1))

if __name__ == "__main__":
    main()
