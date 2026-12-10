"""Record one real aircraft from the free adsb.lol API into a CSV file.

No antenna needed: adsb.lol collects ADS-B from volunteer receivers worldwide.
The API returns positions that are already decoded (lat/lon, speed, track),
so this tests the filters on real flights; it does not exercise our decoder.

Usage (from the project folder):
    python tools/record_flight.py                       # list aircraft near Heathrow, record a turning one
    python tools/record_flight.py --hex 4ca4f8          # record a specific aircraft (ICAO address)
    python tools/record_flight.py --lat 40.64 --lon -73.78 --minutes 10   # somewhere else, longer

Writes data/recordings/<icao>_<UTC time>.csv with one row per poll.
Replay it with build/demo5_recorded_flight.exe.

Please be polite to the free service: the default is one request every 2 s,
and the script slows down further if the server asks it to.
"""
import argparse
import csv
import json
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

API = "https://api.adsb.lol/v2"
HEADERS = {"User-Agent": "adsb-tracker-learning-project"}
FIELDS = ["poll_time", "t_pos", "lat", "lon", "t_vel", "gs_kt", "track_deg", "track_rate",
          "roll", "alt_baro", "baro_rate", "nac_p", "nac_v", "flight"]


def get(path):
    req = urllib.request.Request(f"{API}/{path}", headers=HEADERS)
    with urllib.request.urlopen(req, timeout=10) as r:
        return json.load(r)


def nearby(lat, lon, radius_nm):
    for attempt in range(5):   # the network or server can be briefly unavailable
        try:
            d = get(f"point/{lat}/{lon}/{radius_nm}")
            break
        except Exception as e:
            print(f"search failed ({e}), retrying in 5 s...")
            time.sleep(5)
    else:
        return []
    ac = [a for a in d.get("ac", []) if "lat" in a and "gs" in a and "track" in a
          and a.get("type") == "adsb_icao" and a.get("alt_baro") != "ground"]
    return ac


def choose(aircraft):
    """Prefer an aircraft that is turning (more interesting for the IMM), then a fast one."""
    def score(a):
        return (abs(a.get("track_rate", 0) or 0) > 0.5, a.get("gs", 0))
    aircraft = sorted(aircraft, key=score, reverse=True)
    print(f"{len(aircraft)} airborne ADS-B aircraft nearby. Top candidates:")
    print(f"  {'ICAO':6}  {'flight':8}  {'alt ft':>6}  {'speed kt':>8}  {'turn deg/s':>10}")
    for a in aircraft[:8]:
        print(f"  {a['hex']:6}  {a.get('flight', '').strip():8}  {a.get('alt_baro', ''):>6}  "
              f"{a['gs']:8.0f}  {a.get('track_rate', 0) or 0:10.2f}")
    return aircraft[0]["hex"] if aircraft else None


def record(icao, minutes, interval):
    out_dir = Path("data/recordings")
    out_dir.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%d_%H%M%S")
    path = out_dir / f"{icao}_{stamp}.csv"

    end = time.time() + minutes * 60
    rows = misses = 0
    wait = interval          # grows when the server says we're asking too often
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        while time.time() < end:
            start = time.time()
            try:
                d = get(f"hex/{icao}")
                ac = d.get("ac") or []
                a = ac[0] if ac else None
                if a and "lat" in a:
                    now = d["now"] / 1000.0   # API time, seconds since 1970
                    w.writerow({
                        "poll_time": f"{now:.3f}",
                        "t_pos": f"{now - a.get('seen_pos', 0):.3f}",   # when the position was received
                        "lat": a["lat"], "lon": a["lon"],
                        "t_vel": f"{now - a.get('seen', 0):.3f}",       # last message of any kind
                        "gs_kt": a.get("gs", ""), "track_deg": a.get("track", ""),
                        "track_rate": a.get("track_rate", ""), "roll": a.get("roll", ""),
                        "alt_baro": a.get("alt_baro", ""), "baro_rate": a.get("baro_rate", ""),
                        "nac_p": a.get("nac_p", ""), "nac_v": a.get("nac_v", ""),
                        "flight": (a.get("flight") or "").strip(),
                    })
                    f.flush()
                    rows += 1
                    left = end - time.time()
                    print(f"\r{rows} samples  {a.get('flight', '').strip():8}  "
                          f"turn {a.get('track_rate', 0) or 0:+5.2f} deg/s  ({left:4.0f} s left)", end="")
                else:
                    misses += 1
                    print(f"\raircraft not visible right now ({misses} misses)        ", end="")
                wait = interval   # success: back to the normal pace
            except urllib.error.HTTPError as e:
                if e.code == 429:   # too many requests: slow down
                    retry = e.headers.get("Retry-After")
                    wait = float(retry) if retry and retry.isdigit() else min(wait * 2, 30.0)
                    print(f"\rserver asked us to slow down, waiting {wait:.0f} s        ", end="")
                else:
                    print(f"\rrequest failed: {e}", end="")
            except Exception as e:   # network hiccup: keep going
                print(f"\rrequest failed: {e}", end="")
            time.sleep(max(0.0, wait - (time.time() - start)))
    print(f"\nwrote {rows} samples to {path}")
    return path


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hex", help="ICAO address to follow (default: pick one near --lat/--lon)")
    ap.add_argument("--lat", type=float, default=51.47, help="search centre (default: Heathrow)")
    ap.add_argument("--lon", type=float, default=-0.45)
    ap.add_argument("--radius", type=float, default=40, help="search radius, nautical miles")
    ap.add_argument("--minutes", type=float, default=5)
    ap.add_argument("--interval", type=float, default=2.0,
                    help="seconds between requests (default 2; adsb.lol refuses faster polling)")
    args = ap.parse_args()

    icao = args.hex.lower() if args.hex else choose(nearby(args.lat, args.lon, args.radius))
    if not icao:
        print("No suitable aircraft found; try another --lat/--lon or a bigger --radius.")
        return
    print(f"\nRecording {icao} for {args.minutes} minutes (Ctrl+C to stop early)...")
    try:
        record(icao, args.minutes, max(args.interval, 1.0))
    except KeyboardInterrupt:
        print("\nstopped")


if __name__ == "__main__":
    main()
