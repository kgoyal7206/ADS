# Aircraft ADS-B Tracker

An ADS-B decoder and aircraft tracker in C++17, with no external libraries. It takes raw 112-bit Mode S frames, decodes them bit by bit, and runs the positions through a 5-model IMM Kalman filter to estimate where the aircraft is.

I wrote the decoder, the filters, a message encoder and a flight simulator from scratch, so the whole chain can be tested against known ground truth.

## What it does

**Decoding (`src/decode.cpp`)**
- CRC-24 parity check. Corrupted frames are dropped before anything else sees them.
- DF17/18 extended squitter: identification (callsign), barometric altitude, airborne velocity (ground speed and airspeed subtypes, vertical rate), and operational status (ADS-B version, NACp).
- Global CPR position decoding from even/odd frame pairs, including the NL zone table. `PositionPairDecoder` pairs frames per aircraft, refuses pairs more than 10 s apart or ones that straddle a longitude-zone boundary, and ignores frames that arrive older than the one it already has.

**Tracking (`src/imm.cpp`)**
- An Interacting Multiple Model filter running 5 coordinated-turn Kalman filters side by side: straight flight, and turns at 1.5 and 3 °/s in each direction. Every model has a 4-state `[east, north, v_east, v_north]` filter. Their outputs are blended by model probability, which is updated after every measurement.
- Chi-squared outlier gating (2 degrees of freedom, 99.7%). A position that no model can explain is rejected. If three are rejected in a row, the filter decides it is the one that's wrong and restarts from the measurement.
- Timestamp-aware measurement noise. A position with an uncertain receive time is mostly wrong *along* the direction of travel, so that error is added along each model's own velocity instead of equally in every direction.
- Gap handling. After 10 s without data the model probabilities are pushed back toward straight flight, so a stale turn estimate doesn't curve the prediction off into nowhere. After 60 s the track is dropped and restarted fresh.

There's also a simpler straight-line `Kalman1D` (one per axis), mainly as a baseline to compare the IMM against.

**Testing and evaluation**
- `src/encode.cpp` builds valid DF17 position and velocity messages (CPR-encoded, with correct CRCs) from a true lat/lon. The simulator (`demos/sim.hpp`) uses it to fly a known path, add noise, and push the result through the real decoder and filters, so every error figure is measured against ground truth.
- Unit tests for the decoder (checked against published example frames), `Kalman1D` and the IMM. That's 382 checks, all passing.
- Two real-data demos: a public pyModeS capture of 2000 raw frames, and a flight recorded from the adsb.lol API.

## Results

Simulated flight at 230 m/s with 10 m position noise, one position a second (demos 2–4). Errors are RMS against the true position, sampled every 0.1 s:

| Scenario | Raw decoded | Straight Kalman | IMM |
|---|---|---|---|
| Straight | 12.8 m | 4.7 m | 4.7 m |
| 1.5 °/s right turn | 12.7 m | 30.4 m | 4.8 m |
| 2.2 °/s right turn (no matching model) | 12.7 m | 27.9 m | 4.7 m |
| 3.0 °/s left turn | 12.7 m | 35.2 m | 4.7 m |

The straight-line Kalman is fine until the aircraft turns. Then it lags on the outside of the curve and starts rejecting good measurements. The IMM recognises the turn and keeps the error to about a third of the raw noise, even at a turn rate it has no model for.

Demo 4a adds a 30 s blackout partway through a turn. Without the gap rule, the IMM keeps extrapolating the turn and ends up 768 m RMS off when the turn finishes during the blackout. With the rule, that drops to 209 m.

On real data (demo 6, 2000 raw frames from pyModeS, 925 decoded positions) the error is limited by the file's whole-second timestamps, which alone put about ±70 m of uncertainty along the track. Even so, the filters predict the next position about 27% closer than dead reckoning does (107 m vs 147 m RMS). Sideways error, which shows how well turns are followed, is 2.2 m for the IMM against 14.5 m for the straight-line Kalman.

Decoding plus the IMM update costs about 2 µs per message on a laptop (`-O2`, single thread).

## Building

Needs CMake 3.16+ and any C++17 compiler.

```sh
cmake -S . -B build
cmake --build build
ctest --test-dir build
```

Or without CMake (MinGW/GCC example):

```sh
g++ -std=c++17 -O2 -Isrc src/decode.cpp src/hex.cpp src/position_decode_pair.cpp \
    src/encode.cpp src/kalman1d.cpp src/north_tracker.cpp src/imm.cpp \
    src/main.cpp -o build/adsb_tracker
```

On Windows with MSYS2, if a build crashes at startup, another MinGW's `libstdc++-6.dll` is probably earlier on your PATH (Git for Windows ships one). Put your compiler's `bin` folder first, or link with `-static`.

## Running

```sh
# Decode a file of raw frames (or pipe frames in on stdin)
build/adsb_tracker samples/dump1090_raw.txt
```

Input is one frame per line, optionally with a receive time in seconds, and dump1090's `*...;` format is accepted. It prints each decoded message and finishes with a table of every aircraft seen.

The demos write CSVs to `build/demos/`. Run them from the project folder:

```sh
build/demo4_turn_imm          # simulated turns: raw vs Kalman vs IMM
build/demo4a_turn_gap         # turn with a 30 s blackout
build/demo6_real_raw          # real raw frames from the pyModeS sample
python demos/plot_demos.py    # plots for all of them (needs matplotlib)
```

To try another real flight, `python tools/record_flight.py` records one from adsb.lol, and `build/demo5_recorded_flight <csv>` replays it.

## Layout

```
src/      decoder, CPR pairing, encoder, Kalman1D, IMM, CLI
tests/    unit tests (decoder, Kalman1D, IMM)
demos/    simulator, demos 1-6, plotting scripts
samples/  small raw-frame files for the CLI
data/     pyModeS sample capture, recorded flight
tools/    adsb.lol flight recorder
```

## Limitations and next steps

- The command-line tracker decodes and tabulates every aircraft but doesn't run the filter yet. Filtering is wired up in the demos only, one aircraft at a time. Next up is an IMM per ICAO address in the CLI.
- It starts from demodulated frames, not RF. Hooking up an RTL-SDR goes through dump1090 or similar.
- Measurement noise is set in the config. The decoder already reads NACp (and maps it to metres), but that doesn't feed the filter yet.
- No surface positions, Gillham-coded altitude, or local (single-frame) CPR decoding.
