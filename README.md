# Autonomous Orbital Traffic Controller

**Author:** Neil Saxena

A Python tool that takes real satellite and debris tracking data, predicts every close approach ("conjunction") over the next 24 hours, and automatically plans the smallest avoidance burn for each one — the same basic problem space traffic management systems solve every day.

![Orbit visualization](orbit_plot.png)

## Pipeline

![Pipeline](pipeline_diagram.png)

1. **TLE data** — real orbital data from [CelesTrak](https://celestrak.org): active satellites, the Iridium NEXT constellation, and debris from the 2009 Iridium 33 / Cosmos 2251 collision
2. **Propagate** — the 3D position of every object, every minute, for 24 hours, using SGP4 (the model used operationally with TLEs)
3. **Screen** — the distance between every pair at every time step; any pair closer than **50 km** is flagged, with a ±2 km uncertainty margin per object
4. **Report** — the closest-approach distance and the exact time it happens, for every flagged pair
5. **Plan** — for each flagged pair, the lower-priority object is chosen to move, and the planner searches for the smallest burn that pushes the miss distance back above 50 km

## Results (example run)

- **194 objects** loaded and propagated across 1,440 time steps (24 hours at 1-minute resolution)
- **18,721 unique object pairs** screened per run
- **44 close approaches under 50 km** flagged (after removing docked spacecraft and debris-vs-debris pairs)
- **42 / 44** conjunctions resolved with a viable avoidance maneuver

**Example:** IRIDIUM 113 and IRIDIUM 133 were predicted to pass within **6.5 km**. The planner found that a **2.0 m/s prograde burn, 3 hours before closest approach**, raises the miss distance to **67.7 km**.

![Before and after maneuver](maneuver_before_after.png)

The closest flagged pair over 24 hours, with the 50 km threshold and the moment of closest approach marked:

![Distance vs time](distance_vs_time.png)

The flagged pairs, sorted by closest approach:

![Flagged pairs table](flagged_pairs_table.png)

## How the maneuver planner works

For each flagged conjunction:

1. **Who moves:** each object has a priority (crewed stations highest). The lower-priority object performs the burn.
2. **Candidate burns:** Δv of 0.01, 0.05, 0.1, 0.5, 1, 2 and 5 m/s, prograde or retrograde, performed 6, 3 or 1 hours before closest approach.
3. **Predicting the new path:** after the burn, the satellite is propagated with **two-body (Kepler) orbital mechanics**, solving Kepler's equation with Newton's method and using the f and g functions. The propagator was validated against a numerical (RK4) integration and matched to within nanometres.
4. **No-burn baseline:** the same Kepler propagation is run *without* the burn. The burn's effect is the difference between the two, added on top of the satellite's real SGP4 path. This keeps effects the simple two-body model ignores (like Earth's equatorial bulge) in the prediction.
5. **Decision:** the cheapest burn (smallest Δv) that keeps the pair above 50 km for ±90 minutes around the original closest approach is recommended.

The full plan for every conjunction is written to `avoidance_report.txt`.

## How to run it

```bash
python -m venv venv
.\venv\Scripts\Activate      # Windows PowerShell
pip install -r requirements.txt
python main.py
```

`satellites.txt` contains the input TLE data. Replace or extend it with any objects from [CelesTrak's data groups](https://celestrak.org/NORAD/elements/).

**Outputs:** `orbit_plot.png`, `distance_vs_time.png`, `maneuver_before_after.png`, `flagged_pairs_table.png`, `flagged_pairs.csv`, `avoidance_report.txt`, and an altitude plot for each of the 10 closest conjunctions (`conjunction_<rank>_<id>_<id>.png`). Set `SHOW_PLOTS = True` at the top of `main.py` to open the plots in windows as well.

## Real bugs hit along the way

**Duplicate object names silently overwrote each other.** 28 debris fragments are all named `IRIDIUM 33 DEB`. Early versions used the name as a dictionary key, so each new fragment silently replaced the last, with no error. Fixed by keying everything on each object's unique NORAD catalog ID and keeping a separate lookup table for display names.

**The first maneuver model ignored gravity.** After a burn, the satellite was moved in a straight line along its velocity. That's physically wrong: within minutes the "satellite" leaves orbit entirely, and the miss distances it produced were meaningless. Replaced with two-body Kepler propagation, validated against a numerical integrator, and compared against a no-burn baseline.

**Planner looked satellites up by name.** Same root cause as the duplicate-name bug, so the wrong debris fragment could be moved. Fixed by looking up by NORAD ID.

**Time batches need the correct Skyfield API.** Passing a generator into `ts.utc()` fails with `TypeError: float() argument must be a string or a number, not 'generator'`. Fixed by building a list of datetimes and passing it to `ts.from_datetimes()`.

**Docked spacecraft produce false positives.** The ISS and the vehicles docked to it are ~0 km apart at every time step. Filtered out with an explicit list of co-located groups.

**Naive pairwise loops don't scale.** 18,721 pairs × 1,440 time steps ≈ 27 million distance calculations. A pure-Python loop was slow enough to matter. Vectorizing with NumPy computes each pair's full 24-hour distance history in one operation.

**PowerShell blocks virtual environment activation by default.** Fixed with `Set-ExecutionPolicy -ExecutionPolicy RemoteSigned -Scope CurrentUser`.

## Known limitations

- **Uncertainty modeling is simplified.** Real conjunction assessment uses a covariance matrix per object and computes a probability of collision. This tool uses a fixed ±2 km margin.
- **1-minute sampling.** Objects on crossing orbits close at several km/s, so the true closest approach can fall between samples and be closer than reported. A refinement step around each flagged minimum would fix this.
- **TLE accuracy degrades with age.** Predictions get less reliable the further they are from the TLE's epoch, and the tool doesn't yet weight results by TLE age.
- **Maneuvers are along-track only.** Real operators also use radial and cross-track burns, and check that a maneuver doesn't create a new conjunction with a third object.
- **matplotlib 3D occlusion.** Orbit lines can appear to pass through the Earth sphere. This is a plotting limitation, not a data error.

## What I'd build next

- Collision probability instead of a fixed distance threshold
- A refinement step that finds the exact time of closest approach between samples
- Check each planned maneuver against *all* other objects, not just the original pair
- Automatic TLE download and freshness checking
- A small web dashboard for adjusting the threshold and dataset interactively

## Tech stack

Python, [Skyfield](https://rhodesmill.org/skyfield/) (SGP4), NumPy, Matplotlib. Orbital data from [CelesTrak](https://celestrak.org).
