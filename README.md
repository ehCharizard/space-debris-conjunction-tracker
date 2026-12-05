# Autonomous Orbital Traffic Controller

**Author:** Neil Saxena

This tool reads public TLE data, finds every pair of objects that will pass within 50 km of each other in the next 24 hours, and plans the smallest along-track burn that would keep each pair apart. It's a small, simplified version of the screening and maneuver planning that satellite operators do for real.

The planner is rule-based: a brute-force search over a fixed set of burns, with no machine learning.

![Orbit visualization](orbit_plot.png)

## How it works

![Pipeline](pipeline_diagram.png)

1. **Load TLEs.** `satellites.txt` holds about 194 objects from [CelesTrak](https://celestrak.org): crewed stations, CubeSats, the Iridium NEXT constellation, and fragments from the 2009 Iridium 33 / Cosmos 2251 collision.
2. **Propagate.** Skyfield's SGP4 implementation gives each object's position once a minute for 24 hours (1,440 steps).
3. **Screen.** Every pair is checked at every step. Pairs that come within **50 km** are flagged. Docked spacecraft and debris-vs-debris pairs are skipped. Each result also gets a ±2 km-per-object uncertainty range.
4. **Report.** Each flagged pair gets its closest-approach distance and the time it happens.
5. **Plan.** The lower-priority object in each pair is chosen to move, and the planner looks for the cheapest burn that keeps the pair above 50 km.

## Results from one run

| | |
|---|---|
| Objects | 194 |
| Pairs screened | 18,721 |
| Time steps | 1,440 (1 per minute, 24 h) |
| Close approaches under 50 km | 44 |
| Resolved with a maneuver | 42 / 44 |

Example: IRIDIUM 113 and IRIDIUM 133 were predicted to pass **6.5 km** apart. A **2.0 m/s prograde burn, 3 hours before closest approach**, moves that to **67.7 km**.

![Before and after maneuver](maneuver_before_after.png)

Separation of the closest flagged pair over 24 hours, with the 50 km line and the closest approach marked:

![Distance vs time](distance_vs_time.png)

All flagged pairs, closest first:

![Flagged pairs table](flagged_pairs_table.png)

These numbers come from TLEs downloaded in August 2026. SGP4 error grows with TLE age, so treat specific conjunctions from this run as a demonstration of the method, not a forecast. Refresh `satellites.txt` before relying on any particular pair.

## The maneuver planner

For each flagged conjunction:

1. **Pick the mover.** Each object has a priority. Crewed stations rank highest, and anything unlisted defaults to 0. The lower-priority object burns, and on a tie the first object in the pair moves.
2. **Try candidate burns.** Δv of 0.01, 0.05, 0.1, 0.5, 1, 2 and 5 m/s, prograde or retrograde, at 6, 3 or 1 hours before closest approach.
3. **Propagate after the burn.** The post-burn state is propagated with two-body Kepler motion: Newton's method on Kepler's equation, then the f and g functions. I checked this against an RK4 integration, and the two agree to within nanometres.
4. **Subtract a no-burn baseline.** The same Kepler propagation runs again without the burn. The difference between the two is the burn's effect, which gets added to the object's SGP4 path. This keeps the perturbations SGP4 models (like J2) that pure two-body motion ignores.
5. **Choose.** The smallest Δv that keeps the pair at or above 50 km for ±90 minutes around the original closest approach is the recommendation.

Every plan, including the ones with no solution, goes to `avoidance_report.txt`.

## Running it

```bash
python -m venv venv
.\venv\Scripts\Activate      # Windows PowerShell
pip install -r requirements.txt
python main.py
```

The input is `satellites.txt` in standard 3-line TLE format. Swap in any group from [CelesTrak's data groups](https://celestrak.org/NORAD/elements/) to screen a different set.

On Windows, PowerShell may block the activation script. If it does, run `Set-ExecutionPolicy -ExecutionPolicy RemoteSigned -Scope CurrentUser` once.

### Outputs

- `orbit_plot.png`: 3D view. Flagged orbits are coloured, everything else is grey, and red dots mark closest approaches.
- `distance_vs_time.png`: separation over 24 h for the closest pair.
- `maneuver_before_after.png`: separation with and without the planned burn.
- `flagged_pairs_table.png` and `flagged_pairs.csv`: every flagged pair with distance and time.
- `avoidance_report.txt`: the maneuver plan for each conjunction.
- `conjunction_<rank>_<id>_<id>.png`: altitude over time for each of the 10 closest pairs.

Plots are saved, not shown. Set `SHOW_PLOTS = True` at the top of `main.py` to open them in windows too, but the script then stops at each one.

## Bugs worth knowing about

**Duplicate names overwrote each other.** All 28 Iridium 33 fragments are named `IRIDIUM 33 DEB`. Early versions keyed dictionaries on name, so each fragment replaced the previous one without any error. Everything is now keyed on NORAD catalog ID, with a separate lookup for display names. The planner had the same bug when it picked which satellite to move, and got the same fix.

**The first maneuver model ignored gravity.** After a burn it moved the satellite in a straight line along its velocity vector. Within minutes that path leaves orbit, so every miss distance it produced was meaningless. I replaced it with the Kepler propagation and no-burn baseline described above.

**Skyfield needs a concrete list of times.** Passing a generator to `ts.utc()` raises `TypeError: float() argument must be a string or a number, not 'generator'`. The fix is to build a list of datetimes and pass it to `ts.from_datetimes()`.

**Docked spacecraft show up as conjunctions.** The ISS and the vehicles docked to it sit about 0 km apart at every step and flood the results. They're filtered with a hardcoded list of co-located groups.

**Pure-Python pair loops are slow.** 18,721 pairs × 1,440 steps is about 27 million distance calculations. Vectorizing with NumPy computes each pair's full history in one operation and cut the run from minutes to seconds.

## Limitations

- **No collision probability.** Real conjunction assessment uses per-object covariance and computes a probability of collision. This uses a fixed distance threshold and a flat ±2 km margin.
- **1-minute sampling.** Objects on crossing orbits close at several km/s, so the true closest approach can fall between samples and be closer than reported.
- **TLE age isn't accounted for.** Accuracy drops the further you get from the TLE epoch, and the tool doesn't weight results for it.
- **Along-track burns only.** Real operators also use radial and cross-track burns.
- **No third-object check.** A planned burn is checked only against the pair it's meant to separate, not against everything else.
- **Hardcoded docking list.** New docked vehicles have to be added to `DOCKED_GROUPS` by hand.
- **3D plot occlusion.** Matplotlib doesn't hide lines behind the Earth sphere, so some orbits appear to pass through it.

## Next steps

- Replace the distance threshold with collision probability
- Refine the closest-approach time between 1-minute samples
- Check each planned burn against every other object
- Download TLEs automatically and flag stale ones
- Move the threshold and dataset into a config file or a small UI

## Stack

Python, [Skyfield](https://rhodesmill.org/skyfield/) (SGP4), NumPy, Matplotlib. Orbital data from [CelesTrak](https://celestrak.org).
