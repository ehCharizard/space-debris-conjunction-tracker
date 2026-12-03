"""
Autonomous Orbital Traffic Controller
Author: Neil Saxena

Pipeline:
  1. Load TLE data (satellites.txt)
  2. Propagate every object each minute for 24 hours (SGP4 via Skyfield)
  3. Screen every pair for distances under THRESHOLD (default 50 km)
  4. Report closest approach distance + time (with a +/- uncertainty margin)
  5. Plan an avoidance maneuver for each flagged pair (lowest-priority satellite moves)
  6. Save plots, a results table and a text report
"""

# ----------------------------------------------------------------------
# SETTINGS
# ----------------------------------------------------------------------
SHOW_PLOTS = False   # True = open plot windows (slow, blocks the script). False = only save PNGs.

import matplotlib
if not SHOW_PLOTS:
    matplotlib.use("Agg")   # draw straight to files, no window

from skyfield.api import load, EarthSatellite
import itertools
import csv
from datetime import timedelta
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
import numpy as np


with open("satellites.txt", "r") as f:
    lines = f.readlines()

lines = [line.strip() for line in lines if line.strip() != ""]

DOCKED_GROUPS = [
    ["ISS (ZARYA)", "POISK", "ISS (NAUKA)", "CREW DRAGON 12",
     "PROGRESS-MS 33", "CYGNUS NG-24", "PROGRESS-MS 34"],
    ["CSS (TIANHE)", "CSS (WENTIAN)", "CSS (MENGTIAN)",
     "TIANZHOU-10", "SHENZHOU-23 (SZ-23)"],
]


def is_docked_pair(name1, name2):
    for group in DOCKED_GROUPS:
        if name1 in group and name2 in group:
            return True
    return False


SATELLITE_PRIORITY = {
    "ISS (ZARYA)": 10,
    "POISK": 10,
    "ISS (NAUKA)": 10,
    "CREW DRAGON 12": 10,
    "CSS (TIANHE)": 9,
    "CSS (WENTIAN)": 9,
    "CSS (MENGTIAN)": 9,
}


def get_priority(name):
    return SATELLITE_PRIORITY.get(name, 0)


def is_debris(name):
    return "DEB" in name.upper()


# ----------------------------------------------------------------------
# MANEUVER PHYSICS
# ----------------------------------------------------------------------
MU_EARTH = 398600.4418  # km^3/s^2, Earth's gravitational parameter


def simulate_maneuver(sat, maneuver_time, delta_v_ms, direction, ts):
    """Position at burn time, and the velocity AFTER an along-track burn."""
    geocentric = sat.at(maneuver_time)
    position_km = geocentric.position.km
    velocity_km_s = geocentric.velocity.km_per_s

    speed = np.linalg.norm(velocity_km_s)
    prograde_unit = velocity_km_s / speed

    delta_v_km_s = delta_v_ms / 1000

    if direction == 'retrograde':
        delta_v_km_s = -delta_v_km_s

    new_velocity_km_s = velocity_km_s + (prograde_unit * delta_v_km_s)

    return position_km, new_velocity_km_s


def kepler_propagate(r0, v0, dt_seconds):
    """
    Two-body (Kepler) propagation of a state (r0, v0) forward by each time in dt_seconds.
    Uses the f and g functions with the change in eccentric anomaly (dE),
    solved with Newton's method.  Returns an (N, 3) array of positions in km.
    Valid for elliptical orbits (all Earth satellites).
    """
    r0 = np.asarray(r0, dtype=float)
    v0 = np.asarray(v0, dtype=float)
    dt = np.asarray(dt_seconds, dtype=float)

    r0_mag = np.linalg.norm(r0)
    a = 1.0 / (2.0 / r0_mag - np.dot(v0, v0) / MU_EARTH)   # semi-major axis
    n = np.sqrt(MU_EARTH / a**3)                           # mean motion
    sigma0 = np.dot(r0, v0) / np.sqrt(MU_EARTH)

    # Solve  n*dt = dE + (sigma0/sqrt(a))*(1-cos dE) - (1 - r0/a)*sin dE   for dE
    dE = n * dt
    for _ in range(30):
        f_val = dE + (sigma0 / np.sqrt(a)) * (1 - np.cos(dE)) - (1 - r0_mag / a) * np.sin(dE) - n * dt
        f_der = 1 + (sigma0 / np.sqrt(a)) * np.sin(dE) - (1 - r0_mag / a) * np.cos(dE)
        step = f_val / f_der
        dE = dE - step
        if np.max(np.abs(step)) < 1e-12:
            break

    f = 1 - (a / r0_mag) * (1 - np.cos(dE))
    g = dt + (np.sin(dE) - dE) / n

    return f[:, None] * r0[None, :] + g[:, None] * v0[None, :]


def propagate_after_maneuver(position_km, velocity_km_s, time_after_maneuver_list):
    """
    Where the satellite is after the burn, using real two-body orbital motion
    (replaces the old straight-line drift, which ignored gravity).
    """
    return kepler_propagate(position_km, velocity_km_s, time_after_maneuver_list)


# ----------------------------------------------------------------------
# LOAD DATA
# ----------------------------------------------------------------------
satellites = []
ts = load.timescale()

for i in range(0, len(lines), 3):
    name = lines[i]
    line1 = lines[i + 1]
    line2 = lines[i + 2]

    sat = EarthSatellite(line1, line2, name, ts)
    norad_id = sat.model.satnum  # unique catalog number, never repeats
    satellites.append((norad_id, name, sat))

# Lookup tables: readable names, and satellite objects, both keyed by NORAD ID
id_to_name = {norad_id: name for norad_id, name, sat in satellites}
satellites_by_id = {norad_id: sat for norad_id, name, sat in satellites}

print(f"Loaded {len(satellites)} satellites:")
for norad_id, name, sat in satellites:
    print(f" - {name} (ID {norad_id})")

#-----------------------------------
# OLD - single instant position check (Step 8/9), kept for reference
#now = ts.now()
#positions = {}
#for sat in satellites:
#    gc = sat.at(now)
#    x, y, z = gc.position.km
#    positions[sat.name] = (x, y, z)

#print()
#print("current positions of all satellites: ")
#for name, (x, y, z) in positions.items():
#    print(f" {name}: x={x:.1f}, y={y:.1f}, z={z:.1f}")
#----------------------------------------------------------
# OLD - single-instant pairwise distance check (Step 10), kept for reference
#print()
#print("distances between every pair of satellites (km)")\

#for (n1, p1), (n2, p2) in itertools.combinations(positions.items(), 2):
#    x1, y1, z1 = p1
#    x2, y2, z2 = p2

#    distance = ((x1 - x2)**2 + (y1 - y2)**2 + (z1 - z2)**2) ** 0.5
#    print(f" {n1} <-> {n2}: {distance:.1f} km")

#----------------------------------------------------------------------

start_time = ts.now()
num_steps = 24 * 60
datetime_list = [
    start_time.utc_datetime() + timedelta(minutes=i)
    for i in range(num_steps)
]
time_list = ts.from_datetimes(datetime_list)

print(f"Calculating positions at {num_steps} time steps over 24 hours")


positions_over_time = {}

for norad_id, name, sat in satellites:
    geocentric = sat.at(time_list)
    x, y, z = geocentric.position.km
    positions_over_time[norad_id] = np.column_stack((x, y, z))   # shape (num_steps, 3)

print("Done calculating positions over time.")
first_id = satellites[0][0]
print(f"Example - {id_to_name[first_id]} at step 0:", positions_over_time[first_id][0])
print(f"Example - {id_to_name[first_id]} at step 100:", positions_over_time[first_id][100])

print()
print("Scanning all satellite pairs across all time steps")


# Vectorised: one NumPy operation gives a pair's whole 1,440-point distance history
# (the old per-point Python loop is kept below for reference)
pair_distances = {}

for (id1, pos1), (id2, pos2) in itertools.combinations(positions_over_time.items(), 2):
    pair_distances[(id1, id2)] = np.linalg.norm(pos1 - pos2, axis=1)

# OLD - pure-Python version (very slow at ~194 objects), kept for reference
#for (id1, pos_list1), (id2, pos_list2) in itertools.combinations(positions_over_time.items(), 2):
#    distances = []
#    for (x1, y1, z1), (x2, y2, z2) in zip(pos_list1, pos_list2):
#        d = ((x1 - x2)**2 + (y1 - y2)**2 + (z1 - z2)**2) ** 0.5
#        distances.append(d)
#    pair_distances[(id1, id2)] = distances

print(f"Finished. Calculated distances for {len(pair_distances)} pairs, "
      f"each across {num_steps} time steps.")


sample_pair = list(pair_distances.keys())[0]
sample_distances = pair_distances[sample_pair]
print(f"Example - {id_to_name[sample_pair[0]]} vs {id_to_name[sample_pair[1]]}:")
print(f"  Closest approach over 24h: {min(sample_distances):.1f} km")


thkm = 50

print()
print(f"Checking for close approaches under {thkm} km ")


close_approaches = []

for (id1, id2), distances in pair_distances.items():
    name1 = id_to_name[id1]
    name2 = id_to_name[id2]

    if is_docked_pair(name1, name2):
        continue

    if is_debris(name1) and is_debris(name2):
        continue

    closest = float(np.min(distances))
    if closest < thkm:

        step_index = int(np.argmin(distances))

        tca_time = time_list[step_index].utc_iso()
        close_approaches.append((id1, id2, name1, name2, closest, tca_time))

close_approaches.sort(key=lambda item: item[4])

print(f"Found {len(close_approaches)} close approaches under {thkm} km:")
for id1, id2, name1, name2, closest, tca_time in close_approaches:
    print(f"  {name1}  <->  {name2}")
    print(f"      Closest approach: {closest:.2f} km  at  {tca_time}")


ukm = 2.0

print()
print(f"Re-checking close approaches with a +/-{ukm} km uncertainty margin per satellite")

for id1, id2, name1, name2, closest, tca_time in close_approaches:
    worst_case = closest - (2 * ukm)
    best_case = closest + (2 * ukm)

    print(f"  {name1}  <->  {name2}")
    print(f"      Predicted: {closest:.2f} km  |  "
          f"Realistic range: {worst_case:.2f} km to {best_case:.2f} km")


# ----------------------------------------------------------------------
# RESULTS TABLE (CSV + image)
# ----------------------------------------------------------------------
with open("flagged_pairs.csv", "w", newline="", encoding="utf-8") as f:
    writer = csv.writer(f)
    writer.writerow(["Object A", "NORAD A", "Object B", "NORAD B",
                     "Closest approach (km)", "Time of closest approach (UTC)"])
    for id1, id2, name1, name2, closest, tca_time in close_approaches:
        writer.writerow([name1, id1, name2, id2, f"{closest:.2f}", tca_time])
print("Saved flagged_pairs.csv")

TABLE_ROWS = 15
if close_approaches:
    shown = close_approaches[:TABLE_ROWS]
    cell_text = []
    for rank, (id1, id2, name1, name2, closest, tca_time) in enumerate(shown, start=1):
        cell_text.append([
            str(rank), f"{name1} ({id1})", f"{name2} ({id2})",
            f"{closest:.2f}", tca_time.replace("T", " ").replace("Z", ""),
        ])

    fig_t, ax_t = plt.subplots(figsize=(13, 0.5 + 0.42 * (len(cell_text) + 1)))
    ax_t.axis('off')
    table = ax_t.table(
        cellText=cell_text,
        colLabels=["#", "Object A", "Object B", "Closest approach (km)", "Time (UTC)"],
        colWidths=[0.04, 0.27, 0.27, 0.17, 0.25],
        loc='center', cellLoc='left',
    )
    table.auto_set_font_size(False)
    table.set_fontsize(9)
    table.scale(1, 1.5)
    for (row, col), cell in table.get_celld().items():
        if row == 0:
            cell.set_facecolor('#1f3b5c')
            cell.set_text_props(color='white', fontweight='bold')
        elif row % 2 == 0:
            cell.set_facecolor('#eef3f8')
    ax_t.set_title(f"Flagged conjunctions under {thkm} km (closest {len(shown)} of {len(close_approaches)})",
                   fontsize=12, fontweight='bold')
    plt.tight_layout()
    plt.savefig('flagged_pairs_table.png', dpi=170, bbox_inches='tight', facecolor='white')
    plt.close(fig_t)
    print("Saved flagged_pairs_table.png")


# ----------------------------------------------------------------------
# AVOIDANCE MANEUVER PLANNER
# ----------------------------------------------------------------------
print()
print("Planning avoidance maneuvers for flagged conjunctions...")

# Candidate maneuvers to test
DELTA_V_OPTIONS_MS = [0.01, 0.05, 0.1, 0.5, 1.0, 2.0, 5.0]  # meters per second, smallest tried first
BURN_LEAD_TIMES_HOURS = [6, 3, 1]  # how long before closest approach to perform the burn
DIRECTIONS = ['prograde', 'retrograde']
EVAL_WINDOW_MIN = 90   # judge the miss distance from 90 min before to 90 min after the original TCA (~1 orbit)

avoidance_plans = []

for id1, id2, name1, name2, closest, tca_time in close_approaches:
    # Decide who moves: lower priority satellite moves. If tied, default to satellite 1.
    p1, p2 = get_priority(name1), get_priority(name2)
    if p1 <= p2:
        mover_name, mover_id = name1, id1
        other_name, other_id = name2, id2
    else:
        mover_name, mover_id = name2, id2
        other_name, other_id = name1, id1

    mover_sat = satellites_by_id[mover_id]

    # Find WHICH time step this conjunction's closest approach happens at
    tca_index = int(np.argmin(pair_distances[(id1, id2)]))

    eval_start = max(0, tca_index - EVAL_WINDOW_MIN)
    eval_end = min(num_steps, tca_index + EVAL_WINDOW_MIN + 1)

    best_option = None

    for lead_hours in BURN_LEAD_TIMES_HOURS:
        burn_index = tca_index - (lead_hours * 60)
        if burn_index < 0:
            continue  # can't burn before "now"

        maneuver_time = time_list[burn_index]

        # Judge the new path only from the burn onwards, up to the evaluation window end
        window_start = max(burn_index, eval_start)
        window_end = eval_end
        seconds_list = np.array([(step - burn_index) * 60 for step in range(window_start, window_end)], dtype=float)

        # Satellite state at the moment of the burn, and the NO-BURN baseline path
        position_km, unburned_velocity = simulate_maneuver(mover_sat, maneuver_time, 0.0, 'prograde', ts)
        baseline_kepler = propagate_after_maneuver(position_km, unburned_velocity, seconds_list)

        # The mover's real (SGP4) path in the window, and the other object's path
        mover_sgp4 = positions_over_time[mover_id][window_start:window_end]
        other_positions = positions_over_time[other_id][window_start:window_end]

        for direction in DIRECTIONS:
            for dv in DELTA_V_OPTIONS_MS:
                _, new_velocity = simulate_maneuver(mover_sat, maneuver_time, dv, direction, ts)
                burned_kepler = propagate_after_maneuver(position_km, new_velocity, seconds_list)

                # Effect of the burn = (burned path - unburned path), both in the same two-body model.
                # Adding it to the SGP4 path keeps real-world effects (like Earth's bulge) in the baseline.
                new_positions = mover_sgp4 + (burned_kepler - baseline_kepler)

                dist_after = np.linalg.norm(new_positions - other_positions, axis=1)
                min_dist_after = float(np.min(dist_after))

                if min_dist_after >= thkm:
                    # This maneuver works - keep it only if it's the cheapest (smallest dv) found so far
                    if best_option is None or dv < best_option['delta_v']:
                        best_option = {
                            'delta_v': dv,
                            'direction': direction,
                            'lead_hours': lead_hours,
                            'new_min_distance': min_dist_after,
                            'burn_index': burn_index,
                            'window_start': window_start,
                            'window_end': window_end,
                            'dist_after': dist_after,
                            'dist_before': np.linalg.norm(mover_sgp4 - other_positions, axis=1),
                        }

    avoidance_plans.append({
        'mover': mover_name,
        'other': other_name,
        'original_closest': closest,
        'tca_time': tca_time,
        'tca_index': tca_index,
        'solution': best_option,
    })

report_lines = []
report_lines.append("=" * 70)
report_lines.append("AVOIDANCE PLAN REPORT")
report_lines.append("=" * 70)

for plan in avoidance_plans:
    report_lines.append("")
    report_lines.append(f"CONJUNCTION: {plan['mover']}  <->  {plan['other']}")
    report_lines.append(f"  Predicted closest approach: {plan['original_closest']:.2f} km at {plan['tca_time']}")

    solution = plan['solution']
    if solution is None:
        report_lines.append(f"  WARNING: NO SAFE MANEUVER FOUND within tested options for {plan['mover']}.")
        report_lines.append(f"     Recommend: widen search range or reassign mover satellite.")
    else:
        report_lines.append(f"  RECOMMENDED MANEUVER for {plan['mover']}:")
        report_lines.append(f"     Burn: {solution['delta_v']} m/s, {solution['direction']}")
        report_lines.append(f"     Timing: {solution['lead_hours']} hours before closest approach")
        report_lines.append(f"     Resulting miss distance: {solution['new_min_distance']:.2f} km "
                            f"(threshold: {thkm} km)")

viable = sum(1 for p in avoidance_plans if p['solution'] is not None)
report_lines.append("")
report_lines.append("=" * 70)
report_lines.append(f"Summary: {viable} / {len(avoidance_plans)} conjunctions have a viable avoidance maneuver.")
report_lines.append("=" * 70)

print()
print("\n".join(report_lines))
with open("avoidance_report.txt", "w", encoding="utf-8") as f:
    f.write("\n".join(report_lines))
print("Saved avoidance_report.txt")
print(f"Generated avoidance plans for {len(avoidance_plans)} conjunctions.")


# ----------------------------------------------------------------------
# PLOT: BEFORE / AFTER MANEUVER
# ----------------------------------------------------------------------
example_plan = next((p for p in avoidance_plans if p['solution'] is not None), None)
if example_plan is not None:
    sol = example_plan['solution']
    minutes_axis = (np.arange(sol['window_start'], sol['window_end']) - example_plan['tca_index'])

    # Zoom to +/-3 minutes around the original closest approach, where the difference shows
    zoom = np.abs(minutes_axis) <= 3
    before_min = float(np.min(sol['dist_before']))
    after_min = float(np.min(sol['dist_after']))

    fig_m, ax_m = plt.subplots(figsize=(10, 5))
    ax_m.plot(minutes_axis[zoom], sol['dist_before'][zoom], color='#d62728', linewidth=2,
              marker='o', markersize=4, label=f'Without maneuver (closest {before_min:.1f} km)')
    ax_m.plot(minutes_axis[zoom], sol['dist_after'][zoom], color='#2ca02c', linewidth=2,
              marker='o', markersize=4,
              label=f"With {sol['delta_v']} m/s {sol['direction']} burn, {sol['lead_hours']} h earlier (closest {after_min:.1f} km)")
    ax_m.axhline(thkm, color='black', linestyle='--', linewidth=1.2, label=f'{thkm} km threshold')
    ax_m.set_ylim(0, max(float(np.max(sol['dist_before'][zoom])), float(np.max(sol['dist_after'][zoom]))) * 1.05)
    ax_m.set_xlabel('Minutes from original closest approach')
    ax_m.set_ylabel('Separation (km)')
    ax_m.set_title(f"Avoidance maneuver: {example_plan['mover']} vs {example_plan['other']}")
    ax_m.legend(loc='upper center', fontsize=9)
    ax_m.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig('maneuver_before_after.png', dpi=170)
    plt.close(fig_m)
    print("Saved maneuver_before_after.png")
else:
    print("No viable maneuver found, so no before/after plot was made.")


# ----------------------------------------------------------------------
# PLOT: DISTANCE VS TIME FOR THE CLOSEST FLAGGED PAIR
# ----------------------------------------------------------------------
if close_approaches:
    id1, id2, name1, name2, closest, tca_time = close_approaches[0]
    distances = pair_distances[(id1, id2)]
    hours_axis = np.arange(num_steps) / 60
    tca_idx = int(np.argmin(distances))

    fig_d, ax_d = plt.subplots(figsize=(10, 5))
    ax_d.plot(hours_axis, distances, color='#1f77b4', linewidth=1.6, label='Separation')
    ax_d.axhline(thkm, color='red', linestyle='--', linewidth=1.4, label=f'{thkm} km threshold')
    ax_d.scatter([hours_axis[tca_idx]], [distances[tca_idx]], color='orange', edgecolor='black',
                 s=110, zorder=5, label=f'Closest approach: {closest:.1f} km')
    ax_d.annotate(f'{closest:.1f} km\n{tca_time.replace("T", " ").replace("Z", " UTC")}',
                  xy=(hours_axis[tca_idx], distances[tca_idx]),
                  xytext=(15, 30), textcoords='offset points', fontsize=9,
                  arrowprops=dict(arrowstyle='->'))
    ax_d.set_yscale('log')
    ax_d.set_xlabel('Hours from now')
    ax_d.set_ylabel('Distance between objects (km, log scale)')
    ax_d.set_title(f'{name1}  vs  {name2}: distance over 24 hours')
    ax_d.legend(loc='best', fontsize=9)
    ax_d.grid(alpha=0.3, which='both')
    plt.tight_layout()
    plt.savefig('distance_vs_time.png', dpi=170)
    plt.close(fig_d)
    print("Saved distance_vs_time.png")


# ----------------------------------------------------------------------
# 3D PLOT: flagged orbits coloured, everything else grey
# ----------------------------------------------------------------------
print()
print("Building 3D plot...")

flagged_ids = set()
for id1, id2, name1, name2, closest, tca_time in close_approaches:
    flagged_ids.add(id1)
    flagged_ids.add(id2)

EARTH_RADIUS_KM = 6371

# Zoom: just beyond the highest flagged orbit (or 9000 km if nothing is flagged)
if flagged_ids:
    max_flagged_radius = max(np.max(np.linalg.norm(positions_over_time[i], axis=1)) for i in flagged_ids)
    axis_limit = max_flagged_radius * 1.05
else:
    axis_limit = 9000

fig = plt.figure(figsize=(10, 10))
ax = fig.add_subplot(111, projection='3d')
ax.set_box_aspect([1, 1, 1])

u = np.linspace(0, 2 * np.pi, 40)
v = np.linspace(0, np.pi, 40)
earth_x = EARTH_RADIUS_KM * np.outer(np.cos(u), np.sin(v))
earth_y = EARTH_RADIUS_KM * np.outer(np.sin(u), np.sin(v))
earth_z = EARTH_RADIUS_KM * np.outer(np.ones(np.size(u)), np.cos(v))
ax.plot_surface(earth_x, earth_y, earth_z, color='#6db0f4', alpha=0.35, linewidth=0)


def clipped(pos):
    """Hide points outside the zoomed view so far-away orbits don't spill out of the plot."""
    p = pos.copy()
    p[np.any(np.abs(p) > axis_limit, axis=1)] = np.nan
    return p


# 1) grey: every object that was NOT flagged
for norad_id, pos in positions_over_time.items():
    if norad_id in flagged_ids:
        continue
    p = clipped(pos)
    ax.plot(p[:, 0], p[:, 1], p[:, 2], color='#9a9a9a', linewidth=0.4, alpha=0.35)

# 2) colour: flagged objects only (each flagged object gets its own colour)
flagged_list = sorted(flagged_ids)
colors = plt.cm.tab10(np.linspace(0, 1, 10))
for k, norad_id in enumerate(flagged_list):
    p = clipped(positions_over_time[norad_id])
    ax.plot(p[:, 0], p[:, 1], p[:, 2], color=colors[k % 10], linewidth=1.4)

# 3) red dots where each flagged pair actually comes closest
for id1, id2, name1, name2, closest, tca_time in close_approaches:
    k = int(np.argmin(pair_distances[(id1, id2)]))
    mid = (positions_over_time[id1][k] + positions_over_time[id2][k]) / 2
    if np.all(np.abs(mid) <= axis_limit):
        ax.scatter([mid[0]], [mid[1]], [mid[2]], color='red', s=22, depthshade=False)

ax.set_xlim(-axis_limit, axis_limit)
ax.set_ylim(-axis_limit, axis_limit)
ax.set_zlim(-axis_limit, axis_limit)
ax.set_xticks([]); ax.set_yticks([]); ax.set_zticks([])
ax.set_title(f'{len(close_approaches)} close approaches under {thkm} km in 24 h '
             f'(flagged orbits coloured, all others grey)', fontsize=11)
ax.view_init(elev=20, azim=45)

plt.tight_layout()
plt.savefig('orbit_plot.png', dpi=170)
print("Saved plot as orbit_plot.png")
if SHOW_PLOTS:
    plt.show()
plt.close(fig)


# ----------------------------------------------------------------------
# INDIVIDUAL ALTITUDE PLOTS FOR THE TOP CONJUNCTIONS
# ----------------------------------------------------------------------
print()
print("Building individual path plots for the top conjunctions...")

TOP_N = 10
top_pairs = close_approaches[:TOP_N]

hours = [i / 60 for i in range(num_steps)]

for idx, (id1, id2, name1, name2, closest, tca_time) in enumerate(top_pairs, start=1):
    pos1 = positions_over_time[id1]
    pos2 = positions_over_time[id2]

    # Altitude = distance from Earth's center, minus Earth's radius
    alt1 = np.linalg.norm(pos1, axis=1) - EARTH_RADIUS_KM
    alt2 = np.linalg.norm(pos2, axis=1) - EARTH_RADIUS_KM

    step_index = int(np.argmin(pair_distances[(id1, id2)]))
    closest_hour = hours[step_index]

    fig_i, ax_i = plt.subplots(figsize=(10, 5))

    ax_i.plot(hours, alt1, color='#1f77b4', linewidth=1.8, label=name1)
    ax_i.plot(hours, alt2, color='#2ca02c', linewidth=1.8, label=name2)

    # Mark the moment of closest 3D approach on BOTH paths
    ax_i.scatter([closest_hour], [alt1[step_index]], color='orange', s=80, zorder=5)
    ax_i.scatter([closest_hour], [alt2[step_index]], color='orange', s=80, zorder=5,
                 label=f'Closest approach: {closest:.2f} km\nat {tca_time}')

    ax_i.set_xlabel('Hours from now')
    ax_i.set_ylabel('Altitude above Earth (km)')
    ax_i.set_title(f'{name1}  vs  {name2}')
    ax_i.legend(loc='best', fontsize=8)
    ax_i.grid(alpha=0.3)

    plt.tight_layout()

    # NORAD IDs in the filename keep same-named debris fragments from overwriting each other
    filename = f'conjunction_{idx}_{id1}_{id2}.png'
    plt.savefig(filename, dpi=150)
    plt.close(fig_i)
    print(f"Saved {filename}")

print()
print("All done.")
