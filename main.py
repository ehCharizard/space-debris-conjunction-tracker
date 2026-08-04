from skyfield.api import load, EarthSatellite
import itertools
from datetime import timedelta
import matplotlib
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

def is_debris(name):
    return "DEB" in name.upper()

satellites = []
ts = load.timescale()

for i in range(0, len(lines), 3):
    name = lines[i]
    line1 = lines[i + 1]
    line2 = lines[i + 2]
    
    sat = EarthSatellite(line1, line2, name, ts)
    norad_id = sat.model.satnum  # unique catalog number, never repeats
    satellites.append((norad_id, name, sat))

# Lookup table so we can still print/display readable names later
id_to_name = {norad_id: name for norad_id, name, sat in satellites}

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
    positions_over_time[norad_id] = list(zip(x, y, z))

print("Done calculating positions over time.")
first_id = satellites[0][0]
print(f"Example - {id_to_name[first_id]} at step 0:", positions_over_time[first_id][0])
print(f"Example - {id_to_name[first_id]} at step 100:", positions_over_time[first_id][100])

print()
print("Scanning all satellite pairs across all time steps")


pair_distances = {}

for (id1, pos_list1), (id2, pos_list2) in itertools.combinations(positions_over_time.items(), 2):
    distances = []
    for (x1, y1, z1), (x2, y2, z2) in zip(pos_list1, pos_list2):
        d = ((x1 - x2)**2 + (y1 - y2)**2 + (z1 - z2)**2) ** 0.5
        distances.append(d)
    pair_distances[(id1, id2)] = distances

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

    closest = min(distances)
    if closest < thkm:
        
        step_index = distances.index(closest)
        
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


#----------------------------------------------------------------
print()
print("Building 3D plot...")

fig = plt.figure(figsize=(12, 10))
ax = fig.add_subplot(111, projection='3d')
ax.set_box_aspect([1, 1, 1])


EARTH_RADIUS_KM = 6371
u = np.linspace(0, 2 * np.pi, 30)
v = np.linspace(0, np.pi, 30)
earth_x = EARTH_RADIUS_KM * np.outer(np.cos(u), np.sin(v))
earth_y = EARTH_RADIUS_KM * np.outer(np.sin(u), np.sin(v))
earth_z = EARTH_RADIUS_KM * np.outer(np.ones(np.size(u)), np.cos(v))
ax.plot_surface(earth_x, earth_y, earth_z, color='#6db0f4', alpha=0.3)



flagged_ids = set()
for id1, id2, name1, name2, closest, tca_time in close_approaches:
    flagged_ids.add(id1)
    flagged_ids.add(id2)


flagged_names_for_color = sorted(set(id_to_name[i] for i in flagged_ids))
colors = plt.cm.tab10(np.linspace(0, 1, len(flagged_names_for_color)))
color_map = dict(zip(flagged_names_for_color, colors))


for norad_id, pos_list in positions_over_time.items():
    if norad_id not in flagged_ids:
        continue

    name = id_to_name[norad_id]
    xs = [p[0] for p in pos_list]
    ys = [p[1] for p in pos_list]
    zs = [p[2] for p in pos_list]

    ax.plot(xs, ys, zs, color=color_map[name], linewidth=0.8, label=name)


ax.set_xlabel('X (km)')
ax.set_ylabel('Y (km)')
ax.set_zlabel('Z (km)')
ax.set_title('Satellite Orbits — Colored Lines = Satellites in a Flagged Close Approach')
ax.legend(loc='upper left', fontsize=8)
ax.view_init(elev=20, azim=45)  # a cleaner default camera angle

plt.tight_layout()
all_coords = []
for pos_list in positions_over_time.values():
    for (x, y, z) in pos_list:
        all_coords.append(x)
        all_coords.append(y)
        all_coords.append(z)

max_range = max(abs(min(all_coords)), abs(max(all_coords)))

ax.set_xlim(-max_range, max_range)
ax.set_ylim(-max_range, max_range)
ax.set_zlim(-max_range, max_range)
plt.savefig('orbit_plot.png', dpi=150)
print("Saved plot as orbit_plot.png")
plt.show()
#----------------------------------------------------------------
print()
print("Building individual path plots for the top conjunctions...")

TOP_N = 10
top_pairs = close_approaches[:TOP_N]

hours = [i / 60 for i in range(num_steps)]
EARTH_RADIUS_KM = 6371

for idx, (id1, id2, name1, name2, closest, tca_time) in enumerate(top_pairs, start=1):
    pos1 = positions_over_time[id1]  # list of (x,y,z) for satellite 1
    pos2 = positions_over_time[id2]  # list of (x,y,z) for satellite 2

    # Altitude = distance from Earth's center, minus Earth's radius
    alt1 = [ (x**2 + y**2 + z**2) ** 0.5 - EARTH_RADIUS_KM for (x, y, z) in pos1 ]
    alt2 = [ (x**2 + y**2 + z**2) ** 0.5 - EARTH_RADIUS_KM for (x, y, z) in pos2 ]

    distances = pair_distances[(id1, id2)]
    step_index = int(np.argmin(distances)) if hasattr(distances, "shape") else distances.index(closest)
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

    filename = f'conjunction_{idx}_{name1}_{name2}.png'.replace(" ", "_").replace("/", "-")
    plt.savefig(filename, dpi=150)
    print(f"Saved {filename}")
