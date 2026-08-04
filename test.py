from skyfield.api import load

print("Skyfield is working!")

# Load a timescale - this is skyfield's way of handling
# exact dates and times, accounting for tricky things like leap seconds
ts = load.timescale()
now = ts.now()

print("Right now, according to Skyfield, the time is:")
print(now.utc_iso())