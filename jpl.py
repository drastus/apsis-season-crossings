import numpy as np
import erfa
import spiceypy as spice
from datetime import datetime
from scipy.optimize import brentq, minimize_scalar

# Load kernels
spice.furnsh("naif0012.tls")  # leapseconds
spice.furnsh("de441.bsp")     # DE441 planetary ephemeris
spice.furnsh("pck00010.tpc")


def earth_sun_distance(et):
	state, _ = spice.spkezr('EARTH', et, 'J2000', 'NONE', 'SUN')
	pos = state[:3]
	return np.linalg.norm(pos)

# Search perihelion within a year
def find_perihelion(et1, et2):
	result = minimize_scalar(earth_sun_distance, bounds=(et1, et2), method='bounded')
	return result.x, earth_sun_distance(result.x)

# Example: check each year between 1240 and 1250
from datetime import datetime

perihelions = []
for year in range(1240, 1251):
	jdn1 = spice.str2et(f"01 Jan {year}")  # Beginning of year
	jdn2 = spice.str2et(f"31 Dec {year}") # End of year
	et_min, dist = find_perihelion(jdn1, jdn2)
	jd = spice.unitim(et_min, 'ET', 'JED')
	perihelions.append((year, jd, dist))

# Print results
for year, jd, dist in perihelions:
	print(f"Year {year}: perihelion at JDN {jd:.6f}, distance = {dist:.6f} km")



J2000 = 2451545.0

# Apparent Sun position (light time + aberration), J2000 axes
def sun_position(et):
	pos, _ = spice.spkpos('SUN', et, 'J2000', 'LT+S', 'EARTH')
	return pos

# Apparent ecliptic longitude of date: IAU 2006 precession + IAU 2000A nutation
def sun_longitude(et):
	days = et / 86400
	x, y, z = erfa.ecm06(J2000, days) @ sun_position(et)
	dpsi, _ = erfa.nut06a(J2000, days)
	return np.arctan2(y, x) + dpsi  # radians

# Apparent declination relative to the true equator of date
def sun_declination(et):
	x, y, z = erfa.pnm06a(J2000, et / 86400) @ sun_position(et)
	return np.degrees(np.arctan2(z, np.hypot(x, y)))

# Solstice = apparent longitude reaches 90 deg (summer) or 270 deg (winter)
def find_solstice(year, which):
	if which == 'summer':
		target, guess = np.pi / 2, spice.str2et(f"JUN 21, {year}")
	else:
		target, guess = -np.pi / 2, spice.str2et(f"DEC 21, {year}")
	func = lambda et: (sun_longitude(et) - target + np.pi) % (2 * np.pi) - np.pi
	return brentq(func, guess - 5 * 86400, guess + 5 * 86400, xtol=0.01)

# Delta T = TT - UT in seconds (Espenak & Meeus polynomial, years 500-1600)
def delta_t(year):
	if not 500 <= year <= 1600:
		raise ValueError("delta_t is only valid for years 500-1600")
	u = (year - 1000) / 100
	return np.polyval([0.0083572073, -0.005050998, -0.8503463, 0.319781,
	                   71.23472, -556.01, 1574.2], u)

# Julian calendar date strings in TT and UT
def format_tt(et):
	return spice.timout(et, 'YYYY Mon DD HR:MN:SC ::TDT ::JCAL ::RND')

def format_ut(et):
	year = 2000 + et / (365.25 * 86400)
	return spice.timout(et - delta_t(year), 'YYYY Mon DD HR:MN ::TDT ::JCAL ::RND')

# Summer and winter solstice for each year
print("\nSolstices (Julian calendar; UT is approximate, limited by Delta T)")
for year in range(1240, 1251):
	for which in ('summer', 'winter'):
		et = find_solstice(year, which)
		jd = spice.unitim(et, 'ET', 'JDTDT')
		print(f"Year {year} {which}: {format_tt(et)} TT, {format_ut(et)} UT, "
		      f"JD(TT) {jd:.5f}, decl {sun_declination(et):.4f}°")

# Winter solstice 1240 in detail: hourly declination around it
et = find_solstice(1240, 'winter')
print(f"\nWinter Solstice (1240 CE, Julian calendar): {format_tt(et)} TT, {format_ut(et)} UT")
print("Declination values around the solstice:")
for hour in range(-12, 13):
	t = et + hour * 3600
	print(f"{format_tt(t)} TT: {sun_declination(t):.6f} degrees")
