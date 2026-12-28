"""Find the border date when perihelion and aphelion moved past the solstices
or equinoxes (--season equinoxes).

For each event the nearer apsis is used: perihelion passed the winter solstice around
1246 CE, the autumn equinox around 4100 BCE and the summer solstice around 9530 BCE.
Seasons are those of the northern hemisphere.

gap = apsis time - solstice (or equinox) time, in days: negative means the apsis comes first.
The border is where the long-term linear trend of the gap crosses zero.
Solstices and equinoxes are apparent (light time, aberration, precession, nutation).
Years are astronomical: 0 = 1 BCE, -1 = 2 BCE, -9000 = 9001 BCE.
Run from this directory: .venv/bin/python apsis_crossings.py [--season equinoxes] [--center Y] [--span N]
"""
import argparse
import os

import erfa
import numpy as np
import spiceypy as spice
from scipy.optimize import brentq

DAY = 86400
J2000 = 2451545.0
MIN_YEAR, MAX_YEAR = -13000, 16900  # inside DE441 coverage
TROPICAL_YEAR = 365.2422
SEARCH_DAYS = 25  # apsis is searched this far either side of the event

BODIES = {'EARTH BARYCENTER': 'Earth-Moon barycenter', 'EARTH': 'Earth itself'}
SEASONS = {'solstices': ('winter solstice', 'summer solstice'),
           'equinoxes': ('autumn equinox', 'spring equinox')}
# Apparent longitude of the Sun, approximate day of year in 2000
EVENTS = {'spring equinox': (0, 79), 'summer solstice': (np.pi / 2, 171),
          'autumn equinox': (np.pi, 265), 'winter solstice': (-np.pi / 2, 354)}
CENTERS = {'solstices': 1246, 'equinoxes': -4100}


def load_kernels():
	spice.furnsh("naif0012.tls")
	if os.path.exists("de441_part-2.bsp"):  # only needed after July 1969
		spice.furnsh("de441_part-2.bsp")
	spice.furnsh("de441.bsp")


# Apparent ecliptic longitude of date: long-term precession (Vondrak et al. 2011,
# valid for +-200,000 years, unlike IAU 2006) + IAU 2000A nutation
def sun_longitude(et):
	days = et / DAY
	pos, _ = spice.spkpos('SUN', et, 'J2000', 'LT+S', 'EARTH')
	x, y, _ = erfa.ltecm(decimal_year(et)) @ pos
	dpsi, _ = erfa.nut06a(J2000, days)
	return np.arctan2(y, x) + dpsi  # radians


# Moment when the apparent longitude reaches 0, 90, 180 or 270 deg
def find_event(year, which):
	target, day = EVENTS[which]
	func = lambda et: (sun_longitude(et) - target + np.pi) % (2 * np.pi) - np.pi
	# Start from the modern date and step closer: season dates drift over millennia
	guess = ((year - 2000) * 365.2425 + day) * DAY
	for _ in range(3):
		guess -= func(guess) / (2 * np.pi) * TROPICAL_YEAR * DAY
	return brentq(func, guess - 5 * DAY, guess + 5 * DAY, xtol=0.01)


def sun_distance(et, body):
	return np.linalg.norm(spice.spkpos(body, et, 'J2000', 'NONE', 'SUN')[0])


# Distance * radial velocity: zero at perihelion and aphelion
def radial_motion(et, body):
	state, _ = spice.spkezr(body, et, 'J2000', 'NONE', 'SUN')
	return state[:3] @ state[3:]


# Perihelion or aphelion near a given time; None if there is none in the window
def find_apsis(near, body, apsis, search_days=SEARCH_DAYS):
	sign = 1 if apsis == 'perihelion' else -1
	grid = near + np.arange(-search_days, search_days + 0.5, 0.5) * DAY
	motion = [sign * radial_motion(t, body) for t in grid]
	# The Moon can in principle create several local extrema: keep the true one
	found = [brentq(radial_motion, grid[i], grid[i + 1], args=(body,), xtol=0.01)
	         for i in range(len(grid) - 1) if motion[i] < 0 <= motion[i + 1]]
	return min(found, key=lambda t: sign * sun_distance(t, body)) if found else None


# Which apsis is nearer to this solstice or equinox, and by how many days (signed)
def nearest_apsis(event):
	gaps = {}
	for apsis in ('perihelion', 'aphelion'):
		et = find_apsis(event, 'EARTH BARYCENTER', apsis, search_days=100)
		if et is not None:
			gaps[apsis] = (et - event) / DAY
	apsis = min(gaps, key=lambda a: abs(gaps[a]))
	return apsis, gaps[apsis]


def decimal_year(et):
	return 2000 + et / (365.25 * DAY)


def format_year(year):
	return f"{year} CE" if year > 0 else f"{1 - year} BCE"


# Calendar year and month, proleptic Julian or Gregorian. SPICE prints only 4-digit
# years, so shift by whole 400-year calendar cycles to near 2000 and add them back.
def format_month(et, calendar):
	cycles = round((decimal_year(et) - 2000) / 400)
	cycle_days = 146100 if calendar == 'JCAL' else 146097
	year, month = spice.timout(et - cycles * cycle_days * DAY, f'YYYY Mon ::TDT ::{calendar}').split()
	return f"{format_year(int(year) + 400 * cycles)} {month}"


# Time (ET) at which the fitted trend crosses zero, nearest to the center
def trend_zero(events, gaps, center, degree):
	x = decimal_year(events) - center
	roots = np.roots(np.polyfit(x, gaps, degree))
	roots = roots[np.abs(roots.imag) < 1e-9].real
	if not len(roots):
		return None
	return (center + roots[np.argmin(np.abs(roots))] - 2000) * 365.25 * DAY


def parse_args():
	parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
	parser.add_argument('--season', choices=SEASONS, default='solstices', help="default: solstices")
	parser.add_argument('--center', type=int, help="central year (default 1246, or -4100 for equinoxes)")
	parser.add_argument('--span', type=int, default=250, help="years either side (default 250)")
	args = parser.parse_args()
	if args.center is None:
		args.center = CENTERS[args.season]
	if args.span < 25:
		parser.error("--span must be at least 25")
	if args.center - args.span < MIN_YEAR or args.center + args.span > MAX_YEAR:
		parser.error(f"years must stay within {MIN_YEAR}-{MAX_YEAR}")
	if args.center + args.span > 1968 and not os.path.exists("de441_part-2.bsp"):
		parser.error("years after 1968 need de441_part-2.bsp")
	return args


def main():
	args = parse_args()
	load_kernels()
	years = np.arange(args.center - args.span, args.center + args.span + 1)
	spans = [s for s in (50, 100, 150) if s < args.span] + [args.span]

	names = SEASONS[args.season]
	apsides = {}
	for which in names:
		apsides[which], gap = nearest_apsis(find_event(args.center, which))
		# The gap grows by roughly 0.017 days a year; leave room for the whole span
		if abs(gap) + 0.02 * args.span > SEARCH_DAYS - 3:
			estimate = round(args.center - gap / 0.0172, -2)
			raise SystemExit(f"No crossing close to {args.center}: {apsides[which]} is {gap:+.0f} days from the "
			                 f"{which}.\nThe nearest crossing is very roughly at --center {estimate:.0f}; "
			                 f"use a --span of at most 500.")

	events = {w: np.array([find_event(y, w) for y in years]) for w in names}
	gaps = {(b, w): np.array([find_apsis(t, b, apsides[w]) - t for t in events[w]]) / DAY
	        for b in BODIES for w in names}

	print(f"Border dates: linear trend over {years[0]} to {years[-1]} "
	      f"({format_year(years[0])} to {format_year(years[-1])}), astronomical years")
	for body, body_name in BODIES.items():
		print(f"\n{body_name}")
		for which in names:
			gap = gaps[body, which]
			print(f"  {apsides[which]} / {which}")
			border = trend_zero(events[which], gap, args.center, 1)
			print(f"    border date: {decimal_year(border):.2f} (about {format_month(border, 'JCAL')} Julian, "
			      f"{format_month(border, 'GCAL')} Gregorian)")

			if not years[0] <= decimal_year(border) <= years[-1]:
				print(f"    WARNING: outside the fitted years, rerun with --center {decimal_year(border):.0f}")

			zeros = []
			for span in spans:
				m = np.abs(years - args.center) <= span
				for degree in (1, 2):
					zero = trend_zero(events[which][m], gap[m], args.center, degree)
					if zero is not None:
						zeros.append(decimal_year(zero))
			print(f"    range over {len(zeros)} fits (spans {', '.join(map(str, spans))}; "
			      f"straight and curved): {min(zeros):.2f} to {max(zeros):.2f}")

			after, before = years[gap > 0], years[gap < 0]
			print(f"    first year apsis follows: {after[0] if len(after) else 'none'}, "
			      f"last year it precedes: {before[-1] if len(before) else 'none'}")

	print(f"\nGaps in days (apsis minus {names[0].split()[1]}; negative = apsis first)")
	heads = [f"{apsides[w][:4]}/{w[:3]}" for w in names]
	print("          barycenter            Earth")
	print("  Year    {}  {}    {}  {}".format(*heads, *heads))
	for i in np.flatnonzero(np.abs(years - args.center) <= 10):
		row = [gaps[b, w][i] for b in BODIES for w in names]
		print("{:6d}    {:+8.2f}  {:+8.2f}    {:+8.2f}  {:+8.2f}".format(years[i], *row))


if __name__ == '__main__':
	main()
