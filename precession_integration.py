"""Date BCE apsis / solstice or equinox crossings with an integrated precession.

Instead of a published precession model, Earth's spin axis is integrated back from
J2000 under the pull of the Sun and Moon (positions from DE441) on the equatorial
bulge. The bulge is allowed to change with simplified ice-age histories, which gives
a range for the border date.

  axis motion:  ds/dt = 3 H/w * (T s) x s + geodesic precession
  T = sum over Sun, Moon of GM * u u^T / r^3 (u = unit vector from Earth)

The strength H is calibrated on the modern (IAU 2006) precession over 1600-2000.
Run from this directory: .venv/bin/python precession_integration.py [--season equinoxes]
"""
import argparse
import os
from concurrent.futures import ProcessPoolExecutor
from itertools import product

import erfa
import numpy as np
import spiceypy as spice

import apsis_crossings as aps

DAY = 86400
YEAR = 365.25 * DAY
ARCSEC = np.pi / 648000
GM = {'SUN': 132712440041.279, 'MOON': 4902.800118}  # km^3/s^2, DE440/DE441
OMEGA = 7.292115e-5         # rad/s
H_REF = 0.0032737949        # dynamical ellipticity, IERS Conventions 2010
GEODESIC = 1.9199 * ARCSEC / (100 * YEAR)  # rad/s, about the ecliptic pole
J2 = 1.0826e-3

CENTERS = {'solstices': -9530, 'equinoxes': -4100}
SPAN = 250
SAMPLE = 2 * DAY            # torque sampling
BLOCK = 8                   # samples averaged per integration step
STEP = SAMPLE * BLOCK


# --- Torque tensor, averaged over blocks going back from J2000 ---

def torque_chunk(bounds):
	aps.load_kernels()
	first, last = bounds
	out = np.zeros((last - first, 3, 3))
	for n in range(first, last):
		pos = []
		for i in range(BLOCK):
			et = -(n * BLOCK + i + 0.5) * SAMPLE
			for body, gm in GM.items():
				p = spice.spkpos(body, et, 'J2000', 'NONE', 'EARTH')[0]
				pos.append(p * np.sqrt(gm) / (p @ p) ** 1.25)
		pos = np.array(pos)
		out[n - first] = pos.T @ pos / BLOCK
	spice.kclear()
	return out


def torque_tensors(blocks):
	workers = max(1, min(8, (os.cpu_count() or 2) - 2))
	edges = np.linspace(0, blocks, workers * 4 + 1).astype(int)
	with ProcessPoolExecutor(workers) as pool:
		return np.concatenate(list(pool.map(torque_chunk, zip(edges[:-1], edges[1:]))))


# --- Spin axis integration (midpoint rule), several histories at once ---

def cross(a, b):
	return np.stack([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]])


# h: strengths, array (blocks, histories). Returns the axis at every block edge.
def integrate(tensors, h, step=STEP):
	count = h.shape[1]
	geodesic = GEODESIC * np.repeat(erfa.ltpecl(2000.0)[:, None], count, axis=1)
	s = np.repeat(erfa.pnm06a(aps.J2000, 0.0)[2][:, None], count, axis=1)
	axis = np.empty((len(tensors) + 1, 3, count))
	axis[0] = s
	factor = 3 * h / OMEGA
	for n, tensor in enumerate(tensors):
		rate = factor[n] * cross(tensor @ s, s) + cross(geodesic, s)
		mid = s - rate * step / 2
		rate = factor[n] * cross(tensor @ mid, mid) + cross(geodesic, mid)
		s = s - rate * step
		s /= np.sqrt((s * s).sum(axis=0))
		axis[n + 1] = s
	return axis


def axis_at(axis, et, step=STEP):
	x = -np.asarray(et) / step
	n = np.floor(x).astype(int)
	f = (x - n).reshape(-1, *[1] * (axis.ndim - 1))
	return axis[n] * (1 - f) + axis[n + 1] * f


# --- Shape of the Earth in the past ---

# Ice volume in excess of today, 1 = glacial maximum: approximate shape of
# published sea-level curves, thousands of years before 2000
ICE_AGE = np.array([0, 4, 6, 7, 8, 9, 10, 11, 11.5, 12.5, 14, 14.7, 16.5, 19, 21, 26, 30, 35, 60, 70, 80, 100, 110, 122])
ICE = np.array([0, .01, .03, .06, .12, .22, .32, .42, .46, .52, .62, .75, .87, .96, 1, 1, .75, .65, .6, .65, .35, .35, .4, 0])
ELASTIC = 0.69              # 1 + k2' (elastic load response, degree 2)
GRID = np.arange(0, 122001, 20.0)  # years before 2000


# J2 change relative to today: ice load minus delayed (viscous) response of the mantle
def j2_history(tau, amplitude, residual, shift):
	load = np.interp(GRID - shift, ICE_AGE * 1000, ICE)
	viscous = np.zeros_like(load)
	decay = np.exp(-20.0 / tau)
	for i in range(len(GRID) - 2, -1, -1):
		viscous[i] = viscous[i + 1] * decay + (1 - decay) * (load[i] + load[i + 1]) / 2
	change = -amplitude * (ELASTIC * load - (ELASTIC - residual) * viscous)
	return change - change[0], (change[0] - change[1]) / 20  # history, today's rate per year


# Response times that reproduce today's observed J2 rate (usually a fast and a slow one)
def fit_tau(rate, *params):
	taus = np.geomspace(300, 60000, 70)
	miss = np.array([j2_history(t, *params)[1] - rate for t in taus])
	return [np.exp(np.interp(0, sorted(miss[i:i + 2]), np.log(taus[i:i + 2])[np.argsort(miss[i:i + 2])]))
	        for i in range(len(taus) - 1) if miss[i] * miss[i + 1] < 0]


def ice_histories():
	result = []
	for amplitude, residual, shift, rate in product((4.5e-6, 5.5e-6), (0.02, 0.06), (-500, 0, 500), (-3e-11, -4.5e-11)):
		for tau in fit_tau(rate, amplitude, residual, shift):
			result.append((tau, j2_history(tau, amplitude, residual, shift)[0] / J2))
	return result


# --- Precession angle and border date ---

def equinox(pole, ecliptic):
	v = np.cross(pole, ecliptic)
	return v / np.linalg.norm(v, axis=-1, keepdims=True)


# Mean ecliptic pole around the crossing from the DE441 orbit of the Earth-Moon barycenter
def ecliptic_fit(center, span):
	t = np.arange((center - span - 5 - 2000) * YEAR, (center + span + 5 - 2000) * YEAR, 20 * DAY)
	states = np.array([spice.spkezr('EARTH BARYCENTER', x, 'J2000', 'NONE', 'SUN')[0] for x in t])
	h = np.cross(states[:, :3], states[:, 3:])
	h /= np.linalg.norm(h, axis=1)[:, None]
	x = t / YEAR + 2000 - center
	coef = np.polyfit(x, h, 2)
	return lambda et: np.stack([np.polyval(coef[:, i], np.asarray(et) / YEAR + 2000 - center) for i in range(3)], axis=-1)


class Border:
	def __init__(self, event, center, span=SPAN):
		self.target = aps.EVENTS[event][0]
		years = np.arange(center - span, center + span + 1)
		self.center = center
		self.start = np.array([aps.find_event(y, event) for y in years])
		self.name, _ = aps.nearest_apsis(aps.find_event(center, event))
		self.apsis = np.array([aps.find_apsis(t, 'EARTH BARYCENTER', self.name) for t in self.start])
		self.reference = aps.decimal_year(aps.trend_zero(self.start, self.apsis - self.start, center, 1))

	# pole, ecliptic: functions of ET giving unit vectors
	def solve(self, pole, ecliptic):
		et = self.start.copy()
		for _ in range(3):  # Newton steps to the apparent longitude of the event
			lon = [self.longitude(et + d, pole, ecliptic) for d in (0, DAY)]
			wrap = lambda a: (a + np.pi) % (2 * np.pi) - np.pi
			et -= wrap(lon[0] - self.target) / wrap(lon[1] - lon[0]) * DAY
		return aps.decimal_year(aps.trend_zero(et, self.apsis - et, self.center, 1))

	@staticmethod
	def longitude(et, pole, ecliptic):
		pos = np.array([spice.spkpos('SUN', t, 'J2000', 'LT+S', 'EARTH')[0] for t in et])
		k = ecliptic(et)
		x = equinox(pole(et), k)
		return np.arctan2((np.cross(k, x) * pos).sum(1), (x * pos).sum(1))


# Precession (arcsec) of the axis from J2000, measured along the J2000 ecliptic
def precession_angle(pole):
	k = erfa.ltpecl(2000.0)
	x = equinox(erfa.ltpequ(2000.0), k)
	v = equinox(np.asarray(pole), k)
	return -np.unwrap(np.arctan2(v @ np.cross(k, x), v @ x)) / ARCSEC


def calibrate(tensors):
	n = int(400 * YEAR / STEP)
	years = np.arange(n) * STEP / YEAR
	linear = 1 + 2.77e-8 * years  # J2 rate assumed in IAU 2006
	trial = H_REF * np.array([0.999, 1.001])
	axis = integrate(tensors[:n], linear[:, None] * trial)
	et = -np.arange(0, n, 4) * STEP
	true = precession_angle([erfa.pnm06a(aps.J2000, t / DAY)[2] for t in et])
	slope = [np.polyfit(et, precession_angle(axis[:n:4, :, i]) - true, 1)[0] for i in range(2)]
	return np.interp(0, *zip(*sorted(zip(slope, trial))))


def main():
	parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
	parser.add_argument('--season', choices=aps.SEASONS, default='solstices')
	season = parser.parse_args().season
	center = CENTERS[season]
	aps.load_kernels()
	blocks = int((2000 - (center - SPAN - 5)) * YEAR / STEP) + 2
	tensors = torque_tensors(blocks)
	h0 = calibrate(tensors)
	print(f"Calibrated H = {h0:.7f} (IERS value {H_REF:.7f}, difference {(h0 / H_REF - 1) * 1e6:+.0f} ppm)")

	back = (np.arange(blocks) + 0.5) * STEP / YEAR
	ice = ice_histories()
	shapes = [np.zeros(blocks), 2.77e-8 * back] + [np.interp(back, GRID, d) for _, d in ice]
	axis = integrate(tensors, h0 * (1 + np.array(shapes).T))

	print("\nPrecession since J2000, arcsec, minus the Vondrak 2011 model")
	print("  Year   constant shape   steady J2 drift   IAU 2006")
	for year in [y for y in (1000, 0, -2000, -4000, -6000, -8000) if y > center] + [center]:
		# average over 18.6 years to remove nutation
		t = (year - 2000 + np.linspace(-9.3, 9.3, 187)) * YEAR
		p = axis_at(axis, t)
		model = precession_angle([erfa.ltpequ(2000 + x / YEAR) for x in t])
		iau = precession_angle([erfa.pmat06(aps.J2000, x / DAY)[2] for x in t])
		turn = lambda a: np.mean((a - model + 648000) % 1296000 - 648000)
		print(f"{year:6d}   {turn(precession_angle(p[:, :, 0])):14.1f}   {turn(precession_angle(p[:, :, 1])):15.1f}   {turn(iau):8.1f}")

	orbit = ecliptic_fit(center, SPAN)
	vondrak = lambda et: np.array([erfa.ltpecl(2000 + t / YEAR) for t in et])
	pole = lambda i: lambda et: axis_at(axis[:, :, i], et)
	label = lambda y: f"{y:.2f} ({aps.format_year(int(np.floor(y)))})"
	taus = np.array([t for t, _ in ice])
	for event in aps.SEASONS[season]:
		border = Border(event, center)
		print(f"\nBorder date, {border.name} / {event} (astronomical year)")
		print(f"  Vondrak 2011 model:           {label(border.reference)}")
		print(f"  integrated, constant shape:   {label(border.solve(pole(0), orbit))}"
		      f", with Vondrak's ecliptic: {border.solve(pole(0), vondrak):.2f}")
		print(f"  integrated, steady J2 drift:  {label(border.solve(pole(1), orbit))}")
		dates = np.array([border.solve(pole(i + 2), orbit) for i in range(len(ice))])
		print(f"  integrated, {len(ice)} ice-age histories: {label(dates.min())} to {label(dates.max())}")
		for name, m in (("fast mantle response", taus < 5000), ("slow mantle response", taus >= 5000)):
			if m.any():
				print(f"    {name} ({taus[m].min():.0f}-{taus[m].max():.0f} yr, {m.sum()} cases): "
				      f"{dates[m].min():.2f} to {dates[m].max():.2f}")

if __name__ == '__main__':
	main()
