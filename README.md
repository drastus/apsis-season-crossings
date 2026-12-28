# Apsis–season crossings

When did Earth’s perihelion and aphelion move past the solstices and equinoxes?

Perihelion (Earth closest to the Sun) now falls in early January, about two weeks after the winter solstice. It drifts later through the seasons, by about 25 minutes a year at present, and takes roughly 21,000 years to go all the way round. This repository computes the dates when perihelion and aphelion crossed a solstice or equinox, and estimates how certain those dates are.

Seasons are those of the northern hemisphere.

## Results

| Crossing | Perihelion passes | Aphelion passes | Certainty |
|---|---|---|---|
| **9530s BCE** | summer solstice | winter solstice | about 9538–9531 BCE |
| **~4083 BCE** | autumn equinox | spring equinox | 4083 or 4082 BCE |
| **mid-1246 CE** | winter solstice | summer solstice | within a few months |
| **~6430 CE** | spring equinox | autumn equinox | a year or two (rough estimate) |

The next solstice crossing, with the same pairing as in the 9530s BCE, comes around 11,488 CE. It is uncertain by several years (rough estimate).

### What a “crossing” means

There is no single year in which the order switches cleanly:

- The Moon pulls Earth around their common centre of mass, moving individual perihelia by up to a day or two. Around 1246, Earth’s own perihelion first came after the winter solstice in 1173 and last came before it in 1318.
- For the Earth–Moon barycenter, which removes most of that effect, the back-and-forth lasts from a few years to about 20.

The dates above are therefore where the **long-term trend** of the gap (apsis minus solstice or equinox) crosses zero, for the barycenter. Earth’s own trend gives nearly the same dates.

### Why the certainty differs

Earth’s orbit is known very well. The limit is the direction of Earth’s *axis*, which defines the solstices and equinoxes. An error of 1 arcminute shifts a crossing by about a year. The rate of precession depends on the shape of the Earth, which changed as the ice sheets melted and the land rebounded.

The table shows perihelion crossings in astronomical years, as printed by the scripts, with the BCE year in brackets. Astronomical numbering has a year 0 (= 1 BCE), so −4081 is 4082 BCE. Decimals count forward from the start of a year, so −4081.7 falls in the year −4082, which is 4083 BCE.

| Assumption about precession | 9530s BCE | ~4083 BCE |
|---|---|---|
| Vondrák et al. 2011 model | −9530.4 (9532 BCE) | −4081.0 (turn of 4083/4082 BCE) |
| Earth’s shape never changed | −9534.5 (9536 BCE) | −4081.7 (4083 BCE) |
| Today’s steady change, extrapolated | −9532.9 (9534 BCE) | −4081.3 (4083 BCE) |
| 48 simplified ice-age histories | −9536.8 to −9530.0 (9538–9531 BCE) | −4081.5 to −4080.5 (4083–4082 BCE) |

- **9530s BCE:** the largest unknown is how quickly the mantle responded to the melting ice. Fast and slow responses both fit today’s measurements but give dates several years apart.
- **~4083 BCE:** the large ice sheets were nearly gone by then and there is less time for errors to build up. All cases fall in 4083 or 4082 BCE, and the ice-age histories split almost evenly between the two.
- **1246 CE:** fits over different year ranges give 1246.4 to 1246.6. The definition matters at this level: geometric solstices, without aberration and light travel time, give about 1246.1.
- **~6430 and ~11,488 CE:** these use the Vondrák model only. Their uncertainty is a judgement based on the BCE results, not a calculation, and future ice melt adds an unknown.

These ranges show how much the result depends on the assumptions. They are not formal error bars.

## Setup

Tested with Python 3.14 on Linux.

```
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

### Ephemeris files

The scripts need JPL’s DE441 ephemeris, about 3.3 GB in two parts, which is too large to keep in the repository. Download it from [NAIF](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/) into the repository folder:

```
wget https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de441_part-1.bsp
wget https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de441_part-2.bsp
ln -s de441_part-1.bsp de441.bsp
```

The scripts look for part 1 (up to 1969) under the name `de441.bsp`, hence the link. Don’t join the two parts into one file: SPICE would only see the first one.

The leap-second file `naif0012.tls` is included.

## Scripts

Run both from the repository folder.

### `apsis_crossings.py`

Finds the crossing near a given year. It takes a few seconds.

```
.venv/bin/python apsis_crossings.py                                    # 1246 CE
.venv/bin/python apsis_crossings.py --center -9530                     # 9530s BCE
.venv/bin/python apsis_crossings.py --season equinoxes                 # ~4083 BCE
.venv/bin/python apsis_crossings.py --season equinoxes --center 6430   # ~6430 CE
.venv/bin/python apsis_crossings.py --center 11488                     # ~11,488 CE
```

- `--season`: `solstices` (default) or `equinoxes`.
- `--center`: central year, in astronomical numbering (0 = 1 BCE, −4081 = 4082 BCE).
- `--span`: years either side of the centre, default 250.

The whole range must lie within −13000 to 16900. If there is no crossing nearby, the script suggests a year to try.

How it works:

1. For each year it finds the moment the Sun’s apparent longitude reaches 0°, 90°, 180° or 270°.
2. It finds the perihelion or aphelion within 25 days of that moment, where the distance to the Sun stops changing, for both Earth and the Earth–Moon barycenter.
3. It fits a straight line to the yearly gaps. The border date is where the line crosses zero. Other spans and curved fits show how stable that date is.

### `precession_integration.py`

Tests how much the BCE dates depend on the precession model. It takes about a minute and uses up to 8 processor cores.

```
.venv/bin/python precession_integration.py                      # 9530s BCE
.venv/bin/python precession_integration.py --season equinoxes   # ~4083 BCE
```

How it works:

1. It steps Earth’s axis back from the year 2000 under the pull of the Sun and Moon on the equatorial bulge.
2. The strength of the effect is calibrated on the known precession of 1600–2000. It agrees with the IERS value to about 2 parts per million.
3. It repeats this for a constant shape, a steady change, and 48 ice-age histories chosen to match today’s rate of change.
4. For each case it recomputes the border date.

The ice-age model is simplified, and its ice-volume curve only approximates the shape of published sea-level curves. It is not taken from a specific dataset.

## Data and models

- **Positions of the Sun, Earth and Moon:** JPL [DE441](https://ssd.jpl.nasa.gov/planets/eph_export.html), read with NAIF’s SPICE toolkit through [SpiceyPy](https://github.com/AndrewAnnex/SpiceyPy).
- **Long-term precession:** [Vondrák, Capitaine & Wallace 2011](https://www.aanda.org/10.1051/0004-6361/201117274), through [PyERFA](https://github.com/liberfa/pyerfa).
- **Nutation and modern precession:** IAU 2000A (adjusted to IAU 2006) and IAU 2006, also through PyERFA.
- **Earth’s dynamical ellipticity:** IERS Conventions 2010.

For a detailed treatment of how ice ages change Earth’s shape and precession, see [Farhat, Laskar & Boué 2021](https://arxiv.org/abs/2103.14682).
