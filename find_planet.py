# -*- coding: utf-8 -*-
"""
FINDING A PLANET BY THE DIMMING OF ITS STAR
===========================================

What this program does
  1. Downloads ten days of brightness measurements of one star, made by NASA's Kepler telescope.
  2. Searches for repeated dips without being told where they are (box search).
  3. Fits the shape of the dip and measures the size and the orbit of the object.
  4. Looks for signs of a false alarm: unequal dips, a mistimed fifth dip, light from the object itself.
  5. Weighs the object with public speed measurements of the star (Keck telescope).
  6. Hides fake planets in the real data, to learn which sizes this method would miss.

How to use it
  pip install -r requirements.txt
  python find_planet.py             steps 1 to 5
  python find_planet.py --quick     steps 1 and 2 only
  python find_planet.py --limits    step 6
  python make_figures.py            draws the charts
"""
import argparse
import json
import math
import os
import sys
import urllib.request

try:
    import numpy as np
    from astropy.io import fits
    from scipy.ndimage import median_filter
    from scipy.optimize import minimize
except ImportError as missing:
    sys.exit("A library is missing (%s).\nWindows:      py -m pip install -r requirements.txt\n"
             "Mac or Linux: python3 -m pip install -r requirements.txt\nThen run the program again." % missing.name)

for stream in (sys.stdout, sys.stderr):
    if hasattr(stream, "reconfigure"):
        stream.reconfigure(errors="replace")

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
OUT = os.path.join(HERE, "results")

# ----------------------------------------------------------------------------
# 1. DATA
# ----------------------------------------------------------------------------
# NASA Kepler, star KIC 10666592 (HAT-P-7), quarter 0, one measurement per minute, data release 25.
# The file is the one published by NASA; this copy is kept on GitHub by the Astropy project.
NAME = "kplr010666592-2009131110544_slc.fits"
URL = "https://raw.githubusercontent.com/astropy/astropy-data/gh-pages/timeseries/" + NAME

# Speed of the star along the line of sight, Keck/HIRES: Pal et al. 2008, arXiv:0803.0746, table 1.
# Columns: time (BJD - 2454000), speed (m/s), uncertainty (m/s)
SPEEDS = np.array([[336.73958, 124.40, 1.63], [336.85366, 73.33, 1.48], [337.76211, -223.89, 1.60],
                   [338.77439, 166.71, 1.39], [338.85455, 144.67, 1.42], [339.89886, -241.02, 1.46],
                   [343.83180, -145.42, 1.66], [344.98804, 101.05, 1.91]])
KEPLER_ZERO = 2454833.0      # Kepler times are BJD - 2454833

# The star. Mass and radius: Christensen-Dalsgaard et al. 2010 (vibrations of the star seen by Kepler).
STAR = {"mass": (1.520, 0.036), "radius": (1.991, 0.018), "teff": 6440.0}   # Sun = 1; temperature in kelvin

G, M_SUN, R_SUN = 6.6743e-11, 1.98841e30, 6.957e8
R_EARTH, M_JUP, R_JUP, AU = 6.3781e6, 1.89813e27, 7.1492e7, 1.495978707e11
DAY = 86400.0


def download():
    os.makedirs(DATA, exist_ok=True)
    path = os.path.join(DATA, NAME)
    if not os.path.exists(path):
        print("  downloading", NAME, "(1.5 MB) ...")
        try:
            urllib.request.urlretrieve(URL, path + ".part")
            os.replace(path + ".part", path)
        except Exception as error:
            hint = ("\nOn a Mac, open the Python folder in Applications and run 'Install Certificates.command'."
                    if "CERTIFICATE" in str(error).upper() else "\nYour network may be blocking GitHub: try another one.")
            sys.exit("Could not download the data (%s).%s\nOr download it by hand from %s\nand save it as %s"
                     % (error, hint, URL, path))
    return path


def read_star(column="PDCSAP_FLUX"):
    """Time (days) and brightness (1 = the usual level). Drops the measurements that NASA flagged as bad."""
    with fits.open(download()) as h:
        d = h[1].data
        t, f = np.array(d["TIME"], float), np.array(d[column], float)
        good = np.isfinite(t) & np.isfinite(f) & (d["SAP_QUALITY"] == 0)
        total = len(t)
    return t[good], f[good] / np.median(f[good]), total


# ----------------------------------------------------------------------------
# 2. THE BLIND SEARCH
#    Fold the data at thousands of trial periods; at each one, slide a box and
#    ask how much darker the star is inside it. A real orbit lines up all the dips.
# ----------------------------------------------------------------------------
def group(t, f, minutes=5.0):
    """Averages of a few minutes: same information, fewer points."""
    k = np.floor((t - t[0]) / (minutes / 1440)).astype(int)
    n = np.bincount(k)
    s = n > 0
    return np.bincount(k, t)[s] / n[s], np.bincount(k, f)[s] / n[s]


def flatten(t, f, window=1.0):
    """Divide by the median of the surrounding day: removes slow changes and keeps short dips."""
    step = np.median(np.diff(t))
    grid = np.arange(t[0], t[-1] + step, step)
    smooth = median_filter(np.interp(grid, t, f), size=int(window / step) | 1, mode="nearest")
    return f / np.interp(t, grid, smooth) - 1


PERIODS = 1 / np.linspace(1 / 5.0, 1 / 0.6, 6000)      # trial periods, in days
HOURS = np.array([1.5, 2.5, 4.0, 6.0])                 # trial durations of the dip


def box_search(t, y, periods=PERIODS, bins=240):
    """Signal strength (depth / its uncertainty) of the best box at each period."""
    sigma = 1.4826 * np.median(np.abs(y - np.median(y)))
    y = y - np.median(y)
    middle_time = (t[0] + t[-1]) / 2
    x = t - middle_time
    best = np.zeros((len(periods), 4))
    for i, p in enumerate(periods):
        k = ((x % p) / p * bins).astype(int) % bins
        n = np.bincount(k, minlength=bins).astype(float)
        s = np.bincount(k, y, minlength=bins)
        n, s = np.r_[0, np.cumsum(np.r_[n, n])], np.r_[0, np.cumsum(np.r_[s, s])]
        for h in HOURS:
            w = max(1, int(round(h / 24 / p * bins)))
            if w > bins // 3:
                continue
            inside = n[w:w + bins] - n[:bins]
            total = s[w:w + bins] - s[:bins]
            with np.errstate(divide="ignore", invalid="ignore"):
                strength = np.where(inside > 3, -total / np.sqrt(inside) / sigma, 0)
            j = int(np.argmax(strength))
            if strength[j] > best[i, 0]:
                best[i] = strength[j], middle_time + (j + w / 2) / bins * p, h, -total[j] / inside[j]
    return best       # strength, time of one dip near the middle of the data, duration (hours), depth


# ----------------------------------------------------------------------------
# 3. THE SHAPE OF THE DIP
#    A dark disk (the planet) crosses a bright disk (the star). The edge of the
#    star is darker than its center, and that rounds the bottom of the dip.
# ----------------------------------------------------------------------------
NODES, WEIGHTS = np.polynomial.legendre.leggauss(48)


def covered_light(z, k, u1, u2):
    """Fraction of starlight hidden when a disk of radius k is at a distance z from the center of the star."""
    z = np.atleast_1d(np.abs(z)).astype(float)
    out = np.zeros_like(z)
    m = z < 1 + k
    zz = np.maximum(z[m], 1e-9)[:, None]
    lo, hi = np.maximum(zz - k, 0), np.minimum(zz + k, 1)          # rings of the star touched by the planet
    angle = np.pi / 2 * NODES
    r = (lo + hi) / 2 + (hi - lo) / 2 * np.sin(angle)
    dr = (hi - lo) / 2 * np.cos(angle) * np.pi / 2 * WEIGHTS
    arc = np.arccos(np.clip((zz ** 2 + r ** 2 - k ** 2) / (2 * zz * r), -1, 1))   # half of the ring that is covered
    mu = np.sqrt(np.maximum(1 - r ** 2, 0))
    light = 1 - u1 * (1 - mu) - u2 * (1 - mu) ** 2
    out[m] = (light * 2 * r * arc * dr).sum(axis=1) / (np.pi * (1 - u1 / 3 - u2 / 6))
    # when the planet covers the very center, add the small full disk of radius k - z
    c = m & (z < k)
    if c.any():
        rr = (k - z[c])[:, None] * (NODES + 1) / 2
        mu = np.sqrt(1 - rr ** 2)
        extra = ((1 - u1 * (1 - mu) - u2 * (1 - mu) ** 2) * 2 * np.pi * rr * WEIGHTS * (k - z[c])[:, None] / 2).sum(axis=1)
        zc = z[c][:, None]
        lo, hi = k - zc, np.minimum(zc + k, 1)
        r = (lo + hi) / 2 + (hi - lo) / 2 * np.sin(angle)
        dr = (hi - lo) / 2 * np.cos(angle) * np.pi / 2 * WEIGHTS
        arc = np.arccos(np.clip((zc ** 2 + r ** 2 - k ** 2) / np.maximum(2 * zc * r, 1e-12), -1, 1))
        mu = np.sqrt(np.maximum(1 - r ** 2, 0))
        ring = ((1 - u1 * (1 - mu) - u2 * (1 - mu) ** 2) * 2 * r * arc * dr).sum(axis=1)
        out[c] = (extra + ring) / (np.pi * (1 - u1 / 3 - u2 / 6))
    return out


def separation(t, t0, period, a, b):
    """Distance between the centers of the planet and the star, in stellar radii, and whether it is in front."""
    phase = 2 * np.pi * (t - t0) / period
    return np.sqrt(a ** 2 * np.sin(phase) ** 2 + b ** 2 * np.cos(phase) ** 2), np.cos(phase) > 0


def orbit_size(period, duration, b):
    """a/R of a circular orbit whose planet center spends 'duration' days in front of the star."""
    return math.sqrt(b ** 2 + (1 - b ** 2) / math.sin(math.pi * duration / period) ** 2)


def dip(t, p):
    """Brightness predicted by the model. p = t0, period, k, duration, b, u1+u2, u1-u2."""
    t0, period, k, duration, b, us, ud = p
    z, front = separation(t, t0, period, orbit_size(period, duration, b), b)
    grid = np.linspace(0, 1 + k, 500)
    return 1 - np.where(front, np.interp(z, grid, covered_light(grid, k, (us + ud) / 2, (us - ud) / 2), right=0), 0)


def windows(t, t0, period, half=0.30, complete=True):
    """Lists of points around each dip. Only the dips with data on both sides, if 'complete'."""
    out = []
    for n in range(int(np.floor((t[0] - t0) / period)), int(np.ceil((t[-1] - t0) / period)) + 1):
        c = t0 + n * period
        s = np.abs(t - c) < half
        if s.sum() > 100 and (not complete or (t[0] < c - 0.15 and t[-1] > c + 0.15)):
            out.append(np.where(s)[0])
    return out


def level_and_compare(t, f, model, parts):
    """In each window, adjust a straight line (the star's own drift) and return the differences."""
    left = []
    for s in parts:
        x = t[s] - t[s].mean()
        A = np.c_[model[s], model[s] * x]
        left.append(f[s] - A @ np.linalg.lstsq(A, f[s], rcond=None)[0])
    return left


LOW = np.array([0, 0.5, 0.0, 0.02, 0.0, 0.0, -1.0])
HIGH = np.array([1e9, 10, 0.3, 0.5, 0.95, 1.0, 1.0])


def misfit(p, t, f, parts, sigma):
    if np.any(p < LOW) or np.any(p > HIGH) or p[5] + p[6] < 0:
        return 1e12
    return sum(float(r @ r) for r in level_and_compare(t, f, dip(t, p), parts)) / sigma ** 2


def best_shape(t, f, start, parts, sigma):
    size = np.array([1e-3, 1e-4, 1e-3, 3e-3, 0.1, 0.05, 0.1])
    p = np.array(start, float)
    for _ in range(4):
        simplex = np.vstack([p] + [p + size * np.eye(7)[i] for i in range(7)])
        r = minimize(misfit, p, args=(t, f, parts, sigma), method="Nelder-Mead",
                     options=dict(initial_simplex=simplex, xatol=1e-8, fatol=1e-4, maxiter=4000))
        p = r.x
    return p, r.fun


def correlated_noise(left, minutes=(10, 20, 30)):
    """Neighboring errors can be alike. Returns how much larger the real uncertainty is (1 = independent errors)."""
    worst = 1.0
    white = np.std(np.concatenate(left))
    for m in minutes:
        means = np.concatenate([r[:len(r) // m * m].reshape(-1, m).mean(axis=1) for r in left])
        worst = max(worst, np.std(means) / (white / math.sqrt(m)))
    return worst


def mcmc(cost, p0, spread, steps, seed=1, chains=4):
    """Markov chain (Metropolis): visits each combination of values as often as the data support it."""
    rng = np.random.default_rng(seed)

    def walk(p, n, L):
        q, path, yes = cost(p), np.empty((n, len(p))), 0
        for i in range(n):
            new = p + L @ rng.standard_normal(len(p))
            qn = cost(new)
            if math.log(rng.random()) < (q - qn) / 2:
                p, q, yes = new, qn, yes + 1
            path[i] = p
        return path, yes / n

    p, L = np.array(p0, float), np.diag(spread) * 0.3
    for n in (2000, 3000, 4000):                    # learns the size and direction of good steps
        path, _ = walk(p, n, L)
        p = path[-1]
        L = np.linalg.cholesky(np.cov(path[n // 3:].T) + np.diag(np.array(spread) ** 2 * 1e-8)) * 2.38 / math.sqrt(len(p))
    out = []
    for c in range(chains):
        path, rate = walk(path[rng.integers(n // 2, n)], steps, L)
        out.append(path)
        print("  chain %d of %d done (acceptance %.0f%%)" % (c + 1, chains, 100 * rate), flush=True)
    x = np.array(out)
    within, between = x.var(axis=1, ddof=1).mean(axis=0), x.mean(axis=1).var(axis=0, ddof=1)
    return x.reshape(-1, x.shape[-1]), np.sqrt((steps - 1) / steps + between / within)


# ----------------------------------------------------------------------------
# 4. FALSE ALARMS, AND LIGHT FROM THE PLANET ITSELF
# ----------------------------------------------------------------------------
def depth_of_each(t, f, p, sigma):
    """Fit k alone in each complete dip. Two stars eclipsing each other often give alternating depths."""
    out = []
    for s in windows(t, p[0], p[1]):
        ks = p[2] + np.linspace(-0.002, 0.002, 21)
        q = [misfit(np.r_[p[:2], k, p[3:]], t, f, [s], sigma) for k in ks]
        c = np.polyfit(ks - p[2], q, 2)
        out.append((p[2] - c[1] / (2 * c[0]), 1 / math.sqrt(c[0])))
    return np.array(out)


def fifth_dip(t, f, p, sigma):
    """The fifth dip is cut by the end of the data, so it was left out of the fit. Does it come on time?"""
    s = windows(t, p[0], p[1], complete=False)[-1]
    shifts = np.linspace(-6, 6, 49) / 1440
    q = [misfit(np.r_[p[0] + d, p[1:]], t, f, [s], sigma) for d in shifts]
    i = int(np.clip(np.argmin(q), 3, 45))
    c = np.polyfit(shifts[i - 3:i + 4], q[i - 3:i + 4], 2)
    return -c[1] / (2 * c[0]) * 1440, 1 / math.sqrt(c[0]) * 1440


def hidden_planet(t, f, p):
    """Half an orbit later the planet goes behind the star and its own light disappears. Returns the drop."""
    t0, period, k, duration, b = p[:5]
    a = orbit_size(period, duration, b)
    z, front = separation(t, t0, period, a, b)
    grid = np.linspace(0, 1 + k, 400)
    hidden = np.where(~front, np.interp(z, grid, covered_light(grid, k, 0, 0) / k ** 2, right=0), 0)
    depths, stack = [], []
    for s in windows(t, t0 + period / 2, period, half=0.25):
        x = t[s] - t[s].mean()
        A = np.c_[np.ones_like(x), x, -hidden[s]]
        c = np.linalg.lstsq(A, f[s], rcond=None)[0]
        depths.append(c[2])
        when = (t[s] - t0) % period - period / 2
        stack.append(np.c_[when, f[s] - A[:, :2] @ c[:2]])
    return np.array(depths), np.vstack(stack), hidden


# ----------------------------------------------------------------------------
# 5. THE SCALE: THE SPEED OF THE STAR GIVES THE MASS
# ----------------------------------------------------------------------------
def weigh(t0, period, star_mass):
    """The planet pulls the star back and forth. K is the size of that swing, in m/s."""
    when = SPEEDS[:, 0] + 2454000.0 - KEPLER_ZERO
    phase = 2 * np.pi * (when - t0) / period
    A = np.c_[-np.sin(phase), np.ones(len(when))]
    extra = 0.0                                     # extra scatter from the star itself, raised until chi2 = points - 2
    for _ in range(200):
        w = 1 / (SPEEDS[:, 2] ** 2 + extra ** 2)
        cov = np.linalg.inv(A.T @ (A * w[:, None]))
        c = cov @ (A.T @ (w * SPEEDS[:, 1]))
        if np.sum(w * (SPEEDS[:, 1] - A @ c) ** 2) <= len(when) - 2:
            break
        extra += 0.1
    return c[0], math.sqrt(cov[0, 0]), c[1], extra, phase, SPEEDS[:, 1] - A @ c


def planet_mass(K, period, star_mass, inclination):
    """Kepler's third law plus the balance of momentum between star and planet. Result in kg."""
    M = star_mass * M_SUN
    m = 0.0
    for _ in range(50):
        m = K / math.sin(inclination) * (period * DAY / (2 * math.pi * G)) ** (1 / 3) * (M + m) ** (2 / 3)
    return m


# ----------------------------------------------------------------------------
# 6. LIMITS: WHICH PLANETS WOULD THIS METHOD MISS?
# ----------------------------------------------------------------------------
def limits(t, f, p, eclipse, trials=40, seed=5):
    """Remove the planet, hide fake ones of known size in the same data, and count how many the search finds."""
    rng = np.random.default_rng(seed)
    _, _, hidden = hidden_planet(t, f, p)
    clean = f / dip(t, p) / (1 - eclipse * hidden)
    tb, _ = group(t, f)
    search = 1 / np.linspace(1 / 5.0, 1 / 0.6, 2500)

    # the alarm level: shuffle quarter-day blocks of the real noise and see how strong a signal chance can make
    y = flatten(tb, group(t, clean)[1])
    block = int(0.25 * 288)
    chance = []
    for _ in range(300):
        pieces = [y[i:i + block] for i in range(0, len(y), block)]
        order = rng.permutation(len(pieces))
        z = np.concatenate([pieces[i] for i in order])
        chance.append(box_search(tb, z, search)[:, 0].max())
    alarm = np.percentile(chance, 99)
    print("  alarm level (1%% of shuffled data go above it): %.1f" % alarm, flush=True)

    sizes = np.array([1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0])               # Earth radii
    ranges = [(0.7, 1.5), (1.5, 2.5), (2.5, 3.5), (3.5, 4.7)]           # days
    radius = STAR["radius"][0] * R_SUN / R_EARTH
    density = orbit_size(p[1], p[3], p[4]) ** 3 / p[1] ** 2
    found = np.zeros((len(sizes), len(ranges)))
    for i, size in enumerate(sizes):
        for j, (lo, hi) in enumerate(ranges):
            for _ in range(trials):
                period, b = rng.uniform(lo, hi), rng.uniform(0, 0.9)
                t0 = t[0] + rng.uniform(0, period)
                a = (density * period ** 2) ** (1 / 3)
                z, front = separation(t, t0, period, a, b)
                k = size / radius
                hide = np.where(front, covered_light(z, k, (p[5] + p[6]) / 2, (p[5] - p[6]) / 2), 0)
                r = box_search(tb, flatten(tb, group(t, clean * (1 - hide))[1]), search)
                w = int(np.argmax(r[:, 0]))
                # found = above the alarm level, with the right period (or half, or double) and at the right time
                match = [x for x in (1, 0.5, 2) if abs(search[w] / period / x - 1) < 0.01]
                cycle = period * min(match[0], 1) if match else period
                off = abs((r[w, 1] - t0 + cycle / 2) % cycle - cycle / 2)
                found[i, j] += bool(match) and r[w, 0] > alarm and off < 0.12
            print("  %.1f Earth radii, %.1f to %.1f days: found %d of %d" % (size, lo, hi, found[i, j], trials), flush=True)
    return sizes, ranges, found / trials, alarm, np.array(chance)


# ----------------------------------------------------------------------------
# MAIN PROGRAM
# ----------------------------------------------------------------------------
def middle(x):
    lo, mid, hi = np.percentile(x, [16, 50, 84])
    return float(mid), float((hi - lo) / 2)


def main():
    arg = argparse.ArgumentParser(description="Find a planet by the dimming of its star")
    arg.add_argument("--quick", action="store_true", help="blind search only")
    arg.add_argument("--limits", action="store_true", help="hide fake planets in the data")
    arg.add_argument("--steps", type=int, default=15000, help="steps of each MCMC chain")
    op = arg.parse_args()
    os.makedirs(OUT, exist_ok=True)
    summary = os.path.join(OUT, "summary.json")

    print("1) Reading the data")
    t, f, total = read_star()
    print("   %d good measurements out of %d, in %.2f days" % (len(t), total, t[-1] - t[0]))

    if op.limits:
        if not os.path.exists(summary):
            sys.exit("Run 'python find_planet.py' first.")
        with open(summary, encoding="utf-8") as h:
            s = json.load(h)
        print("2) Hiding fake planets in the real data")
        sizes, ranges, found, alarm, chance = limits(t, f, np.array(s["best"]), s["eclipse_ppm"][0] * 1e-6)
        np.savez(os.path.join(OUT, "limits.npz"), sizes=sizes, ranges=ranges, found=found, alarm=alarm, chance=chance)
        return

    print("2) Blind search")
    tb, fb = group(t, f)
    y = flatten(tb, fb)
    r = box_search(tb, y)
    i = int(np.argmax(r[:, 0]))
    print("   strongest signal: period %.3f days, dip of %.2f%%, about %.1f hours, strength %.0f"
          % (PERIODS[i], 100 * r[i, 3], r[i, 2], r[i, 0]))
    np.savez_compressed(os.path.join(OUT, "search.npz"), periods=PERIODS, strength=r[:, 0], t=tb, y=y, f=fb)
    if op.quick:
        return

    print("3) Fitting the shape of the dip")
    period = PERIODS[i]
    t0 = r[i, 1]
    parts = windows(t, t0, period)
    sigma = np.std(np.diff(f)[np.abs(np.diff(f)) < 0.002]) / math.sqrt(2)
    p, q = best_shape(t, f, [t0, period, math.sqrt(r[i, 3]), 0.16, 0.4, 0.5, 0.1], parts, sigma)
    first = min((t[s[0]] + t[s[-1]]) / 2 for s in parts)
    mid = 2                                                  # the third dip is the reference: less tied to the period
    p[0] += round((first - p[0]) / p[1] + mid) * p[1]
    left = level_and_compare(t, f, dip(t, p), parts)
    points = sum(map(len, left))
    sigma = math.sqrt(sum(x @ x for x in left) / (points - 7 - 2 * len(parts)))
    red = correlated_noise(left)
    print("   %d complete dips, %d points, scatter %.0f ppm per minute, uncertainties enlarged %.2f times"
          % (len(parts), points, 1e6 * sigma, red))
    chain, rhat = mcmc(lambda x: misfit(x, t, f, parts, sigma * red), p,
                       [1e-4, 5e-5, 2e-4, 3e-4, 0.05, 0.03, 0.1], op.steps)
    print("   convergence (Gelman-Rubin, ideal 1.00): %.3f" % rhat.max())

    # from proportions to kilometers: every step of the chain gets its own draw of the star
    rng = np.random.default_rng(2)
    R = rng.normal(*STAR["radius"], len(chain))
    M = rng.normal(*STAR["mass"], len(chain))
    a = np.array([orbit_size(x[1], x[3], x[4]) for x in chain])
    inc = np.arccos(chain[:, 4] / a)
    P = chain[:, 1]
    res = {"best": p.tolist(), "period": middle(P), "t0": middle(chain[:, 0]), "k": middle(chain[:, 2]),
           "b": middle(chain[:, 4]), "a_over_r": middle(a), "inclination": middle(np.degrees(inc)),
           "u1": middle((chain[:, 5] + chain[:, 6]) / 2), "u2": middle((chain[:, 5] - chain[:, 6]) / 2),
           "limb_sum": middle(chain[:, 5]), "scatter_ppm": 1e6 * sigma, "red": red, "points": points,
           "duration_h": middle(24 * P / np.pi * np.arcsin(np.sqrt(((1 + chain[:, 2]) ** 2 - chain[:, 4] ** 2) / (a ** 2 - chain[:, 4] ** 2)))),
           "center_depth_pct": 100 * (1 - dip(np.array([p[0]]), p)[0]),
           "radius_jup": middle(chain[:, 2] * R * R_SUN / R_JUP), "radius_earth": middle(chain[:, 2] * R * R_SUN / R_EARTH),
           "orbit_au": middle((G * M * M_SUN * (P * DAY) ** 2 / (4 * np.pi ** 2)) ** (1 / 3) / AU),
           "star_density_sun": middle(3 * np.pi / (G * (P * DAY) ** 2) * a ** 3 / (M_SUN / (4 / 3 * np.pi * R_SUN ** 3))),
           "temperature_k": middle(STAR["teff"] * np.sqrt(1 / (2 * a)))}
    np.savez_compressed(os.path.join(OUT, "chain.npz"), chain=chain[::5].astype("float64"))

    print("4) Looking for signs of a false alarm")
    each = depth_of_each(t, f, p, sigma * red)
    late, late_err = fifth_dip(t, f, p, sigma * red)
    late_err = math.hypot(late_err, 1440 * float(np.std(chain[:, 0] + (4 - mid) * chain[:, 1])))
    d, stack, _ = hidden_planet(t, f, p)
    res.update(each=each.tolist(), fifth_min=[late, late_err],
               eclipse_ppm=[1e6 * d.mean(), 1e6 * d.std(ddof=1) / math.sqrt(len(d))], eclipse_each=(1e6 * d).tolist())
    np.savez_compressed(os.path.join(OUT, "eclipse.npz"), stack=stack)
    print("   size ratio in each dip:", ", ".join("%.4f" % x for x in each[:, 0]), " typical uncertainty %.4f" % each[:, 1].mean())
    print("   the fifth dip came %.1f +- %.1f minutes from the predicted time" % (late, late_err))
    print("   light lost when the planet is hidden: %.0f +- %.0f ppm" % tuple(res["eclipse_ppm"]))

    print("5) Weighing the object")
    K, K_err, gamma, extra, phase, rest = weigh(p[0], p[1], STAR["mass"][0])
    draws = rng.normal(K, K_err, len(chain))
    mass = np.array([planet_mass(k_, p_, m_, i_) for k_, p_, m_, i_ in zip(draws[::20], P[::20], M[::20], inc[::20])])
    rad = (chain[:, 2] * R * R_SUN)[::20]
    res.update(K=[K, K_err], gamma=gamma, extra_scatter=extra, speed_rest=rest.tolist(), speed_phase=phase.tolist(),
               mass_jup=middle(mass / M_JUP), density=middle(mass / (4 / 3 * np.pi * rad ** 3) / 1000),
               gravity=middle(G * mass / rad ** 2))
    with open(summary, "w", encoding="utf-8") as h:
        json.dump(res, h, indent=1)
    for key, label, unit in [("period", "period", "days"), ("k", "planet/star size", ""), ("duration_h", "duration", "hours"),
                             ("a_over_r", "orbit/star size", ""), ("b", "impact parameter", ""), ("inclination", "inclination", "degrees"),
                             ("radius_jup", "radius", "Jupiters"), ("radius_earth", "radius", "Earths"), ("orbit_au", "orbit", "AU"),
                             ("star_density_sun", "density of the star", "Suns"), ("temperature_k", "temperature", "K"),
                             ("K", "swing of the star", "m/s"), ("mass_jup", "mass", "Jupiters"), ("density", "density", "g/cm3")]:
        print("   %-20s %10.5g +- %.2g %s" % (label, res[key][0], res[key][1], unit))
    print("Done. Now run: python make_figures.py")


if __name__ == "__main__":
    main()
