# -*- coding: utf-8 -*-
"""Draws every figure of the study, from the files in results/.

  python make_figures.py              English labels, saved in figures/
  python make_figures.py --lang pt    Portuguese labels, saved in figures/pt/
"""
import argparse
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle, FancyBboxPatch
from matplotlib.ticker import FuncFormatter

import find_planet as fp

NIGHT, LIGHT, MIST, SUN, SKY = "#0e1424", "#f3f5fa", "#a3adc2", "#ffc65c", "#8fb7ff"
BLUE, ORANGE, GREEN, INK, GREY, GRID = "#257de0", "#f47230", "#00b894", "#191919", "#666666", "#e6e6e6"

TEXT = {
    "en": dict(days="Days since the first measurement", bright="Brightness (100% = the usual level)", hours="Hours before and after the middle of the transit",
               earth="Earth", jupiter="Jupiter", planet="the planet", scale="everything to scale", trial="Trial period (days)",
               strength="Strength of the signal", found="2.2 days", twice="twice the period", alarm="alarm level", residual="Difference (ppm)", data="Kepler, averages of 5 minutes",
               model="Best fit", half="Hours before and after the middle of the eclipse", ppm="Brightness (parts per million)",
               behind="planet hidden\nbehind the star", drop="drop of %s", speed="Speed of the star (m/s)", orbit="Fraction of the orbit since the transit",
               keck="Keck measurements", circ="Circular orbit", size="Size of the planet (Earth = 1)", period="Period of the orbit (days)", share="planets found",
               dip="0.67% darker", each="each dip: the same object passing again", every="every 2.2 days"),
    "pt": dict(days="Dias desde a primeira medida", bright="Brilho (100% = nível normal)", hours="Horas antes e depois do meio do trânsito",
               earth="Terra", jupiter="Júpiter", planet="o planeta", scale="tudo em escala", trial="Período testado (dias)",
               strength="Força do sinal", found="2,2 dias", twice="o dobro do período", alarm="nível de alarme", residual="Diferença (ppm)", data="Kepler, médias de 5 minutos",
               model="Melhor ajuste", half="Horas antes e depois do meio do eclipse", ppm="Brilho (partes por milhão)",
               behind="planeta escondido\natrás da estrela", drop="queda de %s", speed="Velocidade da estrela (m/s)", orbit="Fração da órbita desde o trânsito",
               keck="Medidas do Keck", circ="Órbita circular", size="Tamanho do planeta (Terra = 1)", period="Período da órbita (dias)", share="planetas achados",
               dip="0,67% mais escura", each="cada queda: o mesmo objeto passando de novo", every="a cada 2,2 dias"),
}


class Artist:
    def __init__(self, lang):
        self.t = TEXT[lang]
        self.comma = lang == "pt"
        self.dir = os.path.join(fp.HERE, "figures", "" if lang == "en" else lang)
        os.makedirs(self.dir, exist_ok=True)
        with open(os.path.join(fp.OUT, "summary.json"), encoding="utf-8") as h:
            self.s = json.load(h)
        self.p = np.array(self.s["best"])
        self.time, self.flux, _ = fp.read_star()

    def num(self, x, places=1):
        text = "%.*f" % (places, x)
        return (text.replace(".", ",") if self.comma else text).replace("-", "−")

    def ticks(self, *axes, pct=None):
        f = FuncFormatter(lambda v, _: ("%g" % round(v, 6)).replace(".", "," if self.comma else ".").replace("-", "−"))
        for a in axes:
            a.xaxis.set_major_formatter(f)
            a.yaxis.set_major_formatter(f if pct is None else FuncFormatter(lambda v, _: self.num(v, pct) + "%"))

    # ---- canvases
    def night(self, w, h):
        plt.rcParams.update({"font.family": ["Inter Display", "Inter", "Helvetica", "Arial", "DejaVu Sans"], "font.size": 12.5, "text.color": LIGHT,
                             "axes.labelcolor": MIST, "xtick.color": MIST, "ytick.color": MIST})
        fig = plt.figure(figsize=(w, h), dpi=200)
        fig.patch.set_alpha(0)
        r = 0.018 * w
        fig.add_artist(FancyBboxPatch((r / w, r / h), 1 - 2 * r / w, 1 - 2 * r / h, boxstyle="round,pad=%f,rounding_size=%f" % (r / w, r / w * 1.3),
                                      mutation_aspect=w / h, transform=fig.transFigure, fc=NIGHT, ec="none", zorder=-10))
        return fig

    @staticmethod
    def bare(ax):
        ax.set_facecolor("none")
        for s in ax.spines.values():
            s.set_visible(False)
        ax.tick_params(length=0, pad=7, labelsize=11.5)

    def day(self, w=7.2, h=4.2, **grid):
        plt.rcParams.update({"font.family": ["Inter", "Helvetica", "Arial", "DejaVu Sans"], "font.size": 11, "text.color": INK, "axes.labelcolor": INK,
                             "xtick.color": GREY, "ytick.color": GREY, "axes.edgecolor": "#bdbdbd"})
        fig, axes = plt.subplots(figsize=(w, h), dpi=200, **grid)
        for a in np.atleast_1d(axes):
            a.spines[["top", "right"]].set_visible(False)
            a.grid(axis="y", color=GRID, lw=0.8)
            a.set_axisbelow(True)
        return fig, axes

    def save(self, fig, name, night=False):
        if not night:
            fig.tight_layout()
        fig.savefig(os.path.join(self.dir, name), transparent=night, facecolor="none" if night else "white")
        plt.close(fig)

    # ---- 1. ten days of light
    def ten_days(self):
        fig = self.night(9.8, 4.3)
        ax = fig.add_axes([0.115, 0.165, 0.85, 0.74])
        self.bare(ax)
        t, f = fp.group(self.time, self.flux, 5)
        x = t - self.time[0]
        ax.scatter(x, 100 * f, s=7, color=SUN, alpha=0.16, lw=0)
        ax.scatter(x, 100 * f, s=2.4, color=SUN, lw=0)
        ax.set_xlim(-0.12, 9.85); ax.set_ylim(99.18, 100.16)
        for v in (99.4, 99.6, 99.8, 100):
            ax.axhline(v, color=LIGHT, lw=0.6, alpha=0.10, zorder=0)
        c = self.p[0] - self.time[0] + self.p[1] * np.arange(-2, 3)
        ax.annotate("", (c[1], 99.27), (c[2], 99.27), arrowprops=dict(arrowstyle="<|-|>", color=LIGHT, lw=1.2, mutation_scale=11, shrinkA=0, shrinkB=0))
        ax.text((c[1] + c[2]) / 2, 99.285, self.t["every"], ha="center", va="bottom", fontsize=12.5)
        ax.text(c[3] - 0.18, 99.31, self.t["dip"], ha="right", va="center", fontsize=12.5)
        ax.set_yticks([99.4, 99.6, 99.8, 100]); ax.set_xticks(range(0, 10))
        self.ticks(ax, pct=1)
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: "%d" % v))
        ax.set_xlabel(self.t["days"], labelpad=8, fontsize=12); ax.set_ylabel(self.t["bright"], labelpad=8, fontsize=12)
        self.save(fig, "ten_days.png", True)

    # ---- 2. the transit, to scale, over its own light curve
    def to_scale(self):
        t0, period, k, dur, b, us, ud = self.p
        a, u1, u2 = fp.orbit_size(period, dur, b), (us + ud) / 2, (us - ud) / 2
        w, h = 9.8, 8.0
        fig = self.night(w, h)
        left, width, half = 0.115, 0.850, 3.9                     # half = hours shown on each side
        # one star radius = this many hours, so that the planet above matches the curve below
        speed = a * 2 * np.pi / (period * 24)                     # star radii per hour, near the center
        span = half * speed
        top_h = width * w * (2.42 / (2 * span)) / h
        sky = fig.add_axes([left, 0.965 - top_h, width, top_h])
        self.bare(sky); sky.set_xticks([]); sky.set_yticks([])
        n = 900
        g = np.linspace(-1.06, 1.06, n)
        X, Y = np.meshgrid(g, g)
        r = np.hypot(X, Y)
        mu = np.sqrt(np.clip(1 - r ** 2, 0, 1))
        light = 1 - u1 * (1 - mu) - u2 * (1 - mu) ** 2
        ramp = LinearSegmentedColormap.from_list("star", ["#b4541a", "#f39a2d", "#ffd27a", "#fff4d6"])
        img = ramp(np.clip((light - 0.40) / 0.60, 0, 1))
        img[..., 3] = np.clip((1 - r) * n / 2.12 / 1.5 + 0.5, 0, 1)
        gx, gy = np.meshgrid(np.linspace(-1.9, 1.9, 700), np.linspace(-1.21, 1.21, 446))
        halo = np.zeros(gx.shape + (4,))
        halo[..., :3] = matplotlib.colors.to_rgb("#f7a53c")
        rr = np.hypot(gx, gy)
        halo[..., 3] = 0.34 * np.exp(-np.maximum(rr - 1, 0) / 0.11) * np.clip((1.21 - rr) / 0.21, 0, 1)      # soft glow, for looks only
        sky.imshow(halo, extent=(-1.9, 1.9, -1.21, 1.21), origin="lower", zorder=1, interpolation="bilinear")
        sky.imshow(img, extent=(-1.06, 1.06, -1.06, 1.06), origin="lower", zorder=3, interpolation="bilinear")
        sky.set_xlim(-span, span); sky.set_ylim(-1.21, 1.21); sky.set_aspect("auto")
        hours = np.array([-3.1, -1.98, -1.0, 0, 1.0, 1.98, 3.1])
        ph = 2 * np.pi * hours / 24 / period
        xs, ys = a * np.sin(ph), -b * np.cos(ph)
        path = np.linspace(-half, half, 200) / 24 / period * 2 * np.pi
        sky.plot(a * np.sin(path), -b * np.cos(path), color=LIGHT, lw=0.9, ls=(0, (2, 4)), alpha=0.55, zorder=4)
        for i, (x, y) in enumerate(zip(xs, ys)):
            sky.add_patch(Circle((x, y), k, fc="#1b2540" if abs(x) > 1 + k else "#0a0f1c", ec=SKY, lw=0.9, zorder=6))
        sky.text(xs[0], ys[0] - 0.17, self.t["planet"], ha="center", va="top", fontsize=11.5, color=LIGHT)
        rs = fp.STAR["radius"][0] * fp.R_SUN
        ex = -span + 0.16
        for name, size, yy, color in (("jupiter", fp.R_JUP, 0.98, "#d9a066"), ("earth", fp.R_EARTH, 0.74, "#6fb1ff")):
            sky.add_patch(Circle((ex, yy), size / rs, color=color, lw=0, zorder=6))
            sky.text(ex + 0.12, yy, self.t[name], va="center", fontsize=11.5, color="#e2e7f3")
        sky.text(span - 0.03, 1.03, self.t["scale"], ha="right", va="center", fontsize=11, style="italic", color=MIST)

        ax = fig.add_axes([left, 0.085, width, 0.965 - top_h - 0.085 - 0.02])
        self.bare(ax)
        ax.set_xlim(-half, half); ax.set_ylim(99.27, 100.07)
        x, y = self.folded()
        for v in (99.4, 99.6, 99.8, 100):
            ax.axhline(v, color=LIGHT, lw=0.6, alpha=0.10, zorder=0)
        ax.scatter(x, 100 * y, s=5, color=SUN, alpha=0.40, lw=0, zorder=2)
        fine = np.linspace(-half, half, 900)
        ax.plot(fine, 100 * fp.dip(t0 + fine / 24, self.p), color=LIGHT, lw=2.0, zorder=4)
        for hh, x0 in zip(hours, xs):
            v = 100 * fp.dip(np.array([t0 + hh / 24]), self.p)[0]
            ax.plot(hh, v, "o", ms=7.5, color=NIGHT, mec=SKY, mew=1.6, zorder=6)
        ax.set_yticks([99.4, 99.6, 99.8, 100])
        self.ticks(ax, pct=1)
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: "%d" % v if v >= 0 else "−%d" % -v))
        ax.set_xlabel(self.t["hours"], labelpad=8, fontsize=12); ax.set_ylabel(self.t["bright"], labelpad=8, fontsize=12)
        self.save(fig, "transit_to_scale.png", True)

    def folded(self, group=1):
        """All complete dips on top of each other: hours from the middle, leveled brightness."""
        t, f, p = self.time, self.flux, self.p
        m = fp.dip(t, p)
        xs, ys = [], []
        for s in fp.windows(t, p[0], p[1]):
            x = t[s] - t[s].mean()
            A = np.c_[m[s], m[s] * x]
            c = np.linalg.lstsq(A, f[s], rcond=None)[0]
            xs.append(((t[s] - p[0] + p[1] / 2) % p[1] - p[1] / 2) * 24)
            ys.append(f[s] / (c[0] + c[1] * x))
        x, y = np.concatenate(xs), np.concatenate(ys)
        o = np.argsort(x)
        return x[o], y[o]

    # ---- 3. the blind search
    def search(self):
        d = np.load(os.path.join(fp.OUT, "search.npz"))
        fig, ax = self.day()
        ax.fill_between(d["periods"], 0, d["strength"], color=BLUE, alpha=0.15, lw=0)
        ax.plot(d["periods"], d["strength"], color=BLUE, lw=1.4)
        i = int(np.argmax(d["strength"]))
        top = d["strength"][i]
        ax.set_xlim(0.6, 5); ax.set_ylim(0, top * 1.16)
        ax.text(d["periods"][i], top * 1.03, self.t["found"], ha="center", va="bottom", fontsize=12, weight="semibold")
        j = np.where(np.abs(d["periods"] / d["periods"][i] - 2) < 0.03)[0]
        j = j[np.argmax(d["strength"][j])]
        ax.text(d["periods"][j], d["strength"][j] + top * 0.03, self.t["twice"], ha="center", va="bottom", fontsize=10, color=GREY)
        self.ticks(ax)
        ax.set_xlabel(self.t["trial"]); ax.set_ylabel(self.t["strength"])
        self.save(fig, "blind_search.png")

    # ---- 4. the fit
    def fit(self):
        fig, (a, r) = self.day(7.2, 5.4, nrows=2, sharex=True, gridspec_kw=dict(height_ratios=[3, 1.1]))
        x, y = self.folded()
        bins = np.arange(-7.2, 7.21, 5 / 60)
        k = np.digitize(x, bins)
        g = [j for j in range(1, len(bins)) if (k == j).sum() > 8]
        xb, yb = np.array([x[k == j].mean() for j in g]), np.array([y[k == j].mean() for j in g])
        e = np.array([y[k == j].std() / np.sqrt((k == j).sum()) for j in g])
        fine = np.linspace(-6, 6, 1500)
        a.plot(fine, 100 * fp.dip(self.p[0] + fine / 24, self.p), color=ORANGE, lw=2, label=self.t["model"], zorder=2)
        a.plot(xb, 100 * yb, "o", ms=3.4, color=INK, label=self.t["data"], zorder=3)
        mb = fp.dip(self.p[0] + xb / 24, self.p)
        r.axhline(0, color=ORANGE, lw=2)
        r.errorbar(xb, 1e6 * (yb - mb), 1e6 * e, fmt="o", ms=3, color=INK, lw=0.8)
        a.set_xlim(-5, 5); r.set_ylim(-160, 160)
        a.legend(frameon=False, loc="lower left", fontsize=10)
        self.ticks(a, pct=1); self.ticks(r)
        a.set_ylabel(self.t["bright"]); r.set_ylabel(self.t["residual"]); r.set_xlabel(self.t["hours"])
        self.save(fig, "transit_fit.png")

    # ---- 5. the planet's own light
    def eclipse(self):
        d = np.load(os.path.join(fp.OUT, "eclipse.npz"))["stack"]
        fig, ax = self.day(7.2, 3.9)
        x, y = d[:, 0] * 24, 1e6 * d[:, 1]
        bins = np.arange(-6, 6.01, 0.5)
        k = np.digitize(x, bins)
        g = [j for j in range(1, len(bins)) if (k == j).sum() > 30]
        xb, yb = np.array([x[k == j].mean() for j in g]), np.array([y[k == j].mean() for j in g])
        e = np.array([y[k == j].std() / np.sqrt((k == j).sum()) for j in g]) * self.s["red"]
        t0, period, kk, dur, b = self.p[:5]
        fine = np.linspace(-6, 6, 800)
        z, _ = fp.separation(t0 + fine / 24, t0, period, fp.orbit_size(period, dur, b), b)
        depth = self.s["eclipse_ppm"][0]
        ax.plot(fine, -depth * fp.covered_light(z, kk, 0, 0) / kk ** 2, color=ORANGE, lw=2)
        ax.errorbar(xb, yb, e, fmt="o", ms=5, color=INK, lw=1.2)
        ax.set_xlim(-6, 6); ax.set_ylim(-190, 90)
        ax.text(0, 50, self.t["behind"], ha="center", va="center", fontsize=10.5, color=GREY)
        self.ticks(ax)
        ax.set_xlabel(self.t["half"]); ax.set_ylabel(self.t["ppm"])
        self.save(fig, "hidden_planet.png")

    # ---- 6. the weighing
    def speed(self):
        fig, ax = self.day(7.2, 4.0)
        ph = (np.array(self.s["speed_phase"]) / (2 * np.pi)) % 1
        K = self.s["K"][0]
        fine = np.linspace(0, 1, 300)
        ax.axhline(0, color="#bdbdbd", lw=1)
        ax.plot(fine, -K * np.sin(2 * np.pi * fine), color=ORANGE, lw=2, label=self.t["circ"])
        err = np.hypot(fp.SPEEDS[:, 2], self.s["extra_scatter"])
        ax.errorbar(ph, fp.SPEEDS[:, 1] - self.s["gamma"], err, fmt="o", ms=7, color=INK, lw=1.3, label=self.t["keck"])
        ax.set_xlim(0, 1); ax.set_ylim(-270, 270)
        ax.legend(frameon=False, loc="upper left", fontsize=10)
        self.ticks(ax)
        ax.set_xlabel(self.t["orbit"]); ax.set_ylabel(self.t["speed"])
        self.save(fig, "weighing.png")

    # ---- 7. what the method misses
    def limits(self):
        path = os.path.join(fp.OUT, "limits.npz")
        if not os.path.exists(path):
            print("  (skipping the limits chart: run 'python find_planet.py --limits' first)")
            return
        d = np.load(path)
        fig, ax = self.day(7.2, 4.6)
        ax.grid(False)
        ramp = LinearSegmentedColormap.from_list("b", ["#f2f6fd", "#9cc3f5", "#257de0", "#0c3f86"])
        n, m = d["found"].shape
        for i in range(n):
            for j in range(m):
                v = d["found"][i, j]
                ax.add_patch(FancyBboxPatch((j + 0.03, i + 0.04), 0.94, 0.92, boxstyle="round,pad=0,rounding_size=0.05", fc=ramp(v), ec="none"))
                ax.text(j + 0.5, i + 0.5, "%.0f%%" % (100 * v), ha="center", va="center", color="white" if v > 0.55 else INK, fontsize=11.5)
        ax.set_xlim(0, m); ax.set_ylim(0, n)
        ax.spines[["left", "bottom"]].set_visible(False)
        ax.tick_params(length=0)
        ax.set_xticks(np.arange(m) + 0.5, ["%s – %s" % (self.num(a), self.num(b)) for a, b in d["ranges"]])
        ax.set_yticks(np.arange(n) + 0.5, [("%g" % s).replace(".", "," if self.comma else ".") for s in d["sizes"]])
        ax.set_xlabel(self.t["period"]); ax.set_ylabel(self.t["size"])
        self.save(fig, "limits.png")


if __name__ == "__main__":
    arg = argparse.ArgumentParser()
    arg.add_argument("--lang", default="en", choices=["en", "pt"])
    artist = Artist(arg.parse_args().lang)
    for step in (artist.ten_days, artist.to_scale, artist.search, artist.fit, artist.eclipse, artist.speed, artist.limits):
        step()
    print("Figures saved in", artist.dir)
