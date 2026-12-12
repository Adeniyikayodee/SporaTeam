"""Paper figures. Blue is wet-discharged, orange is dry-released. Land outline from Natural Earth (public domain)."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import FancyBboxPatch

sys.path[:0] = [str(Path(__file__).parent), str(Path(__file__).parents[1] / "experiments")]
from forest import D, INK, MUTED, OUT, plt
from e1_weather import MIN_READS
from e2_dark_taxa import REGION
from e3_release_physics import DRY, MIN_GROUP, SIGNALS, WET, signals
from e3b_release_robustness import DRY_CLASSES
from e3c_sampler_artefact import SIGN, depth, keep_sites, lag_design, partial, z

BLUE, ORANGE, PALE, LINE = "#1f6fc4", "#d9730d", "#eceae6", "#d8d6d1"
VIOLET, SLATE = "#6a4ce2", "#6f7a8a"
plt.rcParams.update({"font.family": ["Helvetica Neue", "Arial", "DejaVu Sans"], "font.size": 9, "axes.edgecolor": LINE, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42, "mathtext.fontset": "custom", "mathtext.it": "Helvetica Neue:italic"})
load = lambda k: json.loads((D / f"{k}_results.json").read_text())
samples, otus = pd.read_parquet(D / "samples.parquet"), pd.read_parquet(D / "otus.parquet").set_index("otu")
reads, physics = pd.read_parquet(D / "reads.parquet", columns=["eventID", "otu", "count"]), pd.read_parquet(D / "physics.parquet")


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=220, bbox_inches="tight")
    plt.close(fig)


def tag(ax, letter, title, x=0, y=1.04, gap=0.07):
    ax.text(x, y, letter, transform=ax.transAxes, weight="bold", fontsize=12, va="bottom")
    ax.text(x + gap, y, title, transform=ax.transAxes, fontsize=10, va="bottom")


def population(s, dry=None, min_reads=MIN_READS):
    s = keep_sites(s[s.reads >= min_reads]).sort_values(["site", "date"])
    g = pd.Series(np.where(otus.genus.isin(DRY) if dry is None else dry, "DD", np.where(otus["class"].isin(WET), "AW", "")), index=otus.index)
    c = reads.assign(g=reads.otu.map(g)).pivot_table(index="eventID", columns="g", values="count", aggfunc="sum", fill_value=0)
    c = c.reindex(s.index, fill_value=0)
    s = keep_sites(s[c.AW + c.DD >= MIN_GROUP])
    return s, c.loc[s.index]


ratio = lambda c: np.log((c.AW.values + 0.5) / (c.DD.values + 0.5))


def index(s, keys=tuple(SIGNALS)):
    on = np.isin(list(SIGNALS), keys)
    return (z(signals(s, physics), s) * SIGN)[:, on].mean(1)


def draws(s, *cols, n=4000):
    M = partial(s, depth(s), *cols)
    G = np.stack([M[i].T @ M[i] for i in s.reset_index().groupby("site").indices.values()])
    w = np.random.default_rng(0).multinomial(len(G), np.full(len(G), 1 / len(G)), n)
    G = np.einsum("bs,sij->bij", w, G)
    return np.linalg.solve(G[:, :-1, :-1], G[:, :-1, -1:])[:, -1, 0]


def world(s, c):
    fig, (ax, eu) = plt.subplots(1, 2, figsize=(9.4, 3.6), gridspec_kw=dict(width_ratios=[2.75, 1], wspace=0.03))
    land = json.loads((Path(__file__).parent / "land.json").read_text())
    every = samples.groupby("site")[["lat", "lon"]].first()
    rest = every[~every.index.isin(s.site)]
    g = pd.DataFrame(dict(site=s.site.values, r=ratio(c))).groupby("site").r.agg(["mean", "size"]).join(every).sort_values("size", ascending=False)
    ramp = LinearSegmentedColormap.from_list("wd", [ORANGE, "#f0c9a0", "#e6e4e0", "#a5c5ea", BLUE])
    for m in (ax, eu):
        m.add_collection(PolyCollection([np.array(p) for p in land], facecolor=PALE, edgecolor=PALE if m is ax else "white", lw=0.4))
        m.scatter(rest.lon, rest.lat, s=16, facecolor="white", edgecolor=MUTED, lw=0.8, zorder=3)
        p = m.scatter(g.lon, g.lat, s=2.2 * g["size"], c=g["mean"], cmap=ramp, vmin=-5, vmax=5, edgecolor="white", lw=0.9, zorder=4)
    eu.set(xlim=(-9, 31), ylim=(42, 72), aspect=1.75, xticks=[], yticks=[])
    eu.spines[:].set(visible=True, color=LINE)
    ax.add_patch(plt.Rectangle((-9, 42), 40, 30, fill=False, ec=MUTED, lw=0.7, zorder=5))
    eu.set_title("Europe", fontsize=9, loc="left")
    ax.set(xlim=(-180, 180), ylim=(-57, 84), aspect=1.15)
    ax.axis("off")
    b = fig.colorbar(p, cax=ax.inset_axes([0.34, -0.03, 0.32, 0.028]), orientation="horizontal", ticks=[-4.6, 0, 4.6], extend="max")
    b.ax.set_xticklabels(["100 times\nmore dry-released", "Equal", "100 times\nmore wet-discharged"], fontsize=7.5)
    b.outline.set_visible(False)
    b.ax.tick_params(length=0)
    for k, n in enumerate((25, 50, 100)):
        ax.scatter(-172 + 17 * k, -41, s=2.2 * n, facecolor="white", edgecolor=MUTED, lw=0.8)
        ax.text(-172 + 17 * k, -54, n, ha="center", fontsize=7.5, color=MUTED)
    ax.text(-178, -30, "Samples per site", fontsize=7.5, color=MUTED)
    save(fig, "paper_map")
    print("map range", g["mean"].min().round(2), g["mean"].max().round(2), len(g), len(rest))


def response(s, c, bins=10):
    x, d, tot = index(s), depth(s), s.reads.values
    cols = dict(r=ratio(c), AW=np.log((c.AW.values + 0.5) / tot), DD=np.log((c.DD.values + 0.5) / tot))
    M = partial(s, d, x, *cols.values())
    M = M[:, 1:] - M[:, :1] @ np.linalg.lstsq(M[:, :1], M[:, 1:], rcond=None)[0]
    x, v = M[:, 0], M[:, 1:]
    q = pd.qcut(x, bins, labels=False)
    codes = pd.factorize(s.site.values)[0]
    S = np.zeros((codes.max() + 1, bins, 5))
    np.add.at(S, (codes, q), np.c_[np.ones(len(x)), x, v])
    w = np.random.default_rng(0).multinomial(len(S), np.full(len(S), 1 / len(S)), 2000)
    mean = S.sum(0)[:, 1:] / S.sum(0)[:, :1]
    B = np.tensordot(w, S, 1)
    lo, hi = np.percentile(B[:, :, 1:] / B[:, :, :1], [2.5, 97.5], axis=0)
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.4, 3.5), gridspec_kw=dict(wspace=0.34))
    slope = x @ v[:, 0] / (x @ x)
    a.scatter(x, v[:, 0], s=7, c=np.where(v[:, 0] > 0, BLUE, ORANGE), alpha=0.22, lw=0, rasterized=True)
    e = np.percentile(x, [0.5, 99.5])
    a.plot(e, slope * e, color=INK, lw=2.2)
    a.set(xlim=(-2.3, 2.3), ylim=(-13.5, 13.5), xlabel="Weather index", ylabel="Log ratio, difference from normal")
    a.text(2.25, 12.4, "More wet-discharged", color=MUTED, ha="right", fontsize=8)
    a.text(2.25, -13.1, "More dry-released", color=MUTED, ha="right", fontsize=8)
    tag(a, "a", "Every sample")
    for j, (col, name) in enumerate(((BLUE, "Wet-discharged"), (ORANGE, "Dry-released")), 1):
        xx, k = mean[:, 0] + (0.5 - (j == 2)) * 0.035, x @ v[:, j] / (x @ x)
        b.vlines(xx, np.exp(lo[:, j + 1]), np.exp(hi[:, j + 1]), color=col, alpha=0.35, lw=2)
        b.plot(e, np.exp(k * e), color=col, lw=2.4)
        b.plot(xx, np.exp(mean[:, j + 1]), "o", color=col, ms=6, mec="white", mew=1, zorder=4)
        b.text(e[1] + 0.06, np.exp(k * e[1]), name.replace("-", "-\n"), va="center", fontsize=8.5)
    b.axhline(1, color=MUTED, lw=0.8, ls=(0, (4, 3)))
    b.set_yscale("log")
    b.set_yticks([0.5, 0.71, 1, 1.41, 2], ["½", "", "Normal", "", "Double"])
    b.minorticks_off()
    b.set(xlabel="Weather index", ylabel="Share of fungal reads", xlim=(e[0] - 0.1, e[1] + 0.95))
    tag(b, "b", "Average share by tenth of the index")
    for ax in (a, b):
        for xx, t, h in ((0, "Dry, windy", "left"), (1, "Humid, calm", "right")):
            ax.text(xx, -0.235, t, transform=ax.transAxes, ha=h, color=MUTED, fontsize=8)
    save(fig, "paper_response")
    print("slope", slope.round(4), "shares", np.exp(mean[[0, -1]][:, 2:]).round(2), "clipped", int((np.abs(x) > 2.3).sum()), int((np.abs(v[:, 0]) > 13.5).sum()))


def ridges(ax, rows, colors, height=0.75):
    """rows: (label, draws, published result). Shapes are bootstrap draws, bars the published interval."""
    for i, ((label, d, v), col) in enumerate(zip(rows, colors)):
        y = len(rows) - 1 - i
        h, e = np.histogram(d, 60, density=True)
        k = np.exp(-0.5 * (np.arange(-6, 7) / 2.2) ** 2)
        h = np.convolve(np.pad(h, 6), k / k.sum())
        m = (e[0] + (np.arange(len(h)) - 11.5) * (e[1] - e[0]))
        on = h > 0.01 * h.max()
        m, h = m[on], h[on]
        ax.fill_between(m, y, y + height * h / h.max(), color=col, alpha=0.28, lw=0)
        ax.plot(m, y + height * h / h.max(), color=col, lw=1)
        ax.plot(v["ci"], [y, y], color=col, lw=3, solid_capstyle="round")
        ax.plot(v["beta"], y, "o", color=col, ms=7, mec="white", mew=1.4, zorder=5)
        ax.text(-0.02, y + 0.15, label, transform=ax.get_yaxis_transform(), ha="right", va="center")
        ax.text(1.02, y + 0.15, f"{v['beta']:.2f}".replace("-", "−"), transform=ax.get_yaxis_transform(), va="center", weight="bold")
    ax.axvline(0, color=INK, lw=0.9)
    ax.set(yticks=[], ylim=(-0.35, len(rows)))
    ax.spines["left"].set_visible(False)


def robustness():
    e3, rb, region = load("e3")["primary"], load("e3b"), samples.continent.replace(REGION)
    rows = []

    def add(label, v, pop, keys=tuple(SIGNALS)):
        s, c = pop
        rows.append((label, draws(s, index(s, keys), ratio(c)), v))
        assert v.get("samples", len(s)) == len(s), label
    full = population(samples)
    add("All sites", e3, full)
    for k, v in rb["regions"].items():
        add(f"Without {'the ' if k == 'Americas' else ''}{k}", v, population(samples[region != k]))
    add("Dry group by class", rb["classes"], population(samples, otus["class"].isin(DRY_CLASSES)))
    add("At least 1,000 reads", rb["depth"], population(samples, min_reads=1000))
    add("Rain and humidity only", rb["wet"], full, ("rain_night", "rh_night_mean", "rh_min"))
    add("Gusts and mixing only", rb["dry"], full, ("gust_max", "blh_day_max"))
    fig, ax = plt.subplots(figsize=(5.6, 4.5))
    ridges(ax, rows, [VIOLET] + [SLATE] * 8)
    ax.set(xlabel="Change in log ratio per unit of the weather index", xlim=(-0.12, 1.3))
    save(fig, "paper_robust")


def registered():
    r = load("e3c")
    s, c = population(samples[samples.hours <= 26])
    near, lag = lag_design(s, physics)
    i, y = index(s), ratio(c)
    rain = (physics.rain_night + physics.rain_day).set_axis(pd.MultiIndex.from_frame(physics[["site", "date"]]))
    wet = sum(rain.reindex(pd.MultiIndex.from_arrays([s.site, s.date + pd.Timedelta(days=k)])).values for k in (0, 1))
    low = keep_sites(s[wet < 1], 10)
    w = pd.read_parquet(D / "weather.parquet").set_index(["site", "date"])[["temperature_2m_mean"]]
    T = z(w.reindex(pd.MultiIndex.from_frame(s[["site", "date"]])).set_axis(s.index), s)
    s4, c4 = no_clado()
    rows = [("H1  Weather 2 to 3 days earlier\n(primary test)", draws(s, *near, lag, y), r["primary"]),
            ("H2  Little or no rain", draws(low, index(low), ratio(c.loc[low.index])), r["dry_days"]),
            ("H3  Adjusted for temperature", draws(s, T, T ** 2, i, y), r["temperature"]),
            ("H4  Without $\\it{Cladosporium}$", draws(s4, index(s4), ratio(c4)), r["no_clado"])]
    for (_, _, v), n in zip(rows, (s, low, s, s4)):
        assert v["samples"] == len(n)
    fig, (a, b) = plt.subplots(2, 1, figsize=(6.2, 5.1), gridspec_kw=dict(height_ratios=[1, 3], hspace=0.3))
    for d in range(-3, 2):
        col = "#d9d2f8" if d <= -2 else "#e6e4e0"
        a.add_patch(FancyBboxPatch((d - 0.44, 0), 0.88, 0.62, boxstyle="round,pad=0,rounding_size=0.08", facecolor=col, edgecolor="none"))
        a.text(d, 0.31, {-3: "3 days before", -2: "2 days before", -1: "Day before", 0: "Sampling day", 1: "Day after"}[d], ha="center", va="center", fontsize=8.5)
    a.text(-2.5, 0.78, "Does this weather still predict the mix", ha="center", fontsize=8.5)
    a.text(0, 0.78, "after adjusting for this weather?", ha="center", fontsize=8.5)
    a.set(xlim=(-3.5, 1.5), ylim=(-0.05, 1))
    a.axis("off")
    tag(a, "a", "How the primary test works", y=1.06, gap=0.045)
    ridges(b, rows, [VIOLET, SLATE, SLATE, SLATE])
    b.set(xlabel="Change in log ratio per unit of the weather index", xlim=(-0.55, 1.5))
    tag(b, "b", "Results", y=1.02, gap=0.045)
    save(fig, "paper_registered")


def no_clado():
    s = keep_sites(samples[(samples.reads >= MIN_READS) & (samples.hours <= 26)]).sort_values(["site", "date"])
    g = pd.Series(np.where(otus.genus.isin(DRY), "DD", np.where(otus["class"].isin(WET), "AW", "")), index=otus.index)
    g[otus.genus == "Cladosporium"] = ""
    c = reads.assign(g=reads.otu.map(g)).pivot_table(index="eventID", columns="g", values="count", aggfunc="sum", fill_value=0).reindex(s.index, fill_value=0)
    s = keep_sites(s[c.AW + c.DD >= MIN_GROUP])
    return s, c.loc[s.index]


def effects():
    sig = load("e3d")["signals"]
    names = {"rain_night": ("Night rain", "0 to 5 mm"), "rh_min": ("Minimum humidity", "+10 points"), "rh_night_mean": ("Night humidity", "+10 points"),
             "gust_max": ("Maximum gust", "+5 m/s"), "blh_day_max": ("Boundary-layer height", "+500 m")}
    fig, ax = plt.subplots(figsize=(6.2, 2.9))
    for i, (k, (n, step)) in enumerate(names.items()):
        y, (f, lo, hi) = len(names) - 1 - i, sig[k]["fold"]
        col = BLUE if f > 1 else ORANGE
        ax.barh(y, np.log2(f), color=col, height=0.5, alpha=0.9)
        ax.plot(np.log2([lo, hi]), [y, y], color=INK, lw=1.3)
        ax.text(-0.02, y + 0.13, n, transform=ax.get_yaxis_transform(), ha="right", va="center")
        ax.text(-0.02, y - 0.22, step, transform=ax.get_yaxis_transform(), ha="right", va="center", color=MUTED, fontsize=8)
        ax.text(1.02, y, f"{100 * (f - 1):+.0f}%".replace("-", "−"), transform=ax.get_yaxis_transform(), va="center", weight="bold")
    ax.axvline(0, color=INK, lw=0.9)
    ax.set(yticks=[], xlim=(-1.05, 2.05), xlabel="Ratio of wet-discharged to dry-released reads")
    ax.set_xticks([-1, 0, 1, 2], ["Half", "No change", "Double", "Four times"])
    ax.spines["left"].set_visible(False)
    save(fig, "paper_effects")


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    pop = population(samples)
    world(*pop)
    response(*pop)
    robustness()
    registered()
    effects()
