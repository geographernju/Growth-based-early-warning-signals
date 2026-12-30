"""Seasonal Growth dynamics using the same trees and reference as Fig. 7.

For each tree, express the centred seven-day mean as percent change from its
mean over 14 June to 21 August of 2019 and 2020, then take the group median.
Only complete windows are shown. Shading shows the Fig. 7 baseline window.
Identify dates independently for each metric. The first day must have the
specified direction (SSL lower than SPH for growth, higher for TWD). In the
seven days starting then, a strict majority must have this direction, with
no reversals. Tied days are neutral. A descriptive, retrospective rule only.
Growth denotes positive changes in daily stem maxima and may include rehydration.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt, dates as mdates
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

DATA_ROOT = Path("D:/data")
METRIC = "Growth"
PATTERN = "08 Growth/{}.csv"
TARGET = Path("D:/results/Fig. 5.png")
REFERENCE = (2019, 2020)
DATES = {2019:("06-14", "08-24"), 2020:("04-16", "08-24"),
         2021:("04-01", "08-21"), 2022:("04-13", "08-29"), 2023:("04-06", "08-27")}
FOCAL_YEARS = (2021, 2023)
SMOOTH_DAYS = 7
CHECK_DAYS = 7
COLORS = {"SPH":"#2467A1", "SPL":"#007E79", "SSL":"#B44920"}
INK = "#202C3A"


def input_data(group):
    path = DATA_ROOT / PATTERN.format(group)
    data = pd.read_csv(path, parse_dates=["Date"], index_col="Date").sort_index()
    if not data.index.is_unique or not all(c.startswith(group) for c in data.columns):
        raise ValueError(f"Check dates or tree IDs in {path}")
    blocks = {}
    for y, (start, end) in DATES.items():
        dates = pd.date_range(f"{y}-{start}", f"{y}-{end}")
        frame = data.reindex(dates).astype(float)
        if not np.isfinite(frame.values).all() or (frame < 0).any().any():
            raise ValueError(f"Missing or invalid daily observations in {path}, {y}")
        blocks[y] = frame
    reference = pd.concat([blocks[y].loc[f"{y}-06-14":f"{y}-08-21"] for y in REFERENCE])
    if len(reference) != 69 * len(REFERENCE):
        raise ValueError("Incomplete baseline")
    mean = reference.mean()
    if (mean <= 0).any():
        raise ValueError(f"Nonpositive baseline in {path}")
    return blocks, mean


def compute(window=SMOOTH_DAYS):
    if window < 1 or window % 2 == 0:
        raise ValueError("Use an odd, positive number of days")
    curves = {}
    counts = {}
    for group in COLORS:
        blocks, mean = input_data(group)
        counts[group] = len(mean)
        for y, frame in blocks.items():
            smooth = frame.rolling(window, center=True, min_periods=window).mean().dropna()
            change = 100 * (smooth.div(mean, axis=1) - 1)
            curves[y, group] = change.median(axis=1)
    return curves, counts


def first_date(gap, days=CHECK_DAYS):
    """Positive gap means the target direction. Require full calendar days."""
    if days < 1:
        raise ValueError("days must be positive")
    if gap.empty:
        return None
    gap = gap.sort_index().asfreq("D")
    for start in range(len(gap) - days + 1):
        block = gap.iloc[start:start + days].to_numpy()
        if (np.isfinite(block).all() and block[0] > 0 and (block >= 0).all()
                and np.count_nonzero(block > 0) > days / 2):
            return gap.index[start]
    return None


def find_markers(curves):
    print("Date comparison:", "SSL < SPH" if METRIC == "Growth" else "SSL > SPH")
    markers = {}
    for y in DATES:
        ssl, sph = curves[y, "SSL"], curves[y, "SPH"]
        gap = sph - ssl if METRIC == "Growth" else ssl - sph
        event = first_date(gap)
        if event is None:
            print(f"{METRIC} {y}: no qualifying {CHECK_DAYS}-day interval")
        else:
            block = gap.loc[event:].iloc[:CHECK_DAYS]
            print(f"{METRIC} {y}: {event.date()} through {block.index[-1].date()}, "
                  f"directional days = {(block > 0).sum()}, ties = {(block == 0).sum()}")
            if y in FOCAL_YEARS:
                markers[y] = event
        if y in FOCAL_YEARS:
            for days in (5, 9):
                check = first_date(gap, days)
                print(f"  {days}-day persistence check: {check.date() if check is not None else 'none'}")
    return markers


def calendar(md):
    return pd.Timestamp("2000-" + md)


def draw(curves, counts, target=TARGET, dpi=600):
    markers = find_markers(curves)
    mpl.rcParams.update({"font.family":"Times New Roman", "font.size":20.0,
                         "xtick.direction":"out", "ytick.direction":"out",
                         "axes.unicode_minus":True, "text.color":INK, "axes.labelcolor":INK})
    fig, axes = plt.subplots(len(DATES), 1, figsize=(14.0, 11.5), sharex=True, sharey=True)
    fig.subplots_adjust(left=.091, right=.939, bottom=.074, top=.926, hspace=.161)
    shade = "#EFF3F7"
    handles = [Line2D([], [], color=color, lw=2.8, label=f"{g} (n = {counts[g]})")
               for g, color in COLORS.items()]
    handles.append(Patch(facecolor=shade, edgecolor="#C5D0DB", label="Reference window (14 Jun–21 Aug)"))
    fig.legend(handles=handles, ncol=4, frameon=False, loc="upper center",
               bbox_to_anchor=(.515, .997), handletextpad=.55, columnspacing=1.1, fontsize=20.0)
    for i, (y, ax) in enumerate(zip(DATES, axes)):
        ax.set_ylim(-125, 550)
        ax.set_yticks([-100, 0, 200, 400])
        ax.set_xlim(calendar("04-01"), calendar("08-30"))
        ax.axvspan(calendar("06-14")-pd.Timedelta(hours=12), calendar("08-21")+pd.Timedelta(hours=12),
                   facecolor=shade, lw=0, zorder=0)
        ax.axhline(0, color="#85939F", lw=1.12, ls=(0,(5,3.5)), zorder=1)
        ax.xaxis.set_major_locator(mdates.MonthLocator(bymonthday=1))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%m/%d"))
        ax.grid(axis="x", color="#D7DFE6", linewidth=.75)
        ax.tick_params(axis="both", colors=INK, labelsize=17.5, pad=5, length=4)
        ax.tick_params(axis="x", labelbottom=i==len(DATES)-1, pad=4)
        ax.spines[["top","right"]].set_visible(False)
        for side in ("left","bottom"):
            ax.spines[side].set_color("#70818D")
            ax.spines[side].set_linewidth(.9)
        ax.text(.013,.94,"ABCDE"[i], transform=ax.transAxes, fontsize=23.5, weight="bold", va="top")
        ax.text(1.011,.50,str(y), transform=ax.transAxes, fontsize=22.5, weight="bold", va="center", ha="left")
        if y in markers:
            event = markers[y].replace(year=2000)
            ax.axvline(event, ymin=0, ymax=.75, lw=1.3, color="#414B56", ls=(0,(4,3)), zorder=2)
            ax.text(event,.78,event.strftime("%m/%d"), bbox=dict(facecolor="white", edgecolor="none", pad=0.7), va="bottom", ha="center", fontsize=17.5,
                    transform=ax.get_xaxis_transform())
        for g, color in COLORS.items():
            series = curves[y, g]
            x = series.index.map(lambda t: t.replace(year=2000))
            if series.min() < ax.get_ylim()[0] or series.max() > ax.get_ylim()[1]:
                raise ValueError(f"Review axis limits for {y}, {g}")
            ax.plot(x, series.to_numpy(), color=color, lw=2.15, alpha=.95, solid_capstyle="round", zorder=3)
    # Anchor the shared title to the central axis so the gap follows the tick labels.
    axes[len(axes)//2].set_ylabel("Growth index change from 2019–2020 mean (%)", fontsize=25.0, labelpad=8)
    axes[-1].set_xlabel("Date", labelpad=5, fontsize=21.0)
    target = Path(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(target, dpi=dpi, bbox_inches="tight", pad_inches=.15, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    curves, counts = compute()
    draw(curves, counts)
    print("Saved", TARGET)
