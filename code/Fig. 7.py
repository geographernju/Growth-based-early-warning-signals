"""Fig. 7. Matched-season percentage changes for each monitored tree.

Use the unstandardized daily metrics from the Growth and TWD folders. Growth
is the sum of positive changes in daily maximum stem readings, which can
include rehydration. TWD is summed over daily maxima. The common observation
period is 14 June to 21 August inclusive. For each tree and metric, the
reference is the arithmetic mean of its 2019 and 2020 totals for that window.
The figure reports medians of within-tree changes, not ratios of group means.
"""
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path("D:/data")
TARGET = Path("D:/results/Fig. 7.png")
BASE = (2019, 2020)
YEARS = (2021, 2022, 2023)
GROUPS = {"SPH": "#2467A1", "SPL": "#007E79", "SSL": "#B44920"}
FILES = {"Growth":"08 Growth/{}.csv", "TWD":"09 TWD/daily_twd_{}.csv"}
INK = "#202C3A"


def compute():
    results = {}
    tree_ids = {}
    for metric, pattern in FILES.items():
        for group in GROUPS:
            path = ROOT / pattern.format(group)
            daily = pd.read_csv(path, parse_dates=["Date"], index_col="Date").sort_index()
            if not daily.index.is_unique or not all(c.startswith(group) for c in daily.columns):
                raise ValueError(f"Check dates and tree IDs in {path}")
            if set(daily.columns) != tree_ids.setdefault(group, set(daily.columns)):
                raise ValueError(f"Tree lists differ for {group}")
            totals = {}
            for yr in (*BASE, *YEARS):
                dates = pd.date_range(f"{yr}-06-14", f"{yr}-08-21")
                values = daily.reindex(dates).astype(float)
                if not np.isfinite(values.values).all() or (values < 0).any().any():
                    raise ValueError(f"Invalid or missing data in {path}, {yr}")
                totals[yr] = values.sum(axis=0, min_count=len(dates))
            totals = pd.DataFrame(totals)
            mean_base = totals[list(BASE)].mean(axis=1)
            if (mean_base <= 0).any():
                raise ValueError(f"Nonpositive baseline in {path}")
            change = 100 * (totals[list(YEARS)].div(mean_base, axis=0) - 1)
            for yr in YEARS:
                results[metric, yr, group] = change[yr]
    return results


def stack(values, scale, gap=.183):
    # Dodge only vertically so each dot retains its exact percentage.
    median = np.median(values)
    offsets = np.zeros(len(values))
    done = []
    for k in np.argsort(values):
        for step in (0, 1, -1, 2, -2, 3, -3, 4, -4):
            y = gap * step
            if abs(values[k]-median) < 1.25 * scale:
                if step == 0:
                    continue
                y += np.sign(step) * .066
            if all(((values[k]-values[t])/scale)**2 + ((y-offsets[t])/gap)**2 >= .999
                   for t in done):
                offsets[k] = y
                done.append(k)
                break
        else:
            raise ValueError("Review the dot spacing")
    return offsets


def draw(results, target=TARGET, dpi=600):
    mpl.rcParams.update({"font.family":"Times New Roman","font.size":20.0,
                         "axes.unicode_minus":True, "xtick.direction":"out",
                         "text.color":INK, "xtick.color":INK, "ytick.color":INK})
    fig, axes = plt.subplots(1, 2, figsize=(17.2, 9.15), sharey=True)
    fig.subplots_adjust(left=.111, right=.935, bottom=.098, top=.864, wspace=.435)
    # Centre the divider between the left median column and the right group labels.
    left, right = (ax.get_position() for ax in axes)
    divider = (left.x1 + .138 * left.width + right.x0 - .098 * right.width) / 2
    fig.add_artist(Line2D([divider, divider], [left.y0 - .055, left.y1 + .047],
                          transform=fig.transFigure, color="#B3C0CC", lw=1.0))
    handles = [
        Line2D([], [], color="#768391", ls="", marker="o", ms=8, label="Individual tree"),
        Line2D([], [], color=INK, ls="", marker="D", ms=9, label="Group median"),
    ]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.5, 1.009),
               ncol=2, handletextpad=.25, columnspacing=1.85, fontsize=21.0, frameon=False)
    for j, metric in enumerate(FILES):
        ax = axes[j]
        lo, hi, step = (-100, 110, 50) if j == 0 else (-100, 400, 100)
        ax.set_xlim(lo, hi)
        ax.set_ylim(9.15, -.67)
        ax.set_xticks(np.arange(lo, hi+1, step))
        ax.set_yticks([])
        ax.set_title(("A    Cumulative growth index", "B    Cumulative TWD")[j],
                     fontsize=25.0, fontweight="bold", pad=12)
        ax.set_xlabel("Change from 2019–2020 mean (%)", fontsize=21.0, labelpad=6)
        ax.tick_params(axis="x", labelsize=18.5, pad=4, length=5)
        ax.spines[["top", "left", "right"]].set_visible(False)
        ax.spines["bottom"].set_color("#6C7C88")
        for tick in ax.get_xticks():
            if tick == 0:
                ax.axvline(0, color="#6F7F8D", lw=1.3, ls=(0, (5, 4)), zorder=1)
            else:
                ax.axvline(tick, color="#DDE3E8", lw=.8, zorder=0)
        trans = ax.get_yaxis_transform()
        ax.text(1.18, 1.022, "Median", transform=ax.transAxes, ha="right", va="bottom",
                fontsize=18.5, color=INK)
        for i, yr in enumerate(YEARS):
            centre = 1 + 3.25*i
            if j == 0:
                ax.text(-.164, centre, str(yr), transform=trans, va="center",
                        fontsize=22.5, fontweight="bold", ha="right")
            if i:
                ax.plot([-.233 if j == 0 else -.098, 1.182], [centre-1.625]*2,
                        transform=trans, clip_on=False, lw=.85, color="#C2CCD3", zorder=0)
            for row, (group, color) in enumerate(GROUPS.items()):
                y = centre + row - 1
                vals = results[metric, yr, group].to_numpy()
                median = np.median(vals)
                if vals.min() <= lo or vals.max() >= hi:
                    raise ValueError(f"Review x limits for {metric} {yr} {group}")
                ax.text(-.018, y, group, transform=trans, ha="right", va="center",
                        fontsize=20.0, color=color, fontweight="bold")
                jitter = stack(vals, (hi-lo)*.024)
                ax.scatter(vals, y+jitter, s=64, color=color, alpha=.6,
                           edgecolors="white", linewidths=.7, zorder=3)
                ax.scatter(median, y, s=105, color=color, marker="D",
                           edgecolors="white", linewidths=1.25, zorder=4)
                pct = f"{median:+.0f}%".replace("-", "−")
                ax.text(1.18, y, pct, color=color, fontsize=20.5, fontweight="bold",
                        transform=trans, ha="right", va="center")
    target = Path(target)
    target.parent.mkdir(exist_ok=True, parents=True)
    fig.savefig(target, dpi=dpi, bbox_inches="tight", pad_inches=.15, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    data = compute()
    for key, series in data.items():
        print(*key, f"n={len(series)}, median={series.median():+.2f}%")
    draw(data)
    print("Saved", TARGET)
