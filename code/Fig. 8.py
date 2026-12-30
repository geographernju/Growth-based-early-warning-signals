"""Figure 8, three-group comparison (2019-2023).

A. For each group and year rank strictly positive deviations from the annual
median growth index in descending order. Curves show the equal-year mean and
shading spans the observed annual range. The 20% share uses the same linear
interpolation as the original analysis.
B. Within each group and year compute percentile ranks using all matched days.
A high-growth day has rank > 90%. Bars are proportions among wet days in
each rain class across years. Lines are nominal 95% Wilson intervals.
Groups share dates. These intervals are descriptive
and do not account for temporal dependence or test group differences.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Patch

ROOT = Path("D:/data")
TARGET = Path("D:/results/Fig. 8.png")
COLORS = {"SPH":"#2467A1", "SPL":"#007E79", "SSL":"#B44920"}
INK = "#202C3A"
EDGES = [0, 2, 5, 10, 20, np.inf]
LABELS = ["0–2", "2–5", "5–10", "10–20", ">20"]
GRID = np.linspace(0, 100, 201)
YEARS = list(range(2019, 2024))
THRESHOLD = 90


def load():
    rain = pd.read_csv(ROOT/"03 Meteorological data"/"M1.csv", usecols=["Date", "Rain"])
    rain["Date"] = pd.to_datetime(rain.Date, errors="coerce")
    # Keep the original Fig. 8 rainfall conversion.
    rain["Rain"] = pd.to_numeric(rain.Rain, errors="coerce") * 48
    rain = rain.dropna().loc[lambda d: d.Rain >= 0]
    groups = {}
    for group in COLORS:
        file = ROOT/"08 Growth"/"standardized"/(group+".csv")
        d = pd.read_csv(file, usecols=["Date","Biweight_chronology"])
        d["Date"] = pd.to_datetime(d.Date, errors="coerce")
        d["Growth"] = pd.to_numeric(d.Biweight_chronology, errors="coerce")
        d = d.dropna().merge(rain, on="Date", how="inner", validate="one_to_one")
        d = d[d.Date.dt.year.isin(YEARS)].sort_values("Date").reset_index(drop=True)
        d["Year"] = d.Date.dt.year
        if sorted(d.Year.unique()) != YEARS:
            raise ValueError(f"Check available years for {group}")
        yearly = d.groupby("Year").Growth
        d["Anomaly"] = (d.Growth - yearly.transform("median")).clip(lower=0)
        d["High"] = yearly.rank(pct=True, method="average") * 100 > THRESHOLD
        # Right-closed classes (0,2], (2,5], (5,10], (10,20], (20,inf).
        d["Class"] = pd.cut(d.Rain, bins=EDGES, labels=False, right=True)
        groups[group] = d
    return groups


def wilson(k, n):
    p, z = k/n, 1.96
    denom = 1 + z*z/n
    mid = (p + z*z/(2*n)) / denom
    half = z*np.sqrt(p*(1-p)/n + z*z/(4*n*n)) / denom
    return 100*p, 100*max(0, mid-half), 100*min(1, mid+half)


def compute():
    summaries, freq = {}, {}
    reference_dates = None
    for group, d in load().items():
        if reference_dates is None:
            reference_dates = d.Date
        elif not reference_dates.equals(d.Date):
            raise ValueError("Dates differ across groups. Review rain-class counts.")
        annual = []
        for yr, sub in d.groupby("Year"):
            v = np.sort(sub.loc[sub.Anomaly > 0, "Anomaly"].values)[::-1]
            if len(v) < 30 or v.sum() <= 0:
                raise ValueError(f"Too few positive anomalies in {group} {yr}")
            share = np.r_[0, v.cumsum()/v.sum()*100]
            annual.append(np.interp(GRID, np.linspace(0,100,len(share)), share))
        a = np.vstack(annual)
        summaries[group] = (a.mean(axis=0), a.min(axis=0), a.max(axis=0))
        bins = []
        for i in range(len(LABELS)):
            part = d.loc[d.Class == i]
            k, n = int(part.High.sum()), len(part)
            if n < 5:
                raise ValueError(f"Insufficient wet days in {group}, {LABELS[i]}")
            bins.append((k,n,*wilson(k,n)))
        freq[group] = np.asarray(bins)
    return summaries, freq


def draw(summaries, freq, target=TARGET, dpi=600):
    mpl.rcParams.update({"font.family":"Times New Roman", "font.size":20.5,
                         "axes.labelcolor":INK, "text.color":INK, "xtick.color":INK,
                         "ytick.color":INK, "xtick.direction":"out", "ytick.direction":"out"})
    fig, (a,b) = plt.subplots(1,2,figsize=(16.7,7.65))
    fig.subplots_adjust(left=.077,right=.988,bottom=.20,top=.959,wspace=.27)
    for tag,ax in zip("AB",(a,b)):
        ax.set_ylim(0,105)
        ax.set_yticks(range(0,101,20))
        ax.spines[["top","right"]].set_visible(False)
        for side in ("bottom","left"):
            ax.spines[side].set_color("#526373")
            ax.spines[side].set_linewidth(1.1)
        ax.tick_params(axis="both", labelsize=19.0, length=5, width=1, pad=5)
        ax.text(.025,.984,tag,transform=ax.transAxes,ha="left",va="top",fontsize=29.0,weight="bold")
    a.set_xlim(0,100)
    a.set_xticks(range(0,101,20))
    a.plot([0,100],[0,100],color="#96A0AC",lw=1.25,ls=(0,(5,4)),zorder=0)
    a.axvline(20,color="#8A98A6",lw=1.25,ls=(0,(2,3)),zorder=0)
    a.set_ylabel("Cumulative share of positive anomalies (%)",fontsize=21.5,labelpad=7)
    a.set_xlabel("Top-ranked days with positive anomalies (%)",fontsize=21.5,labelpad=7)
    a.text(.775,.418,"Share from top 20%",ha="center",va="center",fontsize=20.5,weight="bold",transform=a.transAxes)
    line_alpha = .82
    for idx,(group,color) in enumerate(COLORS.items()):
        avg, low, high = summaries[group]
        a.fill_between(GRID,low,high,color=color,lw=0,alpha=.105,zorder=1)
        a.plot(GRID,avg,color=color,ls="-",alpha=line_alpha,lw=2.6,zorder=3)
        share = np.interp(20,GRID,avg)
        a.scatter(20,share,s=39,edgecolor="white",linewidth=.7,color=color,zorder=5)
        y=.332-idx*.086
        a.plot([.595,.675],[y,y],color=color,ls="-",alpha=line_alpha,lw=2.8,transform=a.transAxes)
        a.text(.70,y,group,va="center",ha="left",fontsize=19.0,transform=a.transAxes)
        a.text(.949,y,f"{share:.0f}%",va="center",ha="right",fontsize=20.5,weight="bold",
               color=color,transform=a.transAxes)
    b.set_ylabel("High-growth days (%)",fontsize=21.5,labelpad=7)
    b.set_xlabel("Daily precipitation (mm)",fontsize=21.5,labelpad=7)
    b.set_xlim(-.53,len(LABELS)-.47)
    x=np.arange(len(LABELS))
    b.set_xticks(x,LABELS)
    b.set_axisbelow(True)
    b.grid(axis="y",color="#E5E9ED",lw=.8)
    b.axhline(100-THRESHOLD,ls=(0,(2,3)),lw=1.3,color="#8A98A6",zorder=1)
    for idx,(group,color) in enumerate(COLORS.items()):
        k,n,p,lo,hi = freq[group].T
        pos = x + (idx-1)*.257
        b.bar(pos,p,width=.231,color=color,alpha=1.0,edgecolor="none",zorder=2)
        b.errorbar(pos,p,yerr=[p-lo,hi-p],fmt="none",ecolor=INK,elinewidth=1.15,
                   capsize=3.6,capthick=1.15,zorder=4)
    b.legend(handles=[Patch(facecolor=c,alpha=1.0,label=g) for g,c in COLORS.items()],
             loc="upper left",bbox_to_anchor=(.112,.991),frameon=False,ncol=3,fontsize=19.0,
             columnspacing=1.05,handlelength=1.25,handletextpad=.4)
    fig.align_xlabels([a, b])
    fig.savefig(target,dpi=dpi,bbox_inches="tight",pad_inches=.17,facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    summaries, freq = compute()
    for group in COLORS:
        print(group, "top 20% share", round(float(np.interp(20,GRID,summaries[group][0])),3),
              "high / wet days", [(int(k),int(n)) for k,n in freq[group][:,:2]])
    draw(summaries, freq)
    print("Saved",TARGET)
