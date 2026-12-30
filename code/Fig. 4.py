"""Figure 4: paired chronology-scale mixed models and first-difference correlations.

Run with Python on the data workstation. Dependencies: numpy, pandas, scipy,
matplotlib and R with lme4. Only Fig. 4.png is written to D:/results.

A/C/E are RWI and B/D/F are LWBI. A-B are live and C-D are dead trees.
A-D: first-difference Pearson correlations on common years. The labels in
parentheses are unweighted means of the four monthly correlations (May-Aug).
E-F: average group x climate interaction from four paired monthly LMMs,
one per month per variable and proxy. With paired standardized chronologies
this coefficient equals the dead-minus-live correlation difference.
The circular block bootstrap resamples paired years, NOT individual trees.
Intervals are pointwise, conditional on the observed chronologies.
A single star marks unadjusted two-sided P < 0.05 across A-F.
A-D test monthly Pearson correlations. E-F test average group differences
using the paired block bootstrap, with pointwise 95% intervals.
BH-adjusted values are still calculated and reported in the console.
"""
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, false_discovery_control
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

BASE = Path("D:/data")
TARGET = Path("D:/results/Fig. 4.png")
VARS = ["SPEI1", "SPEI6", "SPEI12", "swvl1", "swvl3", "stl1", "stl3"]
PROXIES = ["RWI", "LWBI"]
SERIES = ["HDY1", "HDY2", "HDY_BLW1", "HDY_BLW2"]
STAR_ALPHA = 0.05  # Shared by all six panels, using unrounded P values.
MONTHS = (5, 6, 7, 8)
YEARS = np.arange(1970, 2023)
MONTHLY = [f"{v}_month_{m}" for v in VARS for m in range(1, 13)]
SEASON = [f"{v}_month_{m}" for v in VARS for m in MONTHS]


def read_changes():
    climate = pd.read_csv(BASE / "06 Climate/1.5climate.csv", index_col="year")
    frame = climate[MONTHLY].reindex(YEARS).copy()
    for name in SERIES:
        chron = pd.read_csv(BASE / "05 Detrending" / (name + ".csv"), index_col="year")
        frame[name] = chron["Spline"].reindex(YEARS)
    if not np.isfinite(frame.to_numpy()).all():
        raise ValueError("Incomplete coverage of the paired analysis years.")
    return frame.diff().iloc[1:].rename_axis("year")


def monthly_correlations(data):
    r = np.empty((4, len(VARS), 12))
    p = np.empty_like(r)
    for k, name in enumerate(SERIES):
        for i, v in enumerate(VARS):
            for m in range(1, 13):
                r[k, i, m-1], p[k, i, m-1] = pearsonr(
                    data[name], data[f"{v}_month_{m}"])
    return r, p


def mixed_effects(data):
    # The response is a group chronology, with both groups observed each year.
    # Standardize each group separately. A random year intercept pairs groups.
    r_source = r"""
suppressPackageStartupMessages(library(lme4))
d <- read.csv("changes.csv")
out <- list()
for (proxy in c("RWI","LWBI")) {
  id <- if(proxy=="RWI") c("HDY1","HDY2") else c("HDY_BLW1","HDY_BLW2")
  n <- nrow(d)
  paired <- data.frame(y=c(scale(d[[id[1]]]),scale(d[[id[2]]])),
                       dead=rep(0:1,each=n),year=factor(rep(d$year,2)))
  for (v in c("SPEI1","SPEI6","SPEI12","swvl1","swvl3","stl1","stl3")) {
    for (m in 5:8) {
      paired$x <- rep(as.numeric(scale(d[[paste0(v,"_month_",m)]])),2)
      fit <- lmer(y ~ dead*x + (1|year), data=paired, REML=TRUE)
      if(fit@optinfo$conv$opt!=0 || isSingular(fit) ||
         length(fit@optinfo$conv$lme4$messages)>0) stop("Check model ",proxy," ",v," ",m)
      out[[length(out)+1]] <- data.frame(proxy=proxy,variable=v,month=m,
                                       interaction=unname(fixef(fit)["dead:x"]))
    }
  }
}
write.csv(do.call(rbind,out),"fits.csv",row.names=FALSE)
"""
    rscript = Path("C:/Program Files/R/R-4.4.1/bin/Rscript.exe")
    if not rscript.is_file():
        rscript = shutil.which("Rscript")
        if not rscript:
            raise RuntimeError("Rscript with lme4 is required.")
    with tempfile.TemporaryDirectory() as tmp:
        data.to_csv(Path(tmp)/"changes.csv")
        model = Path(tmp)/"fit.R"
        model.write_text(r_source, encoding="ascii")
        subprocess.run([str(rscript), "--vanilla", str(model)], cwd=tmp,
                       env=dict(os.environ, LC_ALL="C"), check=True)
        fit = pd.read_csv(Path(tmp)/"fits.csv")
    order = pd.MultiIndex.from_product([PROXIES, VARS, MONTHS])
    values = fit.set_index(["proxy","variable","month"])["interaction"].reindex(order)
    if values.isna().any():
        raise ValueError("One or more monthly interactions is missing.")
    return values.to_numpy().reshape(2, len(VARS), len(MONTHS))


def paired_bootstrap(data, estimate, draws=100000, length=4, seed=40284):
    """Re-estimate standardized interactions by the identical paired correlation
    formula. Draw four-year blocks of first differences simultaneously across
    groups, months and variables, so differences never cross resampled seams.
    """
    rng = np.random.default_rng(seed)
    n = len(data)
    k = (n + length - 1) // length
    x, y = data[SEASON].to_numpy(), data[SERIES].to_numpy()
    a, b = x.shape[1], y.shape[1]
    moments = np.column_stack([x, y, x*x, y*y, (x[:,:,None]*y[:,None,:]).reshape(n,-1)])
    samples = np.empty((draws, 2, len(VARS)))
    for start in range(0, draws, 2000):
        size = min(2000, draws-start)
        offsets = rng.integers(n, size=(size,k,1))
        ids = ((offsets + np.arange(length)) % n).reshape(size,-1)[:, :n]
        ids += n*np.arange(size)[:,None]
        weights = np.bincount(ids.ravel(), minlength=n*size).reshape(size,n)/n
        xm, ym, xx, yy, xy = np.split(weights@moments, [a,a+b,2*a+b,2*(a+b)], axis=1)
        corr = (xy.reshape(size,a,b) - xm[:,:,None]*ym[:,None,:]) / np.sqrt(
            (xx-xm*xm)[:,:,None]*(yy-ym*ym)[:,None,:])
        delta = corr[:,:,1::2] - corr[:,:,0::2]
        samples[start:start+size] = delta.reshape(size,len(VARS),len(MONTHS),2).mean(2).transpose(0,2,1)
    low, high = np.quantile(samples, [.025, .975], axis=0)
    # Two-sided centred bootstrap P, with one BH family of 2 x 7 contrasts.
    count = (np.abs(samples-estimate) >= np.abs(estimate)).sum(0)
    raw_p = (count+1)/(draws+1)
    q = false_discovery_control(raw_p.ravel(), method="bh").reshape(estimate.shape)
    return low, high, raw_p, q


def number(x):
    return f"{x:.2f}".replace("-", "−")


def render(r, p, estimate, low, high, raw_p, path, dpi=600):
    mpl.rcParams.update({"font.family":"Times New Roman", "mathtext.fontset":"stix",
                         "xtick.labelsize":23, "ytick.labelsize":23,
                         "font.size":19.5, "axes.linewidth":1.0, "xtick.direction":"out",
                         "ytick.direction":"out", "xtick.major.size":4.5,
                         "ytick.major.size":4.5, "axes.unicode_minus":True})
    fig = plt.figure(figsize=(16.8, 14.15), facecolor="white")
    grid = fig.add_gridspec(3,2, left=.128, right=.916, bottom=.112, top=.953,
                            hspace=.48,wspace=.46,height_ratios=[1,1,1.03])
    axes = grid.subplots()
    # Only reorder the display. Computation always uses live/dead pairs by proxy.
    order = [0, 2, 1, 3]
    r, p = r[order], p[order]
    mean_r = r[:,:,np.array(MONTHS)-1].mean(axis=2)
    np.testing.assert_allclose(mean_r[2:]-mean_r[:2], estimate, atol=1e-8)
    titles = ("RWI (Live trees)", "LWBI (Live trees)",
              "RWI (Dead trees)", "LWBI (Dead trees)")
    ink = "#1a3140"
    for i, ax in enumerate(axes.ravel()):
        ax.text(-.18, 1.035, "ABCDEF"[i], size=27.5, weight="bold", transform=ax.transAxes,
                ha="left", va="bottom")
        if i < 4:
            im = ax.imshow(r[i], cmap="RdBu_r", aspect="auto", origin="upper", vmin=-1, vmax=1)
            ax.set_title(titles[i], fontsize=24.0, pad=12)
            ax.set_xticks(np.arange(12),range(1,13))
            ax.set_yticks(np.arange(7),[f"{v} ({number(avg)})" for v,avg in zip(VARS,mean_r[i])])
            ax.tick_params(pad=4)
            for row,col in np.argwhere(p[i] < STAR_ALPHA):
                ax.text(col,row+0.09,"*",ha="center",va="center",fontsize=22.0,weight="bold",
                        color="black")
            if i % 2 == 0:
                ax.set_ylabel("Climate variable", fontsize=22.0, labelpad=7)
            if i >= 2:
                ax.set_xlabel("Month", fontsize=20.5, labelpad=3)
        else:
            j = i-4
            ax.set_title(f"{PROXIES[j]} (May–August)",fontsize=24.0,pad=12)
            ax.set_xlim(-.30,.30)
            ax.set_ylim(6.5,-.5)
            ax.set_xticks(np.arange(-.2,.21,.1))
            ax.xaxis.set_major_formatter(FuncFormatter(lambda v,pos: "0" if abs(v)<1e-7
                                                       else f"{v:.1f}".replace("-","−")))
            ax.set_yticks(range(7), VARS)
            ax.set_xlabel(r"Mean $\Delta r$ (dead − live)", fontsize=22.0,labelpad=5)
            if j==0:
                ax.set_ylabel("Climate variable", fontsize=22.0,labelpad=7)
            for row in (0,2,4,6):
                ax.axhspan(row-.5,row+.5,facecolor="#f1f4f6",lw=0,zorder=0)
            ax.axvline(0,color="#606975",lw=1.35,ls=(0,(4,3)),zorder=1)
            for row,(pt,lo,hi) in enumerate(zip(estimate[j],low[j],high[j])):
                if raw_p[j,row] < STAR_ALPHA:
                    side = 1 if pt >= 0 else -1
                    ax.annotate("*", xy=(hi if side > 0 else lo, row),
                                xytext=(side*5, -2.7), textcoords="offset points",
                                ha="left" if side > 0 else "right", va="center",
                                fontsize=22.0, weight="bold", color="black", zorder=4)
                ax.errorbar(pt,row,xerr=[[pt-lo],[hi-pt]],fmt="o",ms=8.5,
                            color=ink,elinewidth=2,capsize=4,capthick=1.55,zorder=3)
    fig.align_ylabels(axes[:,0])
    cax=fig.add_axes([.94,axes[1,1].get_position().y0,.013,
                      axes[0,1].get_position().y1-axes[1,1].get_position().y0])
    bar=fig.colorbar(im,cax=cax,ticks=np.linspace(-1,1,9))
    bar.ax.tick_params(labelsize=17.0)
    bar.set_label(r"First-difference correlation ($r$)",fontsize=22.0,labelpad=9)
    fig.savefig(path,facecolor="white",dpi=dpi,bbox_inches="tight",pad_inches=.16)
    plt.close(fig)


def main(path=TARGET, dpi=600):
    data = read_changes()
    r, p = monthly_correlations(data)
    interactions = mixed_effects(data)
    expected = (r[1::2]-r[0::2])[:,:,np.array(MONTHS)-1]
    np.testing.assert_allclose(interactions,expected,atol=1e-8)
    estimate = interactions.mean(axis=2)
    low,high,raw_p,q = paired_bootstrap(data,estimate)
    for j, proxy in enumerate(PROXIES):
        for k, var in enumerate(VARS):
            print(f"{proxy} {var}: P = {raw_p[j,k]:.5f}, BH q = {q[j,k]:.5f}")
    path = Path(path)
    path.parent.mkdir(parents=True,exist_ok=True)
    render(r,p,estimate,low,high,raw_p,path,dpi)
    print("Saved",path)
    return estimate,low,high,q


if __name__ == "__main__":
    main()
