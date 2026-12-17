import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import pearsonr, rankdata, ttest_ind
from matplotlib.gridspec import GridSpec
mpl.rcParams["mathtext.fontset"]="stix"
mpl.rcParams["font.family"]="Times New Roman"
mpl.rcParams["savefig.dpi"]=600
mpl.rcParams["font.size"]=24
mpl.rcParams["axes.labelsize"]=26
mpl.rcParams["xtick.labelsize"]=23
mpl.rcParams["ytick.labelsize"]=23
mpl.rcParams["legend.fontsize"]=21
trw_dir = "D:/data/04 Tree rings"
# Fig. 3 F and G. Rebuild the same core-level indices as the Spline chronologies.
# Run this file with Python on the data workstation. Rscript 4.4.1 has dplR 1.7.8. Welch tests use SciPy >= 1.11.
from pathlib import Path
import subprocess
import tempfile
import shutil
outdir = Path("D:/results")
outfile = outdir / "Fig. 3.png"
rcode = r"""
suppressPackageStartupMessages(library(dplR))
dst <- commandArgs(trailingOnly=TRUE)[1]
files <- c("HDY1","HDY2","HDY_BLW1","HDY_BLW2")
result <- list()
for (j in seq_along(files)) {
  f <- files[j]
  txt <- readLines(file.path(commandArgs(trailingOnly=TRUE)[2],paste0(f,".rwl")), warn=FALSE)
  stopifnot(all(!nzchar(trimws(txt[1:3]))))
  tmp <- tempfile(fileext=".rwl")
  writeLines(txt[-(1:3)], tmp)
  invisible(capture.output(raw <- read.rwl(tmp,format="tucson")))
  unlink(tmp)
  if (j <= 2) {
    # dplR decodes Tucson ring widths in mm. Check the raw values plotted in A.
    write.csv(raw, file.path(dirname(dst), paste0(f, "_mm.csv")))
  }
  # Detrend over the full record before selecting the common analysis period.
  rwi <- detrend(raw, method="Spline", nyrs=30)
  ch <- chron(rwi, prefix="")
  ref <- read.csv(file.path("D:/data/05 Detrending", paste0(f,".csv")))
  stopifnot(all(rownames(ch)==ref$year),all(ch$samp.depth==ref$samp.depth),
            max(abs(ch$std-ref$Spline)) < 1e-10)
  # The terminal A/B distinguishes cores from the same tree. Preserve site prefixes.
  stopifnot(all(grepl("[0-9][AB]$", names(rwi))))
  tree <- sub("[AB]$","",names(rwi))
  ids <- data.frame(tree=as.integer(factor(tree)),
                    core=ifelse(endsWith(names(rwi),"A"),1L,2L),row.names=names(rwi))
  stopifnot(!anyDuplicated(ids),length(unique(tree))==c(27,8,27,3)[j])
  yr <- as.integer(rownames(rwi))
  x <- rwi[yr>=1937 & yr<=2022,,drop=FALSE]
  stopifnot(all(as.integer(rownames(x))==1937:2022))
  # dplR rbar.tot is the mean across all eligible pairs of cores.
  # For EPS, dplR accounts for repeated cores via tree IDs and rbar.eff.
  win <- rwi.stats.running(x, ids=ids, method="pearson", prewhiten=FALSE,
           window.length=21,window.overlap=20,first.start=1,
           min.corr.overlap=21,round.decimals=NA)
  full <- rwi.stats(x,ids=ids,method="pearson",prewhiten=FALSE,
                    min.corr.overlap=21,round.decimals=NA)
  full <- data.frame(start.year=1937,mid.year=NA_integer_,end.year=2022,full)
  stopifnot(all(win$mid.year==1947:2012))
  # Independently check all 264 moving-window correlations using complete cores.
  for (i in seq_len(nrow(win))) {
    z <- as.matrix(x[i:(i+20),,drop=FALSE])
    z <- z[,colSums(is.finite(z))==21,drop=FALSE]
    if (ncol(z)<2) {
      stopifnot(is.na(win$rbar.tot[i]),is.na(win$eps[i]))
    } else {
      ct <- cor(z)
      stopifnot(abs(mean(ct[lower.tri(ct)])-win$rbar.tot[i]) < 1e-9)
    }
  }
  d <- rbind(full,win)
  expected <- with(d,n*rbar.eff/(1+(n-1)*rbar.eff))
  stopifnot(isTRUE(all.equal(expected,d$eps,tolerance=1e-9)))
  result[[j]] <- data.frame(Rbar_panel=if(j<=2)"Fig. 3F" else NA_character_, EPS_panel=if(j<=2)"Fig. 3G" else NA_character_,
      proxy=if(j<=2)"RWI" else "LWBI", group=if(j%%2==1)"Live" else "Dead",
      period=ifelse(is.na(d$mid.year),"Full","Moving"),start=d$start.year,
      center=d$mid.year,end=d$end.year,Rbar=d$rbar.tot,EPS=d$eps,
      pairs=d$n.tot,trees_used_for_EPS=d$n,Rbar_between=d$rbar.bt,
      Rbar_effective=d$rbar.eff,series_file=paste0(f,".rwl"))
}
write.csv(do.call(rbind,result),dst,row.names=FALSE,na="")
"""
rscript = Path(r"C:/Program Files/R/R-4.4.1/bin/Rscript.exe")
if not rscript.is_file():
    rscript=shutil.which("Rscript")
    if not rscript:
        raise RuntimeError("Rscript and dplR are required.")
with tempfile.TemporaryDirectory() as temp:
    path=Path(temp)/"stats.R"
    path.write_text(rcode,encoding="utf-8")
    tmp_csv=Path(temp)/"statistics.csv"
    subprocess.run([str(rscript),"--vanilla",str(path),str(tmp_csv),trw_dir],check=True)
    stats=pd.read_csv(tmp_csv)
    raw_mm = {tag: pd.read_csv(Path(temp)/(tag+"_mm.csv"),index_col=0)
              for tag in ("HDY1","HDY2")}
    assert len(stats)==268 and stats.query("period=='Moving'").EPS.count()==262

print(stats.query("period=='Full'").to_string(index=False))

rw_live_file=r"D:/data/05 Detrending/HDY1.csv"
rw_dead_file=r"D:/data/05 Detrending/HDY2.csv"
bi_live_file=r"D:/data/05 Detrending/HDY_BLW1.csv"
bi_dead_file=r"D:/data/05 Detrending/HDY_BLW2.csv"
outdir.mkdir(parents=True,exist_ok=True)
method="Spline"
window=21
min_periods=21
plot_start_year=1937
std_xticks=[1950,1970,1990,2010]
# Use muted tones for individual cores. Keep the top series narrower
# and translucent so the underlying line remains visible at crossings.
live_color = "#C36A19"
dead_color = "#343537"
raw_styles = {
    "Live": dict(color="#DE9759", alpha=0.28, linewidth=0.95),
    "Dead": dict(color="#696969", alpha=0.29, linewidth=0.95),
}
mean_styles = {
    "Live": dict(color=live_color, alpha=0.91, linewidth=4.1),
    "Dead": dict(color=dead_color, alpha=0.74, linewidth=3.3),
}
series_styles = {
    "Live": dict(color=live_color, alpha=0.90, linewidth=2.85),
    "Dead": dict(color=dead_color, alpha=0.73, linewidth=2.3),
}
break_color="blue"
def pettitt_test(annual_difference):
    """Return the last year of the first segment, K and the two-sided approximate P."""
    series = annual_difference.dropna().sort_index()
    x = series.to_numpy(dtype=float)
    n = len(x)
    if n < 3 or not np.isfinite(x).all() or not series.index.is_unique:
        raise ValueError("Pettitt test requires at least three finite observations with unique years.")
    if np.ptp(x) == 0:
        raise ValueError("Pettitt test cannot locate a change in a constant series.")

    # Pettitt (1979). Scan all n-1 splits. Use midranks for tied observations.
    ranks = rankdata(x, method="average")
    splits = np.arange(1, n)
    u = 2.0 * np.cumsum(ranks)[:-1] - splits * (n + 1)
    # In case of equal absolute maxima, take the earliest split.
    idx = int(np.argmax(np.abs(u)))
    k = float(abs(u[idx]))
    p_approx = min(1.0, 2.0 * np.exp(-6.0 * k**2 / (n**3 + n**2)))
    return int(series.index[idx]), k, p_approx



def welch_trw_tests(raw_mm, common_years, split):
    """Console only. Each tree contributes at most one observation per test."""
    years = np.asarray(common_years, dtype=int)
    # Average any paired A/B cores within each tree-year before averaging over years.
    def tree_series(tag):
        x = raw_mm[tag].loc[years].T
        tree = x.index.str.replace(r"[AB]$", "", regex=True)
        return x.groupby(tree).mean().T

    live, dead = tree_series("HDY1"), tree_series("HDY2")
    if not live.columns.intersection(dead.columns).empty:
        raise ValueError("A tree ID occurs in both groups.")
    before, after = years < split, years > split
    if not before.any() or not after.any():
        raise ValueError("The selected split does not leave two non-empty periods.")
    print("Two-sided Welch t tests of TRW (live minus dead, mm; tree as sampling unit)")
    print("Period means weight trees equally; Fig. 3A averages annual core means.")
    # As in the table, omit the boundary year from both period means.
    # The period tests condition on the data-selected split.
    for mask in (before, after):
        a = live.loc[mask].mean().dropna()
        b = dead.loc[mask].mean().dropna()
        if min(len(a), len(b)) < 2:
            raise ValueError("Too few trees for the period comparison.")
        test = ttest_ind(a, b, equal_var=False)
        ci = test.confidence_interval()
        print(f"{years[mask][0]}-{years[mask][-1]}: Live={a.mean():.3f} (n={len(a)}), "
              f"Dead={b.mean():.3f} (n={len(b)}), difference={a.mean()-b.mean():.3f} mm, "
              f"95% CI [{ci.low:.3f}, {ci.high:.3f}], "
              f"t({test.df:.2f})={test.statistic:.4f}, P={test.pvalue:.8g}")

    # Scan ALL common years, including the split year. Holm controls family-wise
    # error across annual comparisons, even when years are dependent.
    valid = (live.count(axis=1).to_numpy() >= 2) & (dead.count(axis=1).to_numpy() >= 2)
    if not valid.any():
        raise ValueError("Insufficient trees for any annual Welch comparison.")
    p = ttest_ind(live.loc[valid].to_numpy(), dead.loc[valid].to_numpy(),
                  axis=1, equal_var=False, nan_policy="omit").pvalue
    if not np.isfinite(p).all():
        raise ValueError("Undefined annual Welch P value. Check tree-level variances.")
    order = np.argsort(p)
    adjusted = np.full(len(years), np.nan)
    adjusted[np.flatnonzero(valid)[order]] = np.minimum(
        1.0, np.maximum.accumulate(p[order] * np.arange(len(p), 0, -1)))
    gap = (live.mean(axis=1) - dead.mean(axis=1)).to_numpy()
    lower = gap > 0
    significant = lower & (adjusted < 0.05)
    print(f"Annual Welch tests: Holm correction across {len(p)} years "
          f"({years[valid][0]}-{years[valid][-1]}), alpha=0.05.")
    if significant.any():
        i = np.flatnonzero(significant)[0]
        print(f"First year with significantly lower mean TRW in dead trees: {years[i]} "
              f"(live - dead = {gap[i]:.3f} mm, Holm P={adjusted[i]:.8g}).")
    else:
        print("No year with significantly lower mean TRW in dead trees after Holm correction.")
    print(f"After {split}: dead mean lower in {lower[after].sum()}/{after.sum()} years, "
          f"significantly lower in {significant[after].sum()}/{valid[after].sum()} tested years.")
    print("First detection is not an exact biological onset date.")


def read_rwl(path):
    # Tucson end marker 999 = 0.01 mm, -9999 = 0.001 mm. Return millimetres.
    data={}
    scale_mm={}
    with open(path,"r",encoding="utf-8") as f:
        for line in f:
            line=line.rstrip()
            if not line:
                continue
            parts=line.split()
            if len(parts)<3:
                continue
            series=parts[0]
            try:
                start_year=int(parts[1])
            except:
                continue
            values=parts[2:]
            for i,v in enumerate(values):
                try:
                    val=int(v)
                except:
                    continue
                if val in (999,-9999):
                    scale_mm[series] = 0.01 if val==999 else 0.001
                    break
                if val==9990:
                    continue
                year=start_year+i
                if series not in data:
                    data[series]={}
                data[series][year]=val
    all_years=sorted({y for s in data.values() for y in s.keys()})
    df=pd.DataFrame(index=all_years)
    for series,year_vals in data.items():
        df[series]=pd.Series(year_vals)*scale_mm[series]
    df.index.name="year"
    return df.sort_index()
def prepare_annual_pair(df):
    live_name=f"{method}_live"
    dead_name=f"{method}_dead"
    annual=df[["year",live_name,dead_name]].dropna(subset=["year"]).copy()
    annual["year"]=annual["year"].astype(int)
    annual=annual[annual["year"]>=plot_start_year]
    if annual.empty:
        raise ValueError("No available data in the selected analysis period")
    annual=annual.groupby("year")[[live_name,dead_name]].mean().sort_index()
    full_years=np.arange(plot_start_year,int(annual.index.max())+1)
    return annual.reindex(full_years)
def centered_annual_std(annual):
    live_name=f"{method}_live"
    dead_name=f"{method}_dead"
    live_std=annual[live_name].rolling(window=window,min_periods=min_periods,center=True).std()
    dead_std=annual[dead_name].rolling(window=window,min_periods=min_periods,center=True).std()
    common=live_std.notna()&dead_std.notna()
    return live_std.where(common),dead_std.where(common)
def mean_dead_live_ratio(dead_std,live_std):
    ratio=(dead_std/live_std).replace([np.inf,-np.inf],np.nan)
    return ratio.mean()
def corr_text(df):
    tmp=df[["live","dead"]].dropna()
    if len(tmp)>=3:
        r,p=pearsonr(tmp["live"],tmp["dead"])
        return rf"$\it{{r}}$ = {r:.2f}, $\it{{P}}$ < 0.001" if p<0.001 else rf"$\it{{r}}$ = {r:.2f}, $\it{{P}}$ = {p:.3f}"
    return r"$\it{r}$ = NA"
def set_year_limits(ax,years,series,require_both=False):
    years=np.asarray(years,dtype=float)
    values=np.column_stack([np.asarray(item,dtype=float) for item in series])
    finite=np.isfinite(values)
    valid=np.isfinite(years)&(finite.all(axis=1) if require_both else finite.any(axis=1))
    if valid.any():
        ax.set_xlim(float(years[valid].min())-1,float(years[valid].max())+1)
    else:
        ax.text(0.5,0.5,"No valid observations",transform=ax.transAxes,ha="center",va="center",fontsize=16)
def add_break_line(ax, year, *, label=False):
    ax.axvline(year, ymin=0.13 if label else 0, color=break_color,
               linestyle="--", linewidth=1.8, zorder=6)
    if label:
        ax.text(year,0.04,str(year),color=break_color,ha="center",va="bottom",
                transform=ax.get_xaxis_transform(),fontsize=20,zorder=20)


def panel_stat(ax, text):
    # Centre the panel statistic above the curves.
    ax.text(0.5, 0.94, text, transform=ax.transAxes, ha="center", va="top",
            fontsize=22, zorder=10, bbox=dict(fc="white",ec="none",pad=1.6))



# Panel A and the R checks use the same two split files. HDY2 includes all dead cores.
live_raw = read_rwl(Path(trw_dir) / "HDY1.rwl")
dead_raw = read_rwl(Path(trw_dir) / "HDY2.rwl")
live_cols, dead_cols = list(live_raw), list(dead_raw)
df_trw = live_raw.join(dead_raw, how="outer")
for tag, cols in (("HDY1",live_cols),("HDY2",dead_cols)):
    raw_group=df_trw[cols]
    ref_mm=raw_mm[tag]
    assert set(raw_group)==set(ref_mm)
    np.testing.assert_allclose(raw_group[ref_mm.columns],ref_mm.reindex(raw_group.index),
                               equal_nan=True,atol=1e-8)
live_mean=df_trw[live_cols].mean(axis=1,skipna=True)
dead_mean=df_trw[dead_cols].mean(axis=1,skipna=True)
compare_df=pd.DataFrame({"live":live_mean,"dead":dead_mean}).dropna()
compare_df=compare_df.loc[compare_df.index>=plot_start_year]
# Use the same raw mean series and common years as in panel A.
trw_difference = compare_df["live"] - compare_df["dead"]
break_year, pettitt_k, pettitt_p = pettitt_test(trw_difference)
print(
    f"Pettitt test (mean raw TRW, live - dead, "
    f"{trw_difference.index.min()}-{trw_difference.index.max()}, n={len(trw_difference)}): "
    f"change point = {break_year} (last year of first segment), "
    f"K = {pettitt_k:g}, approximate two-sided P = {pettitt_p:.6g}"
)
# Keep the original panel A table convention: exclude the boundary year from both means.
before_mask=compare_df.index<break_year
after_mask=compare_df.index>break_year
live_before=compare_df.loc[before_mask,"live"].mean()
dead_before=compare_df.loc[before_mask,"dead"].mean()
live_after=compare_df.loc[after_mask,"live"].mean()
dead_after=compare_df.loc[after_mask,"dead"].mean()
print(f"Before {break_year}: Live={live_before:.2f} mm, Dead={dead_before:.2f} mm, Dead/Live={dead_before/live_before*100:.1f}%")
print(f"After {break_year}: Live={live_after:.2f} mm, Dead={dead_after:.2f} mm, Dead/Live={dead_after/live_after*100:.1f}%")
welch_trw_tests(raw_mm, compare_df.index, break_year)
rw_live_df=pd.read_csv(rw_live_file)[["year",method]].copy()
rw_dead_df=pd.read_csv(rw_dead_file)[["year",method]].copy()
bi_live_df=pd.read_csv(bi_live_file)[["year",method]].copy()
bi_dead_df=pd.read_csv(bi_dead_file)[["year",method]].copy()
for df in [rw_live_df,rw_dead_df,bi_live_df,bi_dead_df]:
    df["year"]=pd.to_numeric(df["year"],errors="coerce")
    df[method]=pd.to_numeric(df[method],errors="coerce")
df_rw=pd.merge(rw_live_df[["year",method]],rw_dead_df[["year",method]],on="year",how="outer",suffixes=("_live","_dead")).sort_values("year").reset_index(drop=True)
df_bi=pd.merge(bi_live_df[["year",method]],bi_dead_df[["year",method]],on="year",how="outer",suffixes=("_live","_dead")).sort_values("year").reset_index(drop=True)
rw_annual=prepare_annual_pair(df_rw)
bi_annual=prepare_annual_pair(df_bi)
rw_live_std,rw_dead_std=centered_annual_std(rw_annual)
bi_live_std,bi_dead_std=centered_annual_std(bi_annual)
rw_plot=pd.DataFrame({"year":rw_annual.index.to_numpy(),"live":rw_annual[f"{method}_live"].to_numpy(),"dead":rw_annual[f"{method}_dead"].to_numpy(),"live_std":rw_live_std.to_numpy(),"dead_std":rw_dead_std.to_numpy()})
bi_plot=pd.DataFrame({"year":bi_annual.index.to_numpy(),"live":bi_annual[f"{method}_live"].to_numpy(),"dead":bi_annual[f"{method}_dead"].to_numpy(),"live_std":bi_live_std.to_numpy(),"dead_std":bi_dead_std.to_numpy()})
text_rw=corr_text(rw_plot)
text_bi=corr_text(bi_plot)
ratio_D=mean_dead_live_ratio(rw_plot["dead_std"],rw_plot["live_std"])
ratio_E=mean_dead_live_ratio(bi_plot["dead_std"],bi_plot["live_std"])
ratio_D_text="Dead/Live = NA" if pd.isna(ratio_D) else f"Dead/Live = {ratio_D:.1f}"
ratio_E_text="Dead/Live = NA" if pd.isna(ratio_E) else f"Dead/Live = {ratio_E:.1f}"
fig=plt.figure(figsize=(18.4,22.4))
gs=GridSpec(4,2,figure=fig,height_ratios=[1.32,1,1,1.04],hspace=0.21,wspace=0.225)
axA=fig.add_subplot(gs[0,:])
axB=fig.add_subplot(gs[1,0])
axC=fig.add_subplot(gs[1,1])
axD=fig.add_subplot(gs[2,0])
axE=fig.add_subplot(gs[2,1])
axF=fig.add_subplot(gs[3,0])
axG=fig.add_subplot(gs[3,1])
for panel in (axA, axB, axC, axD, axE, axF, axG):
    panel.tick_params(axis='both', direction='out', length=5, width=1.2, labelsize=23)
for group, columns in (("Live", live_cols), ("Dead", dead_cols)):
    for col in columns:
        axA.plot(df_trw.index, df_trw[col], zorder=1, **raw_styles[group])
axA.plot(df_trw.index, live_mean, zorder=20, **mean_styles["Live"])
axA.plot(df_trw.index, dead_mean, zorder=21, **mean_styles["Dead"])
axA.axvline(break_year,ymin=0.105,color=break_color,linestyle="--",linewidth=2.4,zorder=25)
ymin,ymax=axA.get_ylim()
yr=ymax-ymin
axA.text(break_year,ymin+yr*0.03,f"{break_year}",color=break_color,fontsize=22,ha="center",va="bottom",zorder=26)
table_data=[[f"Before {break_year}",f"{live_before:.2f}",f"{dead_before:.2f}"],[f"After {break_year}",f"{live_after:.2f}",f"{dead_after:.2f}"]]
table=axA.table(cellText=table_data,colLabels=["Period","Live (mm)","Dead (mm)"],cellLoc="center",loc="upper right",bbox=[0.61,0.69,0.38,0.28],colWidths=[0.42,0.29,0.29])
table.auto_set_font_size(False)
table.set_fontsize(21)
table.set_zorder(30)
for _,cell in table.get_celld().items():
    cell.set_linewidth(0.8)
    cell.set_facecolor((1,1,1,0.82))
    cell.set_zorder(30)
    cell.get_text().set_zorder(31)
axA.text(0.01,0.96,"A",transform=axA.transAxes,fontsize=36,fontweight="bold",va="top")
axA.set_ylabel("TRW (mm)")
axA.yaxis.set_major_locator(mpl.ticker.MultipleLocator(2))
legend_A = [
    Line2D([], [], label=group+" trees", color=raw_styles[group]["color"], alpha=0.55, linewidth=2.2)
    for group in ("Live", "Dead")
] + [
    Line2D([], [], label="Mean of "+group.lower()+" trees", **mean_styles[group])
    for group in ("Live", "Dead")
]
axA.legend(handles=legend_A,loc="upper left",bbox_to_anchor=(0.06,0.96),frameon=False,ncol=1,handlelength=2.2,handletextpad=0.7,borderpad=0.2,labelspacing=0.45,columnspacing=1.0,fontsize=19)
for spine in axA.spines.values():
    spine.set_linewidth(1.4)
axB.plot(rw_plot["year"],rw_plot["live"],**series_styles["Live"])
axB.plot(rw_plot["year"],rw_plot["dead"],**series_styles["Dead"])
axB.text(0.02,0.95,"B",transform=axB.transAxes,ha="left",va="top",fontsize=32,fontweight="bold")
panel_stat(axB, text_rw)
axB.set_ylabel("RWI")
axC.plot(bi_plot["year"],bi_plot["live"],**series_styles["Live"])
axC.plot(bi_plot["year"],bi_plot["dead"],**series_styles["Dead"])
axC.text(0.02,0.95,"C",transform=axC.transAxes,ha="left",va="top",fontsize=32,fontweight="bold")
panel_stat(axC, text_bi)
axC.set_ylabel("LWBI")
axD.plot(rw_plot["year"],rw_plot["live_std"],**series_styles["Live"])
axD.plot(rw_plot["year"],rw_plot["dead_std"],**series_styles["Dead"])
axD.text(0.02,0.95,"D",transform=axD.transAxes,ha="left",va="top",fontsize=32,fontweight="bold")
panel_stat(axD, ratio_D_text)
axD.set_ylabel("RWI variability")

axE.plot(bi_plot["year"],bi_plot["live_std"],**series_styles["Live"])
axE.plot(bi_plot["year"],bi_plot["dead_std"],**series_styles["Dead"])
axE.text(0.02,0.95,"E",transform=axE.transAxes,ha="left",va="top",fontsize=32,fontweight="bold")
panel_stat(axE, ratio_E_text)
axE.set_ylabel("LWBI variability")

set_year_limits(axA,df_trw.index.to_numpy(),[live_mean.to_numpy(),dead_mean.to_numpy()])
set_year_limits(axB,rw_plot["year"],[rw_plot["live"],rw_plot["dead"]])
set_year_limits(axC,bi_plot["year"],[bi_plot["live"],bi_plot["dead"]])
set_year_limits(axD,rw_plot["year"],[rw_plot["live_std"],rw_plot["dead_std"]],require_both=True)
set_year_limits(axE,bi_plot["year"],[bi_plot["live_std"],bi_plot["dead_std"]],require_both=True)
for panel in (axB,axC,axD,axE):
    lo,hi=panel.get_ylim()
    panel.set_ylim(lo-0.095*(hi-lo),hi+0.175*(hi-lo))
axD.set_xticks(std_xticks)
axE.set_xticks(std_xticks)
rw_std_years=rw_plot.loc[rw_plot["live_std"].notna()&rw_plot["dead_std"].notna(),"year"]
bi_std_years=bi_plot.loc[bi_plot["live_std"].notna()&bi_plot["dead_std"].notna(),"year"]
fig.align_ylabels([axA,axB,axD])
fig.align_ylabels([axC,axE])
print("RWI centered 21-year STD valid years:",f"{int(rw_std_years.min())}-{int(rw_std_years.max())}" if len(rw_std_years) else "none")
print("LWBI centered 21-year STD valid years:",f"{int(bi_std_years.min())}-{int(bi_std_years.max())}" if len(bi_std_years) else "none")
for ax in [axB,axC,axD,axE]:
    for spine in ax.spines.values():
        spine.set_linewidth(1.3)
def plot_quality(ax,letter,metric):
    ax.set_xlim(axD.get_xlim())
    ax.set_xticks(std_xticks)
    ax.set_xlabel("Year")
    ax.set_ylabel(f"RWI {metric}",fontsize=25)
    if metric=="Rbar":
        ax.set_ylim(0.395,1.015)
        ax.set_yticks([0.4,0.5,0.6,0.7,0.8,0.9])
    else:
        ax.set_ylim(0.68,1.069)
        ax.set_yticks([0.70,0.80,0.90,1.00])
        ax.axhline(.85,ls=(0,(3,2.3)),lw=1.65,color="#777777",zorder=1)
        ax.text(0.5, 0.85, "0.85", ha="center", va="center", color="#565656", fontsize=18,
                transform=ax.get_yaxis_transform(),bbox=dict(fc="white",ec="none",pad=1.5))
    for group in ("Live", "Dead"):
        sub=stats[(stats.proxy=="RWI")&(stats.group==group)&(stats.period=="Moving")]
        ax.plot(sub.center,sub[metric],zorder=4,label=group+" trees",**series_styles[group])
    ax.text(0.02,0.95,letter,transform=ax.transAxes,ha="left",va="top",fontsize=32,fontweight="bold")
    for spine in ax.spines.values():
        spine.set_linewidth(1.3)

plot_quality(axF,"F","Rbar")
plot_quality(axG,"G","EPS")
fig.align_ylabels([axA,axB,axD,axF])
fig.align_ylabels([axC,axE,axG])
fig.savefig(outfile,bbox_inches="tight")
plt.close(fig)
print("Saved figure:", outfile)
