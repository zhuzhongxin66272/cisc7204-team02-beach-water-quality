import sys, io, json
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from lifelines import KaplanMeierFitter

D, O, F = sys.argv[1], sys.argv[2], sys.argv[3]
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.edgecolor": "#8a8a85", "axes.labelcolor": "#33332f",
                     "xtick.color": "#55554f", "ytick.color": "#55554f", "axes.grid": True,
                     "grid.color": "#e6e5e0", "grid.linewidth": 0.6, "figure.dpi": 200})
INK, MUTED = "#22221f", "#6b6b65"
ORDER = ["Butterfly Beach", "Golden Beach", "Repulse Bay Beach", "Shek O Beach",
         "Clear Water Bay First Beach", "Silver Mine Bay Beach"]
COL = dict(zip(ORDER, ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300"]))
SHORT = {"Butterfly Beach": "Butterfly", "Golden Beach": "Golden", "Repulse Bay Beach": "Repulse Bay",
         "Shek O Beach": "Shek O", "Clear Water Bay First Beach": "Clear Water Bay 1st",
         "Silver Mine Bay Beach": "Silver Mine Bay"}

# data
t = open(f"{D}/CISC7204_EPD_beach_2021_2025_combined.csv", encoding="utf-8-sig").read()
dfs = []
for p in [p for p in t.split("### YEAR ") if p.strip()]:
    y, body = p.split("\n", 1)
    d = pd.read_csv(io.StringIO(body)); d.columns = ["beach", "date", "ecoli"]; dfs.append(d)
epd = pd.concat(dfs); epd["beach"] = epd.beach.str.strip()
epd["date"] = pd.to_datetime(epd.date, format="%d/%m/%Y")
r = pd.read_csv(f"{D}/daily_SKW_RF_ALL.csv", skiprows=2, encoding="utf-8-sig"); r.columns = ["y", "m", "d", "v", "c"]
r = r[pd.to_numeric(r.y, errors="coerce").notna()].copy()
r["date"] = pd.to_datetime(dict(year=r.y.astype(int), month=r.m.astype(int), day=r.d.astype(int)))
r["mm"] = pd.to_numeric(r.v, errors="coerce")
skw = r.set_index("date").mm

# ---------- Figure 3: worked example, Shek O Beach, Oct 2023
E = pd.read_csv(f"{O}/events_30mm_120pct_gap7.csv", parse_dates=["start", "end"])
ev = E[(E.beach == "Shek O Beach") & (E.start == "2023-10-08")].iloc[0]
s = epd[(epd.beach == "Shek O Beach") & (epd.date >= "2023-09-16") & (epd.date <= "2023-11-15")].sort_values("date")
base = s[s.date < ev.start].tail(3)
post = s[s.date > ev.end]
rec_date = ev.end + pd.Timedelta(days=int(ev.days))
fig, (a1, a2) = plt.subplots(2, 1, figsize=(6.6, 3.9), sharex=True, gridspec_kw=dict(height_ratios=[1, 2.2], hspace=0.08))
rr = skw.loc["2023-09-16":"2023-11-15"]
a1.bar(rr.index, rr.values, width=0.8, color="#86b6ef", edgecolor="none")
a1.set_ylabel("Rain (mm)\nSKW station", fontsize=8)
a1.axvspan(ev.start - pd.Timedelta(hours=12), ev.end + pd.Timedelta(hours=12), color="#e6e5e0", zorder=0)
a1.text(ev.start - pd.Timedelta(days=1), rr.max() * 0.82, f"Event: {ev.start:%d}–{ev.end:%d} Oct, {ev.total_mm:.1f} mm", ha="right", fontsize=8, color=INK)
a2.axvspan(ev.start - pd.Timedelta(hours=12), ev.end + pd.Timedelta(hours=12), color="#e6e5e0", zorder=0)
a2.plot(s.date, s.ecoli, color="#8a8a85", lw=1, zorder=1)
a2.scatter(s.date, s.ecoli, s=18, color="#8a8a85", zorder=2, edgecolor="white", linewidth=0.8)
a2.scatter(base.date, base.ecoli, s=34, color="#2a78d6", zorder=3, edgecolor="white", linewidth=1, label="3 baseline samples")
a2.axhline(ev.baseline, color="#2a78d6", lw=1, ls="--")
a2.axhline(ev.baseline * 1.2, color="#eb6834", lw=1.2)
a2.text(pd.Timestamp("2023-09-16"), ev.baseline * 0.62, f"Baseline geometric mean {ev.baseline:.1f}", fontsize=7.5, color="#1c5cab")
a2.text(pd.Timestamp("2023-09-16"), ev.baseline * 1.2 * 1.25, f"Recovery threshold 120% = {ev.baseline*1.2:.1f}", fontsize=7.5, color="#b04a1f")
fp = post.iloc[0]
a2.annotate(f"First post-event sample\n{fp.ecoli:.0f} cfu/100 mL", (fp.date, fp.ecoli), xytext=(18, -6), textcoords="offset points", fontsize=7.5, color=INK, arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.7))
rv = post[post.date == rec_date].iloc[0]
a2.scatter([rv.date], [rv.ecoli], s=60, facecolor="none", edgecolor="#eb6834", linewidth=1.6, zorder=4)
a2.annotate(f"Recovered: day {int(ev.days)}", (rv.date, rv.ecoli), xytext=(10, -18), textcoords="offset points", fontsize=7.5, color=INK, arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.7))
a2.set_yscale("log"); a2.set_ylabel("E. coli (cfu per 100 mL, log)")
a2.legend(loc="upper right", frameon=False, fontsize=7.5)
import matplotlib.dates as mdates
a2.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
fig.savefig(f"{F}/fig3_worked_example.png", bbox_inches="tight", facecolor="white")
plt.close(fig)
json.dump(dict(start=str(ev.start.date()), end=str(ev.end.date()), total=ev.total_mm, base=ev.baseline,
               base_vals=base.ecoli.tolist(), base_dates=[str(x.date()) for x in base.date],
               first=float(fp.ecoli), first_date=str(fp.date.date()), rec_date=str(rec_date.date()), rec_val=float(rv.ecoli), days=int(ev.days)),
          open(f"{O}/worked_example.json", "w"))

# ---------- Figure 4: KM curves
V = E[E.status.isin(["recovered", "censored"])]
fig, ax = plt.subplots(figsize=(6.6, 3.4))
kmf = KaplanMeierFitter()
ends = []
for b in ORDER:
    g = V[V.beach == b]
    kmf.fit(g.days, g.event)
    sf = kmf.survival_function_.iloc[:, 0]
    ax.step(sf.index, sf.values, where="post", color=COL[b], lw=2)
    ends.append((b, sf.loc[:30].iloc[-1]))
ax.axhline(0.5, color=MUTED, lw=0.8, ls=":")
ax.text(30.3, 0.5, "median", fontsize=7, color=MUTED, va="center")
ax.set_xlim(0, 32); ax.set_ylim(0, 1.02)
ax.set_xlabel("Days after the end of the rain event"); ax.set_ylabel("Share of events not yet recovered")
ax.legend([plt.Line2D([], [], color=COL[b], lw=2) for b in ORDER], [SHORT[b] for b in ORDER], frameon=False, fontsize=7, ncol=3, loc="upper center", bbox_to_anchor=(0.45, 1.16))
fig.savefig(f"{F}/fig4_km_curves.png", bbox_inches="tight", facecolor="white")
plt.close(fig)

# ---------- Figure 5: sensitivity grid (KM median days)
sets = [("30mm_120pct_gap1", "30 mm, 120%,\nno merge"), ("30mm_120pct_gap7", "30 mm, 120%\n(main)"),
        ("50mm_120pct_gap7", "50 mm,\n120%"), ("30mm_100pct_gap7", "30 mm,\n100%"), ("30mm_150pct_gap7", "30 mm,\n150%")]
M = pd.DataFrame({lab: pd.read_csv(f"{O}/summary_{k}.csv").set_index("beach").km_median for k, lab in sets}).loc[ORDER]
fig, ax = plt.subplots(figsize=(6.6, 2.7))
ramp = matplotlib.colors.LinearSegmentedColormap.from_list("b", ["#cde2fb", "#6da7ec", "#256abf", "#0d366b"])
im = ax.imshow(M.values, cmap=ramp, vmin=5, vmax=15, aspect="auto")
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        v = M.values[i, j]
        ax.text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=8.5, color="white" if v >= 10 else INK)
ax.set_xticks(range(M.shape[1]), M.columns, fontsize=7.5); ax.set_yticks(range(M.shape[0]), [SHORT[b] for b in ORDER])
ax.grid(False); ax.tick_params(length=0)
for sp in ax.spines.values(): sp.set_visible(False)
ax.set_xticks(np.arange(-.5, M.shape[1]), minor=True); ax.set_yticks(np.arange(-.5, M.shape[0]), minor=True)
ax.grid(which="minor", color="white", linewidth=2); ax.tick_params(which="minor", length=0)
cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02); cb.set_label("KM median days", fontsize=7.5); cb.outline.set_visible(False)
fig.savefig(f"{F}/fig5_sensitivity.png", bbox_inches="tight", facecolor="white")
plt.close(fig)
M.to_csv(f"{O}/sensitivity_grid.csv")

# ---------- Figure 6: dashboard wireframe
fig, ax = plt.subplots(figsize=(6.6, 3.5)); ax.set_xlim(-2, 102); ax.set_ylim(-2, 62); ax.axis("off")
def box(x, y, w, h, title, sub="", fc="#f4f3ef"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.3,rounding_size=1.2", fc=fc, ec="#b9b8b0", lw=0.9))
    ax.text(x + 1.5, y + h - 2.6, title, fontsize=8, color=INK, weight="bold", va="top")
    if sub: ax.text(x + 1.5, y + h - 6.2, sub, fontsize=7, color=MUTED, va="top", wrap=True)
box(0, 52, 100, 7.5, "Filters:  Beach ▾   Year ▾   Season ▾   Event rule ▾   Recovery threshold ▾", fc="#e8f0fb")
box(0, 27, 38, 23, "A. Folium beach map", "Six beaches and four HKO\nstations; marker size =\nKM median days; click a\nbeach to filter B–D")
box(40, 27, 60, 23, "B. Event-aligned recovery curves", "E. coli ratio to baseline (log) against days since\nevent end; one line per event; selected beach\nhighlighted, others in grey")
box(0, 0, 38, 25, "C. Recovery ranking", "Median days with IQR, valid\nevents, recovered count and\ncensored share; table view\ntoggle for every chart")
box(40, 0, 29, 25, "D. KM curves", "Kaplan–Meier curves;\nupdate with the\nevent and recovery\nsettings above")
box(71, 0, 29, 25, "E. Event table", "Event dates, rainfall,\nbaseline, first sample,\nstatus; CSV download")
fig.savefig(f"{F}/fig6_dashboard_wireframe.png", bbox_inches="tight", facecolor="white")
plt.close(fig)
print(M)
