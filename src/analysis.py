import io, sys, json
import numpy as np, pandas as pd
from lifelines import KaplanMeierFitter
from lifelines.statistics import multivariate_logrank_test

D = sys.argv[1]
OUT = sys.argv[2]
EV_MM = float(sys.argv[3]) if len(sys.argv) > 3 else 30.0
REC = float(sys.argv[4]) if len(sys.argv) > 4 else 1.2
GAP = int(sys.argv[5]) if len(sys.argv) > 5 else 1
TAG = f"{int(EV_MM)}mm_{int(REC*100)}pct_gap{GAP}"

BEACHES = {
    "Butterfly Beach": "TU1", "Golden Beach": "TU1",
    "Repulse Bay Beach": "SKW", "Shek O Beach": "SKW",
    "Clear Water Bay First Beach": "JKB", "Silver Mine Bay Beach": "PEN",
}

# ---- EPD
t = open(f"{D}/CISC7204_EPD_beach_2021_2025_combined.csv", encoding="utf-8-sig").read()
dfs = []
for p in [p for p in t.split("### YEAR ") if p.strip()]:
    y, body = p.split("\n", 1)
    d = pd.read_csv(io.StringIO(body)); d.columns = ["beach", "date", "ecoli"]; d["file_year"] = int(y)
    dfs.append(d)
epd_all = pd.concat(dfs, ignore_index=True)
epd_all["beach"] = epd_all.beach.str.strip()
epd_all["date"] = pd.to_datetime(epd_all.date, format="%d/%m/%Y")
epd_all["ecoli"] = pd.to_numeric(epd_all.ecoli)
epd = epd_all[epd_all.beach.isin(BEACHES)].copy()
epd["station"] = epd.beach.map(BEACHES)

# ---- HKO
rain = {}
for st in ["PEN", "JKB", "SKW", "TU1"]:
    r = pd.read_csv(f"{D}/daily_{st}_RF_ALL.csv", skiprows=2, encoding="utf-8-sig")
    r.columns = ["y", "m", "d", "v", "c"]
    r = r[pd.to_numeric(r.y, errors="coerce").notna()].copy()
    r["date"] = pd.to_datetime(dict(year=r.y.astype(int), month=r.m.astype(int), day=r.d.astype(int)))
    r["mm"] = pd.to_numeric(r.v.replace({"Tr": "0.05"}), errors="coerce")
    r = r[(r.date >= "2020-12-01") & (r.date <= "2025-12-31")].set_index("date")
    rain[st] = r[["mm", "c"]]

def events_for(st):
    r = rain[st].loc["2021-01-01":"2025-12-31"]
    wet = r.index[r.mm >= EV_MM]
    ev = []
    for day in wet:
        if ev and (day - ev[-1]["end"]).days <= GAP:
            ev[-1]["end"] = day; ev[-1]["peak"] = max(ev[-1]["peak"], r.mm[day]); ev[-1]["total"] += r.mm[day]
        else:
            ev.append(dict(start=day, end=day, peak=r.mm[day], total=r.mm[day]))
    return ev

rows = []
for beach, st in BEACHES.items():
    s = epd[epd.beach == beach].sort_values("date")
    ev = events_for(st)
    for i, e in enumerate(ev):
        pre = s[(s.date < e["start"]) & (s.date >= e["start"] - pd.Timedelta(days=30))].tail(3)
        nxt = ev[i + 1]["start"] if i + 1 < len(ev) else pd.Timestamp("2026-01-31")
        base = np.exp(np.log(pre.ecoli.clip(lower=1)).mean()) if len(pre) == 3 else np.nan
        post = s[(s.date > e["end"]) & (s.date <= e["end"] + pd.Timedelta(days=30))]
        post_before_next = post[post.date < nxt]
        rec = dict(beach=beach, station=st, start=e["start"], end=e["end"], peak_mm=e["peak"],
                   total_mm=e["total"], n_base=len(pre), baseline=base,
                   month=e["start"].month, year=e["start"].year)
        rec["season"] = {12: "Winter", 1: "Winter", 2: "Winter", 3: "Spring", 4: "Spring", 5: "Spring",
                         6: "Summer", 7: "Summer", 8: "Summer"}.get(e["start"].month, "Autumn")
        rec["rain_7d"] = rain[st].mm.loc[e["start"] - pd.Timedelta(days=6): e["end"]].sum()
        if np.isnan(base):
            rec["status"] = "no_baseline"; rows.append(rec); continue
        if len(post_before_next) == 0:
            rec["status"] = "no_post_sample"; rows.append(rec); continue
        first = post_before_next.iloc[0]
        rec["first_post_ecoli"] = first.ecoli
        rec["first_post_days"] = (first.date - e["end"]).days
        rec["first_post_ratio"] = first.ecoli / base
        ok = post_before_next[post_before_next.ecoli <= REC * base]
        if len(ok):
            rec["status"] = "recovered"; rec["days"] = (ok.iloc[0].date - e["end"]).days; rec["event"] = 1
        else:
            rec["status"] = "censored"
            rec["days"] = (post_before_next.iloc[-1].date - e["end"]).days; rec["event"] = 0
        rec["n_post"] = len(post_before_next)
        rows.append(rec)

R = pd.DataFrame(rows)
R.to_csv(f"{OUT}/events_{TAG}.csv", index=False)
V = R[R.status.isin(["recovered", "censored"])].copy()

summ = []
kmf = KaplanMeierFitter()
for b in BEACHES:
    v = V[V.beach == b]
    allb = R[R.beach == b]
    row = dict(beach=b, station=BEACHES[b], events=len(allb), usable=len(v),
               recovered=int(v.event.sum()), censored=int((v.event == 0).sum()),
               median_obs=float(v[v.event == 1].days.median()) if v.event.sum() else np.nan,
               iqr_lo=float(v[v.event == 1].days.quantile(.25)) if v.event.sum() else np.nan,
               iqr_hi=float(v[v.event == 1].days.quantile(.75)) if v.event.sum() else np.nan,
               spike_share=float((v.first_post_ratio > REC).mean()) if len(v) else np.nan)
    if len(v):
        kmf.fit(v.days, v.event)
        row["km_median"] = float(kmf.median_survival_time_)
    summ.append(row)
S = pd.DataFrame(summ)
S.to_csv(f"{OUT}/summary_{TAG}.csv", index=False)
lr = multivariate_logrank_test(V.days, V.beach, V.event) if len(V) else None
info = dict(ev_mm=EV_MM, rec=REC, n_samples=len(epd), n_samples_all=len(epd_all), n_beaches_all=epd_all.beach.nunique(),
            events_by_station={st: len(events_for(st)) for st in rain},
            status_counts=R.status.value_counts().to_dict(),
            logrank_p=float(lr.p_value) if lr else None, logrank_stat=float(lr.test_statistic) if lr else None,
            rain_missing={st: int(rain[st].loc["2021":"2025"].mm.isna().sum()) for st in rain})
json.dump(info, open(f"{OUT}/info_{TAG}.json", "w"), indent=1, default=str)
pd.set_option("display.width", 200)
print(json.dumps(info, default=str))
print(S.round(2).to_string(index=False))
