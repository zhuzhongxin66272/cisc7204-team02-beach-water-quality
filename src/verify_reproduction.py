"""Zero-dependency standard-library verifier for CISC7204 Class K Team 02 Final Project Archive.
Recomputes EPD sample counts, HKO unavailable days, event scoring, and Kaplan-Meier medians
directly from data/raw/ CSV files and compares against expected reported values.
"""
import csv, math, os, json
from datetime import datetime, timedelta
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, "data", "raw")

BEACHES = {
    "Butterfly Beach": "TU1",
    "Golden Beach": "TU1",
    "Repulse Bay Beach": "SKW",
    "Shek O Beach": "SKW",
    "Clear Water Bay First Beach": "JKB",
    "Silver Mine Bay Beach": "PEN",
}

def load_epd():
    rows = []
    for yr in range(2021, 2026):
        with open(os.path.join(RAW, f"epd_{yr}.csv"), encoding="utf-8-sig") as f:
            rdr = csv.reader(f)
            next(rdr)
            for row in rdr:
                if len(row) >= 3 and row[0].strip():
                    rows.append((row[0].strip(), datetime.strptime(row[1].strip(), "%d/%m/%Y").date(), float(row[2].strip()), yr))
    return rows

def load_hko():
    rain, unavail = {}, {}
    for st in ["PEN", "JKB", "SKW", "TU1"]:
        rmap, miss = {}, 0
        with open(os.path.join(RAW, f"daily_{st}_RF_ALL.csv"), encoding="utf-8-sig") as f:
            for _ in range(3):
                next(f)
            for row in csv.reader(f):
                if len(row) < 4:
                    continue
                try:
                    y, m, d = int(row[0]), int(row[1]), int(row[2])
                except ValueError:
                    continue
                dt = datetime(y, m, d).date()
                if not (datetime(2020, 12, 1).date() <= dt <= datetime(2025, 12, 31).date()):
                    continue
                v = row[3].strip()
                if v == "Tr":
                    mm = 0.05
                else:
                    try:
                        mm = float(v)
                    except ValueError:
                        mm = None
                        if dt.year >= 2021:
                            miss += 1
                rmap[dt] = mm
        rain[st] = rmap
        unavail[st] = miss
    return rain, unavail

def score_and_km(six_samples, rain, ev_mm=30.0, rec_ratio=1.2, gap=7):
    by_beach = defaultdict(list)
    for b, dt, val, _ in six_samples:
        by_beach[b].append((dt, val))
    for b in by_beach:
        by_beach[b].sort()

    def get_events(st):
        wet = sorted(dt for dt, mm in rain[st].items() if dt.year >= 2021 and mm is not None and mm >= ev_mm)
        evs = []
        for day in wet:
            if evs and (day - evs[-1]["end"]).days <= gap:
                evs[-1]["end"] = day
            else:
                evs.append({"start": day, "end": day})
        return evs

    records = []
    for b, st in BEACHES.items():
        s = by_beach[b]
        evs = get_events(st)
        for i, e in enumerate(evs):
            pre = [(dt, val) for dt, val in s if e["start"] - timedelta(days=30) <= dt < e["start"]][-3:]
            nxt = evs[i + 1]["start"] if i + 1 < len(evs) else datetime(2026, 1, 31).date()
            if len(pre) < 3:
                records.append({"beach": b, "status": "no_baseline"})
                continue
            base = math.exp(sum(math.log(max(v, 1.0)) for _, v in pre) / 3.0)
            post = [(dt, val) for dt, val in s if e["end"] < dt <= e["end"] + timedelta(days=30) and dt < nxt]
            if not post:
                records.append({"beach": b, "status": "no_post_sample"})
                continue
            ok = [(dt, val) for dt, val in post if val <= rec_ratio * base]
            if ok:
                records.append({"beach": b, "status": "recovered", "days": (ok[0][0] - e["end"]).days, "event": 1})
            else:
                records.append({"beach": b, "status": "censored", "days": (post[-1][0] - e["end"]).days, "event": 0})

    medians = {}
    for b in BEACHES:
        v = [r for r in records if r["beach"] == b and r["status"] in ("recovered", "censored")]
        surv, med = 1.0, None
        for t in sorted(set(r["days"] for r in v if r["event"] == 1)):
            at_risk = sum(1 for r in v if r["days"] >= t)
            d = sum(1 for r in v if r["days"] == t and r["event"] == 1)
            surv *= (1.0 - d / at_risk)
            if surv <= 0.5 and med is None:
                med = t
        medians[b] = med
    counts = defaultdict(int)
    for r in records:
        counts[r["status"]] += 1
    return len(records), dict(counts), medians

if __name__ == "__main__":
    epd_all = load_epd()
    six = [r for r in epd_all if r[0] in BEACHES]
    rain, unavail = load_hko()
    pairs, counts, meds = score_and_km(six, rain, 30.0, 1.2, 7)
    print(f"EPD total records: {len(epd_all)} across {len(set(r[0] for r in epd_all))} beaches")
    print(f"Six study beaches: {len(six)} samples")
    print(f"HKO unavailable days (2021-2025): {unavail}")
    print(f"Main specification (30 mm, 120%, gap <= 7d): {pairs} pairs -> {counts}")
    print("Kaplan-Meier median recovery days:", meds)
    assert len(epd_all) == 7874 and len(six) == 1157
    assert pairs == 254 and counts["recovered"] == 174 and counts["censored"] == 59
    assert meds == {"Butterfly Beach": 8, "Golden Beach": 12, "Repulse Bay Beach": 9, "Shek O Beach": 10, "Clear Water Bay First Beach": 8, "Silver Mine Bay Beach": 7}
    print("ALL ARCHIVE REPRODUCTION ASSERTIONS PASSED!")
