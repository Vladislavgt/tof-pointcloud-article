"""Independent check from raw measurement rows using only the Python standard library."""
import argparse
from collections import defaultdict
import csv
import gzip
from math import isclose
from statistics import median, quantiles
from pathlib import Path


def rows(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", encoding="utf-8-sig", newline="") as src:
        yield from csv.DictReader(src)


def check(ok, *message):
    if not ok:
        raise ValueError(message)


def verify(row, **values):
    for col, value in values.items():
        check(isclose(float(row[col]), value, rel_tol=0, abs_tol=1e-8), col, row, value)


def iqr(x):
    q = quantiles(x, n=4, method="inclusive")
    return q[2] - q[0]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("results", "diagnostics", "tables"):
        parser.add_argument("--" + name, type=Path, required=True)
    opt = parser.parse_args()
    base, diag, tables = opt.results, opt.diagnostics, opt.tables
    new = {"F006", "F008", "F017", "O002", "O006", "T100"}
    groups = {"strict": new | {"C225", "F001", "O009"}, "new_six": new, "F315": {"F315"}}
    clouds = defaultdict(dict)
    for path in [base / "raw.csv", diag / "04_sor_estimates.csv.gz"]:
        for r in rows(path):
            if r["condition"] == "clean":
                continue
            key = (r["axes"], r["level"], r.get("method") or r["extent"],
                   r["object"], r["observation_id"])
            condition = r["condition"], int(r["seed"])
            check(condition not in clouds[key], key, condition)
            errs = [float(r[k]) - float(r["ref_" + k]) for k in "LWH"]
            clouds[key][condition] = max(map(abs, errs)), errs[0]
    series = {}
    for key, values in clouds.items():
        near = [values["fp_near", seed][0] for seed in range(10)]
        far = [values["fp_far", seed][0] for seed in range(10)]
        series[key, "M_near"] = near
        series[key, "M_far"] = far
        series[key, "delta_FP"] = [t - c for t, c in zip(far, near)]
        if ("fn_edge", -1) in values:
            edge = values["fn_edge", -1][1]
            interior = [values["fn_interior", s][1] for s in range(10)]
            series[key, "eL_interior"] = interior
            series[key, "delta_FN"] = [edge - c for c in interior]
            series[key, "delta_abs_L"] = [abs(edge) - abs(c) for c in interior]
    check(len(series) == 8856 and len(clouds) == 1800, len(series), len(clouds))

    def cfg(row):
        return row["axes"], row["level"], row["method"]

    by_obj = defaultdict(list)
    for row in rows(tables / "repeats_observations.csv"):
        key = (*cfg(row), row["object"], row["observation_id"])
        data = series.pop((key, row["metric"]))
        verify(row, iqr_mm=iqr(data), median_mm=median(data), min_mm=min(data), max_mm=max(data),
               n_repeats=10)
        by_obj[key[:-1], row["metric"]].append(data)
    check(not series, "Missing repeat summaries")
    objs = {}
    for row in rows(tables / "repeats_objects.csv"):
        key = (*cfg(row), row["object"])
        data = by_obj.pop((key, row["metric"]))
        val = median(map(median, data))
        disp = median(map(iqr, data))
        absmed = median(median(abs(x) for x in observed) for observed in data)
        verify(row, within_iqr_mm=disp, value_mm=val, n_observations=len(data))
        objs[key, row["metric"]] = (val, disp, absmed)
    check(not by_obj and len(objs) == 900, "Missing object summaries")
    n = 0
    for row in rows(tables / "repeats_summary.csv"):
        vals, spread, _ = zip(*(objs[(*cfg(row), obj), row["metric"]] for obj in groups[row["cohort"]]))
        verify(row, median_mm=median(vals), within_iqr_mm=median(spread), object_min_mm=min(vals),
               object_max_mm=max(vals))
        if len(vals) > 1:
            verify(row, between_iqr_mm=iqr(vals))
        else:
            check(not row["between_iqr_mm"], row)
        n += 1
    check(n == 270, n)
    by_method = {}
    for row in rows(tables / "fp_objects.csv"):
        key = (*cfg(row), row["object"])
        d, _, a = objs[key, "delta_FP"]
        verify(row, D_mm=d, B_mm=abs(d), A_mm=a)
        by_method[key] = (d, a)
    check(len(by_method) == 180, "Missing FP contrasts")
    for row in rows(tables / "fp_summary.csv"):
        signed, mag = zip(*(by_method[(*cfg(row), obj)] for obj in groups[row["cohort"]]))
        verify(row, signed_median_mm=median(signed), median_A_mm=median(mag),
               median_B_mm=median(map(abs, signed)), abs_group_signed_median_mm=abs(median(signed)))
    for row in rows(tables / "fp_quantiles_vs_full.csv"):
        a = 1 if row["metric"] == "A_mm" else 0
        differences = []
        for obj in groups[row["cohort"]]:
            var = [abs(by_method[row["axes"], row["level"], k, obj][a])
                   for k in ("q01_q99", "full")]
            differences.append(var[0] - var[1])
        verify(row, smaller=sum(x < 0 for x in differences), equal=differences.count(0),
               larger=sum(x > 0 for x in differences))
    for row in rows(tables / "sor_vs_quantiles.csv"):
        x = [float(v["delta_M3"]) for v in rows(diag / "04_sor_paired_by_object.csv")
             if v["object"] in groups[row["cohort"]] and v["compared_to"] == "q01_q99"
             and all(v[k] == row[k] for k in ("axes", "condition", "level"))]
        verify(row, median_sor_minus_q_mm=median(x), q_smaller=sum(z > 0 for z in x),
               sor_smaller=sum(z < 0 for z in x), equal=x.count(0), min_abs_difference_mm=min(map(abs, x)))
    for row in rows(tables / "height_cutoff.csv"):
        method, _, _, cutoff = row["metric"].split("_")
        by_obj = defaultdict(list)
        for v in rows(diag / "02_cutoff_observations.csv"):
            if v["object"] in groups[row["cohort"]]:
                by_obj[v["object"]].append(abs(float(v[method + "_H_" + cutoff]) - float(v["ref_H"])))
        verify(row, median=median(map(median, by_obj.values())), n_objects=len(by_obj))
    print("Verified 8856 observation summaries, 900 object summaries, 270 dispersion rows,")
    print("180 FP object contrasts, group contrasts, SOR comparisons and height diagnostics.")


if __name__ == "__main__":
    main()
