"""Summarize existing HILO CSV files. No images, masks, point clouds or resampling."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

OBS = ["object", "observation_id"]
CFG = ["axes", "level", "method"]
KEY = OBS + CFG + ["seed"]
LEVELS = {0.005, 0.01, 0.02}
SEEDS = set(range(10))
TOL = 1e-8  # comparison of saved floating point records only, in mm


def require(condition, message):
    if not condition:
        raise ValueError(message)


def load(path):
    return pd.read_csv(path, float_precision="round_trip", encoding="utf-8-sig")


def save(df, folder, name):
    df.to_csv(folder / (name + ".csv"), index=False, lineterminator="\n")


def match(a, b, keys, columns):
    z = a.merge(b, on=keys, suffixes=("_new", "_saved"), how="outer",
                validate="one_to_one", indicator=True)
    require((z["_merge"] == "both").all(), f"Key mismatch: {columns}")
    for col in columns:
        np.testing.assert_allclose(z[col + "_new"], z[col + "_saved"], rtol=0, atol=TOL,
                                   equal_nan=False, err_msg=col)


def groups(df, memberships):
    # The six new objects form a subset. Physical objects are counted once per cohort.
    return pd.concat([df[df["object"].isin(objects)].assign(cohort=cohort)
                      for cohort, objects in memberships.items()], ignore_index=True)


def validate(df, n, methods):
    require(len(df) == n and not df.duplicated(KEY).any(), "Wrong count or duplicate")
    require(set(df.method) == set(methods) and set(df["axes"]) == {"hull", "pca"}
            and set(df.level) == LEVELS and set(df.seed) == SEEDS, "Unexpected configuration")
    require(df.groupby(OBS + CFG).size().eq(10).all(), "Incomplete repeats")
    require(df.groupby(OBS).size().eq(10 * 3 * 2 * len(methods)).all(), "Incomplete settings")
    require(np.isfinite(df[["control", "test", "delta"]]).all().all(), "Nonfinite data")
    np.testing.assert_allclose(df.test - df.control, df.delta, rtol=0, atol=TOL)


def contrasts(folder, out, cohorts, fp, archive):
    # D_i = median over observations of signed within-observation medians
    # B_i = abs(D_i), A_i = same hierarchy applied to abs(delta) at source.
    v = fp.assign(abs_delta=fp.delta.abs())
    obs = v.groupby(CFG + OBS, as_index=False).agg(
        signed_mm=("delta", "median"), median_abs_mm=("abs_delta", "median"),
        n_repeats=("seed", "size"))
    obj = obs.groupby(CFG + ["object"], as_index=False).agg(
        D_mm=("signed_mm", "median"), A_mm=("median_abs_mm", "median"),
        n_observations=("observation_id", "size"))
    obj["B_mm"] = obj.D_mm.abs()
    grouped = groups(obj, cohorts)
    c = ["cohort"] + CFG
    summary = grouped.groupby(c, as_index=False).agg(
        n_objects=("object", "size"), n_observations=("n_observations", "sum"),
        signed_median_mm=("D_mm", "median"), median_B_mm=("B_mm", "median"),
        median_A_mm=("A_mm", "median"), min_A_mm=("A_mm", "min"), max_A_mm=("A_mm", "max"))
    summary["abs_group_signed_median_mm"] = summary.signed_median_mm.abs()
    # Check the original object and cohort contrasts before exporting any new metrics.
    match(grouped[grouped.method != "sor_full"], archive.rename(columns={"median_delta_mm": "D_mm"}),
          c + ["object"], ["D_mm", "n_observations"])
    old = load(folder / "summary.csv")
    old = old[(old["subset"] == "all") & (old.contrast == "fp_far-fp_near")]
    match(summary[summary.method != "sor_full"],
          old.rename(columns={"extent": "method", "median_mm": "signed_median_mm"}),
          c, ["signed_median_mm", "n_objects", "n_observations"])
    wins = []
    for metric in ("B_mm", "A_mm"):
        wide = grouped.pivot(index=["cohort", "axes", "level", "object"],
                             columns="method", values=metric)
        diff = wide.q01_q99 - wide.full
        stats = pd.DataFrame({"smaller": diff < 0, "equal": diff == 0, "larger": diff > 0})
        wins.append(stats.groupby(level=[0, 1, 2]).sum().reset_index().assign(metric=metric))
    save(obs, out, "fp_observations")
    save(obj, out, "fp_objects")
    save(summary, out, "fp_summary")
    save(pd.concat(wins, ignore_index=True), out, "fp_quantiles_vs_full")


def dispersion(out, cohorts, fp, fn):
    # FN edge has a single deterministic value per observation and level.
    # It is used in each pair, never counted as ten independent measurements.
    entries = []
    for source, mapping in [
        (fp, {"control": "M_near", "test": "M_far", "delta": "delta_FP"}),
        (fn, {"control": "eL_interior", "delta": "delta_FN", "delta_aL": "delta_abs_L"})]:
        for col, metric in mapping.items():
            val = source.groupby(CFG + OBS)[col]
            t = val.quantile([.25, .5, .75], interpolation="linear").unstack()
            t.columns = ["q25_mm", "median_mm", "q75_mm"]
            t["iqr_mm"] = t.q75_mm - t.q25_mm
            t["min_mm"], t["max_mm"], t["n_repeats"] = val.min(), val.max(), val.size()
            entries.append(t.reset_index().assign(metric=metric))
    obs = pd.concat(entries, ignore_index=True)
    c = CFG + ["metric"]
    obj = obs.groupby(c + ["object"], as_index=False).agg(
        n_observations=("observation_id", "size"), value_mm=("median_mm", "median"),
        within_iqr_mm=("iqr_mm", "median"), max_observation_iqr_mm=("iqr_mm", "max"))
    g = groups(obj, cohorts).groupby(["cohort"] + c)
    summary = g.agg(n_objects=("object", "size"), n_observations=("n_observations", "sum"),
                    within_iqr_mm=("within_iqr_mm", "median"),
                    max_observation_iqr_mm=("max_observation_iqr_mm", "max"),
                    median_mm=("value_mm", "median"), object_min_mm=("value_mm", "min"),
                    object_max_mm=("value_mm", "max"))
    summary["between_iqr_mm"] = g.value_mm.quantile(.75) - g.value_mm.quantile(.25)
    summary.loc[summary.n_objects == 1, "between_iqr_mm"] = np.nan
    save(obs, out, "repeats_observations")
    save(obj, out, "repeats_objects")
    save(summary.reset_index(), out, "repeats_summary")


def diagnostics(checks, out, cohorts, fp):
    # All comparisons are paired prior to taking medians.
    q = fp[fp.method == "q01_q99"]
    so = fp[fp.method == "sor_full"]
    k = [x for x in KEY if x != "method"]
    joined = so.merge(q, on=k, suffixes=("_sor", "_q"), validate="one_to_one")
    require(len(joined) == 6000, "Incomplete SOR vs quantiles pairs")
    vals = []
    for field, condition in [("control", "fp_near"), ("test", "fp_far")]:
        t = joined[k].copy()
        t["delta_M3"] = joined[field + "_sor"] - joined[field + "_q"]
        vals.append(t.assign(condition=condition))
    c = ["axes", "level", "condition"]
    ob = pd.concat(vals).groupby(c + OBS).delta_M3.median().reset_index()
    obj = ob.groupby(c + ["object"]).delta_M3.median().reset_index()
    original = load(checks / "04_sor_paired_by_object.csv")
    match(obj, original[original.compared_to == "q01_q99"], c + ["object"], ["delta_M3"])
    grouped = groups(obj, cohorts)
    grouped["q_smaller"] = grouped.delta_M3 > 0
    grouped["sor_smaller"] = grouped.delta_M3 < 0
    grouped["equal"] = grouped.delta_M3 == 0
    summary = grouped.groupby(["cohort"] + c, as_index=False).agg(
        n_objects=("object", "size"), median_sor_minus_q_mm=("delta_M3", "median"),
        q_smaller=("q_smaller", "sum"), sor_smaller=("sor_smaller", "sum"),
        equal=("equal", "sum"), min_abs_difference_mm=("delta_M3", lambda x: x.abs().min()))
    save(summary, out, "sor_vs_quantiles")
    cut = load(checks / "02_cutoff_observations.csv")
    require(len(cut) == 100 and not cut.observation_id.duplicated().any()
            and set(cut.observation_id) == set(fp.observation_id), "Cutoff panel mismatch")
    h = []
    for method in ["full", "q"]:
        for threshold in (12, 0):
            x = cut[OBS].copy()
            x["abs_H"] = (cut[f"{method}_H_{threshold}mm"] - cut.ref_H).abs()
            require(np.isfinite(x.abs_H).all(), "Missing height")
            h.append(x.assign(metric=f"{method}_absH_at_{threshold}mm"))
    obj_h = pd.concat(h).groupby(["metric", "object"], as_index=False).abs_H.median()
    result = groups(obj_h, cohorts).groupby(["cohort", "metric"], as_index=False).agg(
        median=("abs_H", "median"), n_objects=("object", "size"))
    saved = load(checks / "02_cutoff_effect_summary.csv")
    saved = saved[saved.metric.isin(result.metric) & saved.cohort.isin(cohorts)]
    match(result[result.cohort.isin(saved.cohort)], saved, ["cohort", "metric"],
          ["median", "n_objects"])
    save(result, out, "height_cutoff")


def render_table(out):
    def index(path):
        result = {}
        for row in load(out / path).to_dict("records"):
            if row["cohort"] != "strict" or row["level"] != 0.01 or row.get("metric", "M_far") != "M_far":
                continue
            result[row["axes"], row["method"]] = row
        return result

    main, repeat = index("fp_summary.csv"), index("repeats_summary.csv")
    lines = [r"\newcommand{\RepeatRows}{%"]
    for axis, title in [("hull", "Стороны"), ("pca", "Главные оси")]:
        for method, name in [("full", "Размах"), ("q01_q99", "Квантили"), ("sor_full", "Фильтрация")]:
            a, b = main[axis, method], repeat[axis, method]
            cells = [title if method == "full" else "", name]
            for val, precision in [(a["median_B_mm"], 2), (a["median_A_mm"], 2),
                                   (b["within_iqr_mm"], 1), (b["between_iqr_mm"], 1)]:
                cells.append(r"\(" + format(val, f".{precision}f").replace(".", "{,}") + r"\)")
            lines.append(" & ".join(cells) + r" \\")
    lines.append("}")
    (out / "repeat_spread.tex").write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ["results", "diagnostics", "out"]:
        parser.add_argument("--" + key, type=Path, required=True)
    a = parser.parse_args()
    if a.out.exists() and any(a.out.iterdir()):
        parser.error("Use a new or empty output directory")
    a.out.mkdir(exist_ok=True, parents=True)
    old = load(a.results / "by_object.csv").rename(columns={"extent": "method"})
    old = old[(old["subset"] == "all") & (old.contrast == "fp_far-fp_near")]
    cohorts = {key: set(group.object) for key, group in old.groupby("cohort")}
    require({k: len(v) for k, v in cohorts.items()} == {"strict": 9, "new_six": 6, "F315": 1}
            and cohorts["new_six"] < cohorts["strict"] and cohorts["F315"] == {"F315"}
            and "F315" not in cohorts["strict"], "Cohort mismatch")
    pairs = load(a.results / "pairs.csv").rename(columns={"extent": "method"})
    require((pairs.observation_id == pairs.object + "__" + pairs.scene + "__" + pairs.frame).all(),
            "Invalid observation identity")
    fp = pairs[(pairs.contrast == "fp_far-fp_near") & (pairs.metric == "max_abs_mm")]
    fn = pairs[(pairs.contrast == "fn_edge-fn_interior") & (pairs.metric == "dL")].copy()
    require(len(pairs) == 23520, "Unexpected number of pairs")
    validate(fp, 12000, ["full", "q01_q99"])
    validate(fn, 11520, ["full", "q01_q99"])
    require(fn.groupby(CFG + OBS).test.nunique().max() == 1, "Inconsistent deterministic FN")
    fn["delta_aL"] = fn.test.abs() - fn.control.abs()
    sor = load(a.diagnostics / "04_sor_estimates.csv.gz")
    require(len(sor) == 12000 and set(sor.height) == {"range"} and set(sor.fn) == {0},
            "Unexpected SOR data")
    so = sor.pivot(index=KEY, columns="condition", values="M3").reset_index()
    so = so.rename(columns={"fp_near": "control", "fp_far": "test"})
    so["delta"] = so.test - so.control
    validate(so, 6000, ["sor_full"])
    ref = fp[fp.method == "full"]
    match(sor[sor.condition == "fp_near"], ref, [x for x in KEY if x != "method"], ["fp"])
    match(sor[sor.condition == "fp_far"], ref, [x for x in KEY if x != "method"], ["fp"])
    fp = pd.concat([fp[KEY + ["control", "test", "delta"]], so], ignore_index=True)
    contrasts(a.results, a.out, cohorts, fp, old)
    dispersion(a.out, cohorts, fp, fn)
    diagnostics(a.diagnostics, a.out, cohorts, fp)
    render_table(a.out)
    print("Verified 12000 FP pairs, 11520 FN pairs and 6000 separate SOR comparisons.")


if __name__ == "__main__":
    main()
