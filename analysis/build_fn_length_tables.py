"""Aggregate paired FN length errors from the archived HILO publication CSVs."""

from argparse import ArgumentParser
from collections import defaultdict
import csv
from itertools import product
from math import isclose
from pathlib import Path
from statistics import median

from build_review_tables import AXES, load, number, write_rows


LEVELS = ("0.005", "0.01", "0.02")
EXTENTS = ("full", "q01_q99")
SEEDS = frozenset(str(seed) for seed in range(10))
SETTING = ("level", "axes", "extent")
OBSERVATION = ("object", "scene", "frame", "observation_id")
METRICS = (
    "signed_interior_mm",
    "signed_edge_mm",
    "absolute_interior_mm",
    "absolute_edge_mm",
    "paired_signed_edge_minus_interior_mm",
    "paired_absolute_edge_minus_interior_mm",
)


def key(row, fields):
    return tuple(row[field] for field in fields)


def require_close(actual, expected, label):
    if not isclose(actual, float(expected), rel_tol=0, abs_tol=1e-8):
        raise ValueError(f"{label}: expected {expected}, found {actual}")


def archived_pairs(results):
    approved = {
        row["observation_id"]: key(row, OBSERVATION)
        for row in load(results / "observations_current.csv")
        if (row["stratum"], row["status"]) == ("strict", "approved_and_used")
    }
    raw = {}
    for row in load(results / "raw.csv"):
        if row["observation_id"] not in approved or row["condition"] not in (
            "fn_interior", "fn_edge",
        ):
            continue
        raw_key = key(row, ("observation_id", *SETTING, "condition", "seed"))
        if raw_key in raw or key(row, OBSERVATION) != approved[row["observation_id"]]:
            raise ValueError(f"Unexpected raw FN record: {raw_key}")
        raw[raw_key] = row

    paired = {}
    used = set()
    for row in load(results / "pairs.csv"):
        if row["observation_id"] not in approved or (row["contrast"], row["metric"]) != (
            "fn_edge-fn_interior", "dL",
        ):
            continue
        obs = key(row, OBSERVATION)
        ids = key(row, ("observation_id", *SETTING))
        if obs != approved[row["observation_id"]]:
            raise ValueError(f"Pair differs from manifest: {ids}")
        seed = row["seed"]
        pair_key = (*obs, *key(row, SETTING), seed)
        if pair_key in paired:
            raise ValueError(f"Duplicate pair: {pair_key}")
        interior_key = (*ids, "fn_interior", seed)
        edge_key = (*ids, "fn_edge", "-1")
        interior, edge = raw[interior_key], raw[edge_key]
        used.update((interior_key, edge_key))

        shared = ("fn", "fp", "iou", "partial_occlusion")
        if key(interior, (*shared, "n_base")) != key(edge, (*shared, "n_base")) or (
            key(edge, shared) != key(row, shared)
        ):
            raise ValueError(f"Different perturbation budgets: {pair_key}")
        require_close(float(interior["ref_L"]), edge["ref_L"], pair_key)
        signed_interior = float(interior["L"]) - float(interior["ref_L"])
        signed_edge = float(edge["L"]) - float(edge["ref_L"])
        absolute_interior, absolute_edge = abs(signed_interior), abs(signed_edge)
        signed_delta = signed_edge - signed_interior
        for actual, expected in (
            (signed_interior, interior["dL"]),
            (signed_edge, edge["dL"]),
            (absolute_interior, interior["abs_L"]),
            (absolute_edge, edge["abs_L"]),
            (signed_interior, row["control"]),
            (signed_edge, row["test"]),
            (signed_delta, row["delta"]),
        ):
            require_close(actual, expected, pair_key)
        paired[pair_key] = (
            signed_interior, signed_edge, absolute_interior, absolute_edge,
            signed_delta, absolute_edge - absolute_interior,
        )

    if used != raw.keys():
        raise ValueError("The strict raw FN records and admitted pairs do not cover the same inputs")
    return paired


def medians(values):
    return {field: median(column) for field, column in zip(METRICS, zip(*values))}


def summarize(paired):
    by_observation = defaultdict(dict)
    for (*obs_setting, seed), values in paired.items():
        by_observation[tuple(obs_setting)][seed] = values

    observations = []
    for obs_setting, repeats in sorted(by_observation.items()):
        if repeats.keys() != SEEDS:
            raise ValueError(f"Expected the ten archived seeds: {obs_setting}")
        row = dict(zip((*OBSERVATION, *SETTING), obs_setting))
        observations.append(dict(row, n_pairs=len(repeats), **medians(repeats.values())))

    by_object = defaultdict(list)
    observation_ids = defaultdict(set)
    for row in observations:
        by_object[key(row, (*SETTING, "object"))].append(row)
        observation_ids[key(row, SETTING)].add(row["observation_id"])
    settings = set(product(LEVELS, AXES, EXTENTS))
    if observation_ids.keys() != settings or any(
        len(ids) != 86 or ids != next(iter(observation_ids.values()))
        for ids in observation_ids.values()
    ):
        raise ValueError("Expected the same 86 strict observations for all 12 settings")

    objects = []
    for ids, rows in sorted(by_object.items()):
        values = [key(row, METRICS) for row in rows]
        objects.append(dict(zip((*SETTING, "object"), ids),
                            n_observations=len(rows), **medians(values)))

    summary = []
    for setting in sorted(settings):
        rows = [row for row in objects if key(row, SETTING) == setting]
        if len(rows) != 9:
            raise ValueError(f"Expected nine strict objects: {setting}")
        contrasts = [row[METRICS[-1]] for row in rows]
        summary.append(dict(
            zip(SETTING, setting), n_objects=len(rows),
            n_observations=len(observation_ids[setting]),
            n_pairs=len(SEEDS) * len(observation_ids[setting]),
            **medians([key(row, METRICS) for row in rows]),
            paired_absolute_min_mm=min(contrasts), paired_absolute_max_mm=max(contrasts),
            n_objects_absolute_increased=sum(value > 0 for value in contrasts),
            n_objects_absolute_unchanged=sum(value == 0 for value in contrasts),
            n_objects_absolute_decreased=sum(value < 0 for value in contrasts),
        ))
    return observations, objects, summary


def check_archived_signed_summary(results, summary):
    archived = {
        key(row, SETTING): row["median_mm"] for row in load(results / "summary.csv")
        if (row["cohort"], row["subset"], row["contrast"]) == (
            "strict", "all", "fn_edge-fn_interior",
        )
    }
    for row in summary:
        require_close(row[METRICS[-2]], archived[key(row, SETTING)], key(row, SETTING))


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_tex(out, summary):
    rows = []
    for row in summary:
        if row["level"] != "0.01":
            continue
        axes = {"hull": "Прямоугольник", "pca": "PCA"}[row["axes"]]
        extent = {"full": "Размах", "q01_q99": r"$P_1$--$P_{99}$"}[row["extent"]]
        values = [rf"\({number(row[field])}\)" for field in METRICS[:4]]
        delta = row[METRICS[-1]]
        values.append(rf"\({'+' if delta > 0 else ''}{number(delta)}\)")
        rows.append([axes, extent, *values])
    write_rows(out, "fn_length_errors.tex", "FNLengthErrorRows", rows)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--tex-out", type=Path)
    args = parser.parse_args()

    tables = summarize(archived_pairs(args.results))
    check_archived_signed_summary(args.results, tables[-1])
    args.out.mkdir(parents=True, exist_ok=True)
    for name, rows in zip(("by_observation", "by_object", "summary"), tables):
        write_csv(args.out / f"fn_length_{name}.csv", rows)
    if args.tex_out:
        args.tex_out.mkdir(parents=True, exist_ok=True)
        write_tex(args.tex_out, tables[-1])


if __name__ == "__main__":
    main()
