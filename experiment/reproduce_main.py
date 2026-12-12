"""Reproduce the frozen 100-observation series from an offline HILO slice."""
import argparse
import csv
import json
from math import isclose
from pathlib import Path
import shutil

import numpy as np
from PIL import Image

import extra
import hilo


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def compare_rows(frozen, actual, fields, numerical):
    def index(path):
        rows = read_csv(path)
        indexed = {tuple(float(row[k]) if k == "level" else row[k] for k in fields): row
                   for row in rows}
        if len(indexed) != len(rows):
            raise ValueError(f"Duplicate result keys in {path}")
        return indexed

    left, right = index(frozen), index(actual)
    if left.keys() != right.keys():
        raise AssertionError(f"Different rows in {actual.name}")
    for key, expected in left.items():
        observed = right[key]
        for field, value in expected.items():
            if value and field in numerical:
                if not isclose(float(observed[field]), float(value), rel_tol=0, abs_tol=1e-8):
                    raise AssertionError(f"{actual.name}, {key}, {field}: {value} != {observed[field]}")
            elif value != observed[field]:
                raise AssertionError(f"{actual.name}, {key}, {field}: {value!r} != {observed[field]!r}")
    return len(left)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True, help="HILO_Dataset directory")
    parser.add_argument("--out", type=Path, required=True, help="New directory for the replay")
    parser.add_argument("--results", type=Path, required=True, help="Extracted frozen/final directory")
    args = parser.parse_args()
    saved = args.results.resolve()
    data, output = args.data.resolve(), args.out.resolve()
    if any(path == output or path in output.parents for path in (data, saved)):
        parser.error("--out must lie outside inputs and frozen results")
    entries = hilo.manifest(saved / "observations.csv")
    expected = json.loads((saved / "verification.json").read_text(encoding="utf-8"))
    original_qc = json.loads((saved / "qc.json").read_text(encoding="utf-8"))
    original_frames = {row["observation_id"]: row for row in original_qc["frames"]}
    counts = {
        "objects": len({row["object"] for row in entries}),
        "observations": len(entries),
        "rgbd_frames": len({(row["scene"], row["frame"]) for row in entries}),
        "scenes": len({row["scene"] for row in entries}),
    }
    assert tuple(counts.values()) == (10, 100, 86, 17)
    for name in ("raw", "pairs"):
        assert hilo.sha(saved / f"{name}.csv") == expected[f"{name}_sha256"]

    assets = {}
    for entry in entries:
        row = original_frames[hilo.ident(entry)]
        for asset in hilo.asset_paths(data, entry):
            digest = row["input_sha256"][asset.relative_to(data).as_posix()]
            if asset not in assets:
                if hilo.sha(asset) != digest:
                    raise ValueError(f"Wrong input SHA-256: {asset}")
                assets[asset] = digest
            elif assets[asset] != digest:
                raise ValueError(f"Conflicting input SHA-256: {asset}")
    output.mkdir(parents=True, exist_ok=False)
    staged = output / "annotations"
    for entry in entries:
        key = hilo.ident(entry)
        source = saved / "annotation_snapshot" / f"{key}.json"
        record = hilo.read_json(source)
        if not hilo.approval(record) or record.get("status") != "approved":
            raise ValueError(f"Invalid archived approval: {key}")
        revision = original_frames[key]["revision"]
        if Path(revision).name != revision:
            raise ValueError(f"Invalid archived revision: {key}")
        if hilo.sha(source) != original_frames[key]["annotation_sha256"]:
            raise ValueError(f"Archived snapshot SHA-256 mismatch: {key}")
        target = staged / key / revision / "annotation.json"
        target.parent.mkdir(parents=True)
        shutil.copyfile(source, target)

    result = output / "results"
    qc = extra.batch(data, entries, staged, result)
    if any(row["status"] != "measured" for row in qc):
        raise RuntimeError("At least one observation failed; see results/qc.json")
    raw_num = set(extra.RAW) - {*extra.OBS, "stratum", "axes", "extent", "condition", "partial_occlusion"}
    counts["raw_rows"] = compare_rows(
        saved / "raw.csv", result / "raw.csv",
        ["observation_id", "axes", "extent", "condition", "level", "seed"], raw_num,
    )
    counts["pairs"] = compare_rows(
        saved / "pairs.csv", result / "pairs.csv",
        ["observation_id", "axes", "extent", "contrast", "level", "seed"],
        {"fp", "fn", "iou", "delta", "test", "control", "level"},
    )
    compare_rows(saved / "summary.csv", result / "summary.csv",
                 ["cohort", "subset", *extra.SETTING], {"min_mm", "median_mm", "max_mm"})
    counts["masks"] = 0
    for entry in entries:
        filename = f"{hilo.ident(entry)}.png"
        with Image.open(saved / "masks" / filename) as a, Image.open(result / "masks" / filename) as b:
            np.testing.assert_array_equal(np.asarray(a), np.asarray(b), err_msg=filename)
        counts["masks"] += 1
    assert (counts["raw_rows"], counts["pairs"], counts["masks"]) == (37072, 23520, 100)
    observed_qc = json.loads((result / "qc.json").read_text(encoding="utf-8"))
    mismatch = {tuple(sorted(x.items())) for x in original_qc["unavailable_pairs"]} ^ {
        tuple(sorted(x.items())) for x in observed_qc["unavailable_pairs"]
    }
    assert not mismatch
    counts["unavailable_pairs"] = len(observed_qc["unavailable_pairs"])
    counts["hilo_files_verified"] = len(assets)
    counts["raw_byte_identical"] = hilo.sha(saved / "raw.csv") == hilo.sha(result / "raw.csv")
    counts["pairs_byte_identical"] = hilo.sha(saved / "pairs.csv") == hilo.sha(result / "pairs.csv")
    counts["library_versions"] = observed_qc["library_versions"]
    hilo.write_json(output / "replay_verification.json", counts)
    print(json.dumps(counts, indent=2))


if __name__ == "__main__":
    main()
