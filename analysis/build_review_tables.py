from argparse import ArgumentParser
import csv
from pathlib import Path

AXES = ("hull", "pca")
METHODS = (
    ("full", "Размах"),
    ("q01_q99", "Квантили"),
    ("sor_full", "Фильтрация"),
)
CONTRASTS = ("fp_far-fp_near", "fn_edge-fn_interior")


def load(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def one(rows, **filters):
    selected = [row for row in rows if all(row[field] == val for field, val in filters.items())]
    if len(selected) != 1:
        raise ValueError(f"Expected one row for {filters}, found {len(selected)}")
    return selected[0]


def number(value, digits=1):
    return format(float(value), f".{digits}f").replace(".", "{,}")


def write_rows(out, filename, macro, rows):
    contents = "\n".join(" & ".join(cells) + r" \\" for cells in rows)
    (out / filename).write_text("\\newcommand{\\" + macro + "}{%\n"
                               + contents + "%\n}\n", encoding="utf-8", newline="\n")


def main():
    parser = ArgumentParser(description="Format the published HILO tables from archived CSV summaries.")
    for name in ("results", "diagnostics", "sor", "out"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--percentages", type=Path, help="Optional CSV of changes in aggregate medians")
    parser.add_argument("--panel", type=Path, help="Optional constant_2pct_panel_all_levels.csv")
    args = parser.parse_args()
    if args.panel and not args.percentages:
        parser.error("--panel requires --percentages")
    diagnostic = load(args.diagnostics / "02_03_04_error_summary.csv")
    clean_sor = load(args.sor / "sor_clean_strict_summary.csv")
    effects = load(args.results / "summary.csv")
    out = args.out
    out.mkdir(parents=True, exist_ok=True)

    def error(method, axis, metric, condition, level):
        if method == "sor_full" and condition == "clean":
            return one(clean_sor, axes=axis, metric=metric)
        return one(diagnostic, cohort="strict", method=method, axes=axis, height="range",
                   condition=condition, level=level, metric=metric)

    def spread(row, fields=("median", "minimum", "maximum"), digits=1):
        value, low, high = [number(row[field], digits) for field in fields]
        return rf"\shortstack[c]{{\({value}\)\\[-1pt]{{\scriptsize \([{low};\,{high}]\)}}}}"

    if args.percentages:
        # Contrast signs and per-observation ratios are deliberately not used here.
        args.percentages.parent.mkdir(parents=True, exist_ok=True)
        with args.percentages.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(["axes", "condition", "level", "reference", "method",
                             "reference_median_mm", "method_median_mm", "change_percent"])
            for axis in AXES:
                for condition, level in (("clean", "0.0"), ("fp_near", "0.01"),
                                         ("fp_far", "0.01"), ("fp_far", "0.02")):
                    pairs = [("full", "q01_q99"), ("full", "sor_full")]
                    if condition == "clean" or level == "0.02":
                        pairs.append(("q005_q995", "q025_q975"))
                    for ref, method in pairs:
                        base, result = [error(m, axis, "M3", condition, level) for m in (ref, method)]
                        if base["n_objects"] != "9" or result["n_objects"] != "9":
                            raise ValueError("Incomplete strict cohort")
                        a, b = float(base["median"]), float(result["median"])
                        if a <= 1e-8:
                            raise ValueError("Undefined or unstable percentage")
                        writer.writerow([axis, condition, level, ref, method, a, b, 100 * (b - a) / a])

            if args.panel:
                # The same ten observations of three objects are available at all levels.
                panel = load(args.panel)

                def aggregate(band, level):
                    row = one(panel, axes="hull", method="q01_q99", condition="fp_far",
                              band=band, level=level)
                    return float(row["M3"])

                b = aggregate("15_40_mm", "0.02")
                for band, level in (("historical_below", "0.02"), ("15_40_mm", "0.01")):
                    a = aggregate(band, level)
                    if a <= 1e-8:
                        raise ValueError("Undefined or unstable percentage")
                    writer.writerow(["hull", "fp_far_common_panel", "0.02", band + "_" + level,
                                     "15_40_mm_0.02", a, b, 100 * (b - a) / a])

    all_errors = []
    for axes, axis_label in zip(AXES, ("Стороны", "Главные оси")):
        for i, (method, label) in enumerate(METHODS):
            settings = [("clean", "0.0"), ("fp_near", "0.01")]
            settings += [("fp_far", level) for level in ("0.005", "0.01", "0.02")]
            values = [error(method, axes, "M3", c, p) for c, p in settings]
            all_errors.append([axis_label if i == 0 else "", label, *map(spread, values)])
    write_rows(out, "publication_tradeoff.tex", "PublicationTradeRows", all_errors)

    horizontal = []
    for method, label in METHODS:
        settings = [("clean", "0.0"), ("fp_far", "0.01")]
        cells = [
            rf"\({number(error(method, axes, 'M2', condition, level)['median'])}\)"
            for condition, level in settings for axes in AXES
        ]
        horizontal.append([label, *cells])
    write_rows(out, "horizontal_errors.tex", "HorizontalErrorRows", horizontal)

    comparisons = []
    for axes, axis_label in zip(AXES, ("Стороны", "Главные оси")):
        for method, label in METHODS[:2]:
            cells = []
            for contrast in CONTRASTS:
                row = one(effects, cohort="strict", subset="all", axes=axes,
                          extent=method, level="0.01", contrast=contrast)
                assert (row["n_objects"], row["n_observations"]) == (
                    "9", "90" if contrast == CONTRASTS[0] else "86"
                )
                # Keep hundredths for the small signed contrasts (including -0.03 mm).
                cells.append(spread(row, ("median_mm", "min_mm", "max_mm"), digits=2))
            comparisons.append([axis_label, label, *cells])
    write_rows(out, "paired_contrasts.tex", "PairedContrastRows", comparisons)


if __name__ == "__main__":
    main()
