from argparse import ArgumentParser
import csv
from pathlib import Path

AXES = ("hull", "pca")
METHODS = (
    ("full", "Полный размах"),
    ("q01_q99", r"$P_1$--$P_{99}$"),
    ("sor_full", "SOR + размах"),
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


def number(value):
    return format(float(value), ".2f").replace(".", "{,}")


def write_rows(out, filename, macro, rows):
    contents = "\n".join(" & ".join(cells) + r" \\" for cells in rows)
    (out / filename).write_text("\\newcommand{\\" + macro + "}{%\n"
                               + contents + "%\n}\n", encoding="utf-8", newline="\n")


def main():
    parser = ArgumentParser(description="Format the published HILO tables from archived CSV summaries.")
    for name in ("results", "diagnostics", "sor", "out"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args()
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

    def spread(row, fields=("median", "minimum", "maximum")):
        value, low, high = [number(row[field]) for field in fields]
        return rf"\shortstack[c]{{\({value}\)\\[-1pt]{{\scriptsize \([{low};\,{high}]\)}}}}"

    all_errors = []
    for axes, axis_label in zip(AXES, ("Прямоугольник", "PCA")):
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
    for axes, axis_label in zip(AXES, ("Прямоугольник", "PCA")):
        for method, label in METHODS[:2]:
            cells = []
            for contrast in CONTRASTS:
                row = one(effects, cohort="strict", subset="all", axes=axes,
                          extent=method, level="0.01", contrast=contrast)
                assert (row["n_objects"], row["n_observations"]) == (
                    "9", "90" if contrast == CONTRASTS[0] else "86"
                )
                cells.append(spread(row, ("median_mm", "min_mm", "max_mm")))
            comparisons.append([axis_label, label, *cells])
    write_rows(out, "paired_contrasts.tex", "PairedContrastRows", comparisons)


if __name__ == "__main__":
    main()
