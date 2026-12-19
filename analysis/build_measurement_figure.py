"""Plot measured horizontal bounds for two archived HILO samples, checking all 3D sizes."""
from argparse import ArgumentParser
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from PIL import Image
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiment"))
import protocol_core as core

KEY = "C225__scene_03_s0_c1__arc0_image7"  # Same observation and repeat as Fig. 3
SEED = 0
LEVELS = (0.01, 0.02)
METHODS = ("full", "q01_q99", "sor_full")


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def archived_rows(args):
    rows = {}
    paths = [args.results / "raw.csv", args.diagnostics / "04_sor_estimates.csv.gz"]
    for path in paths:
        opener = gzip.open if path.suffix == ".gz" else open
        with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
            for row in csv.DictReader(stream):
                if (row["observation_id"] != KEY or row["condition"] != "fp_far"
                        or row["axes"] != "hull" or int(row["seed"]) != SEED
                        or float(row["level"]) not in LEVELS or row.get("height", "range") != "range"):
                    continue
                key = (float(row["level"]), row.get("method") or row["extent"])
                check(key not in rows, f"Duplicate measurement {key}")
                rows[key] = row
    check(set(rows) == {(l, t) for l in LEVELS for t in METHODS}, "Missing or unexpected row")
    return rows


def box(xyz, quantile=False):
    """Return dimensions and actual rectangle in table coordinates, without re-centring."""
    axes = core.bases(xyz, core.C["pcaRadialKeepQuantile"])["hull"]
    proj = np.c_[xyz[:, :2] @ axes.T, xyz[:, 2]]
    if quantile:
        lo, hi = np.quantile(proj, core.C["estimatorQuantiles"], axis=0)
    else:
        lo, hi = proj.min(axis=0), proj.max(axis=0)
    size = hi - lo
    corners = np.array([[lo[0], lo[1]], [hi[0], lo[1]],
                        [hi[0], hi[1]], [lo[0], hi[1]]]) @ axes
    return np.r_[np.sort(size[:2])[::-1], size[2]], corners


def load_scene(args):
    meta, = [v for v in core.read(args.results / "qc.json")["frames"] if v["observation_id"] == KEY]
    for path, digest in meta["input_sha256"].items():
        check(sha256((args.data / path).read_bytes()).hexdigest() == digest, path)
    ann = core.read(args.results / "annotation_snapshot" / f"{KEY}.json")
    scene, table, world, valid = core.inputs(args.data, ann)
    prepared = core.prepare(ann, world, valid)
    mask = np.zeros_like(valid)
    mask[tuple(prepared[1].T)] = True
    with Image.open(args.results / "masks" / f"{KEY}.png") as im:
        np.testing.assert_array_equal(mask, np.asarray(im) > 0)

    # Reference orientation is only used to draw the view and check measurements.
    mesh = args.data / "HILO_Objects" / "simplified" / (ann["object"] + "_simplified.obj")
    verts = np.array([s.split()[1:4] for s in mesh.read_text().splitlines() if s.startswith("v ")], float)
    pose, = [x["trans"] for x in core.read(scene / "object_pose_wrt_arc0_image7.json")
             if x["Model"] == ann["object"]]
    dims, ref = box(core.apply(verts, table @ np.asarray(pose)))
    np.testing.assert_allclose(dims, meta["reference_mm"], atol=1e-7, rtol=0)
    edges = ref[1:3] - ref[:2]
    u = edges[np.argmax(np.linalg.norm(edges, axis=1))]
    u /= np.linalg.norm(u)
    if u[np.argmax(abs(u))] < 0:
        u *= -1
    rotation = np.array([u, [-u[1], u[0]]])
    center = ref.mean(0)

    def xy(x):
        return (x[:, :2] - center) @ rotation.T

    return prepared, dims, xy(ref), xy


def width_sources(cloud, n):
    """Report which projections bracket each width percentile (in the actual hull basis)."""
    axes = core.bases(cloud, core.C["pcaRadialKeepQuantile"])["hull"]
    proj = cloud[:, :2] @ axes.T
    tails = core.C["estimatorQuantiles"]
    width_axis = np.argmin(np.diff(np.quantile(proj, tails, axis=0), axis=0)[0])
    y = proj[:, width_axis]
    order = np.argsort(y, kind="stable")
    result = []
    for p in tails:
        t = (len(y) - 1) * p
        idx = order[[int(np.floor(t)), int(np.ceil(t))]]
        result.append(dict(p=p, ranks=[int(np.floor(t)), int(np.ceil(t))],
                           sources=["FP" if j >= n else "base" for j in idx]))
    return result


def recover(args):
    rows = archived_rows(args)
    prepared, ref_size, ref, xy = load_scene(args)
    cfg = core.read(args.diagnostics / "diagnostic_config.json")["sor"]
    check(cfg["iterations"] == 1 and cfg["reestimate_horizontal_axes_after_filter"], "SOR parameters")
    n = len(prepared[0])
    report = dict(observation_id=KEY, seed=SEED, condition="fp_far", axes="hull",
                  n_base=n, reference_mm=ref_size.tolist(), reference_xy_mm=ref.tolist(),
                  mask_match=True, measurements=[])
    panels = {}
    for frac, seed, condition, cloud, count, _, _, pixels in core.sample(prepared):
        if frac not in LEVELS or seed != SEED or condition != "fp_far":
            continue
        dist = cKDTree(cloud).query(cloud, k=cfg["k"] + 1)[0][:, 1:].mean(1)
        limit = dist.mean() + cfg["std_multiplier"] * dist.std(ddof=cfg["variance_ddof"])
        keep = dist <= limit
        sor = rows[frac, "sor_full"]
        np.testing.assert_allclose(limit, float(sor["limit_mm"]), rtol=0, atol=1e-7)
        check((int(sor["removed_base"]), int(sor["removed_fp"])) ==
              (int(sum(~keep[:n])), int(sum(~keep[n:]))), "SOR retention mismatch")
        report.setdefault("width_percentiles", {})[str(frac)] = width_sources(cloud, n)
        for method in METHODS:
            row = rows[frac, method]
            check(int(row["fp"]) == count, "Wrong number of FP")
            size, rect = box(cloud[keep] if method == "sor_full" else cloud, method == "q01_q99")
            measured = np.array([float(row[k]) for k in "LWH"])
            np.testing.assert_allclose(size, measured, atol=1e-7, rtol=0)
            np.testing.assert_allclose(ref_size, [float(row["ref_" + k]) for k in "LWH"],
                                       atol=1e-7, rtol=0)
            np.testing.assert_allclose(abs(size - ref_size).max(), float(row.get("M3") or row["max_abs_mm"]),
                                       atol=1e-7, rtol=0)
            panels[frac, method] = (xy(cloud[:n]), xy(cloud[n:]), xy(rect), size)
            report["measurements"].append(dict(
                level=frac, fp=count, method=method, dimensions_mm=size.tolist(),
                rectangle_xy_mm=xy(rect).tolist(), max_difference_from_csv_mm=float(abs(size-measured).max()),
                fp_pixels_sha256=sha256(pixels.astype("<i4").tobytes()).hexdigest(),
                removed_base=int(sum(~keep[:n])) if method == "sor_full" else 0,
                removed_fp=int(sum(~keep[n:])) if method == "sor_full" else 0))
        if len(panels) == len(rows):
            break
    check(panels.keys() == rows.keys(), "Incomplete figure")
    return ref, panels, report


def draw(path, ref, panels):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "pdf.fonttype": 42,
                         "axes.linewidth": .55, "axes.edgecolor": "#72808a"})
    fig, grid = plt.subplots(2, 3, figsize=(178/25.4, 85/25.4))
    fig.subplots_adjust(left=.102, right=.987, top=.874, bottom=.207, wspace=.105, hspace=.23)
    blue, red, base = "#005593", "#aa401b", "#bac6ce"
    styles = [dict(color=blue, lw=1.3), dict(color="black", lw=1.0, ls=(0, (3, 2)))]
    for i, level in enumerate(LEVELS):
        for j, method in enumerate(METHODS):
            ax = grid[i, j]
            pts, fp, rect, size = panels[level, method]
            # Show the same input points for the three estimates in each row.
            ax.scatter(*pts.T, s=1.3, color=base, linewidths=0, rasterized=True)
            ax.scatter(*fp.T, s=6.5, color=red, linewidths=.65, marker="+")
            for poly, style in zip((rect, ref), styles):
                ax.plot(*np.vstack([poly, poly[0]]).T, **style)
            xlim, ylim = 225, 125
            check(np.all(np.abs(np.vstack([fp, pts, rect, ref])) < [xlim, ylim]), "Clipped bounds")
            ax.set(xlim=(-xlim, xlim), ylim=(-ylim, ylim), aspect="equal",
                   xticks=[-200, -100, 0, 100, 200], yticks=[-100, 0, 100])
            ax.tick_params(length=2.2, pad=2, labelsize=7.6, labelbottom=i == 1, labelleft=j == 0)
            if j == 0:
                ax.set_ylabel(f"{level:.0%} фона   ·   y, мм".replace("%", " %"), labelpad=2)
            if i == 0:
                ax.set_title(("Полный размах", "Квантили", "После фильтрации")[j], fontsize=9, pad=5)
            if i == 1:
                ax.set_xlabel("x, мм", labelpad=1.2)
            label = f"{size[0]:.1f} × {size[1]:.1f}".replace(".", ",")
            ax.text(.5, -.119 if i == 0 else -.39, label, fontsize=8.2, ha="center",
                    va="center", transform=ax.transAxes, color=blue)
    handles = [Line2D([], [], lw=0, color=base, marker="o", markersize=5),
               Line2D([], [], lw=0, color=red, marker="+", markersize=6)]
    handles.extend(Line2D([], [], **style) for style in styles)
    a, b = np.ptp(ref, axis=0)
    reference = f"Эталон {a:.1f} × {b:.1f} мм".replace(".", ",")
    fig.legend(handles, ["Базовое облако", "Дальние точки фона", "Оценка L × W, мм", reference],
               loc="lower center", ncol=4, frameon=False, handlelength=2.1, handletextpad=.55,
               columnspacing=1.0, bbox_to_anchor=(.52, -.015))
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=400, metadata={"CreationDate": None})
    plt.close(fig)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    for name in ("data", "results", "diagnostics", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--audit", type=Path)
    args = parser.parse_args()
    ref, panels, report = recover(args)
    draw(args.output, ref, panels)
    if args.audit:
        args.audit.parent.mkdir(parents=True, exist_ok=True)
        args.audit.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print("C225: mask, reference, six L/W/H triples, maximum errors and SOR counts verified.")
