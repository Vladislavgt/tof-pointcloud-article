"""Visualize the four already-evaluated perturbations of one real HILO observation."""
from argparse import ArgumentParser
import csv
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np
from PIL import Image

PROJECT = Path(__file__).resolve().parents[1]
KEY = "C225__scene_03_s0_c1__arc0_image7"
LEVEL = 0.01
SEED = 0
PANELS = (
    ("fp_near", "(а) Ближние точки фона", False),
    ("fp_far", "(б) Дальние точки фона", False),
    ("fn_interior", "(в) Внутренний пропуск", True),
    ("fn_edge", "(г) Краевой пропуск", True),
)


def load_experiment(args):
    sys.path.insert(0, str(args.pipeline.resolve()))
    import protocol_core as core

    record_file = args.results / "annotation_snapshot" / f"{KEY}.json"
    record = json.loads(record_file.read_text(encoding="utf-8"))
    _, _, world, valid = core.inputs(args.data, record)
    prepared = core.prepare(record, world, valid)
    base, pixels, _, _, projected, *_ = prepared
    archived = np.asarray(Image.open(args.results / "masks" / f"{KEY}.png")) > 0
    expected = np.zeros(valid.shape, dtype=bool)
    expected[tuple(pixels.T)] = True
    np.testing.assert_array_equal(expected, archived)

    # Recover the same local horizontal frame already used by prepare().
    design = lambda xyz: np.c_[xyz[:, :2], np.ones(len(xyz))]
    matrix = np.linalg.lstsq(design(base), projected, rcond=None)[0]
    np.testing.assert_allclose(design(base) @ matrix, projected, atol=1e-9)
    sizes = {}
    with (args.results/"raw.csv").open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            if (row["observation_id"] == KEY and float(row["level"]) == LEVEL
                    and row["axes"] == "hull" and row["extent"] == "full"
                    and int(row["seed"]) == (-1 if row["condition"] == "fn_edge" else SEED)):
                sizes[row["condition"]] = int(row["fp"]) + int(row["fn"])

    points = {}
    for level, seed, condition, _, nfp, nfn, _, yx in core.sample(prepared):
        if level == LEVEL and seed == (-1 if condition == "fn_edge" else SEED):
            points[condition] = design(world[tuple(yx.T)]) @ matrix
            assert len(yx) == nfp + nfn == sizes[condition]
            assert len(yx) == int(LEVEL * len(base))
        if len(points) == len(PANELS):
            break
    assert set(points) == {kind for kind, *_ in PANELS}
    return projected, points


def draw(projected, affected):
    plt.rcParams.update({
        "font.family":"DejaVu Serif", "font.size":9, "axes.titlesize":9.8, "axes.labelsize":9,
        "axes.spines.top":False, "axes.spines.right":False, "pdf.fonttype":42,
        "legend.fontsize":8.4, "xtick.labelsize":8.5, "ytick.labelsize":8.5,
    })
    fig, grid = plt.subplots(2, 2, figsize=(7.15, 3.6), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.13, right=0.99, top=0.92, bottom=0.195, hspace=0.41, wspace=0.12)
    lo, hi = np.quantile(projected, (0.01,0.99), axis=0)
    combined = np.vstack([projected,*affected.values()])
    x0,y0 = combined.min(axis=0) - [8,8]
    x1,y1 = combined.max(axis=0) + [8,8]
    for ax,(kind,label,removal) in zip(grid.flat,PANELS):
        ax.set_title(label, pad=4)
        ax.scatter(*projected.T, s=1.1, c="#a3a3a3", linewidths=0, alpha=0.78)
        ax.add_patch(Rectangle(lo,*(hi-lo),fill=False,edgecolor="#484848",
                               linestyle=(0,(4,3)),linewidth=0.65,zorder=2))
        added = affected[kind]
        if removal:
            ax.scatter(*added.T,s=9,marker="x",c="#234e77",linewidths=0.68,zorder=4)
        else:
            ax.scatter(*added.T,s=8,marker="o",facecolors="white",edgecolors="#8f3a20",
                       linewidths=0.65,zorder=4)
        ax.set_xlim(x0,x1)
        ax.set_ylim(y0,y1)
        ax.set_aspect("equal","box")
        ax.tick_params(length=2.5,pad=2)
    fig.supxlabel("Координата вдоль длинной оси, мм", y=0.09)
    fig.supylabel("Координата вдоль поперечной оси, мм", x=0.02)
    legend = [
        Line2D([],[],marker=".",linestyle="none",color="#777777",label="Базовое облако"),
        Line2D([],[],marker="o",linestyle="none",markerfacecolor="white",color="#8f3a20",
               label="Добавленные точки"),
        Line2D([],[],marker="x",linestyle="none",color="#234e77",label="Удалённые точки"),
        Line2D([],[],linestyle="--",color="#484848",label="Прямоугольник B"),
    ]
    fig.legend(handles=legend,loc="lower center",bbox_to_anchor=(0.56,0.008),ncol=4,
               frameon=False,handlelength=1.25,columnspacing=1.25,markerscale=0.72)
    fig.savefig(PROJECT / "figures/spatial_scenarios.pdf",
                metadata={"CreationDate":None,"ModDate":None,"Creator":"HILO article analysis"})
    plt.close(fig)


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--pipeline", type=Path, required=True)
    p.add_argument("--data", type=Path, required=True)
    p.add_argument("--results", type=Path, required=True)
    base, affected = load_experiment(p.parse_args())
    draw(base, affected)
    print(f"{KEY}: {len(base)} baseline points, {len(next(iter(affected.values())))} marked per scenario.")


if __name__ == "__main__":
    main()
