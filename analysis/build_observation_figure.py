"""Draw one archived HILO observation without estimating dimensions or adding errors."""
from argparse import ArgumentParser
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import Normalize
import numpy as np
from PIL import Image

OBSERVATION = "C225__scene_03_s0_c1__arc0_image7"


def main():
    parser = ArgumentParser(description=__doc__)
    for name in ("data", "results", "pipeline", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args()

    sys.path.insert(0, str(args.pipeline.resolve()))
    import protocol_core as core

    record_path = args.results / "annotation_snapshot" / f"{OBSERVATION}.json"
    record = json.loads(record_path.read_text(encoding="utf-8"))
    scene, _, points, valid = core.inputs(args.data, record)
    frame = record["frame"]
    with Image.open(scene / "rgb_undistorted" / f"{frame}.png") as source:
        rgb = np.asarray(source.convert("RGB"))
    with Image.open(scene / "depth_undistorted" / f"{frame}.png") as source:
        depth = np.asarray(source)
    with Image.open(args.results / "masks" / f"{OBSERVATION}.png") as source:
        mask = np.asarray(source) > 0
    if not (rgb.shape[:2] == depth.shape == valid.shape == mask.shape):
        raise ValueError("RGB, depth and archived mask must have the same pixel grid")
    if np.any(mask & ~valid) or mask.sum() != 8143:
        raise ValueError("Archived mask differs from the verified C225 observation")
    cloud = points[mask]
    cloud = cloud - np.array([*cloud[:, :2].mean(axis=0), 0])
    overlay = rgb.astype(float) / 255
    overlay[mask] = 0.33 * overlay[mask] + 0.67 * np.array([0.08, 0.78, 0.69])

    plt.rcParams.update({
        "font.family": "DejaVu Serif", "font.size": 8.5,
        "grid.color": "#c5c5c5", "grid.linewidth": .55, "pdf.fonttype": 42,
    })
    fig = plt.figure(figsize=(7.15, 2.25))
    grid = fig.add_gridspec(
        1, 4, left=.007, right=.977, top=.89, bottom=.21, wspace=.065,
        width_ratios=[1, 1, 1, 1.55],
    )
    image_axes = [fig.add_subplot(grid[0, i]) for i in range(3)]
    cloud_ax = fig.add_subplot(grid[0, 3], projection="3d", proj_type="ortho")
    for i, title in enumerate((
        "(а) Цветной кадр", "(б) Карта глубины", "(в) Итоговая маска", "(г) Очищенное облако",
    )):
        panel = grid[0, i].get_position(fig)
        fig.text((panel.x0 + panel.x1) / 2, .949, title, ha="center", va="center",
                 fontsize=9.5)
    image_axes[0].imshow(rgb)
    depth_palette = plt.colormaps["cividis"].with_extremes(bad="#eeeeee")
    depth_view = image_axes[1].imshow(
        np.ma.masked_where(~valid, depth), cmap=depth_palette, norm=Normalize(500, 1400)
    )
    image_axes[2].imshow(overlay)
    image_axes[2].contour(mask, [.5], colors=["white"], linewidths=.65)
    for ax in image_axes:
        ax.set_axis_off()

    box = image_axes[1].get_position()
    scale_bottom, scale_height = .152, .028
    scale_ax = fig.add_axes([box.x0 + .025, scale_bottom, box.width - .05, scale_height])
    scale = fig.colorbar(depth_view, cax=scale_ax, orientation="horizontal", ticks=[500, 950, 1400])
    scale.ax.tick_params(labelsize=7.3, length=2, pad=1.2)
    scale.ax.set_xlabel("Глубина, мм", labelpad=1.1)
    scale.outline.set_linewidth(.45)

    height_view = cloud_ax.scatter(
        *cloud.T, c=cloud[:, 2], cmap="cividis", s=2, linewidths=0,
        depthshade=False, rasterized=True,
    )
    cloud_ax.set(
        xlim=(-90, 90), ylim=(-165, 165), zlim=(0, 55),
        xticks=[-60, 0, 60], yticks=[-150, 0, 150], zticks=[0, 20, 40],
    )
    cloud_ax.set_box_aspect([np.ptp(limits) for limits in (
        cloud_ax.get_xlim(), cloud_ax.get_ylim(), cloud_ax.get_zlim(),
    )])
    cloud_ax.view_init(elev=31, azim=-65)
    for axis, label in zip((cloud_ax.xaxis, cloud_ax.yaxis, cloud_ax.zaxis), "XYZ"):
        axis.set_label_text(f"{label}, мм", fontsize=8)
        axis.labelpad = .5
        axis.set_tick_params(labelsize=7.2, pad=.2)
        axis.pane.set_facecolor("#f5f5f5")
        axis.pane.set_edgecolor("#d0d0d0")
    cloud_box = grid[0, 3].get_position(fig)
    height_scale_ax = fig.add_axes([
        cloud_box.x0 + .075, scale_bottom, cloud_box.width - .15, scale_height,
    ])
    height_scale = fig.colorbar(
        height_view, cax=height_scale_ax, orientation="horizontal", ticks=[10, 25, 40],
    )
    height_scale.ax.tick_params(labelsize=7.3, length=2, pad=1.2)
    height_scale.ax.set_xlabel("Высота Z, мм", labelpad=1.1)
    height_scale.outline.set_linewidth(.45)

    fig.savefig(args.output, dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    main()
