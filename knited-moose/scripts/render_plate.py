#!/usr/bin/env python3
"""Draw a labeled top view of the SPARKX i7 plate."""

from __future__ import annotations

import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

from mesh_ops import load_3mf_mesh

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT / "output" / "knitted_moose_sparkx_i7.3mf"
OUT = ROOT / "output" / "plate_layout.png"
EXTRACT = Path("/tmp/moose/plate_extract")

NS = {"m": "http://schemas.microsoft.com/3dmanufacturing/core/2015/02"}
PROD = "{http://schemas.microsoft.com/3dmanufacturing/production/2015/06}"
COLORS = {
    "Body": "#6F513D",
    "Nose": "#AB7449",
    "LeftHorn": "#D3B7A7",
    "RightHorn": "#D3B7A7",
    "LeftEye": "#111111",
    "RightEye": "#111111",
    "LeftNostril": "#111111",
    "RightNostril": "#111111",
}


def main() -> None:
    if EXTRACT.exists():
        import shutil

        shutil.rmtree(EXTRACT)
    EXTRACT.mkdir(parents=True)
    with zipfile.ZipFile(PROJECT) as zf:
        zf.extractall(EXTRACT)

    model = ET.parse(EXTRACT / "3D/3dmodel.model")
    config = ET.parse(EXTRACT / "Metadata/model_settings.config")
    names = {}
    for obj in config.findall("object"):
        for part in obj.findall("part"):
            meta = {m.get("key"): m.get("value") for m in part.findall("metadata") if m.get("key")}
            names[int(part.get("id"))] = meta.get("name")

    fig, ax = plt.subplots(figsize=(8.2, 8.2), dpi=140)
    ax.add_patch(Rectangle((0, 0), 260, 260, facecolor="#d9dde2", edgecolor="#4b5563", linewidth=1.2))
    for obj in model.findall("m:resources/m:object", NS):
        for comp in obj.findall("m:components/m:component", NS):
            name = names[int(comp.get("objectid"))]
            verts, _faces = load_3mf_mesh(str(EXTRACT / comp.get(f"{PROD}path").lstrip("/")))
            transform = [float(x) for x in comp.get("transform").split()]
            matrix = np.asarray(transform[:9]).reshape(3, 3)
            world = verts @ matrix + np.asarray(transform[9:])
            low = world[:, 2] <= world[:, 2].min() + 1.2
            pts = world[low][:, :2] if int(low.sum()) >= 8 else world[:, :2]
            ax.scatter(pts[:, 0], pts[:, 1], s=0.15, c=COLORS[name], linewidths=0, alpha=0.9)
            center = (world[:, :2].min(axis=0) + world[:, :2].max(axis=0)) * 0.5
            label = name.replace("Left", "L ").replace("Right", "R ")
            dy = -7 if "Nostril" in name else 5
            ax.text(center[0], center[1] + dy, label, ha="center", va="bottom", fontsize=7, color="#1f2937")

    for x, y, text in (
        (60, 38, "1  Antlers, slot 4"),
        (200, 38, "2  Nose, slot 3"),
        (60, 228, "3  Eyes + nostrils, slot 2"),
        (200, 232, "4  Body, slot 1"),
    ):
        ax.text(
            x,
            y,
            text,
            ha="center",
            va="center",
            fontsize=9,
            color="#111827",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#9ca3af", alpha=0.92),
        )
    ax.set_xlim(-8, 268)
    ax.set_ylim(-8, 268)
    ax.set_aspect("equal")
    ax.set_xlabel("X mm")
    ax.set_ylabel("Y mm")
    ax.set_title("SPARKX i7 plate, printed by object")
    fig.tight_layout()
    fig.savefig(OUT)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
