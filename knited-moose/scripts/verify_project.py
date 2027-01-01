#!/usr/bin/env python3
"""Reopen the finished 3MF and check mesh, fit, plate, and settings."""

from __future__ import annotations

import json
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np
import trimesh

from mesh_ops import load_3mf_mesh, to_manifold, to_trimesh

ROOT = Path(__file__).resolve().parents[1]
SRC = Path("/tmp/moose/src")
PROJECT = ROOT / "output" / "knitted_moose_sparkx_i7.3mf"
REPORT = ROOT / "output" / "verify_report.json"

NS = {"m": "http://schemas.microsoft.com/3dmanufacturing/core/2015/02"}
NOSE_SCALE = np.array(
    [0.97999016118430671, 0.9979710452372309, 0.98211870782205912], dtype=np.float64
)
ASSEMBLE = {
    "Body": [1, 0, 0, 0, 1, 0, 0, 0, 1, 0.030185699462890625, 2.6377058029174805, -5.3443237897008657],
    "Nose": [1, 0, 0, 0, 1, 0, 0, 0, 1, 0.033167839050292969, -12.93607234954834, -5.1417195256799459],
}


def apply_transform(verts: np.ndarray, values: list[float]) -> np.ndarray:
    matrix = np.asarray(values[:9], dtype=np.float64).reshape(3, 3)
    return verts @ matrix + np.asarray(values[9:], dtype=np.float64)


def parse_transform(text: str) -> list[float]:
    return [float(x) for x in text.split()]


def main() -> None:
    extract = Path("/tmp/moose/reopen")
    if extract.exists():
        import shutil

        shutil.rmtree(extract)
    extract.mkdir(parents=True)
    with zipfile.ZipFile(PROJECT) as zf:
        zf.extractall(extract)

    model = ET.parse(extract / "3D/3dmodel.model")
    settings = json.loads((extract / "Metadata/project_settings.config").read_text())
    config = ET.parse(extract / "Metadata/model_settings.config")

    objects = []
    for obj in model.findall("m:resources/m:object", NS):
        parts = []
        for comp in obj.findall("m:components/m:component", NS):
            path = comp.get("{http://schemas.microsoft.com/3dmanufacturing/production/2015/06}path")
            mesh_path = extract / path.lstrip("/")
            verts, faces = load_3mf_mesh(str(mesh_path))
            parts.append(
                {
                    "objectid": int(comp.get("objectid")),
                    "transform": parse_transform(comp.get("transform")),
                    "verts": verts,
                    "faces": faces,
                }
            )
        objects.append({"id": int(obj.get("id")), "parts": parts})

    names = {}
    extruders = {}
    brims = {}
    for obj in config.findall("object"):
        oid = int(obj.get("id"))
        meta = {m.get("key"): m.get("value") for m in obj.findall("metadata") if m.get("key")}
        names[oid] = meta.get("name")
        extruders[oid] = meta.get("extruder")
        brims[oid] = (meta.get("brim_type"), meta.get("brim_width"))
        for part in obj.findall("part"):
            pmeta = {m.get("key"): m.get("value") for m in part.findall("metadata") if m.get("key")}
            names[("part", int(part.get("id")))] = pmeta.get("name")

    plates = config.findall("plate")
    plate_ids = [
        int(inst.find("metadata[@key='object_id']").get("value"))
        for inst in plates[0].findall("model_instance")
    ]

    checks = {}
    mesh_report = []
    placed = {}
    for obj in objects:
        for part in obj["parts"]:
            name = names[("part", part["objectid"])]
            mesh = to_trimesh(part["verts"], part["faces"])
            world = apply_transform(part["verts"], part["transform"])
            placed[name] = world
            solid_ok = True
            try:
                solid = to_manifold(part["verts"], part["faces"])
                volume = float(solid.volume())
            except Exception as exc:  # noqa: BLE001
                solid_ok = False
                volume = None
                checks[f"{name}_manifold_error"] = str(exc)
            mesh_report.append(
                {
                    "name": name,
                    "watertight": bool(mesh.is_watertight),
                    "winding": bool(mesh.is_winding_consistent),
                    "manifold": solid_ok,
                    "volume": volume,
                    "zmin": float(world[:, 2].min()),
                    "zmax": float(world[:, 2].max()),
                    "xy_min": world[:, :2].min(axis=0).tolist(),
                    "xy_max": world[:, :2].max(axis=0).tolist(),
                    "height": float(world[:, 2].max() - world[:, 2].min()),
                }
            )

    # Plug vertices: original nose scaled, Y above the dome edge, should match.
    original_nose, _faces = load_3mf_mesh(str(SRC / "3D/Objects/object_9.model"))
    original_scaled = original_nose * NOSE_SCALE
    new_nose = None
    for obj in objects:
        for part in obj["parts"]:
            if names[("part", part["objectid"])] == "Nose":
                new_nose = part["verts"]
    plug = original_scaled[:, 1] > 1.92
    # Same vertex order is not guaranteed after the boolean cut, so compare plug points by nearest neighbour.
    from scipy.spatial import cKDTree

    tree = cKDTree(new_nose)
    dist, _ = tree.query(original_scaled[plug], k=1)
    checks["plug_vertices"] = int(plug.sum())
    checks["plug_max_move_mm"] = float(dist.max())
    checks["plug_median_move_mm"] = float(np.median(dist))

    # Assembly overlap of nose and body.
    body_v, body_f = load_3mf_mesh(str(SRC / "3D/Objects/object_10.model"))
    body_asm = apply_transform(body_v, ASSEMBLE["Body"])
    nose_asm = apply_transform(new_nose, ASSEMBLE["Nose"])
    overlap = to_manifold(nose_asm, _nose_faces(objects, names)) ^ to_manifold(body_asm, body_f)
    checks["assembled_nose_body_overlap_mm3"] = float(overlap.volume())

    orig_nose_v, orig_nose_f = load_3mf_mesh(str(SRC / "3D/Objects/object_9.model"))
    orig_asm = apply_transform(
        orig_nose_v,
        [0.97999016118430671, 0, 0, 0, 0.9979710452372309, 0, 0, 0, 0.98211870782205912, 0.033167839050292969, -12.93607234954834, -5.1417195256799459],
    )
    orig_overlap = to_manifold(orig_asm, orig_nose_f) ^ to_manifold(body_asm, body_f)
    checks["original_nose_body_overlap_mm3"] = float(orig_overlap.volume())

    # Inserts versus assembled nose, using assemble transforms from the project.
    assemble_items = []
    for item in config.find("assemble").findall("assemble_item"):
        assemble_items.append(parse_transform(item.get("transform")))
    # Order written by the packager: horns, nose, eyes, inserts, body.
    insert_transforms = assemble_items[5:7]
    nose_faces = _nose_faces(objects, names)
    nose_solid = to_manifold(nose_asm, nose_faces)
    insert_checks = []
    for name, transform in zip(("LeftNostril", "RightNostril"), insert_transforms):
        iv = ifaces = None
        for obj in objects:
            for part in obj["parts"]:
                if names[("part", part["objectid"])] == name:
                    iv, ifaces = part["verts"], part["faces"]
        seated = apply_transform(iv, transform)
        hit = nose_solid ^ to_manifold(seated, ifaces)
        # clearance: nearest nose surface from insert vertices
        nose_mesh = to_trimesh(nose_asm, nose_faces)
        closest, dist, _ = nose_mesh.nearest.on_surface(seated)
        insert_checks.append(
            {
                "name": name,
                "intersection_mm3": float(hit.volume()),
                "min_clearance_mm": float(dist.min()),
                "median_clearance_mm": float(np.median(dist)),
            }
        )
    checks["inserts"] = insert_checks

    # Object spacing, edge to edge on XY, ignoring brim.
    groups = {
        "Antlers": ["LeftHorn", "RightHorn"],
        "Nose": ["Nose"],
        "EyesNostrils": ["LeftEye", "RightEye", "LeftNostril", "RightNostril"],
        "Body": ["Body"],
    }
    boxes = {}
    for group, members in groups.items():
        pts = np.vstack([placed[m][:, :2] for m in members])
        boxes[group] = (pts.min(axis=0), pts.max(axis=0))
    gaps = {}
    keys = list(boxes)
    for i, a in enumerate(keys):
        for b in keys[i + 1 :]:
            amin, amax = boxes[a]
            bmin, bmax = boxes[b]
            dx = max(0.0, max(amin[0] - bmax[0], bmin[0] - amax[0]))
            dy = max(0.0, max(amin[1] - bmax[1], bmin[1] - amax[1]))
            # separation is the larger axis gap if boxes overlap on the other axis; otherwise diagonal.
            if dx == 0 and dy == 0:
                gap = 0.0
            elif dx == 0:
                gap = dy
            elif dy == 0:
                gap = dx
            else:
                gap = float(np.hypot(dx, dy))
            gaps[f"{a}-{b}"] = gap
    checks["object_gaps_mm"] = gaps
    checks["group_centers"] = {
        name: ((boxes[name][0] + boxes[name][1]) * 0.5).tolist() for name in boxes
    }
    checks["on_bed"] = all(
        boxes[name][0][0] >= 0 and boxes[name][0][1] >= 0 and boxes[name][1][0] <= 260 and boxes[name][1][1] <= 260
        for name in boxes
    )

    checks["plate_count"] = len(plates)
    checks["plate_object_ids"] = plate_ids
    checks["object_names_in_id_order"] = [names[i] for i in sorted(names_ids(names))]
    checks["extruders"] = {names[i]: extruders[i] for i in sorted(extruders)}
    checks["brims"] = {names[i]: brims[i] for i in sorted(brims)}
    checks["filament_colour"] = settings.get("filament_colour")
    checks["print_sequence"] = settings.get("print_sequence")
    checks["enable_prime_tower"] = settings.get("enable_prime_tower")
    checks["enable_support"] = settings.get("enable_support")
    checks["printer_settings_id"] = settings.get("printer_settings_id")
    checks["print_settings_id"] = settings.get("print_settings_id")
    checks["filament_settings_id"] = settings.get("filament_settings_id")
    checks["different_settings_to_system"] = settings.get("different_settings_to_system")
    checks["meshes"] = mesh_report
    checks["all_watertight"] = all(m["watertight"] and m["manifold"] for m in mesh_report)
    checks["all_z0"] = all(abs(m["zmin"]) < 0.02 for m in mesh_report)
    checks["heights_before_body_mm"] = {
        m["name"]: m["height"] for m in mesh_report if m["name"] != "Body"
    }

    REPORT.write_text(json.dumps(checks, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: checks[k] for k in checks if k != "meshes"}, indent=2))
    for mesh in mesh_report:
        print(
            f"{mesh['name']}: watertight={mesh['watertight']} manifold={mesh['manifold']} "
            f"z={mesh['zmin']:.4f}..{mesh['zmax']:.3f} h={mesh['height']:.3f}"
        )


def names_ids(names: dict) -> list[int]:
    return [k for k in names if isinstance(k, int)]


def _nose_faces(objects, names):
    for obj in objects:
        for part in obj["parts"]:
            if names[("part", part["objectid"])] == "Nose":
                return part["faces"]
    raise RuntimeError("nose missing")


if __name__ == "__main__":
    main()
