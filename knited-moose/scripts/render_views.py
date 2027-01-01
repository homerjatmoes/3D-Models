#!/usr/bin/env python3
"""Render the assembled moose and the print plate."""

from __future__ import annotations

import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

import bpy
import numpy as np
from mathutils import Vector

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT / "output" / "knitted_moose_sparkx_i7.3mf"
OUT = ROOT / "output"
EXTRACT = Path("/tmp/moose/reopen")

NS = {"m": "http://schemas.microsoft.com/3dmanufacturing/core/2015/02"}
PROD = "{http://schemas.microsoft.com/3dmanufacturing/production/2015/06}"

COLORS = {
    "Body": (0.435, 0.318, 0.239, 1.0),
    "Nose": (0.671, 0.455, 0.286, 1.0),
    "LeftHorn": (0.827, 0.718, 0.655, 1.0),
    "RightHorn": (0.827, 0.718, 0.655, 1.0),
    "LeftEye": (0.02, 0.02, 0.02, 1.0),
    "RightEye": (0.02, 0.02, 0.02, 1.0),
    "LeftNostril": (0.02, 0.02, 0.02, 1.0),
    "RightNostril": (0.02, 0.02, 0.02, 1.0),
}

ASSEMBLE_FALLBACK = {
    "Body": [1, 0, 0, 0, 1, 0, 0, 0, 1, 0.030185699462890625, 2.6377058029174805, -5.3443237897008657],
}


def load_mesh(path: Path) -> tuple[np.ndarray, np.ndarray]:
    verts = []
    faces = []
    for _event, el in ET.iterparse(path, events=("end",)):
        tag = el.tag.split("}")[-1]
        if tag == "vertex":
            verts.append((float(el.get("x")), float(el.get("y")), float(el.get("z"))))
        elif tag == "triangle":
            faces.append((int(el.get("v1")), int(el.get("v2")), int(el.get("v3"))))
        el.clear()
    return np.asarray(verts, dtype=np.float64), np.asarray(faces, dtype=np.int32)


def apply_transform(verts: np.ndarray, values: list[float]) -> np.ndarray:
    matrix = np.asarray(values[:9], dtype=np.float64).reshape(3, 3)
    return verts @ matrix + np.asarray(values[9:], dtype=np.float64)


def clear_scene() -> None:
    bpy.ops.wm.read_factory_settings(use_empty=True)


def add_mesh(name: str, verts: np.ndarray, faces: np.ndarray, color) -> bpy.types.Object:
    mesh = bpy.data.meshes.new(name)
    mesh.from_pydata(verts.tolist(), [], faces.tolist())
    mesh.update()
    obj = bpy.data.objects.new(name, mesh)
    bpy.context.scene.collection.objects.link(obj)
    mat = bpy.data.materials.new(name + "_mat")
    mat.use_nodes = True
    bsdf = mat.node_tree.nodes.get("Principled BSDF")
    bsdf.inputs["Base Color"].default_value = color
    bsdf.inputs["Roughness"].default_value = 0.55
    obj.data.materials.append(mat)
    return obj


def setup_world() -> None:
    scene = bpy.context.scene
    scene.render.engine = "BLENDER_EEVEE"
    scene.render.resolution_x = 1400
    scene.render.resolution_y = 1100
    scene.render.film_transparent = False
    scene.render.image_settings.file_format = "PNG"
    world = bpy.data.worlds.new("World")
    scene.world = world
    world.use_nodes = True
    bg = world.node_tree.nodes["Background"]
    bg.inputs[0].default_value = (0.93, 0.91, 0.87, 1.0)
    bg.inputs[1].default_value = 0.7

    light_data = bpy.data.lights.new("Key", "AREA")
    light_data.energy = 250
    light_data.size = 40
    light = bpy.data.objects.new("Key", light_data)
    bpy.context.scene.collection.objects.link(light)
    light.location = (30, -40, 40)

    fill_data = bpy.data.lights.new("Fill", "AREA")
    fill_data.energy = 80
    fill_data.size = 50
    fill = bpy.data.objects.new("Fill", fill_data)
    bpy.context.scene.collection.objects.link(fill)
    fill.location = (-35, -20, 20)


def look_at(camera, target: Vector) -> None:
    direction = target - camera.location
    camera.rotation_euler = direction.to_track_quat("-Z", "Y").to_euler()


def add_camera(location, target, ortho_scale=None) -> None:
    cam_data = bpy.data.cameras.new("Camera")
    if ortho_scale is None:
        cam_data.lens = 70
    else:
        cam_data.type = "ORTHO"
        cam_data.ortho_scale = ortho_scale
    cam = bpy.data.objects.new("Camera", cam_data)
    bpy.context.scene.collection.objects.link(cam)
    cam.location = location
    look_at(cam, Vector(target))
    bpy.context.scene.camera = cam


def load_project():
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
    parts = []
    for obj in model.findall("m:resources/m:object", NS):
        for comp in obj.findall("m:components/m:component", NS):
            path = EXTRACT / comp.get(f"{PROD}path").lstrip("/")
            verts, faces = load_mesh(path)
            transform = [float(x) for x in comp.get("transform").split()]
            parts.append(
                {
                    "name": names[int(comp.get("objectid"))],
                    "verts": verts,
                    "faces": faces,
                    "print": transform,
                }
            )
    assemble = []
    for item in config.find("assemble").findall("assemble_item"):
        assemble.append([float(x) for x in item.get("transform").split()])
    return parts, assemble


def render(path: Path) -> None:
    bpy.context.scene.render.filepath = str(path)
    bpy.ops.render.render(write_still=True)


def main() -> None:
    parts, assemble = load_project()
    # Assemble order matches the packager: horns, nose, eyes, inserts, body.
    assembled = []
    for part, transform in zip(parts, assemble):
        assembled.append((part["name"], apply_transform(part["verts"], transform), part["faces"]))

    clear_scene()
    setup_world()
    for name, verts, faces in assembled:
        add_mesh(name, verts, faces, COLORS[name])
    # Moose faces -Y. Frame the whole assembled body, including antlers and feet.
    add_camera((0.0, -130.0, 1.2), (0.0, -0.2, 1.2), ortho_scale=88)
    render(OUT / "moose_front.png")

    clear_scene()
    setup_world()
    for name, verts, faces in assembled:
        add_mesh(name, verts, faces, COLORS[name])
    add_camera((78.0, -100.0, 42.0), (0.0, -0.2, 1.2), ortho_scale=92)
    render(OUT / "moose_angled.png")
    print("wrote moose views")


if __name__ == "__main__":
    main()
