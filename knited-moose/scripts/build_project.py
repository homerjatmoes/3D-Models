#!/usr/bin/env python3
"""Pack the edited moose into a one-plate OrcaSlicer 2.5.5 project."""

from __future__ import annotations

import json
import shutil
import zipfile
from pathlib import Path
from xml.sax.saxutils import escape

import numpy as np

from mesh_ops import load_3mf_mesh

ROOT = Path(__file__).resolve().parents[1]
SRC = Path("/tmp/moose/src")
WORK = Path("/tmp/moose/work")
PROFILES = Path("/tmp/orca-profiles")
OUT_DIR = ROOT / "output"
OUT_3MF = OUT_DIR / "knitted_moose_sparkx_i7.3mf"

FILAMENT_COUNT = 4
COLORS = ["#6F513D", "#000000", "#AB7449", "#D3B7A7"]

# Original print transforms. Convention matches the source file: p' = v @ M + t.
BUILD = {
    "LeftEye": "0.7492365 -0.3688675 -0.5232828 -0.3688675 0.390378 -0.8364496 0.5128171 0.8197206 0.162872",
    "RightEye": "0.7479401 0.3708677 0.5237417 0.3708677 0.3872961 -0.8370202 -0.5132668 0.8202798 0.1584043",
    "RightHorn": "0.4607957 -0.1894746 0.8554921 -0.1894746 0.9221611 0.3062976 -0.8641334 -0.3093915 0.3969261",
    "LeftHorn": "0.4274195 0.1590682 -0.8786979 0.1590677 0.945024 0.2484493 0.8875737 -0.2509586 0.3863065",
    "Nose": "0.9799711 0.0060894 -0.0006301 -0.0033633 0.4754517 -0.87745 -0.0055449 0.8692513 0.4571286",
    "Body": "1 0 0 0 1 0 0 0 1",
}

ASSEMBLE = {
    "Body": [1, 0, 0, 0, 1, 0, 0, 0, 1, 0.030185699462890625, 2.6377058029174805, -5.3443237897008657],
    "Nose": [1, 0, 0, 0, 1, 0, 0, 0, 1, 0.033167839050292969, -12.93607234954834, -5.1417195256799459],
    "LeftHorn": [0.98999999999999944, 0, 0, 0, 0.98999999999999944, 0, 0, 0, 0.99999999999999911, -15.279979467391968, 3.2940701246261597, 19.931740129366517],
    "LeftEye": [0.98547649701699602, 0, 0, 0, 0.99399295730767512, 0, 0, 0, 0.98053054567532671, -6.1077492237091064, -9.3665599822998047, 2.4883435312658548],
    "RightHorn": [0.9900000000000001, 0, 0, 0, 0.99000000000000032, 0, 0, 0, 1, 15.281404733657837, 3.8196755647659302, 19.911045396700501],
    "RightEye": [0.98548610663672787, 0, 0, 0, 0.99401205506648116, 0, 0, 0, 0.98050183829679005, 6.1329665184020996, -9.3410096168518066, 2.4934151712805033],
}


def linear_of(name: str) -> np.ndarray:
    return np.array([float(x) for x in BUILD[name].split()], dtype=np.float64).reshape(3, 3)


def nose_print_rotation() -> np.ndarray:
    # Drop the source build scale. The edited nose is already in assembled millimetres.
    matrix = linear_of("Nose")
    u, _s, vt = np.linalg.svd(matrix)
    rotation = u @ vt
    if np.linalg.det(rotation) < 0:
        u[:, -1] *= -1
        rotation = u @ vt
    return rotation


def placed_bounds(verts: np.ndarray, linear: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    placed = verts @ linear
    return placed.min(axis=0), placed.max(axis=0)


def placement_transform(verts: np.ndarray, linear: np.ndarray, center_xy: tuple[float, float]) -> list[float]:
    mn, mx = placed_bounds(verts, linear)
    tx = center_xy[0] - 0.5 * (mn[0] + mx[0])
    ty = center_xy[1] - 0.5 * (mn[1] + mx[1])
    tz = -mn[2]
    return [
        linear[0, 0], linear[0, 1], linear[0, 2],
        linear[1, 0], linear[1, 1], linear[1, 2],
        linear[2, 0], linear[2, 1], linear[2, 2],
        tx, ty, tz,
    ]


def transform_string(values: list[float]) -> str:
    return " ".join(f"{v:.9f}" for v in values)


def matrix16(values: list[float]) -> str:
    m = values
    # model_settings uses a column-vector 4x4, row-major text.
    cols = [
        m[0], m[3], m[6], m[9],
        m[1], m[4], m[7], m[10],
        m[2], m[5], m[8], m[11],
        0, 0, 0, 1,
    ]
    return " ".join(f"{v:.9f}" for v in cols)


def write_mesh(path: Path, object_id: int, verts: np.ndarray, faces: np.ndarray) -> None:
    lines = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        '<model unit="millimeter" xml:lang="en-US" xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02" xmlns:BambuStudio="http://schemas.bambulab.com/package/2021" xmlns:p="http://schemas.microsoft.com/3dmanufacturing/production/2015/06" requiredextensions="p">',
        ' <metadata name="BambuStudio:3mfVersion">1</metadata>',
        " <resources>",
        f'  <object id="{object_id}" type="model">',
        "   <mesh>",
        "    <vertices>",
    ]
    for x, y, z in verts:
        lines.append(f'     <vertex x="{x:.6f}" y="{y:.6f}" z="{z:.6f}"/>')
    lines.append("    </vertices>")
    lines.append("    <triangles>")
    for a, b, c in faces:
        lines.append(f'     <triangle v1="{int(a)}" v2="{int(b)}" v3="{int(c)}"/>')
    lines.extend(["    </triangles>", "   </mesh>", "  </object>", " </resources>", " <build/>", "</model>", ""])
    path.write_text("\n".join(lines), encoding="utf-8")


def load_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def find_profile(name: str) -> Path:
    hits = list(PROFILES.rglob(f"{name}.json"))
    if not hits:
        raise FileNotFoundError(name)
    return hits[0]


def merge_chain(name: str) -> dict:
    chain = []
    current = name
    seen = set()
    while current:
        if current in seen:
            raise RuntimeError(f"inherit cycle at {current}")
        seen.add(current)
        data = load_json(find_profile(current))
        chain.append(data)
        current = data.get("inherits") or ""
    merged: dict = {}
    for data in reversed(chain):
        for key, value in data.items():
            merged[key] = value
    return merged


def as_project_value(value):
    if isinstance(value, bool):
        return "1" if value else "0"
    if isinstance(value, (int, float)):
        return str(value)
    if isinstance(value, list):
        return [as_project_value(v) if not isinstance(v, list) else v for v in value]
    if value is None:
        return ""
    return str(value)


META_KEYS = {
    "type", "name", "inherits", "from", "setting_id", "instantiation",
    "description", "filament_id", "renamed_from",
}


def expand_filament(value):
    value = as_project_value(value)
    if isinstance(value, list):
        if len(value) == 1:
            return value * FILAMENT_COUNT
        if len(value) == FILAMENT_COUNT:
            return value
        return [value[0]] * FILAMENT_COUNT
    return [value] * FILAMENT_COUNT


def build_settings() -> tuple[dict, dict]:
    machine = merge_chain("Creality SPARKX i7 0.4 nozzle")
    process = merge_chain("0.16mm Optimal @Creality SPARKX i7 0.4 nozzle")
    filament = merge_chain("Generic PLA @SPARKX i7-all")
    filament_keys = set(filament) - META_KEYS

    system = {}
    for source in (machine, process):
        for key, value in source.items():
            if key in META_KEYS:
                continue
            system[key] = as_project_value(value)
    for key in filament_keys:
        system[key] = expand_filament(filament[key])

    settings = dict(system)
    original = json.loads((SRC / "Metadata/project_settings.config").read_text(encoding="utf-8"))
    overrides = {
        "print_sequence": "by object",
        "enable_prime_tower": "0",
        "enable_support": "1",
        "support_type": original["support_type"],
        "support_threshold_angle": original["support_threshold_angle"],
        "support_on_build_plate_only": original["support_on_build_plate_only"],
        "support_top_z_distance": original["support_top_z_distance"],
        "support_interface_pattern": original["support_interface_pattern"],
        "tree_support_branch_diameter": original["tree_support_branch_diameter"],
        "tree_support_branch_distance": original["tree_support_branch_distance"],
        "sparse_infill_density": original["sparse_infill_density"],
        "sparse_infill_pattern": original["sparse_infill_pattern"],
        "skeleton_infill_density": original["skeleton_infill_density"],
        "skin_infill_density": original["skin_infill_density"],
        "filament_colour": COLORS,
        "printer_settings_id": "Creality SPARKX i7 0.4 nozzle",
        "print_settings_id": "0.16mm Optimal @Creality SPARKX i7 0.4 nozzle",
        "filament_settings_id": ["Generic PLA @SPARKX i7-all"] * FILAMENT_COUNT,
        "printer_model": machine.get("printer_model", "Creality SPARKX i7"),
    }
    settings.update(overrides)
    settings["name"] = "project_settings"
    settings["from"] = "project"
    settings["version"] = "02.05.05.00"
    settings["is_custom_defined"] = "0"

    process_diff = []
    filament_diff = [[] for _ in range(FILAMENT_COUNT)]
    machine_diff = []
    machine_keys = set(machine) - META_KEYS
    process_keys = set(process) - META_KEYS
    skip = {
        "different_settings_to_system",
        "inherits_group",
        "name",
        "from",
        "version",
        "is_custom_defined",
        "print_compatible_printers",
    }
    for key, value in settings.items():
        if key in skip or key in META_KEYS:
            continue
        if key in system and system[key] == value:
            continue
        if key not in system and key not in overrides:
            continue
        if key in filament_keys or key == "filament_colour":
            for i in range(FILAMENT_COUNT):
                filament_diff[i].append(key)
        elif key in machine_keys and key not in process_keys:
            machine_diff.append(key)
        else:
            process_diff.append(key)
    settings["different_settings_to_system"] = [
        ";".join(sorted(set(process_diff))),
        *[";".join(sorted(set(slot))) for slot in filament_diff],
        ";".join(sorted(set(machine_diff))),
    ]
    settings["inherits_group"] = ["", "", "", "", "", ""]
    settings["print_compatible_printers"] = ["Creality SPARKX i7 0.4 nozzle"]

    # Every per-filament option must have four values.
    for key in filament_keys:
        if key in settings and isinstance(settings[key], list) and len(settings[key]) != FILAMENT_COUNT:
            settings[key] = expand_filament(settings[key])
    return settings, system


def main() -> None:
    if OUT_DIR.exists():
        shutil.rmtree(OUT_DIR)
    stage = OUT_DIR / "stage"
    (stage / "3D/Objects").mkdir(parents=True)
    (stage / "3D/_rels").mkdir(parents=True)
    (stage / "Metadata").mkdir(parents=True)
    (stage / "_rels").mkdir(parents=True)

    nose = np.load(WORK / "nose_result.npz")
    insert = np.load(WORK / "insert.npz")
    meshes = {
        "LeftEye": load_3mf_mesh(str(SRC / "3D/Objects/object_5.model")),
        "RightEye": load_3mf_mesh(str(SRC / "3D/Objects/object_6.model")),
        "RightHorn": load_3mf_mesh(str(SRC / "3D/Objects/object_7.model")),
        "LeftHorn": load_3mf_mesh(str(SRC / "3D/Objects/object_8.model")),
        "Nose": (nose["verts"], nose["faces"]),
        "Body": load_3mf_mesh(str(SRC / "3D/Objects/object_10.model")),
        "LeftNostril": (insert["verts"], insert["faces"]),
        "RightNostril": (insert["verts"].copy(), insert["faces"].copy()),
    }
    linears = {name: linear_of(name) for name in BUILD}
    linears["Nose"] = nose_print_rotation()
    linears["LeftNostril"] = np.eye(3)
    linears["RightNostril"] = np.eye(3)

    # Print order follows ascending object ids.
    objects = [
        {
            "id": 2,
            "name": "Antlers",
            "extruder": 4,
            "brim": True,
            "parts": [
                ("LeftHorn", (44.0, 62.0), 4),
                ("RightHorn", (76.0, 62.0), 4),
            ],
        },
        {
            "id": 4,
            "name": "Nose",
            "extruder": 3,
            "brim": True,
            "parts": [("Nose", (200.0, 62.0), 3)],
        },
        {
            "id": 6,
            "name": "EyesNostrils",
            "extruder": 2,
            "brim": True,
            "parts": [
                ("LeftEye", (51.0, 191.0), 2),
                ("RightEye", (69.0, 191.0), 2),
                ("LeftNostril", (51.0, 209.0), 2),
                ("RightNostril", (69.0, 209.0), 2),
            ],
        },
        {
            "id": 8,
            "name": "Body",
            "extruder": 1,
            "brim": False,
            "parts": [("Body", (200.0, 200.0), 1)],
        },
    ]

    mesh_ids = {}
    next_mesh = 1
    resources = []
    rels = []
    placements = {}
    for obj in objects:
        components = []
        for part_name, center, _extruder in obj["parts"]:
            mesh_id = next_mesh
            next_mesh += 1
            mesh_ids[part_name] = mesh_id
            verts, faces = meshes[part_name]
            filename = f"object_{mesh_id}.model"
            write_mesh(stage / "3D/Objects" / filename, mesh_id, verts, faces)
            rels.append(filename)
            transform = placement_transform(verts, linears[part_name], center)
            placements[part_name] = transform
            components.append(
                f'    <component p:path="/3D/Objects/{filename}" objectid="{mesh_id}" transform="{transform_string(transform)}" />'
            )
        resources.append(
            "\n".join(
                [
                    f'  <object id="{obj["id"]}" type="model">',
                    "   <components>",
                    *components,
                    "   </components>",
                    "  </object>",
                ]
            )
        )

    model = "\n".join(
        [
            '<?xml version="1.0" encoding="UTF-8"?>',
            '<model xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02" xmlns:p="http://schemas.microsoft.com/3dmanufacturing/production/2015/06" unit="millimeter" xml:lang="en-US" requiredextensions="p" xmlns:BambuStudio="http://schemas.bambulab.com/package/2021">',
            ' <metadata name="Application">OrcaSlicer-2.5.5</metadata>',
            ' <metadata name="BambuStudio:3mfVersion">1</metadata>',
            ' <metadata name="Title">Knitted Moose SPARKX i7</metadata>',
            " <resources>",
            *resources,
            " </resources>",
            " <build>",
            *[
                f'  <item objectid="{obj["id"]}" transform="1 0 0 0 1 0 0 0 1 0 0 0" printable="1" />'
                for obj in objects
            ],
            " </build>",
            "</model>",
            "",
        ]
    )
    (stage / "3D/3dmodel.model").write_text(model, encoding="utf-8")

    rel_lines = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">',
    ]
    for i, filename in enumerate(rels, start=1):
        rel_lines.append(
            f' <Relationship Target="/3D/Objects/{filename}" Id="rel-{i}" Type="http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel"/>'
        )
    rel_lines.append("</Relationships>")
    (stage / "3D/_rels/3dmodel.model.rels").write_text("\n".join(rel_lines) + "\n", encoding="utf-8")
    (stage / "_rels/.rels").write_text(
        """<?xml version="1.0" encoding="UTF-8"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
 <Relationship Target="/3D/3dmodel.model" Id="rel-1" Type="http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel"/>
</Relationships>
""",
        encoding="utf-8",
    )
    (stage / "[Content_Types].xml").write_text(
        """<?xml version="1.0" encoding="UTF-8"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
 <Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
 <Default Extension="model" ContentType="application/vnd.ms-package.3dmanufacturing-3dmodel+xml"/>
 <Default Extension="config" ContentType="text/xml"/>
 <Default Extension="json" ContentType="application/json"/>
 <Default Extension="png" ContentType="image/png"/>
</Types>
""",
        encoding="utf-8",
    )

    settings_xml = ['<?xml version="1.0" encoding="UTF-8"?>', "<config>"]
    identify = 100
    for obj in objects:
        face_count = sum(len(meshes[name][1]) for name, _c, _e in obj["parts"])
        settings_xml.append(f'  <object id="{obj["id"]}">')
        settings_xml.append(f'    <metadata key="name" value="{escape(obj["name"])}"/>')
        settings_xml.append(f'    <metadata key="extruder" value="{obj["extruder"]}"/>')
        if obj["brim"]:
            settings_xml.append('    <metadata key="brim_type" value="outer_only"/>')
            settings_xml.append('    <metadata key="brim_width" value="5"/>')
        settings_xml.append(f'    <metadata face_count="{face_count}"/>')
        for part_name, _center, extruder in obj["parts"]:
            mesh_id = mesh_ids[part_name]
            settings_xml.append(f'    <part id="{mesh_id}" subtype="normal_part">')
            settings_xml.append(f'      <metadata key="name" value="{part_name}"/>')
            settings_xml.append(f'      <metadata key="extruder" value="{extruder}"/>')
            settings_xml.append(f'      <metadata key="matrix" value="{matrix16(placements[part_name])}"/>')
            settings_xml.append(
                f'      <mesh_stat face_count="{len(meshes[part_name][1])}" edges_fixed="0" degenerate_facets="0" facets_removed="0" facets_reversed="0" backwards_edges="0"/>'
            )
            settings_xml.append("    </part>")
        settings_xml.append("  </object>")
    settings_xml.append("  <plate>")
    settings_xml.append('    <metadata key="plater_id" value="1"/>')
    settings_xml.append('    <metadata key="plater_name" value=""/>')
    settings_xml.append('    <metadata key="locked" value="false"/>')
    for obj in objects:
        identify += 1
        settings_xml.append("    <model_instance>")
        settings_xml.append(f'      <metadata key="object_id" value="{obj["id"]}"/>')
        settings_xml.append('      <metadata key="instance_id" value="0"/>')
        settings_xml.append(f'      <metadata key="identify_id" value="{identify}"/>')
        settings_xml.append("    </model_instance>")
    settings_xml.append("  </plate>")
    settings_xml.append("  <assemble>")
    # Assembled nose already includes the fit scale. Other parts keep their source assemble transforms.
    for obj in objects:
        for part_name, _center, _extruder in obj["parts"]:
            if part_name in ASSEMBLE:
                transform = ASSEMBLE[part_name]
            elif part_name == "LeftNostril":
                transform = seated_insert_transform(-1.0)
            else:
                transform = seated_insert_transform(1.0)
            settings_xml.append(
                f'   <assemble_item object_id="{obj["id"]}" instance_id="0" transform="{transform_string(transform)}" offset="0 0 0" />'
            )
    settings_xml.append("  </assemble>")
    settings_xml.append("</config>")
    (stage / "Metadata/model_settings.config").write_text("\n".join(settings_xml) + "\n", encoding="utf-8")

    settings, _system = build_settings()
    if not settings.get("machine_start_gcode") or not settings.get("machine_end_gcode"):
        raise RuntimeError("SPARKX start/end G-code missing from merged preset")
    (stage / "Metadata/project_settings.config").write_text(
        json.dumps(settings, indent=4) + "\n", encoding="utf-8"
    )
    (stage / "Metadata/filament_sequence.json").write_text(
        json.dumps({"plate_1": {"nozzle_sequence": [], "optimal_assignment": [], "sequence": []}}) + "\n",
        encoding="utf-8",
    )

    if OUT_3MF.exists():
        OUT_3MF.unlink()
    with zipfile.ZipFile(OUT_3MF, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for path in sorted(stage.rglob("*")):
            if path.is_file():
                zf.write(path, path.relative_to(stage).as_posix())

    report = {
        "placements": {name: placements[name][9:] for name in placements},
        "different_settings_to_system": settings["different_settings_to_system"],
        "print_sequence": settings["print_sequence"],
        "filament_colour": settings["filament_colour"],
        "start_gcode_prefix": str(settings["machine_start_gcode"])[:40],
    }
    (OUT_DIR / "build_report.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print("wrote", OUT_3MF, "bytes", OUT_3MF.stat().st_size)


def seated_insert_transform(sign: float) -> list[float]:
    from mesh_ops import rotation_between

    frames = np.load(WORK / "nose_result.npz")["frames"]
    frame = frames[0] if sign < 0 else frames[1]
    center = frame[:3]
    direction = frame[3:] / np.linalg.norm(frame[3:])
    rot = rotation_between(np.array([0.0, 0.0, 1.0]), -direction)
    # Wide face sits 0.8 mm inward from the socket mouth.
    origin = center - direction * 0.8
    nose = np.array(ASSEMBLE["Nose"], dtype=np.float64)
    nose_m = nose[:9].reshape(3, 3)
    # Assemble transform of the insert: local insert -> nose -> assembly.
    # p_asm = (p_local @ rot.T + origin) @ nose_m + nose_t
    linear = rot.T @ nose_m
    translation = origin @ nose_m + nose[9:]
    return [
        linear[0, 0], linear[0, 1], linear[0, 2],
        linear[1, 0], linear[1, 1], linear[1, 2],
        linear[2, 0], linear[2, 1], linear[2, 2],
        float(translation[0]), float(translation[1]), float(translation[2]),
    ]


if __name__ == "__main__":
    main()
