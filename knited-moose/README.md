# Knitted moose for Creality SPARKX i7

This project edits the multi-part knitted moose so the nose uses the same stitch as the body, the nostrils become press-fit sockets, and the parts print as one OrcaSlicer 2.5.5 plate for a Creality SPARKX i7 with a 0.4 mm nozzle and CFS Lite.

## Finished files

- `output/knitted_moose_sparkx_i7.3mf` — one-plate project
- `output/moose_front.png` — assembled front view
- `output/moose_angled.png` — assembled angled view
- `output/plate_layout.png` — plate layout and print order

Open the 3MF in OrcaSlicer 2.5.5. The printer preset is `Creality SPARKX i7 0.4 nozzle`, the process is `0.16mm Optimal @Creality SPARKX i7 0.4 nozzle`, and all four filament slots use `Generic PLA @SPARKX i7-all`.

## Colors and print order

| Slot | Color | Parts |
| --- | --- | --- |
| 1 | `#6F513D` | Body |
| 2 | `#000000` | Eyes and nostril inserts |
| 3 | `#AB7449` | Nose |
| 4 | `#D3B7A7` | Antlers |

The plate prints by object, in this order:

1. Antlers, centered near `(60, 62)`, horns 32 mm apart
2. Nose, centered at `(200, 62)`
3. Eyes and nostril inserts, 18 mm apart, centered near `(60, 200)`
4. Body, centered at `(200, 200)`

Antlers, nose, and the eye/nostril group use a 5 mm outer brim. The body prints last because it is about 45.5 mm tall.

Nostril inserts are named `LeftNostril` and `RightNostril`. They print wide-face down. Seat each insert so its flat face sits about 0.8 mm below the nose surface at the socket center.

## What changed on the mesh

The body, antlers, and eyes keep their original shapes and print orientations. Only the nose dome was edited:

- The original nostril dents were filled.
- The body stitch was copied onto the nose front. Columns run vertically, the V stitches point down, and one column sits on the nose midline.
- The tapered nose plug was left unchanged.
- Two mirrored sockets replace the old dents. Each socket is 2.8 mm wide and 3.6 mm tall at the mouth, tapers inward, and has a flat floor about 3.0 mm deep.

## Rebuild

The mesh scripts expect the unpacked source at `/tmp/moose/src` and write intermediate meshes to `/tmp/moose/work`.

```bash
python3 scripts/knit_nose.py
python3 scripts/build_project.py
python3 scripts/verify_project.py
blender -b -P scripts/render_views.py
python3 scripts/render_plate.py
```

`scripts/build_project.py` reads OrcaSlicer 2.5.5 Creality profiles from `/tmp/orca-profiles`. Start, end, and filament-change G-code come from the SPARKX i7 machine preset.

## Checks

Reopening the finished 3MF showed every mesh watertight, every part on Z=0, and the nose plug matching the original. Assembled nose-to-body overlap stayed at the original 0.027 mm³. The seated inserts do not intersect the nose.

OrcaSlicer 2.5.5 sliced the plate successfully. The G-code prints Antlers, Nose, EyesNostrils, then Body, and uses filament slots 4, 3, 2, and 1.
