# Sunlu 250 g Spool Adapter

A two-piece adapter that lets small 250 g Sunlu spools run in filament changers built for 1 kg spools. The two flanges screw together through the spool's center hole and clamp the spool between them.

It is designed to keep loose filament from slipping between the small spool and the adapter during rewind. The rim of the spool sits in a sloped seat with no open gap behind it, and a 2 mm lip guides loose filament back onto the spool.

It fits the newer 140 mm spools directly. Two hub inserts adapt it to the older 118 mm spools.

## Status

- Rim fit and lip height: confirmed with a printed test ring on a 140 mm spool.
- Thread fit and engagement: confirmed on a printed adapter.
- Older spool hub fit: confirmed with the printed hub test piece.
- Full hub insert, and feeding and rewinding in a filament box: not yet tested.

## Files

| Half | 3MF | STL | STEP |
|---|---|---|---|
| Post (external thread) | [3MF](Sunlu_250g_Spool_Adapter_Post.3mf) | [STL](Sunlu_250g_Spool_Adapter_Post.stl) | [STEP](Sunlu_250g_Spool_Adapter_Post.step) |
| Socket (internal thread) | [3MF](Sunlu_250g_Spool_Adapter_Socket.3mf) | [STL](Sunlu_250g_Spool_Adapter_Socket.stl) | [STEP](Sunlu_250g_Spool_Adapter_Socket.step) |

Print one of each half. All dimensions are in millimeters.

| Extra part | Use | 3MF | STL | STEP |
|---|---|---|---|---|
| Hub insert | Adapts older 118 mm spools. Print two. | [3MF](Old_Spool_Hub_Insert.3mf) | [STL](Old_Spool_Hub_Insert.stl) | [STEP](Old_Spool_Hub_Insert.step) |
| Hub fit test | Checks the older spool's hub fit before printing the inserts | [3MF](Old_Spool_Hub_Fit_Test.3mf) | [STL](Old_Spool_Hub_Fit_Test.stl) | [STEP](Old_Spool_Hub_Fit_Test.step) |
| Rim test ring | Checks the 140 mm spool's rim fit and lip height | [3MF](Rim_Test_Ring.3mf) | [STL](Rim_Test_Ring.stl) | [STEP](Rim_Test_Ring.step) |

## Dimensions

| | Size |
|---|---|
| Adapter diameter | 200 mm |
| Assembled width with a 33 mm spool | 55 mm |
| Spool diameter | 140 mm |
| Spool width | 28 to 42 mm |
| Spool center hole | larger than 36 mm |
| Lip height at the rim | 2 mm |
| Thread | 4 mm pitch, 0.35 mm modeled gap per side |

Without inserts, the assembled width is the spool width plus 22 mm.

## Older 118 mm spools

These spools measure 118 mm across and 42 mm wide, with a 42 mm hub hole. Use one hub insert on each side. Each insert fills the recess in the flange, flush with its shoulder, and centers the spool by its hub.

| | Size |
|---|---|
| Insert disc | 131 mm across, 6 mm thick |
| Hub boss | 41 mm across, 10 mm tall |
| Bore | 36.8 mm |
| Assembled width with a 42 mm spool | 62 mm |

With inserts, the assembled width is the spool width plus 20 mm.

Some of these hubs may narrow toward the middle, so print the hub fit test first. Its foot should sit flat against both sides of the spool.

The insert leaves a shallow shelf about 3 mm deep between the spool rim and the adapter's lip. Watch it during the first few rewinds in case loose filament settles there.

## Compatibility

Based on the manufacturers' published spool limits, for the 55 mm and 62 mm assembled widths above:

| System | Diameter | Width | Within limits |
|---|---|---|---|
| QIDI Box | 195 to 202 mm | 50 to 72 mm | Yes |
| Creality CFS Lite | 195 to 202 mm | 42 to 68 mm | Yes |

## Printing

- **Orientation:** flat, outer face down. No supports needed.
- **Plates:** one half per plate.
- **Walls and infill:** 3 walls, 20% infill.
- **Layer height:** 0.2 mm.
- **Material:** PETG or ABS. ABS is the better choice if the adapter will stay in a filament box during hot drying. PLA may warp there.
- **Filament:** about 223 g of PETG for the two adapter halves, before any brim. Each hub insert takes about 30 g of ABS.
- **Hub inserts:** flat side down, boss up, in the same material as the adapter.

The 3MF files carry their own layer height, wall and infill settings. In OrcaSlicer, check for a height range under the part, since it overrides the process profile.

If you use a brim, clear it from the filament holes near the rim and from the socket before testing the threads.

## Assembly

For an older 118 mm spool, first place a hub insert in the recess of each half with the boss facing the spool.

1. Set the spool on the post half. A 140 mm spool rests in the sloped seat, and a 118 mm spool sits over the insert's boss.
2. Screw the socket half on through the center hole.
3. Tighten by hand only, until the spool no longer turns inside the adapter.
4. Watch the first few loads and unloads, then check that it has not worked loose.

The small holes near the rim hold the loose end of the filament during storage.

## Rim test ring

The ring has the same seat as the adapter, with six lip heights around it. Notches on the outside edge mark each one:

| Notches | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| Lip height | 1.0 mm | 1.5 mm | 2.0 mm | 2.5 mm | 3.0 mm | 3.5 mm |

Set the spool in the ring and find the lowest section where filament slides over the rim without catching. The adapter uses the three-notch height, 2.0 mm.
