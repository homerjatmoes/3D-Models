# Sunlu 250 g Spool Adapter

A two-piece adapter that lets small 250 g Sunlu spools run in filament changers built for 1 kg spools. The two flanges screw together through the spool's center hole and clamp the spool between them.

It is designed to keep loose filament from slipping between the small spool and the adapter during rewind. The rim of the spool sits in a sloped seat with no open gap behind it, and a 2 mm lip guides loose filament back onto the spool.

## Status

- Rim fit and lip height: checked with a printed test ring on a 140 mm Sunlu spool.
- Threads and the complete adapter: not yet confirmed with a print. Test the thread fit before printing a full set.

## Files

| Half | 3MF | STL | STEP |
|---|---|---|---|
| Post (external thread) | [3MF](Sunlu_250g_Spool_Adapter_Post.3mf) | [STL](Sunlu_250g_Spool_Adapter_Post.stl) | [STEP](Sunlu_250g_Spool_Adapter_Post.step) |
| Socket (internal thread) | [3MF](Sunlu_250g_Spool_Adapter_Socket.3mf) | [STL](Sunlu_250g_Spool_Adapter_Socket.stl) | [STEP](Sunlu_250g_Spool_Adapter_Socket.step) |

Print one of each. All dimensions are in millimeters.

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

The assembled width is the spool width plus 22 mm.

This does not fit the older Sunlu 250 g spools that measure about 118 mm across.

## Compatibility

Based on the manufacturers' published spool limits:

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
- **Filament:** about 223 g of PETG for the pair, before any brim.

The 3MF files carry their own layer height, wall and infill settings. In OrcaSlicer, check for a height range under the part, since it overrides the process profile.

If you use a brim, clear it from the filament holes near the rim and from the socket before testing the threads.

## Assembly

1. Set the spool on the post half so the rim rests in the sloped seat.
2. Screw the socket half on through the center hole.
3. Tighten by hand only, until the spool no longer turns inside the adapter.
4. Watch the first few loads and unloads, then check that it has not worked loose.

The small holes near the rim hold the loose end of the filament during storage.
