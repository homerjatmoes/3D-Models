#!/usr/bin/env python3
"""Knit the moose nose from the body stitch and cut nostril sockets."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import trimesh
from scipy.spatial import cKDTree
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from mesh_ops import (
    adjacency,
    arap_parameterize,
    from_manifold,
    laplacian_smooth_region,
    load_3mf_mesh,
    rotation_between,
    sample_bilinear,
    tapered_oval_solid,
    to_manifold,
    to_trimesh,
    transform_points,
    vertex_normals,
)

ROOT = Path("/tmp/moose/src/3D/Objects")
OUT = Path("/tmp/moose/work")
OUT.mkdir(parents=True, exist_ok=True)

NOSE_SCALE = np.array(
    [0.97999016118430671, 0.9979710452372309, 0.98211870782205912], dtype=np.float64
)


def extract_body_tile(body_v: np.ndarray) -> dict:
    # Middle of the body's back: +Y, near the vertical middle.
    xs = np.linspace(-6.5, 6.5, 261)
    zs = np.linspace(-1.0, 6.2, 289)
    cand = body_v[body_v[:, 1] > 8.0]
    tree = cKDTree(cand[:, [0, 2]])
    height = np.full((len(zs), len(xs)), np.nan)
    for i, z in enumerate(zs):
        for j, x in enumerate(xs):
            idx = tree.query_ball_point([x, z], 0.28)
            if idx:
                height[i, j] = cand[idx, 1].max()
    if np.isfinite(height).mean() < 0.7:
        raise RuntimeError("body back sample is too sparse")

    # Fill small holes, then remove the overall curve with a local quadratic.
    filled = height.copy()
    nan = ~np.isfinite(filled)
    if nan.any():
        yy, xx = np.nonzero(~nan)
        tree_h = cKDTree(np.c_[xx, yy])
        qy, qx = np.nonzero(nan)
        _, nn = tree_h.query(np.c_[qx, qy], k=1)
        filled[nan] = filled[yy[nn], xx[nn]]

    zz, xx = np.meshgrid(zs, xs, indexing="ij")
    # sliding quadratic detrend
    residual = np.zeros_like(filled)
    win = 18  # samples, about 0.9 mm * 18 ~ local window of ~1.6? spacing ~0.05
    # spacing
    dx = xs[1] - xs[0]
    dz = zs[1] - zs[0]
    rad_x = max(8, int(round(1.6 / dx)))
    rad_z = max(8, int(round(1.6 / dz)))
    for i in range(filled.shape[0]):
        i0, i1 = max(0, i - rad_z), min(filled.shape[0], i + rad_z + 1)
        for j in range(filled.shape[1]):
            j0, j1 = max(0, j - rad_x), min(filled.shape[1], j + rad_x + 1)
            patch = filled[i0:i1, j0:j1]
            pz = zz[i0:i1, j0:j1].ravel()
            px = xx[i0:i1, j0:j1].ravel()
            a = np.c_[np.ones(px.size), px, pz, px * px, pz * pz, px * pz]
            coef, *_ = np.linalg.lstsq(a, patch.ravel(), rcond=None)
            fit = (
                coef[0]
                + coef[1] * xs[j]
                + coef[2] * zs[i]
                + coef[3] * xs[j] ** 2
                + coef[4] * zs[i] ** 2
                + coef[5] * xs[j] * zs[i]
            )
            residual[i, j] = filled[i, j] - fit

    def first_period(sig: np.ndarray, spacing: float) -> float:
        s = sig - sig.mean()
        corr = np.correlate(s, s, mode="full")
        corr = corr[len(corr) // 2 :]
        corr /= corr[0]
        peaks = []
        for k in range(6, len(corr) - 1):
            if corr[k] > corr[k - 1] and corr[k] >= corr[k + 1] and corr[k] > 0.15:
                peaks.append(k)
        if not peaks:
            raise RuntimeError("could not measure stitch period")
        return peaks[0] * spacing

    # Use the clearest central band.
    band = residual[40:240, 30:230]
    period_x = first_period(band[band.shape[0] // 2], dx)
    period_z = first_period(band[:, band.shape[1] // 2], dz)

    # Average repeats into one tile. Tile rows follow Z (vertical), columns follow X.
    nx = max(8, int(round(period_x / dx)))
    nz = max(8, int(round(period_z / dz)))
    tile_acc = np.zeros((nz, nx), dtype=np.float64)
    tile_n = np.zeros((nz, nx), dtype=np.float64)
    # start from a stable interior origin
    z0 = 50
    x0 = 40
    for i in range(z0, residual.shape[0] - nz, nz):
        for j in range(x0, residual.shape[1] - nx, nx):
            tile_acc += residual[i : i + nz, j : j + nx]
            tile_n += 1.0
    tile = tile_acc / np.maximum(tile_n, 1.0)
    tile -= tile.mean()

    # Orient the tile so the V opening points toward +Z (up). Detect by
    # comparing the row of maximum variance.
    # A downward-pointing V has the point lower than the arms. We store the
    # tile with row 0 at the bottom of the stitch after orientation.
    col_profile = tile.mean(axis=1)
    # Keep native orientation for now; caller can flip after visual check.
    amp = float(tile.max() - tile.min())
    info = {
        "period_x": float(period_x),
        "period_z": float(period_z),
        "amplitude": amp,
        "tile": tile,
        "residual": residual,
        "xs": xs,
        "zs": zs,
        "dx": float(dx),
        "dz": float(dz),
    }
    return info


def _quad_design(xz: np.ndarray) -> np.ndarray:
    x = xz[:, 0]
    z = xz[:, 1]
    return np.column_stack((np.ones(len(xz)), x, z, x * x, z * z, x * z))


def _quad_fit(xz: np.ndarray, y: np.ndarray) -> np.ndarray:
    coef, *_ = np.linalg.lstsq(_quad_design(xz), y, rcond=None)
    return coef


def _quad_eval(coef: np.ndarray, xz: np.ndarray) -> np.ndarray:
    return _quad_design(xz) @ coef


def fill_nostril_dents(verts: np.ndarray, faces: np.ndarray) -> np.ndarray:
    """Replace the original nostril dents with the surrounding dome surface."""
    from mesh_ops import vertex_normals

    out = verts.copy()
    normals = vertex_normals(verts, faces)
    # Forward dome only. Side walls and the plug are left untouched.
    front = (normals[:, 1] < -0.35) & (verts[:, 1] < -3.0) & (np.abs(verts[:, 0]) < 7.2) & (np.abs(verts[:, 2]) < 4.5)
    near_nostril = np.zeros(len(verts), dtype=bool)
    for cx in (-4.5, 4.5):
        near_nostril |= ((verts[:, 0] - cx) / 2.1) ** 2 + ((verts[:, 2] + 0.12) / 2.6) ** 2 < 1.0

    fit_pts = front & ~near_nostril
    coef = _quad_fit(verts[fit_pts][:, [0, 2]], verts[fit_pts, 1])
    filled_count = 0
    for _ in range(3):
        pred = _quad_eval(coef, verts[:, [0, 2]])
        # Behind the dome means a larger Y than the fitted front.
        dent = front & near_nostril & (verts[:, 1] > pred + 0.04)
        fit_pts = front & ~dent
        coef = _quad_fit(verts[fit_pts][:, [0, 2]], verts[fit_pts, 1])

    pred = _quad_eval(coef, verts[:, [0, 2]])
    dent = front & near_nostril & (verts[:, 1] > pred + 0.03)
    # Also catch dent-wall vertices whose normals tip away from -Y.
    wall = (
        near_nostril
        & (verts[:, 1] < -2.8)
        & (verts[:, 1] > pred + 0.08)
        & (normals[:, 1] < 0.15)
    )
    dent |= wall
    dent_idx = np.where(dent)[0]
    if len(dent_idx) < 20:
        raise RuntimeError("nostril dents were not found")
    fitted = pred[dent_idx]
    take = verts[dent_idx, 1] > fitted + 0.005
    out[dent_idx[take], 1] = fitted[take]
    filled_count = int(take.sum())
    print(
        "dent fill",
        filled_count,
        "max move",
        float((verts[dent_idx, 1] - out[dent_idx, 1]).max()),
        "residual after",
        float((out[dent_idx, 1] - pred[dent_idx]).max()),
    )

    blend = dent.copy()
    neigh = adjacency(len(verts), faces)
    for i in dent_idx:
        blend[neigh[i]] = True
    blend &= verts[:, 1] < -2.6
    blend[verts[:, 1] > 1.4] = False
    smoothed = laplacian_smooth_region(out, faces, blend, iterations=3, lam=0.15)
    out[blend] = smoothed[blend]
    # Smoothing must not reopen the dent or move the plug.
    pred2 = _quad_eval(coef, out[:, [0, 2]])
    reopen = dent & (out[:, 1] > pred2 + 0.03)
    out[reopen, 1] = pred2[reopen]
    out[verts[:, 1] > 1.4] = verts[verts[:, 1] > 1.4]
    print("dent verts filled", filled_count)
    return out


# The nose is widest near Y=2.0, where the domed front meets the tapered plug.
DOME_EDGE_Y = 1.92


def nose_body_clearance(nose_verts: np.ndarray) -> np.ndarray:
    """Distance from each scaled nose vertex to the assembled body surface."""
    from mesh_ops import load_3mf_mesh, to_trimesh

    body_v, body_f = load_3mf_mesh(str(ROOT / "object_10.model"))
    body_t = np.array(
        [1, 0, 0, 0, 1, 0, 0, 0, 1, 0.030185699462890625, 2.6377058029174805, -5.3443237897008657],
        dtype=np.float64,
    )
    nose_t = np.array(
        [1, 0, 0, 0, 1, 0, 0, 0, 1, 0.033167839050292969, -12.93607234954834, -5.1417195256799459],
        dtype=np.float64,
    )
    body_m = np.array(body_t[:9]).reshape(3, 3)
    nose_m = np.array(nose_t[:9]).reshape(3, 3)
    body = to_trimesh(body_v @ body_m + body_t[9:], body_f)
    world = nose_verts @ nose_m + nose_t[9:]
    dist = np.empty(len(world), dtype=np.float64)
    for i in range(0, len(world), 800):
        sl = slice(i, min(len(world), i + 800))
        _pts, d, _tri = body.nearest.on_surface(world[sl])
        dist[sl] = d
    print(
        "body clearance min",
        float(dist.min()),
        "front median",
        float(np.median(dist[nose_verts[:, 1] < -2.0])),
    )
    return dist


def dome_disk(verts: np.ndarray, faces: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Largest front disk, bounded by the dome/plug edge. Returns verts, faces, source ids."""
    cent = (verts[faces[:, 0]] + verts[faces[:, 1]] + verts[faces[:, 2]]) / 3.0
    sel = cent[:, 1] < DOME_EDGE_Y
    sub = faces[sel]
    parent: dict[int, int] = {}

    def find(x: int) -> int:
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b, c in sub:
        ra, rb, rc = find(int(a)), find(int(b)), find(int(c))
        parent[rb] = ra
        parent[rc] = ra
    groups: dict[int, list[int]] = {}
    for i, (a, _b, _c) in enumerate(sub):
        groups.setdefault(find(int(a)), []).append(i)
    best = max(groups.values(), key=len)
    sub = sub[np.asarray(best, dtype=np.int32)]
    used = np.unique(sub.ravel())
    remap = -np.ones(len(verts), dtype=np.int32)
    remap[used] = np.arange(len(used))
    return verts[used], remap[sub], used


def distance_to_rim(verts: np.ndarray, rim_pts: np.ndarray) -> np.ndarray:
    tree = cKDTree(rim_pts)
    dist, _ = tree.query(verts, k=1)
    return dist


def orient_uv(uv: np.ndarray, verts: np.ndarray, dome_idx: np.ndarray) -> np.ndarray:
    """Rotate and mirror UV so +U follows +X, +V follows +Z, origin on the nose middle."""
    pts = verts[dome_idx]
    local = uv.copy()
    center_local = int(np.argmin(pts[:, 1]))
    up_local = int(np.argmin(np.linalg.norm(pts - (pts[center_local] + np.array([0.0, 0.0, 2.0])), axis=1)))
    delta = local[up_local] - local[center_local]
    # Angle of the +Z direction in UV, measured from +V toward +U.
    ang = np.arctan2(delta[0], delta[1])
    c, s = np.cos(ang), np.sin(ang)
    # Rotate so that direction lands on +V.
    rot = np.array([[c, -s], [s, c]])
    local = local @ rot.T
    right_local = int(np.argmin(np.linalg.norm(pts - (pts[center_local] + np.array([2.0, 0.0, 0.0])), axis=1)))
    if local[right_local, 0] < local[center_local, 0]:
        local[:, 0] *= -1.0
    # If +Z still points toward -V, flip V. Downward Vs are applied later from the tile.
    up_delta = local[up_local] - local[center_local]
    if up_delta[1] < 0:
        local[:, 1] *= -1.0
    local -= local[center_local]
    return local


def apply_knit(
    verts: np.ndarray,
    faces: np.ndarray,
    tile_info: dict,
    flip_v: bool,
) -> tuple[np.ndarray, dict]:
    normals = vertex_normals(verts, faces)
    sub_v, sub_f, used = dome_disk(verts, faces)
    print(f"dome verts {len(sub_v)} faces {len(sub_f)}")
    uv = arap_parameterize(sub_v, sub_f, iterations=10)
    uv = orient_uv(uv, verts, used)

    tile = tile_info["tile"]
    if flip_v:
        tile = tile[::-1]
    period_u = tile_info["period_x"]
    period_v = tile_info["period_z"]
    # tile pixel coordinates
    th, tw = tile.shape
    # u,v in mm -> tile pixels. One period spans the tile.
    def sample_height(u_shift: float) -> np.ndarray:
        pu = ((uv[:, 0] + u_shift) / period_u) * tw
        pv = (uv[:, 1] / period_v) * th
        sampled = sample_bilinear(tile, pu, pv)
        sampled = sampled - 0.5 * (sampled.min() + sampled.max())
        return sampled

    # Place a stitch-column peak on the nose midline.
    height = sample_height(0.0)
    pts = verts[used]
    band = (np.abs(pts[:, 2]) < 0.55) & (pts[:, 1] < -4.0) & (np.abs(pts[:, 0]) < 5.5)
    if band.sum() > 30:
        grid = np.linspace(-5.0, 5.0, 201)
        profile = np.full(len(grid), np.nan)
        for i, x in enumerate(grid):
            sel = band & (np.abs(pts[:, 0] - x) < 0.18)
            if sel.sum() >= 3:
                profile[i] = float(np.median(height[sel]))
        good = np.isfinite(profile)
        if good.sum() > 20:
            filled_profile = profile.copy()
            filled_profile[~good] = np.interp(grid[~good], grid[good], profile[good])
            peaks = [
                i
                for i in range(2, len(grid) - 2)
                if filled_profile[i] > filled_profile[i - 1]
                and filled_profile[i] >= filled_profile[i + 1]
                and filled_profile[i] > 0.04
            ]
            if peaks:
                peak_x = float(grid[min(peaks, key=lambda i: abs(grid[i]))])
                height = sample_height(-peak_x)
                print(f"column phase shift {peak_x:.3f} mm")
    # middle of the height range stays on the original surface
    height = height - 0.5 * (height.min() + height.max())

    # Rim: boundary vertices of the dome submesh, mapped back.
    from mesh_ops import boundary_loop

    loop = boundary_loop(sub_f)
    rim_pts = sub_v[loop]
    dist = distance_to_rim(verts, rim_pts)

    fade = np.clip(dist / 0.8, 0.0, 1.0)
    # smoothstep
    fade = fade * fade * (3.0 - 2.0 * fade)
    # The nose seats in the body from about Y=-0.4 rearward, with under 0.4 mm clearance.
    # Keep that seating band unchanged so the assembled fit does not tighten.
    clearance = nose_body_clearance(verts)
    seat = np.clip((clearance - 0.20) / 0.80, 0.0, 1.0)
    seat = seat * seat * (3.0 - 2.0 * seat)
    fade *= seat

    # Socket keep-out is applied later, after we know socket centers. Store UV data.
    disp = np.zeros(len(verts), dtype=np.float64)
    disp[used] = height * fade[used]
    # Never move the tapered plug.
    dome = np.zeros(len(verts), dtype=bool)
    dome[used] = True
    plug = (~dome) | (verts[:, 1] > DOME_EDGE_Y)
    disp[plug] = 0.0
    disp[~dome] = 0.0

    moved = verts + normals * disp[:, None]
    # restore plug exactly
    moved[plug] = verts[plug]
    moved[~dome] = verts[~dome]
    stats = {
        "used": used,
        "uv": uv,
        "rim_pts": rim_pts,
        "fade": fade,
        "normals": normals,
        "dome": dome,
        "height_span": float(height.max() - height.min()),
        "period_u": period_u,
        "period_v": period_v,
    }
    return moved, stats


def socket_fade(verts: np.ndarray, centers: list[np.ndarray], directions: list[np.ndarray]) -> np.ndarray:
    """0 inside the smooth rim, 1 outside the blend band."""
    fade = np.ones(len(verts), dtype=np.float64)
    for center, direction in zip(centers, directions):
        direction = direction / np.linalg.norm(direction)
        rel = verts - center
        axial = rel @ direction
        radial = rel - axial[:, None] * direction
        # local oval axes: width along a vector perpendicular to direction and mostly X
        up = np.array([0.0, 0.0, 1.0])
        x_axis = np.cross(up, direction)
        if np.linalg.norm(x_axis) < 1e-6:
            x_axis = np.array([1.0, 0.0, 0.0])
        x_axis /= np.linalg.norm(x_axis)
        y_axis = np.cross(direction, x_axis)
        y_axis /= np.linalg.norm(y_axis)
        lx = radial @ x_axis
        ly = radial @ y_axis
        # socket 2.8 x 3.6, rim 0.25, blend 0.35
        # elliptical radius in mm beyond the socket edge
        # normalized ellipse radius
        ell = np.sqrt((lx / 1.4) ** 2 + (ly / 1.8) ** 2)
        # distance outside the rim, approximate in mm using the local radius
        local_r = np.sqrt(lx * lx + ly * ly)
        edge_r = np.sqrt((1.4 * lx / np.maximum(local_r, 1e-6)) ** 2 + (1.8 * ly / np.maximum(local_r, 1e-6)) ** 2)
        # simpler: scale the ellipse so ell=1 is the socket edge
        # 0.25 mm rim ~ average radius 1.6, so delta ell ~= 0.25/1.6
        outside = (ell - 1.0) * 1.6
        band = np.clip((outside - 0.25) / 0.35, 0.0, 1.0)
        band = band * band * (3.0 - 2.0 * band)
        # only affect the front side of the socket
        near = axial > -1.2
        fade = np.where(near, np.minimum(fade, band), fade)
    return fade


def find_socket_frame(verts: np.ndarray, faces: np.ndarray, x_sign: float) -> tuple[np.ndarray, np.ndarray]:
    direction = np.array([x_sign * 0.49, -0.871, -0.027], dtype=np.float64)
    direction /= np.linalg.norm(direction)
    mesh = to_trimesh(verts, faces)
    # Mouth center sits on the front surface at X=±4.5, Z=-0.12.
    start = np.array([x_sign * 4.5, -20.0, -0.12])
    locations, _index_ray, _index_tri = mesh.ray.intersects_location(
        ray_origins=[start],
        ray_directions=[np.array([0.0, 1.0, 0.0])],
        multiple_hits=True,
    )
    if len(locations) == 0:
        raise RuntimeError(f"socket ray missed the nose at x sign {x_sign}")
    travel = np.linalg.norm(locations - start, axis=1)
    hit = locations[int(np.argmin(travel))]
    return hit, direction


def cut_sockets(verts: np.ndarray, faces: np.ndarray, frames: list[tuple[np.ndarray, np.ndarray]]):
    solid = to_manifold(verts, faces)
    for center, direction in frames:
        cutter_v, cutter_f = tapered_oval_solid(
            width=2.8,
            height=3.6,
            depth=2.98,
            taper_per_side=0.1,
            collar=0.45,
        )
        # cutter +Z points into the nose. Local z=0 is the nominal mouth on the surface.
        rot = rotation_between(np.array([0.0, 0.0, 1.0]), -direction)
        origin = center
        placed = transform_points(cutter_v, rot, origin)
        cutter = to_manifold(placed, cutter_f)
        solid = solid - cutter
    return from_manifold(solid)


def make_insert() -> tuple[np.ndarray, np.ndarray]:
    # Wide flat face down on the plate. Height 2.1 mm, taper matches the socket.
    verts, faces = tapered_oval_solid(
        width=2.48,
        height=3.28,
        depth=2.1,
        taper_per_side=0.1,
    )
    # tapered_oval_solid already has the wide end at z=0 and narrow end at z=depth.
    # The prompt wants the wide visible face down, which is z=0. Good.
    return verts, faces


def render_nose(verts, faces, path, title):
    # Frontmost Y in each XZ bin, so the back of the nose cannot cover the dome.
    xs = np.linspace(-9.2, 9.2, 280)
    zs = np.linspace(-6.6, 6.6, 210)
    img = np.full((len(zs), len(xs)), np.nan)
    front = verts[:, 1] < 0.8
    tree = cKDTree(verts[front][:, [0, 2]])
    pts = verts[front]
    for i, z in enumerate(zs):
        for j, x in enumerate(xs):
            idx = tree.query_ball_point([x, z], 0.16)
            if idx:
                img[i, j] = pts[idx, 1].min()
    fig, ax = plt.subplots(figsize=(6.2, 5.2))
    im = ax.imshow(
        img,
        origin="lower",
        extent=[xs[0], xs[-1], zs[0], zs[-1]],
        cmap="copper",
        vmin=-6.1,
        vmax=-2.2,
    )
    ax.set_aspect("equal")
    ax.set_title(title)
    fig.colorbar(im, ax=ax, fraction=0.046, label="front Y mm")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
    # Center crop so stitch direction and column placement can be judged.
    crop = str(path).replace(".png", "_crop.png")
    fig, ax = plt.subplots(figsize=(5.4, 5.0))
    im = ax.imshow(
        img,
        origin="lower",
        extent=[xs[0], xs[-1], zs[0], zs[-1]],
        cmap="copper",
        vmin=-6.1,
        vmax=-3.6,
    )
    ax.set_xlim(-6.2, 6.2)
    ax.set_ylim(-4.2, 4.6)
    ax.set_aspect("equal")
    ax.set_title(title + " center")
    fig.colorbar(im, ax=ax, fraction=0.046, label="front Y mm")
    fig.tight_layout()
    fig.savefig(crop, dpi=160)
    plt.close(fig)


def main():
    body_v, _body_f = load_3mf_mesh(str(ROOT / "object_10.model"))
    nose_v, nose_f = load_3mf_mesh(str(ROOT / "object_9.model"))
    nose_v = nose_v * NOSE_SCALE
    print("scaled nose bbox", nose_v.min(0), nose_v.max(0))

    tile_info = extract_body_tile(body_v)
    print(
        "stitch",
        tile_info["period_x"],
        tile_info["period_z"],
        "amp",
        tile_info["amplitude"],
        "tile",
        tile_info["tile"].shape,
    )
    np.save(OUT / "tile.npy", tile_info["tile"])
    fig, ax = plt.subplots(1, 2, figsize=(8, 3.5))
    ax[0].imshow(tile_info["residual"], origin="lower", cmap="coolwarm")
    ax[0].set_title("body residual")
    ax[1].imshow(tile_info["tile"], origin="lower", cmap="coolwarm")
    ax[1].set_title("averaged tile")
    fig.tight_layout()
    fig.savefig(OUT / "tile.png", dpi=140)
    plt.close(fig)

    filled = fill_nostril_dents(nose_v, nose_f)
    plug_delta = np.linalg.norm(filled[nose_v[:, 1] > 2.0] - nose_v[nose_v[:, 1] > 2.0], axis=1)
    print("plug move after fill", float(plug_delta.max()) if len(plug_delta) else 0.0)
    render_nose(filled, nose_f, OUT / "nose_filled.png", "nose after dent fill")

    knitted, stats = apply_knit(filled, nose_f, tile_info, flip_v=False)
    render_nose(knitted, nose_f, OUT / "nose_knit.png", "nose knit")

    frames = [find_socket_frame(knitted, nose_f, -1.0), find_socket_frame(knitted, nose_f, 1.0)]
    print("socket frames", frames)
    fade = socket_fade(filled, [f[0] for f in frames], [f[1] for f in frames])
    # Reapply knit with socket fade, using stored heights via recompute on filled mesh.
    # Simpler: scale existing displacement by socket fade.
    normals = stats["normals"]
    disp = np.sum((knitted - filled) * normals, axis=1)
    disp *= fade
    knitted2 = filled + normals * disp[:, None]
    knitted2[~stats["dome"]] = filled[~stats["dome"]]
    render_nose(knitted2, nose_f, OUT / "nose_knit_fade.png", "nose knit with socket fade")

    np.savez(OUT / "nose_precut.npz", verts=knitted2, faces=nose_f)
    cut_v, cut_f = cut_sockets(knitted2, nose_f, frames)
    cut_mesh = to_trimesh(cut_v, cut_f)
    print(
        "cut mesh",
        len(cut_v),
        len(cut_f),
        "watertight",
        cut_mesh.is_watertight,
        "volume",
        float(cut_mesh.volume),
    )
    render_nose(cut_v, cut_f, OUT / "nose_cut.png", "nose with sockets")

    np.savez(
        OUT / "nose_result.npz",
        verts=cut_v,
        faces=cut_f,
        frames=np.array([[*f[0], *f[1]] for f in frames]),
        plug_source=nose_v,
    )
    insert_v, insert_f = make_insert()
    np.savez(OUT / "insert.npz", verts=insert_v, faces=insert_f)
    meta = {
        "period_x": tile_info["period_x"],
        "period_z": tile_info["period_z"],
        "amplitude": tile_info["amplitude"],
        "height_span": stats["height_span"],
        "socket_centers": [f[0].tolist() for f in frames],
        "socket_dirs": [f[1].tolist() for f in frames],
    }
    (OUT / "knit_meta.json").write_text(json.dumps(meta, indent=2))
    print("wrote", OUT)


if __name__ == "__main__":
    main()
