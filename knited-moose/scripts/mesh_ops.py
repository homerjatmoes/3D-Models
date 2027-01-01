"""Mesh helpers for the knitted moose edit."""

from __future__ import annotations

import numpy as np
from lxml import etree
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.spatial import cKDTree
import trimesh
import manifold3d


NS = "http://schemas.microsoft.com/3dmanufacturing/core/2015/02"


def load_3mf_mesh(path: str) -> tuple[np.ndarray, np.ndarray]:
    verts = []
    faces = []
    for _event, el in etree.iterparse(path, events=("end",)):
        tag = el.tag.split("}")[-1]
        if tag == "vertex":
            verts.append((float(el.get("x")), float(el.get("y")), float(el.get("z"))))
        elif tag == "triangle":
            faces.append((int(el.get("v1")), int(el.get("v2")), int(el.get("v3"))))
        el.clear()
    return np.asarray(verts, dtype=np.float64), np.asarray(faces, dtype=np.int32)


def to_trimesh(verts: np.ndarray, faces: np.ndarray) -> trimesh.Trimesh:
    return trimesh.Trimesh(vertices=verts, faces=faces, process=False)


def to_manifold(verts: np.ndarray, faces: np.ndarray) -> manifold3d.Manifold:
    mesh = manifold3d.Mesh(
        vert_properties=np.ascontiguousarray(verts, dtype=np.float32),
        tri_verts=np.ascontiguousarray(faces, dtype=np.uint32),
    )
    solid = manifold3d.Manifold(mesh)
    status = solid.status()
    if status != manifold3d.Error.NoError:
        raise RuntimeError(f"manifold construction failed: {status}")
    return solid


def from_manifold(solid: manifold3d.Manifold) -> tuple[np.ndarray, np.ndarray]:
    mesh = solid.to_mesh()
    verts = np.asarray(mesh.vert_properties, dtype=np.float64)[:, :3]
    faces = np.asarray(mesh.tri_verts, dtype=np.int32)
    return verts, faces


def vertex_normals(verts: np.ndarray, faces: np.ndarray) -> np.ndarray:
    mesh = to_trimesh(verts, faces)
    normals = np.asarray(mesh.vertex_normals, dtype=np.float64)
    lengths = np.linalg.norm(normals, axis=1, keepdims=True)
    lengths[lengths < 1e-12] = 1.0
    return normals / lengths


def adjacency(n_verts: int, faces: np.ndarray) -> list[np.ndarray]:
    buckets: list[list[int]] = [[] for _ in range(n_verts)]
    for a, b, c in faces:
        buckets[a].extend((b, c))
        buckets[b].extend((a, c))
        buckets[c].extend((a, b))
    return [np.unique(np.asarray(nb, dtype=np.int32)) for nb in buckets]


def laplacian_smooth_region(
    verts: np.ndarray,
    faces: np.ndarray,
    region: np.ndarray,
    iterations: int = 18,
    lam: float = 0.65,
) -> np.ndarray:
    out = verts.copy()
    neigh = adjacency(len(verts), faces)
    idx = np.where(region)[0]
    for _ in range(iterations):
        nxt = out.copy()
        for i in idx:
            nb = neigh[i]
            if len(nb) == 0:
                continue
            nxt[i] = (1.0 - lam) * out[i] + lam * out[nb].mean(axis=0)
        out = nxt
    return out


def boundary_loop(faces: np.ndarray) -> np.ndarray:
    edges = np.concatenate(
        [faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]], axis=0
    )
    edges_sorted = np.sort(edges, axis=1)
    # unique edges that appear once
    void = np.dtype((np.void, edges_sorted.dtype.itemsize * 2))
    flat = np.ascontiguousarray(edges_sorted).view(void).ravel()
    uniq, counts = np.unique(flat, return_counts=True)
    border = uniq[counts == 1].view(edges_sorted.dtype).reshape(-1, 2)
    if len(border) == 0:
        raise RuntimeError("mesh has no boundary")
    adj: dict[int, list[int]] = {}
    for a, b in border:
        adj.setdefault(int(a), []).append(int(b))
        adj.setdefault(int(b), []).append(int(a))
    start = int(border[0, 0])
    loop = [start]
    prev = -1
    cur = start
    for _ in range(len(border) + 2):
        nxts = [n for n in adj[cur] if n != prev]
        if not nxts:
            break
        nxt = nxts[0]
        if nxt == start:
            break
        loop.append(nxt)
        prev, cur = cur, nxt
    return np.asarray(loop, dtype=np.int32)


def _triangle_local(verts: np.ndarray, faces: np.ndarray) -> np.ndarray:
    p0 = verts[faces[:, 0]]
    p1 = verts[faces[:, 1]]
    p2 = verts[faces[:, 2]]
    e1 = p1 - p0
    e2 = p2 - p0
    xlen = np.linalg.norm(e1, axis=1)
    xlen = np.maximum(xlen, 1e-12)
    xaxis = e1 / xlen[:, None]
    normal = np.cross(e1, e2)
    nlen = np.linalg.norm(normal, axis=1)
    nlen = np.maximum(nlen, 1e-12)
    yaxis = np.cross(normal / nlen[:, None], xaxis)
    local = np.zeros((len(faces), 3, 2), dtype=np.float64)
    local[:, 1, 0] = xlen
    local[:, 2, 0] = np.einsum("ij,ij->i", e2, xaxis)
    local[:, 2, 1] = np.einsum("ij,ij->i", e2, yaxis)
    return local


def _cotangent_weights(local: np.ndarray) -> np.ndarray:
    # weights for edges (1,2), (2,0), (0,1)
    w = np.zeros((len(local), 3), dtype=np.float64)
    for i, (a, b) in enumerate(((1, 2), (2, 0), (0, 1))):
        # cotangent at the opposite vertex
        opp = 3 - a - b
        u = local[:, a] - local[:, opp]
        v = local[:, b] - local[:, opp]
        cross = u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]
        dot = np.einsum("ij,ij->i", u, v)
        cot = dot / np.maximum(np.abs(cross), 1e-12) * np.sign(cross + 1e-18)
        w[:, i] = 0.5 * cot
    return np.clip(w, 1e-4, 50.0)


def arap_parameterize(
    verts: np.ndarray,
    faces: np.ndarray,
    iterations: int = 12,
) -> np.ndarray:
    """Low-distortion UV for a disk mesh. Returns UV in the same length units as verts."""
    n = len(verts)
    local = _triangle_local(verts, faces)
    weights = _cotangent_weights(local)
    loop = boundary_loop(faces)

    # Harmonic initialization, boundary on a circle.
    rows = []
    cols = []
    data = []
    edge_w: dict[tuple[int, int], float] = {}
    for t, (i, j, k) in enumerate(faces):
        for (a, b), w in (
            ((j, k), weights[t, 0]),
            ((k, i), weights[t, 1]),
            ((i, j), weights[t, 2]),
        ):
            key = (a, b) if a < b else (b, a)
            edge_w[key] = edge_w.get(key, 0.0) + float(w)
    boundary = set(int(v) for v in loop)
    interior = [i for i in range(n) if i not in boundary]
    index = {v: k for k, v in enumerate(interior)}
    rhs = np.zeros((len(interior), 2), dtype=np.float64)
    # circle boundary, arc-length parameterized
    loop_pts = verts[loop]
    seg = np.linalg.norm(np.roll(loop_pts, -1, axis=0) - loop_pts, axis=1)
    arc = np.concatenate([[0.0], np.cumsum(seg[:-1])])
    total = float(seg.sum())
    angles = 2.0 * np.pi * arc / max(total, 1e-9)
    radius = total / (2.0 * np.pi)
    uv = np.zeros((n, 2), dtype=np.float64)
    uv[loop, 0] = radius * np.cos(angles)
    uv[loop, 1] = radius * np.sin(angles)

    diag = np.zeros(len(interior), dtype=np.float64)
    for (a, b), w in edge_w.items():
        a_in = a in index
        b_in = b in index
        if a_in and b_in:
            ia, ib = index[a], index[b]
            rows.extend((ia, ib, ia, ib))
            cols.extend((ia, ib, ib, ia))
            data.extend((w, w, -w, -w))
        elif a_in:
            ia = index[a]
            diag[ia] += w
            rhs[ia] += w * uv[b]
        elif b_in:
            ib = index[b]
            diag[ib] += w
            rhs[ib] += w * uv[a]
    for i, d in enumerate(diag):
        rows.append(i)
        cols.append(i)
        data.append(d)
    mat = sparse.coo_matrix((data, (rows, cols)), shape=(len(interior), len(interior))).tocsr()
    solved = np.column_stack([spsolve(mat, rhs[:, 0]), spsolve(mat, rhs[:, 1])])
    if not np.isfinite(solved).all():
        raise RuntimeError("harmonic parameterization failed")
    uv[interior] = solved

    # Harmonic maps can come out mirrored. Keep the UV orientation of the rest triangles
    # so the ARAP rotations are proper rotations rather than reflections.
    flip_votes = 0
    for t, face in enumerate(faces):
        p = local[t]
        q = uv[face]
        rest_area = (p[1, 0] - p[0, 0]) * (p[2, 1] - p[0, 1]) - (p[1, 1] - p[0, 1]) * (p[2, 0] - p[0, 0])
        uv_area = (q[1, 0] - q[0, 0]) * (q[2, 1] - q[0, 1]) - (q[1, 1] - q[0, 1]) * (q[2, 0] - q[0, 0])
        flip_votes += 1 if rest_area * uv_area < 0 else -1
    if flip_votes > 0:
        uv[:, 0] *= -1.0

    # Free-boundary ARAP, pinned at the vertex nearest the centroid to kill translation.
    pin = int(np.argmin(np.linalg.norm(verts - verts.mean(axis=0), axis=1)))
    free = [i for i in range(n) if i != pin]
    free_index = {v: k for k, v in enumerate(free)}

    def build_matrix():
        rr, cc, dd = [], [], []
        diagonal = np.zeros(len(free), dtype=np.float64)
        for (a, b), w in edge_w.items():
            a_f = a in free_index
            b_f = b in free_index
            if a_f and b_f:
                ia, ib = free_index[a], free_index[b]
                rr.extend((ia, ib, ia, ib))
                cc.extend((ia, ib, ib, ia))
                dd.extend((w, w, -w, -w))
            elif a_f:
                diagonal[free_index[a]] += w
            elif b_f:
                diagonal[free_index[b]] += w
        for i, d in enumerate(diagonal):
            rr.append(i)
            cc.append(i)
            dd.append(max(d, 1e-8))
        return sparse.coo_matrix((dd, (rr, cc)), shape=(len(free), len(free))).tocsr()

    system = build_matrix()
    rest_edges = []
    for t, (i, j, k) in enumerate(faces):
        rest_edges.append(
            (
                (j, k, local[t, 2] - local[t, 1], weights[t, 0]),
                (k, i, local[t, 0] - local[t, 2], weights[t, 1]),
                (i, j, local[t, 1] - local[t, 0], weights[t, 2]),
            )
        )

    for _ in range(iterations):
        rotations = []
        for t, face in enumerate(faces):
            p = local[t]
            q = uv[face]
            p0 = p - p.mean(axis=0)
            q0 = q - q.mean(axis=0)
            cov = p0.T @ q0
            if not np.isfinite(cov).all():
                rot = np.eye(2)
            else:
                try:
                    u, _s, vt = np.linalg.svd(cov)
                except np.linalg.LinAlgError:
                    rot = np.eye(2)
                else:
                    rot = u @ vt
                    if np.linalg.det(rot) < 0:
                        u[:, -1] *= -1
                        rot = u @ vt
            rotations.append(rot)
        rhs = np.zeros((len(free), 2), dtype=np.float64)
        for t, edges in enumerate(rest_edges):
            rot = rotations[t]
            for a, b, rest, w in edges:
                target = rot @ rest
                if a in free_index:
                    rhs[free_index[a]] += w * target
                if b in free_index:
                    rhs[free_index[b]] -= w * target
                # pinned contributions
                if a == pin and b in free_index:
                    rhs[free_index[b]] += w * uv[pin]
                    # equation for b: ... already subtracted target; pinned neighbor adds w*uv_pin
                if b == pin and a in free_index:
                    rhs[free_index[a]] += w * uv[pin]
        # The assembly above is incomplete for pinned nodes. Rebuild RHS cleanly.
        rhs[:] = 0.0
        pin_uv = uv[pin].copy()
        for t, edges in enumerate(rest_edges):
            rot = rotations[t]
            for a, b, rest, w in edges:
                # rest runs from a to b, so the solved edge should satisfy u[b] - u[a] = rot @ rest.
                target = w * (rot.T @ rest)
                if a in free_index:
                    rhs[free_index[a]] -= target
                    if b == pin:
                        rhs[free_index[a]] += w * pin_uv
                if b in free_index:
                    rhs[free_index[b]] += target
                    if a == pin:
                        rhs[free_index[b]] += w * pin_uv
        solved = np.column_stack([spsolve(system, rhs[:, 0]), spsolve(system, rhs[:, 1])])
        if not np.isfinite(solved).all():
            raise RuntimeError("ARAP solve failed")
        uv[free] = solved
        uv[pin] = pin_uv

    # Restore approximate metric scale from median edge length.
    e = faces[:, [0, 1]]
    ratio = np.linalg.norm(verts[e[:, 0]] - verts[e[:, 1]], axis=1) / np.maximum(
        np.linalg.norm(uv[e[:, 0]] - uv[e[:, 1]], axis=1), 1e-9
    )
    uv *= float(np.median(ratio))
    return uv


def sample_bilinear(grid: np.ndarray, u: np.ndarray, v: np.ndarray) -> np.ndarray:
    h, w = grid.shape
    u = np.mod(u, w)
    v = np.mod(v, h)
    u0 = np.floor(u).astype(np.int32)
    v0 = np.floor(v).astype(np.int32)
    u1 = (u0 + 1) % w
    v1 = (v0 + 1) % h
    fu = u - u0
    fv = v - v0
    g00 = grid[v0, u0]
    g10 = grid[v0, u1]
    g01 = grid[v1, u0]
    g11 = grid[v1, u1]
    return (g00 * (1 - fu) + g10 * fu) * (1 - fv) + (g01 * (1 - fu) + g11 * fu) * fv


def rotation_between(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    a = a / np.linalg.norm(a)
    b = b / np.linalg.norm(b)
    v = np.cross(a, b)
    c = float(np.dot(a, b))
    if np.linalg.norm(v) < 1e-10:
        if c > 0:
            return np.eye(3)
        # 180 degrees: pick any orthogonal axis
        axis = np.array([1.0, 0.0, 0.0])
        if abs(a[0]) > 0.9:
            axis = np.array([0.0, 1.0, 0.0])
        axis = axis - a * np.dot(axis, a)
        axis /= np.linalg.norm(axis)
        k = np.array(
            [[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]]
        )
        return np.eye(3) + 2 * (k @ k)
    vx = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + vx + vx @ vx * (1.0 / (1.0 + c))


def tapered_oval_solid(
    width: float,
    height: float,
    depth: float,
    taper_per_side: float,
    sections: int = 28,
    rings: int = 18,
    collar: float = 0.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Oval frustum along +Z, wide end at z=0, narrow end at z=depth. Caps included.

    collar extends the wide section backward to z=-collar so a boolean mouth
    can sit outside a surface while the nominal size remains at z=0.
    """
    if collar > 0:
        zs = np.concatenate(([-collar], np.linspace(0.0, depth, rings)))
    else:
        zs = np.linspace(0.0, depth, rings)
    rings = len(zs)
    verts = []
    # rings
    for z in zs:
        shrink = taper_per_side * max(z, 0.0)
        rx = max(width * 0.5 - shrink, 0.15)
        ry = max(height * 0.5 - shrink, 0.15)
        for i in range(sections):
            ang = 2.0 * np.pi * i / sections
            verts.append((rx * np.cos(ang), ry * np.sin(ang), z))
    # centers for caps
    bottom_c = len(verts)
    verts.append((0.0, 0.0, float(zs[0])))
    top_c = len(verts)
    verts.append((0.0, 0.0, depth))
    verts = np.asarray(verts, dtype=np.float64)
    faces = []
    for r in range(rings - 1):
        for i in range(sections):
            a = r * sections + i
            b = r * sections + (i + 1) % sections
            c = (r + 1) * sections + i
            d = (r + 1) * sections + (i + 1) % sections
            faces.append((a, b, c))
            faces.append((b, d, c))
    for i in range(sections):
        a = i
        b = (i + 1) % sections
        faces.append((bottom_c, b, a))
        a = (rings - 1) * sections + i
        b = (rings - 1) * sections + (i + 1) % sections
        faces.append((top_c, a, b))
    return verts, np.asarray(faces, dtype=np.int32)


def transform_points(verts: np.ndarray, rot: np.ndarray, origin: np.ndarray) -> np.ndarray:
    return verts @ rot.T + origin
