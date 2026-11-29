#!/usr/bin/env python3
"""
Plot a binary or ternary phase diagram from the lower convex hull written by convex_hull.py.

Lower-hull facets are classified by the number of coexisting phases they connect:

  * Binary (triangular facets): coplanar facets are merged. A merged facet whose projection contains
    only grid points lying on its plane is a one-phase region (blue points); otherwise its edges are
    tie lines connecting coexisting phases (orange).
  * Ternary (tetrahedral facets): each tetrahedron is classified by its extent relative to
    --tie-length as one phase (all edges short), two phases (vertices near one long edge), three phases
    (vertices near one large face) or four phases.

The ternary figure has three rows:
  A. "pyramid" overview: slices at c_tot = 0.05 ... 0.25, each scaled by c_tot and placed along the
     c_tot axis so that their corners lie on the three species axes from the origin O.
  B. the slice at the c_tot of each parent concentration (--parents), with a star at that composition.
  C. a 3D view per parent concentration: the predicted coexisting phases (tie line or tie triangle)
     of the lower-hull facet containing it, the c_tot = 0.25 plane, and a star at the parent.
Without --parents only row A is drawn.
"""

import argparse
import os
from collections import defaultdict, deque, Counter

import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib import colors as mcolors
from matplotlib.collections import PolyCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.path import Path
from mpl_toolkits.mplot3d import proj3d
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

SQ3 = np.sqrt(3.0)


# -----------------------------
# Binary: coplanar facet merging
# -----------------------------

def group_identical_rows(equations):
    """
    Facet indices grouped by plane.

    When qhull merges coplanar points into one non-simplicial facet, scipy splits it into several
    simplices with bit-identical equation rows, so grouping by exact equality recovers the merged facet.
    """
    row_dict = {}
    for idx, row in enumerate(equations):
        row_dict.setdefault(tuple(row), []).append(idx)
    return list(row_dict.values())


def points_inside_simplex(points_xy, poly_xy, eps=1e-10):
    """
    Inclusive point-in-polygon test (boundary counts as inside).

    Parameters
    ----------
    points_xy : (N, 2)
    poly_xy : (M, 2) polygon vertices (need not be closed)
    eps : tolerance in data units
    """
    if not np.allclose(poly_xy[0], poly_xy[-1]):
        poly_closed = np.vstack([poly_xy, poly_xy[0]])
    else:
        poly_closed = poly_xy

    # Interior test, inflated slightly so that edges count
    inside = Path(poly_closed).contains_points(points_xy, radius=eps)

    # Boundary test: distance to any edge <= eps
    A = poly_closed[:-1]                                           # (K, 2)
    B = poly_closed[1:]
    P = points_xy[:, None, :]                                      # (N, 1, 2)
    AB = B - A
    AP = P - A[None, :, :]                                         # (N, K, 2)
    denom = (AB**2).sum(axis=1)
    denom_safe = np.where(denom == 0, 1.0, denom)
    t = np.clip((AP * AB[None, :, :]).sum(axis=2) / denom_safe[None, :], 0.0, 1.0)
    proj = A[None, :, :] + t[..., None] * AB[None, :, :]
    on_boundary = (((P - proj)**2).sum(axis=2) <= eps**2).any(axis=1)

    return inside | on_boundary


def all_points_on_plane(points, polygon, equation, tol=1e-15):
    """True if every grid point inside the projected polygon lies on the facet plane, and that mask."""
    mask = points_inside_simplex(points[:, :2], polygon[:, :2])
    values = np.dot(points[mask], equation[:-1]) + equation[-1]
    return np.all(np.abs(values) < tol), mask


def merge_triangles(triangles):
    """
    Merge edge-sharing triangles into polygons.

    Parameters
    ----------
    triangles : list of 3-vertex index arrays

    Returns
    -------
    merged_shapes : list of vertex-index loops, one per connected group of triangles
    """
    n = len(triangles)
    edge_to_triangles = defaultdict(list)
    for i, tri in enumerate(triangles):
        for edge in (tuple(sorted((tri[0], tri[1]))), tuple(sorted((tri[1], tri[2]))),
                     tuple(sorted((tri[2], tri[0])))):
            edge_to_triangles[edge].append(i)

    adj = [[] for _ in range(n)]
    for tris in edge_to_triangles.values():
        for i in range(len(tris)):
            for j in range(i + 1, len(tris)):
                adj[tris[i]].append(tris[j])
                adj[tris[j]].append(tris[i])

    visited = [False] * n
    merged_shapes = []
    for i in range(n):
        if visited[i]:
            continue
        # Connected group of triangles
        group, queue = [], deque([i])
        visited[i] = True
        while queue:
            curr = queue.popleft()
            group.append(curr)
            for neighbor in adj[curr]:
                if not visited[neighbor]:
                    visited[neighbor] = True
                    queue.append(neighbor)

        # Outer boundary: edges used by exactly one triangle of the group
        edge_counter = Counter()
        for idx in group:
            tri = triangles[idx]
            for edge in ((tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])):
                edge_counter[tuple(sorted(edge))] += 1
        outer_edges = [edge for edge, count in edge_counter.items() if count == 1]

        edge_map = defaultdict(list)
        for a, b in outer_edges:
            edge_map[a].append(b)
            edge_map[b].append(a)

        # Walk the boundary into a loop of vertex indices
        start = next((node for node, nb in edge_map.items() if len(nb) == 1), outer_edges[0][0])
        loop, prev, curr = [start], None, start
        while True:
            next_nodes = [nb for nb in edge_map[curr] if nb != prev]
            if not next_nodes:
                break
            loop.append(next_nodes[0])
            prev, curr = curr, next_nodes[0]
            if curr == start:
                break
        merged_shapes.append(loop)
    return merged_shapes


def classify_binary(points, scaled_points, simplices, equations):
    """
    One-phase grid points and coexistence facets of a binary mixture.

    Returns
    -------
    single : (P, 2) one-phase grid points (chain/nm^3)
    ties : list of (K, 2) vertex loops of the coexistence facets (chain/nm^3)
    """
    single, ties = [], []
    for group in group_identical_rows(equations):
        for loop in merge_triangles([simplices[k] for k in group]):
            flag, mask = all_points_on_plane(scaled_points, scaled_points[loop], equations[group[0]])
            if flag:
                single.append(points[mask, :2])
            else:
                ties.append(points[loop, :2])
    single = np.unique(np.concatenate(single, axis=0), axis=0) if single else np.zeros((0, 2))
    return single, ties


def plot_binary(single, ties, labels):
    """Binary phase diagram: one-phase grid points (blue) and tie lines (orange)."""
    fig, ax = plt.subplots()
    ax.plot(*single.T, "o", markersize=0.8, color="C0", rasterized=True)
    for loop in ties:
        ax.plot(*loop.T, linewidth=0.8, color="C1", rasterized=True)
    ax.axis("scaled")
    ax.set_xticks([0, 0.05, 0.1, 0.15, 0.2, 0.25])
    ax.set_yticks([0, 0.05, 0.1, 0.15, 0.2, 0.25])
    ax.set_xlabel(f"{labels[0]} (chain/nm$^3$)", fontsize=10)
    ax.set_ylabel(f"{labels[1]} (chain/nm$^3$)", fontsize=10)
    fig.tight_layout()
    return fig


# -----------------------------
# Ternary: tetrahedron classification
# -----------------------------

TETRA_EDGES = np.array([[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]])
TETRA_OTHER = np.array([[2, 3], [1, 3], [1, 2], [0, 3], [0, 2], [0, 1]])  # vertices off each edge
TETRA_FACES = np.array([[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]])       # face opposite vertex i


def tetra_volume(tetrahedra):
    """Volume of each tetrahedron, (n, 4, 3) -> (n,)."""
    v0, v1, v2, v3 = (tetrahedra[:, i] for i in range(4))
    return np.abs(np.einsum("ij,ij->i", v1 - v0, np.cross(v2 - v0, v3 - v0))) / 6.0


def tetra_edge_lengths(tetrahedra):
    """Edge lengths, (n, 4, 3) -> (n, 6), in TETRA_EDGES order."""
    diff = tetrahedra[:, TETRA_EDGES[:, 0]] - tetrahedra[:, TETRA_EDGES[:, 1]]
    return np.linalg.norm(diff, axis=-1)


def tetra_face_areas(tetrahedra):
    """Face areas, (n, 4, 3) -> (n, 4), face i opposite vertex i."""
    tri = tetrahedra[:, TETRA_FACES]                                # (n, 4, 3, 3)
    return 0.5 * np.linalg.norm(np.cross(tri[:, :, 1] - tri[:, :, 0], tri[:, :, 2] - tri[:, :, 0]), axis=-1)


def point_line_distances(lines, points):
    """Distance from points (n, k, 3) to the infinite lines (n, 2, 3) -> (n, k)."""
    p0 = lines[:, 0, :]
    direction = lines[:, 1, :] - p0
    cross = np.cross(points - p0[:, None, :], direction[:, None, :])
    return np.linalg.norm(cross, axis=-1) / np.linalg.norm(direction, axis=-1)[:, None]


def point_triangle_plane_distances(triangles, points):
    """Distance from points (n, k, 3) to the planes of triangles (n, 3, 3) -> (n, k)."""
    a, b, c = triangles[:, 0, :], triangles[:, 1, :], triangles[:, 2, :]
    normal = np.cross(b - a, c - a)
    r = points - a[:, None, :]
    return np.abs(np.sum(r * normal[:, None, :], axis=-1)) / np.linalg.norm(normal, axis=-1)[:, None]


def classify_ternary(tetrahedra, tie_length, cstep):
    """
    Number of coexisting phases on each lower-hull tetrahedron.

    Degenerate (flat) tetrahedra are discarded first. A tetrahedron on the concentration lattice has
    volume |det| * cstep^3 / 6 with integer det, so it is degenerate when its volume is zero relative
    to the lattice cell.

    Parameters
    ----------
    tetrahedra : (M, 4, 3) vertex concentrations (chain/nm^3)
    tie_length : length (chain/nm^3) separating a tie from a one-phase cell
    cstep : lattice spacing of the concentration grid (chain/nm^3)

    Returns
    -------
    tetrahedra : (M', 4, 3) the kept tetrahedra
    classes : (M',) 1-4
    """
    tetrahedra = tetrahedra[~np.isclose(tetra_volume(tetrahedra) / cstep**3, 0)]
    rows = np.arange(tetrahedra.shape[0])[:, None]

    # Distance of the other two vertices from the longest edge
    lengths = tetra_edge_lengths(tetrahedra)
    longest = np.argsort(lengths, axis=1)[:, -1]
    dist_from_line = point_line_distances(tetrahedra[rows, TETRA_EDGES[longest]],
                                          tetrahedra[rows, TETRA_OTHER[longest]])

    # Distance of the fourth vertex from the plane of the largest face
    largest = np.argsort(tetra_face_areas(tetrahedra), axis=1)[:, -1]
    dist_from_plane = point_triangle_plane_distances(tetrahedra[rows, TETRA_FACES[largest]],
                                                     tetrahedra[rows, largest[:, None]])[:, 0]

    mask_single = np.sort(lengths, axis=1)[:, -1] < tie_length
    mask_double = ~mask_single & (np.sort(dist_from_line, axis=1)[:, -1] < tie_length)
    mask_triple = ~(mask_single | mask_double) & (dist_from_plane < tie_length)
    mask_quad = dist_from_plane > tie_length

    classes = np.zeros(tetrahedra.shape[0], dtype=int)
    classes[mask_single] = 1
    classes[mask_double] = 2
    classes[mask_triple] = 3
    classes[mask_quad] = 4
    assert np.all(classes != 0), "unclassified tetrahedra"
    return tetrahedra, classes


def containing_simplex(tetrahedra, p, tol=1e-9):
    """
    Indices of every tetrahedron (M, 4, 3) containing the point p (3,).

    Bounding boxes first, exact barycentric solve on the survivors. A point on a shared face lies in
    several tetrahedra, so all of them are returned.
    """
    p = np.asarray(p, dtype=float)
    c0 = tetrahedra[:, :, 0]
    idx = np.flatnonzero((c0.min(axis=1) <= p[0] + tol) & (c0.max(axis=1) >= p[0] - tol))
    V = tetrahedra[idx]
    for k in (1, 2):
        ck = V[:, :, k]
        keep = (ck.min(axis=1) <= p[k] + tol) & (ck.max(axis=1) >= p[k] - tol)
        idx, V = idx[keep], V[keep]
    if not len(idx):
        return idx

    # Barycentric weights of p relative to vertex 0; the degeneracy cut is relative to the cell size
    A = np.stack([V[:, 1] - V[:, 0], V[:, 2] - V[:, 0], V[:, 3] - V[:, 0]], axis=2)
    ok = np.abs(np.linalg.det(A)) > tol * np.abs(A).max(axis=(1, 2)) ** 3
    b = np.linalg.solve(A[ok], (p - V[ok, 0])[:, :, None])[:, :, 0]
    inside = (b >= -tol).all(axis=1) & (b.sum(axis=1) <= 1 + tol)
    return idx[np.flatnonzero(ok)[inside]]


def phase_vertices(V, tol):
    """
    Distinct coexisting phases of a tetrahedron V (4, 3): vertices closer than tol are grouped and
    replaced by their mean. 3 rows for a tie triangle, 2 for a tie line, 1 for a single phase.
    """
    V = np.asarray(V, dtype=float)
    close = np.linalg.norm(V[:, None] - V[None, :], axis=-1) <= tol
    lab = np.arange(len(V))
    for _ in range(len(V)):
        lab = np.array([lab[close[k]].min() for k in range(len(V))])
    return np.array([V[lab == k].mean(axis=0) for k in np.unique(lab)])


def predicted_phases(tetrahedra, classes, c_parent, tie_length):
    """Coexisting phases predicted at the parent concentration, or None if it lies in no tetrahedron."""
    hits = containing_simplex(tetrahedra, c_parent)
    if not len(hits):
        print(f"c = {c_parent} lies in no lower-hull tetrahedron")
        return None
    pick = int(hits[np.argmax(classes[hits])])                     # the coexistence one if on a shared face
    return phase_vertices(tetrahedra[pick], tie_length)


# -----------------------------
# Ternary: slice geometry
# -----------------------------

# Corners of the unit triangle: c1 bottom left, c2 bottom right, c3 top
TRI2D = np.array([[0.0, 0.0], [1.0, 0.0], [0.5, SQ3 / 2]])


def tetra_cross_plane(tetrahedra, plane, tol=1e-12):
    """True for tetrahedra (n, 4, 3) cut through their interior by the plane (a, b, c, d)."""
    a, b, c, d = plane
    s = tetrahedra @ np.array([a, b, c]) + d                       # signed plane value, (n, 4)
    return (s.min(axis=1) < -tol) & (s.max(axis=1) > tol)


def tetra_plane_cross_section(tetra, plane, eps=1e-12):
    """
    Cross sections of tetrahedra with the plane a x + b y + c z + d = 0, in an orthonormal in-plane frame.

    The frame has its origin at the midpoint of A = (-d/a, 0, 0) and B = (0, -d/b, 0), with x along A -> B.

    Returns
    -------
    xy : (N, 4, 2) cross-section polygon vertices (triangles have a NaN fourth vertex)
    valid : (N, 4) True where xy is a real vertex
    """
    tetra = np.asarray(tetra, dtype=float)
    a, b, c, d = np.asarray(plane, dtype=float)
    normal = np.array([a, b, c], dtype=float)

    # In-plane frame
    A = np.array([-d / a, 0.0, 0.0])
    B = np.array([0.0, -d / b, 0.0])
    origin = 0.5 * (A + B)
    ex = (B - A) / np.linalg.norm(B - A)
    ey = np.cross(normal, ex)
    ey /= np.linalg.norm(ey)

    # Intersections of the 6 edges with the plane: P = Pi + t (Pj - Pi), t = si / (si - sj)
    s = tetra @ normal + d                                         # (N, 4)
    i, j = TETRA_EDGES[:, 0], TETRA_EDGES[:, 1]
    si, sj = s[:, i], s[:, j]
    cross = si * sj < 0
    denom = si - sj
    t = np.zeros_like(si)
    np.divide(si, denom, out=t, where=np.abs(denom) > eps)
    Pi, Pj = tetra[:, i, :], tetra[:, j, :]
    P = Pi + t[..., None] * (Pj - Pi)                              # (N, 6, 3)

    # Project into the plane and keep the (3 or 4) crossing edges
    q = P - origin
    xy6 = np.stack([q @ ex, q @ ey], axis=-1)                      # (N, 6, 2)
    rank = np.cumsum(cross, axis=1) - 1
    xy = np.full((tetra.shape[0], 4, 2), np.nan)
    rows, edge_idx = np.where(cross)
    xy[rows, rank[rows, edge_idx]] = xy6[rows, edge_idx]
    return xy, ~np.isnan(xy[..., 0])


def triangulate_sections(xy, valid):
    """
    Triangulate the cross-section polygons.

    Returns
    -------
    triangles : (L, 3, 2)
    parent : (L,) index of the tetrahedron each triangle came from
    """
    N = len(xy)
    nvert = valid.sum(axis=1)                                      # 3 or 4

    # Sort polygon vertices cyclically around the centroid; invalid entries go last
    centroid = np.nanmean(np.where(valid[..., None], xy, np.nan), axis=1)
    delta = xy - centroid[:, None, :]
    angle = np.where(valid, np.arctan2(delta[..., 1], delta[..., 0]), np.inf)
    poly = np.take_along_axis(xy, np.argsort(angle, axis=1)[..., None], axis=1)

    # Every polygon contributes triangle (0, 1, 2); quadrilaterals also (0, 2, 3)
    quad = nvert == 4
    triangles = np.concatenate([poly[:, [0, 1, 2], :], poly[quad][:, [0, 2, 3], :]], axis=0)
    parent = np.concatenate([np.arange(N), np.flatnonzero(quad)])
    return triangles, parent


def normalize_sections(triangles, plane):
    """
    Cross sections rescaled onto the unit triangle, independent of c_tot.

    For the (1, 1, 1) plane this sends (c_tot, 0, 0) -> (0, 0), (0, c_tot, 0) -> (1, 0) and
    (0, 0, c_tot) -> (0.5, sqrt(3)/2).
    """
    a, b, c, d = np.asarray(plane, dtype=float)
    side = np.linalg.norm(np.array([0.0, -d / b, 0.0]) - np.array([-d / a, 0.0, 0.0]))
    return triangles / side + np.array([0.5, 0.0])


def cut_slice(tetrahedra, classes, ctot):
    """The c1 + c2 + c3 = ctot cross section on the unit triangle: (triangles (L, 3, 2), classes (L,))."""
    plane = (1, 1, 1, -ctot)
    on = np.flatnonzero(tetra_cross_plane(tetrahedra, plane))
    xy, valid = tetra_plane_cross_section(tetrahedra[on], plane)
    triangles, parent = triangulate_sections(xy, valid)
    return normalize_sections(triangles, plane), classes[on[parent]]


def to_ternary(P):
    """Concentrations (..., 3) -> cartesian coordinates on the unit triangle TRI2D."""
    P = np.asarray(P, dtype=float)
    s = P.sum(axis=-1, keepdims=True)
    f = np.divide(P, s, out=np.full(P.shape, 1.0 / 3.0), where=s > 0)
    return np.stack([f[..., 1] + 0.5 * f[..., 2], (SQ3 / 2) * f[..., 2]], axis=-1)


# -----------------------------
# Ternary: figure
# -----------------------------

# The slices are cut at c_tot - CTOT_EPS, off the concentration lattice
CTOT_EPS = 1e-4

# Fills by number of coexisting phases
PHASE_COLORS = {1: "#8fbbda", 2: "#ffbf86", 3: "#c6aba5", 4: "#eb9393"}
CLASS_LABELS = {1: "1 phase", 2: "2 phase", 3: "3 phase", 4: "4 phase"}

# Parent concentrations: star colours; a second parent at the same c_tot shares its row-B slice
STAR_COLORS = ("C2", "gold")
STAR_2D = dict(marker="*", markersize=14, markeredgecolor="0.1", markeredgewidth=1.0, zorder=6)
STAR_3D = dict(marker="*", s=120, edgecolor="0.1", linewidths=1.0, depthshade=False)
SHARED_COL = 0.8                    # width of a column shared by two parents at the same c_tot

# Row A: slice c_tots, spacing along the c_tot axis and its slant (degrees)
PYRAMID_CTOTS = (0.05, 0.10, 0.15, 0.20, 0.25)
PYRAMID_K = 18
PYRAMID_ANGLE = -12
PYRAMID_REF = 0.25                  # the slice drawn at unit side length
AXIS_EXT = 0.30                     # species axes run to the c_tot = AXIS_EXT corners

# Row C: 3D box 0-LIM_3D on each axis
LIM_3D = 0.27
TICKS_3D = (0.1, 0.2)
ZOOM_3D = 1.2
VIEW_3D = dict(elev=30, azim=-60)
CTOT_SURF = 0.25                    # the c1 + c2 + c3 = CTOT_SURF plane drawn in 3D

DEPTH = np.array([np.cos(np.radians(PYRAMID_ANGLE)), np.sin(np.radians(PYRAMID_ANGLE))])


def ternary_frame(ax, labels):
    """Unit-triangle outline with corner labels."""
    ax.add_patch(plt.Polygon(TRI2D, facecolor="0.92", edgecolor="0.2", linewidth=1.0, zorder=0))
    for xy, lab, ha, va in zip(TRI2D, labels, ["right", "left", "center"], ["top", "top", "bottom"]):
        ax.annotate(lab, xy, fontsize=12, fontweight="bold", ha=ha, va=va,
                    xytext=(0, -6 if va == "top" else 6), textcoords="offset points")
    ax.set_xlim(-0.18, 1.18)
    ax.set_ylim(-0.20, SQ3 / 2 + 0.16)
    ax.set_aspect("equal")
    ax.axis("off")


def ternary_ticks(ax, n=4, length=0.022, pad=0.020, fontsize=7):
    """Mole-fraction tick marks along the three edges of the unit triangle."""
    centroid = TRI2D.mean(axis=0)
    fracs = np.linspace(0.0, 1.0, n + 1)
    for i, j in ((0, 1), (1, 2), (2, 0)):
        Vi, Vj = TRI2D[i], TRI2D[j]
        e = Vj - Vi
        normal = np.array([e[1], -e[0]]) / np.linalg.norm(e)
        if normal @ (0.5 * (Vi + Vj) - centroid) < 0:              # point away from the triangle
            normal = -normal

        base = Vi + fracs[:, None] * e
        tip = base + length * normal
        ax.plot(np.stack([base[:, 0], tip[:, 0]]), np.stack([base[:, 1], tip[:, 1]]),
                color="0.2", linewidth=0.7, zorder=6)

        nx, ny = normal
        ha = "left" if nx > 0.1 else "right" if nx < -0.1 else "center"
        va = "bottom" if ny > 0.1 else "top" if ny < -0.1 else "center"
        for t, p in zip(fracs, tip):
            if 0.0 < t < 1.0:
                ax.annotate(f"{t:g}", p + pad * normal, fontsize=fontsize, color="0.3",
                            ha=ha, va=va, zorder=6)


def add_fills(ax, tri, cls_here, transform=lambda P: P):
    """One-phase base triangle plus the 2/3/4-phase fills, mapped through `transform`."""
    ax.add_patch(plt.Polygon(transform(TRI2D), facecolor=PHASE_COLORS[1],
                             edgecolor="0.2", linewidth=0.8, zorder=1))
    present = set()
    for k in (2, 3, 4):
        sel = cls_here == k
        if not sel.any():
            continue
        present.add(k)
        ax.add_collection(PolyCollection(transform(tri[sel]), facecolor=PHASE_COLORS[k],
                                         edgecolor="none", linewidth=0.001,
                                         zorder=1 + k, rasterized=True, antialiased=False))
    return present


def draw_slice(ax, tri_n, cls_here, labels):
    """A full-detail slice: frame, ticks and fills."""
    ternary_frame(ax, labels)
    ternary_ticks(ax)
    return add_fills(ax, tri_n, cls_here)


def pyramid_map(c):
    """Unit-triangle coordinates -> row-A coordinates of the slice at c_tot = c."""
    centroid = TRI2D.mean(axis=0)
    s = c / PYRAMID_REF
    return lambda P: PYRAMID_K * c * DEPTH + s * (np.asarray(P) - centroid)


def draw_pyramid(ax, slices, labels):
    """
    Row A. The slice at c_tot = c is the unit slice scaled by c / PYRAMID_REF and centred at
    PYRAMID_K * c along DEPTH, so its k-th corner lies on the line from the origin O through the
    k-th corner of every other slice: that line is the c_k axis.

    Returns
    -------
    present : classes drawn
    k_bottom : index of the bottom-most axis, numbered with the slice c_tots
    """
    present = set()
    for c, (tri, cls_here) in zip(PYRAMID_CTOTS, slices):
        present |= add_fills(ax, tri, cls_here, pyramid_map(c))

    # Species axes from O to the c_tot = AXIS_EXT corners, ticked at every slice corner
    ends = pyramid_map(AXIS_EXT)(TRI2D)
    dirs = ends / np.linalg.norm(ends, axis=1, keepdims=True)
    k_bottom = int(np.argmin(ends[:, 1]))
    for k, (end, d, lab) in enumerate(zip(ends, dirs, labels)):
        n = np.array([-d[1], d[0]])                                 # ticks point away from the other axes
        n = n if n @ (dirs.sum(axis=0) - d) < 0 else -n
        ax.plot([0, end[0]], [0, end[1]], color="k", linewidth=1.0, zorder=8)
        for c in PYRAMID_CTOTS:
            p = pyramid_map(c)(TRI2D)[k]
            ax.plot(*np.stack([p, p + 0.06 * n]).T, color="k", linewidth=0.8, zorder=8)
            if k == k_bottom:
                ax.text(*(p + 0.2 * n), f"{c:g}", ha="center", va="center", fontsize=9, zorder=8)
        ax.text(*(end + 0.22 * d), lab, ha="center", va="center", fontsize=12,
                fontweight="bold", zorder=8)
    ax.text(-0.12, 0, "O", ha="right", va="center", fontsize=12, zorder=8)

    ax.set_xlim(-0.5, ends[:, 0].max() + 0.5)
    top = max(0.0, max(pyramid_map(c)(TRI2D)[:, 1].max() for c in PYRAMID_CTOTS), ends[:, 1].max())
    ax.set_ylim(ends[:, 1].min() - 0.4, top + 0.3)
    ax.set_aspect("equal")
    ax.axis("off")
    return present, k_bottom


def origin_axes(ax, labels, lim, ticks, tick_len=0.008, fontsize=11):
    """
    Three axis lines out of the origin, with ticks and labels, in place of matplotlib's 3D box.
    Ticks point away from the other two axes, so they read the same from any view angle.
    """
    ax.set_axis_off()
    unit = np.eye(3)
    # Tick direction per axis: perpendicular to the axis and to the line of sight
    el, az = np.radians(ax.elev), np.radians(ax.azim)
    view = np.array([np.cos(el) * np.cos(az), np.cos(el) * np.sin(az), np.sin(el)])
    tick_dir = np.cross(unit, view)
    for k in range(3):
        if np.linalg.norm(tick_dir[k]) < 1e-6:                      # looking straight down axis k
            tick_dir[k] = unit[(k + 1) % 3]
        tick_dir[k] /= np.linalg.norm(tick_dir[k])
        if tick_dir[k] @ (1 - unit[k]) > 0:
            tick_dir[k] *= -1

    for k in range(3):
        ax.plot(*np.stack([np.zeros(3), unit[k] * lim]).T, color="k", linewidth=1.0)
        for t in ticks:
            p = unit[k] * t
            ax.plot(*np.stack([p, p + tick_dir[k] * tick_len]).T, color="k", linewidth=0.8)
            ax.text(*(p + tick_dir[k] * tick_len * 3.5), f"{t:g}", fontsize=fontsize - 2,
                    ha="center", va="center")
        ax.text(*(unit[k] * (lim + 0.02)), labels[k], fontsize=fontsize + 3,
                ha="center", va="center", fontweight="bold")


def setup_axes3d(ax, labels):
    """3D axes: 0-LIM_3D box, orthographic view, the c_tot = CTOT_SURF plane and origin axes."""
    ax.set_xlim(0, LIM_3D); ax.set_ylim(0, LIM_3D); ax.set_zlim(0, LIM_3D)
    ax.set_proj_type("ortho")
    ax.set_box_aspect((1, 1, 1), zoom=ZOOM_3D)
    ax.view_init(**VIEW_3D)
    ax.computed_zorder = False                                      # draw in add order: star on top
    tri = np.array([[CTOT_SURF, 0, 0], [0, CTOT_SURF, 0], [0, 0, CTOT_SURF]])
    ax.add_collection3d(Poly3DCollection([tri], facecolor="0.6", alpha=0.12, edgecolor="0.35", linewidth=1.0))
    origin_axes(ax, labels, lim=LIM_3D, ticks=TICKS_3D)
    ax.text(-0.006, -0.006, -0.006, "O", ha="right", va="top", fontsize=12)


def draw_prediction3d(ax, shape, c_parent, star_color):
    """Predicted coexisting phases (tie line / triangle) and a star at the parent concentration."""
    if shape is not None:
        ax.add_collection3d(Poly3DCollection([shape], alpha=0.25, facecolor=star_color,
                                             edgecolor=star_color, linewidth=2))
    ax.scatter(*c_parent, color=star_color, **STAR_3D)


def scale_triangles(fig, tops):
    """One common data-per-inch scale for all row-B triangles, so they are all the same size."""
    W, H = fig.get_size_inches()
    boxes = [ax.get_position(original=True) for ax in tops]
    min_w = min(b.width * W for b in boxes)
    h = min(b.height * H for b in boxes)
    upi = max(1.36 / min_w, (SQ3 / 2 + 0.36) / h)                   # ternary_frame's limit spans
    base_in = 0.20 / upi                                            # its -0.20 bottom margin, in inches
    for ax, b in zip(tops, boxes):
        w_in, h_in = b.width * W, b.height * H
        ax.set_xlim(0.5 - 0.5 * w_in * upi, 0.5 + 0.5 * w_in * upi)
        ax.set_ylim(-base_in * upi, (h_in - base_in) * upi)


def center_3d(fig, gs, cells3d):
    """Shift each 3D axes sideways so its content (O and the axis labels) is centred in its column."""
    W = fig.bbox.width
    ends = np.vstack([np.zeros(3), np.eye(3) * (LIM_3D + 0.02)])
    for ax3, col in cells3d:
        x2, y2, _ = proj3d.proj_transform(*ends.T, ax3.get_proj())
        xs = ax3.transData.transform(np.column_stack([x2, y2]))[:, 0] / W
        cell = gs[2, col].get_position(fig)
        dx = 0.5 * (cell.x0 + cell.x1) - 0.5 * (xs.min() + xs.max())
        pos = ax3.get_position()
        ax3.set_position([pos.x0 + dx, pos.y0, pos.width, pos.height])


def draw_elbows(fig, pax, guides):
    """
    Dashed right-angle guides from row A down to each row-B slice. Guides heading right turn higher
    the further right they start (and vice versa), so no two guides cross.
    """
    to_fig = fig.transFigure.inverted()
    pts = []
    for start, ax in guides:
        s = to_fig.transform(pax.transData.transform(start))
        t = to_fig.transform(ax.transData.transform((0.5, SQ3 / 2 + 0.13)))
        pts.append((s, t))
    if not pts:
        return
    lo = max(t[1] for _, t in pts)
    hi = to_fig.transform(pax.get_tightbbox(fig.canvas.get_renderer()).p0)[1]
    pad = 0.15 * (hi - lo)
    lo, hi = lo + pad, hi - pad

    right = sorted([i for i, (s, t) in enumerate(pts) if t[0] >= s[0]], key=lambda i: pts[i][0][0])
    left = sorted([i for i, (s, t) in enumerate(pts) if t[0] < s[0]], key=lambda i: -pts[i][0][0])
    n = max(len(right), len(left))
    level = {}
    for group in (right, left):
        for rank, i in enumerate(group):
            level[i] = lo + (rank + 1) / (n + 1) * (hi - lo)

    for i, (s, t) in enumerate(pts):
        y = level[i]
        fig.add_artist(Line2D([s[0], s[0], t[0], t[0]], [s[1], y, y, t[1]],
                              transform=fig.transFigure, linestyle="--", color="0.4", linewidth=0.9))


def plot_ternary(tetrahedra, classes, labels, parents, tie_length):
    """
    Ternary phase diagram: row A pyramid, and per parent concentration a row-B slice and a row-C 3D view.

    Parameters
    ----------
    tetrahedra : (M, 4, 3) classified lower-hull tetrahedra (chain/nm^3)
    classes : (M,) number of coexisting phases, 1-4
    labels : corner labels (c1, c2, c3)
    parents : (P, 3) parent concentrations (chain/nm^3); may be empty
    """
    # Parents grouped by c_tot; at most len(STAR_COLORS) per c_tot
    columns = {}
    for c in parents:
        columns.setdefault(round(float(np.sum(c)), 6), []).append(np.asarray(c, dtype=float))
    for ctot, entries in columns.items():
        if len(entries) > len(STAR_COLORS):
            raise ValueError(f"c_tot {ctot}: {len(entries)} parents, at most {len(STAR_COLORS)} per c_tot")
    ctots = sorted(columns)
    ratios = [1.0 if len(columns[c]) == 1 else SHARED_COL for c in ctots for _ in columns[c]] or [1.0]

    nrows = 3 if parents.size else 1
    heights = (1.1, 1, 1.3)[:nrows]
    fig = plt.figure(figsize=(max(3.8 * sum(ratios), 7.6), 12.5 * sum(heights) / 3.4))
    gs = fig.add_gridspec(nrows, len(ratios), height_ratios=heights, width_ratios=ratios)
    fig.subplots_adjust(left=0.02, right=0.98, top=0.98, bottom=0.06, wspace=0.05, hspace=0.02)

    # Row A: the pyramid
    pax = fig.add_subplot(gs[0, :])
    pyramid = [cut_slice(tetrahedra, classes, c - CTOT_EPS) for c in PYRAMID_CTOTS]
    present, k_bottom = draw_pyramid(pax, pyramid, labels)

    tops, guides, cells3d = [], [], []
    j = 0
    for ctot in ctots:
        entries = columns[ctot]
        m = len(entries)

        # Row B: one slice per c_tot, a star per parent
        ax = fig.add_subplot(gs[1, j:j + m])
        tri_n, cls_here = cut_slice(tetrahedra, classes, ctot - CTOT_EPS)
        present |= draw_slice(ax, tri_n, cls_here, labels)
        for c_parent, color in zip(entries, STAR_COLORS):
            ax.plot(*to_ternary(c_parent), color=color, **STAR_2D)
        tops.append(ax)
        ax.text(0.5, -0.16, f"$c_{{tot}}$ = {ctot:g}", ha="center", va="top", fontsize=12)

        # Guide from the c_tot point on the bottom axis of row A to this slice
        start = pyramid_map(ctot)(TRI2D)[k_bottom]
        pax.plot(*start, marker="o", markersize=5, color=STAR_COLORS[0],
                 markeredgecolor="0.1", markeredgewidth=0.5, zorder=9)
        guides.append((start, ax))

        # Row C: a 3D view per parent
        for l, (c_parent, color) in enumerate(zip(entries, STAR_COLORS)):
            ax3 = fig.add_subplot(gs[2, j + l], projection="3d")
            cell = gs[2, j + l].get_position(fig)
            w = cell.width / ratios[j + l]                          # a shared column keeps the full width
            ax3.set_position([0.5 * (cell.x0 + cell.x1) - 0.5 * w, cell.y0, w, cell.height])
            setup_axes3d(ax3, labels)
            draw_prediction3d(ax3, predicted_phases(tetrahedra, classes, c_parent, tie_length), c_parent, color)
            cells3d.append((ax3, j + l))
        j += m

    # Legend
    star = dict(linestyle="none", marker="*", markersize=13, markeredgecolor="0.1", markeredgewidth=1.0)
    handles = [Patch(facecolor=PHASE_COLORS[1], edgecolor="0.2", label=CLASS_LABELS[1])]
    handles += [Patch(facecolor=PHASE_COLORS[k], label=CLASS_LABELS[k]) for k in sorted(present)]
    if parents.size:
        handles += [Line2D([], [], color=STAR_COLORS[0], label="parent concentration", **star),
                    Patch(facecolor=mcolors.to_rgba(STAR_COLORS[0], 0.25), edgecolor=STAR_COLORS[0],
                          label="predicted coexisting phases")]
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), frameon=False, fontsize=11)

    if tops:
        scale_triangles(fig, tops)
        fig.canvas.draw()
        center_3d(fig, gs, cells3d)
        draw_elbows(fig, pax, guides)
    return fig


# -----------------------------
# CLI
# -----------------------------

def parse_args():
    p = argparse.ArgumentParser(description="Plot a binary or ternary phase diagram from the lower convex hull.")
    p.add_argument("hull_path", type=str,
                   help="Path to the lower convex hull (.npz) written by convex_hull.py")
    p.add_argument("--out", type=str, default="phase_diagram.pdf",
                   help="Path to write the phase diagram (.pdf)")
    p.add_argument("--labels", type=str, nargs="+", default=None,
                   help="Component labels, one per sequence (default c_1, c_2[, c_3])")
    p.add_argument("--parents", type=float, nargs="+", default=[],
                   help="Ternary only: parent concentrations c1 c2 c3 [c1 c2 c3 ...] (chain/nm^3) "
                        "shown in rows B and C")
    p.add_argument("--tie-length", type=float, default=0.010001,
                   help="Ternary only: tie length (chain/nm^3) separating coexisting phases from one-phase cells")
    return p.parse_args()


def main():
    args = parse_args()
    hull = np.load(args.hull_path)
    points, simplices = hull["points"], hull["simplices"]
    n = points.shape[1] - 1
    labels = args.labels if args.labels is not None else [f"$c_{i+1}$" for i in range(n)]

    if n == 2:
        # Same z-scoring as convex_hull.py, so the plane test sees the coordinates the hull was built in
        scaled_points = (points - hull["scaler_mean"]) / hull["scaler_scale"]
        single, ties = classify_binary(points, scaled_points, simplices, hull["equations"])
        print(f"{single.shape[0]} one-phase grid points, {len(ties)} coexistence facets")
        fig = plot_binary(single, ties, labels)
    elif n == 3:
        if len(args.parents) % 3:
            raise SystemExit("--parents takes concentrations in groups of 3")
        tetrahedra, classes = classify_ternary(points[simplices, :3], args.tie_length, float(hull["cstep"]))
        print("tetrahedra with 1/2/3/4 coexisting phases: "
              + " / ".join(str(int((classes == k).sum())) for k in (1, 2, 3, 4)), flush=True)
        fig = plot_ternary(tetrahedra, classes, labels, np.array(args.parents).reshape(-1, 3),
                           args.tie_length)
    else:
        raise SystemExit(f"expected 2 or 3 components, got {n}")

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    fig.savefig(args.out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
