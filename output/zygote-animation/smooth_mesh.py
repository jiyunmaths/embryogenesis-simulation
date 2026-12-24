"""Rounded display surfaces fitted inside the saved convex compartments."""

from functools import lru_cache

import numpy as np
from scipy.spatial import ConvexHull, QhullError
import vtk
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray, vtk_to_numpy


def normalized(values):
    return values / np.linalg.norm(values, axis=-1, keepdims=True)


@lru_cache(maxsize=None)
def directions(level):
    solid = vtk.vtkPlatonicSolidSource()
    solid.SetSolidTypeToIcosahedron()
    subdivide = vtk.vtkLinearSubdivisionFilter()
    subdivide.SetInputConnection(solid.GetOutputPort())
    subdivide.SetNumberOfSubdivisions(level)
    subdivide.Update()
    mesh = subdivide.GetOutput()
    points = normalized(vtk_to_numpy(mesh.GetPoints().GetData()).astype(float))
    faces = vtk_to_numpy(mesh.GetPolys().GetConnectivityArray()).reshape(-1, 3).copy()
    a, b, c = points[faces].transpose(1, 0, 2)
    inward = np.einsum("ij,ij->i", np.cross(b - a, c - a), a) < 0.
    faces[inward] = faces[inward][:, (0, 2, 1)]
    return points, faces


def rounded_surface(vertices, level, shrink=1., order=14):
    """The positive-part p-norm of normalized face distances defines the rounded hull."""
    planes = np.unique(np.round(ConvexHull(vertices).equations, 10), axis=0)
    center = vertices.mean(axis=0)
    normal = planes[:, :3]
    margin = -(planes[:, 3] + normal @ center)
    if np.any(margin <= 0.):
        raise ValueError("Display mesh center must be strictly inside the compartment")
    slopes = normal / margin[:, None]
    rays, faces = directions(level)
    ratio = np.maximum(rays @ slopes.T, 0.)
    peak = ratio.max(axis=1, keepdims=True)
    scaled = ratio / peak
    radial = 1. / (peak[:, 0] * (scaled**order).sum(axis=1)**(1. / order))
    lights = normalized(scaled**(order - 1) @ slopes)
    return center + shrink * radial[:, None] * rays, lights, faces


def rotated_first(faces, pick):
    start = pick.argmax(axis=1)
    return np.take_along_axis(faces, (start[:, None] + np.arange(3)) % 3, axis=1)


def cut_surface(points, normals, faces, direction, depth):
    """Clip the smooth triangles and close the cut with an independently shaded cap."""
    signed = points @ direction - depth
    inside = signed <= 0.
    if inside.all():
        return points, normals, faces
    if not inside.any():
        return None

    def intersection(a, b):
        low, high = np.minimum(a, b), np.maximum(a, b)
        weight = (signed[low] / (signed[low] - signed[high]))[:, None]
        cross = points[low] + weight * (points[high] - points[low])
        shade = normalized(normals[low] + weight * (normals[high] - normals[low]))
        return cross, shade

    masks = inside[faces]
    n_inside = masks.sum(axis=1)
    vertex_blocks, normal_blocks = [points], [normals]
    face_blocks = [faces[n_inside == 3]]
    boundary = []
    offset = len(points)
    for number in (1, 2):
        subset = n_inside == number
        rows = faces[subset]
        if not len(rows):
            continue
        a, b, c = rotated_first(rows, masks[subset] if number == 1 else ~masks[subset]).T
        ab, nb = intersection(a, b)
        ac, nc = intersection(a, c)
        boundary.extend((ab, ac))
        ring = np.arange(offset, offset + 2 * len(rows)).reshape(2, -1)
        ib, ic = ring
        vertex_blocks.extend((ab, ac))
        normal_blocks.extend((nb, nc))
        if number == 1:
            face_blocks.append(np.column_stack((a, ib, ic)))
        else:
            face_blocks.extend((np.column_stack((ib, b, c)), np.column_stack((ib, c, ic))))
        offset += 2 * len(rows)
    if not boundary:
        return None
    rim = np.unique(np.round(np.vstack(boundary), 10), axis=0)
    pivot = np.eye(3)[np.argmin(np.abs(direction))]
    right = normalized(np.cross(direction, pivot))
    up = np.cross(direction, right)
    try:
        index = ConvexHull(np.column_stack((rim @ right, rim @ up))).vertices
    except QhullError:
        if len(rim) >= 3 and np.linalg.matrix_rank(rim - rim[0], tol=1e-8) > 1:
            raise
    else:
        rim = rim[index]
        vertex_blocks.append(rim)
        normal_blocks.append(np.broadcast_to(direction, rim.shape))
        face_blocks.append(np.column_stack((np.full(len(rim) - 2, offset),
                                          np.arange(offset + 1, offset + len(rim) - 1),
                                          np.arange(offset + 2, offset + len(rim)))))
    return np.vstack(vertex_blocks), np.vstack(normal_blocks), np.vstack(face_blocks)


def mesh_data(pieces):
    mesh = vtk.vtkPolyData()
    if not pieces:
        return mesh
    corner, shade, face, color = [], [], [], []
    offset = 0
    for (points, normals, triangles), rgb in pieces:
        corner.append(points)
        shade.append(normals)
        face.append(triangles + offset)
        color.append(np.broadcast_to(rgb, (len(triangles), 3)))
        offset += len(points)
    points = vtk.vtkPoints()
    points.SetData(numpy_to_vtk(np.vstack(corner).astype(np.float32), deep=True))
    mesh.SetPoints(points)
    mesh.GetPointData().SetNormals(numpy_to_vtk(np.vstack(shade).astype(np.float32), deep=True))
    cells = vtk.vtkCellArray()
    triangle_ids = np.vstack(face).astype(np.int64)
    cells.SetData(numpy_to_vtkIdTypeArray(np.arange(0, triangle_ids.size + 1, 3, dtype=np.int64), deep=True),
                  numpy_to_vtkIdTypeArray(triangle_ids.ravel(), deep=True))
    mesh.SetPolys(cells)
    mesh.GetCellData().SetScalars(numpy_to_vtk(np.vstack(color).astype(np.uint8), deep=True))
    return mesh
