"""Checks of the vesicle reducer on shapes whose harmonic content is known.

    ~/anaconda3/bin/python -m pytest test_vesicle_reduce.py -q
"""
import numpy as np

import vesicle_reduce as vr
from membrane_fluid_surface import SubdividedSurface


def icosphere(level):
    phi = (1 + 5 ** 0.5) / 2
    p = [(-1, phi, 0), (1, phi, 0), (-1, -phi, 0), (1, -phi, 0), (0, -1, phi), (0, 1, phi),
         (0, -1, -phi), (0, 1, -phi), (phi, 0, -1), (phi, 0, 1), (-phi, 0, -1), (-phi, 0, 1)]
    f = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11), (1, 5, 9), (5, 11, 4), (11, 10, 2),
         (10, 7, 6), (7, 1, 8), (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9), (4, 9, 5),
         (2, 4, 11), (6, 2, 10), (8, 6, 7), (9, 8, 1)]
    p = [np.array(x, float) / np.linalg.norm(x) for x in p]
    for _ in range(level):
        cache, g = {}, []

        def mid(a, b):
            key = (min(a, b), max(a, b))
            if key not in cache:
                v = p[a] + p[b]
                p.append(v / np.linalg.norm(v))
                cache[key] = len(p) - 1
            return cache[key]

        for a, b, c in f:
            ab, bc, ca = mid(a, b), mid(b, c), mid(c, a)
            g += [(a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)]
        f = g
    return np.array(p), np.array(f)


def test_real_harmonics_are_orthonormal():
    unit, faces = icosphere(4)
    w = vr.vertex_solid_angles(unit, faces)
    w *= 4 * np.pi / w.sum()
    Y = vr.real_sph_harm(8, unit)
    gram = Y.T @ (Y * w[:, None])
    assert np.abs(gram - np.eye(gram.shape[0])).max() < 5e-3   # the error of the vertex quadrature
    l, m = vr.mode_table(8)
    assert len(l) == 81 and l[0] == 0 and (l[1:4] == 1).all() and list(m[1:4]) == [-1, 0, 1]


def test_fit_recovers_a_known_shape_about_its_centroid():
    rng = np.random.default_rng(1)
    unit, faces = icosphere(4)
    lmax = 10
    l, _ = vr.mode_table(lmax)
    truth = rng.normal(size=len(l)) * 0.01
    truth[0] = 0.0
    truth[1:4] = 0.0                                   # no l = 1: that is the centre
    r0 = 30.0
    r = r0 * (1 + vr.real_sph_harm(lmax, unit) @ truth)
    offset = np.array([0.7, -0.4, 1.1])
    points = unit * r[:, None] + offset
    _, _, centroid = vr.area_volume_centroid(points, faces)
    coeff = vr.fit_shape(points, faces, lmax, centroid)
    u = coeff / (coeff[0] / np.sqrt(4 * np.pi))
    # The centroid is the centre to second order in the amplitudes: sum u^2 = 0.012 here, so it
    # sits within 0.012 R of it, and the l = 1 terms it leaves are that small too.
    assert np.abs(centroid - offset).max() < 0.02
    assert abs(coeff[0] / np.sqrt(4 * np.pi) - r0) < 1e-2
    assert np.abs(u[1:4]).max() < 1e-3
    assert np.abs(u[4:] - truth[4:]).max() < 3e-4


def test_limit_surface_of_the_generated_sphere_is_a_sphere():
    # the control net SLIMED generates for rSphere = 30, lFace = 5 would be read back at 30 nm
    unit, faces = icosphere(3)
    surface = SubdividedSurface(faces, len(unit), levels=1)
    points = surface.limit_points(unit * 30.0)
    area, volume, centroid = vr.area_volume_centroid(points, surface.faces)
    coeff = vr.fit_shape(points, surface.faces, 12, centroid)
    r0 = coeff[0] / np.sqrt(4 * np.pi)
    u = coeff / r0
    l, _ = vr.mode_table(12)
    assert 29.0 < r0 < 30.0
    assert np.abs(u[l >= 1]).max() < 2e-3              # only the icosahedral l = 6, 10, 12 survive, weakly
    assert abs(volume - 4 / 3 * np.pi * r0 ** 3) / volume < 5e-3
