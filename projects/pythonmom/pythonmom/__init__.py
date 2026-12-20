"""Planar PEC EFIE with peak exp(+jwt) phasors and SI units."""
from dataclasses import dataclass
import numpy as np

__version__ = "0.1.0"
C0 = 299792458.
ETA = 376.730313668
PI = np.pi


@dataclass(frozen=True)
class Mesh:
    triangles: np.ndarray
    support: np.ndarray
    free: np.ndarray
    lengths: np.ndarray
    edges: np.ndarray


def mesh(vertices, triangles):
    """Build full RWGs on interior edges of a conforming xy triangulation."""
    v = np.asarray(vertices, float)
    t = np.asarray(triangles)
    if v.ndim != 2 or v.shape[1] != 2 or not np.isfinite(v).all():
        raise ValueError("vertices must be finite xy pairs")
    if (t.ndim != 2 or t.shape[1] != 3 or not t.size or t.dtype.kind not in 'iu'
            or t.min() < 0 or t.max() >= len(v)):
        raise ValueError("invalid zero-based triangle indices")
    tri = v[t]
    p, q = (tri[:, 1:] - tri[:, :1]).transpose(1, 0, 2)
    if np.any(p[:, 0]*q[:, 1] <= p[:, 1]*q[:, 0]):
        raise ValueError("triangles must be nondegenerate and counterclockwise")
    seen = {}
    for i, face in enumerate(t):
        for j in range(3):
            a, b = face[j-2], face[j-1]
            edge = tuple(sorted((a, b)))
            sides = seen.setdefault(edge, [])
            if sides and (len(sides) > 1 or sides[0][2] == a):
                raise ValueError("nonmanifold or inconsistent edge")
            sides.append((i, face[j], a))
    internal = [e for e in seen if len(seen[e]) == 2]
    if not internal:
        raise ValueError("no interior edges")
    support, free, _ = np.array([seen[e] for e in internal]).T.swapaxes(1, 2)
    edges = v[internal]
    return Mesh(tri, support, v[free], np.linalg.norm(edges[:, 1]-edges[:, 0], axis=1), edges)


def dipole(wavelength, panels=5):
    """Half-wave strip, width lambda/100, with one centre diagonal feed."""
    if not np.isfinite(wavelength) or wavelength <= 0 or not 1 <= panels < 50:
        raise ValueError("positive wavelength and 1..49 panels per arm required")
    a = 0.005
    x = np.arange(1, panels) * (0.25 / panels)
    top = np.r_[-.25, -x[::-1], -a, a, x, .25]
    bottom = np.r_[-.25, -x[::-1]-a, -a, a, x+a, .25]
    v = [(u, y) for pair in zip(bottom, top) for u, y in zip(pair, (-a, a))]
    faces = []
    for i in range(0, len(v)-2, 2):
        faces.extend([(i, i+2, i+1), (i+1, i+2, i+3)])
    m = mesh(np.asarray(v)*wavelength, faces)
    return m, int(np.argmin(np.linalg.norm(m.edges.mean(1), axis=1)))


def quadrature():
    """Degree-five symmetric triangle cubature. Weights sum to one."""
    s = np.sqrt(15)
    pts, w = [[1/3]*3], [.225]
    for sign in (-1, 1):
        a = (6+sign*s)/21
        pts.extend(np.roll([1-2*a, a, a], i) for i in range(3))
        w.extend([(155+sign*s)/1200]*3)
    return np.array(pts), np.array(w)


def _dot(a, b):
    return np.sum(a*b, axis=-1)


def _cpu(t, f, points, weights, k):
    """Integrate pairs of half RWGs. Batch observation sides to cap temporaries."""
    result = np.empty((len(t), len(t)), complex)
    for start in range(0, len(t), 24):
        sl = slice(start, start+24)
        o = points[sl, None]
        u = o - f[sl, None, None]
        v = o - f[None, :, None]
        # Source integrals of 1/R and R and their first moments by edge sums.
        x, y = (t[:, 1:] - t[:, :1]).transpose(1, 0, 2)
        area2 = x[:, 0]*y[:, 1]-x[:, 1]*y[:, 0]
        static = 0
        base = _dot(u, v) - 4/k**2
        for i in range(3):
            a, b = t[:, i-1], t[:, i]
            edge = b-a
            tangent = (edge/np.linalg.norm(edge, axis=1)[:, None])[:, None]
            normal = tangent[..., ::-1] * [1, -1]
            p, q = a[:, None]-o, b[:, None]-o
            h = _dot(p, normal)
            lo, hi = _dot(p, tangent), _dot(q, tangent)
            # h=0 contributes only the continuous limits of the line moments.
            d = np.where(h == 0, 1, abs(h))
            log = np.arcsinh(hi/d) - np.arcsinh(lo/d)
            ra, rb = np.hypot(lo, h), np.hypot(hi, h)
            r1 = (hi*rb-lo*ra+h*h*log)/2
            r3 = (hi*rb**3-lo*ra**3+3*h*h*r1)/4
            static += base*h*(log-k*k*r1/6) + _dot(u, normal)*(r1-k*k*r3/6)
        total = 2*static/area2[:, None]
        for j, w in enumerate(weights):
            delta = points[None, :, j:j+1] - o
            r = np.sqrt(_dot(delta, delta))
            rem = np.expm1(-1j*k*r)/np.where(r == 0, 1, r) + k*k*r/2
            total = total + w*(base+_dot(u, delta))*np.where(r == 0, -1j*k, rem)
        result[sl] = total @ weights
    return result


def assemble(m, frequency, backend=None):
    """Dense Galerkin impedance in ohm m^2. None uses the NumPy reference."""
    if not np.isfinite(frequency) or frequency <= 0:
        raise ValueError("positive frequency required")
    k = 2*PI*frequency/C0
    bary, w = quadrature()
    t = m.triangles[m.support.ravel()]
    f = m.free.reshape(-1, 2)
    half = (_cpu if backend is None else backend)(t, f, bary @ t, w, k)
    # Combine the two signed supports with RWG area factors cancelled.
    z = half[::2, ::2]-half[1::2, ::2]-half[::2, 1::2]+half[1::2, 1::2]
    return 1j*k*ETA/(16*PI)*np.outer(m.lengths, m.lengths)*z


def solve(m, z, feed, voltage=1.):
    """Return RWG coefficients [A/m] and centre-gap input impedance [ohm]."""
    if not 0 <= feed < len(m.edges) or not np.isfinite(voltage) or voltage == 0:
        raise ValueError("invalid feed or drive")
    b = np.zeros(len(m.edges), complex)
    b[feed] = voltage*m.lengths[feed]
    current = np.linalg.solve(z, b)
    return current, voltage/(m.lengths[feed]*current[feed])


def far_field(m, current, frequency, directions):
    """Vector r exp(jkr) E [V] at a batch of xyz unit directions."""
    d = np.asarray(directions, float)
    if d.ndim != 2 or d.shape[1] != 3 or not np.allclose(_dot(d, d), 1):
        raise ValueError("expected unit xyz directions")
    k = 2*PI*frequency/C0
    bary, w = quadrature()
    p = bary @ m.triangles[m.support]
    j = (p-m.free[:, :, None])*w[:, None]

    j = j * (current*m.lengths)[:, None, None, None]*np.array([.5, -.5])[:, None, None]
    ft = np.exp(1j*k*(d[:, :2] @ p.reshape(-1, 2).T)) @ j.reshape(-1, 2)
    ft = np.pad(ft, ((0, 0), (0, 1)))
    return -1j*k*ETA/(4*PI)*(ft - d*_dot(d, ft)[:, None])
