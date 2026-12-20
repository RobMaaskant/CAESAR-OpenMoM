"""Double-precision OpenCL assembly. GPU selection is explicit and fail-closed."""
import numpy as np


class OpenCL:
    """Reusable context for a GPU with cl_khr_fp64."""

    def __init__(self, index=0):
        import pyopencl as cl
        devices = [d for p in cl.get_platforms() for d in p.get_devices()
                   if d.type & cl.device_type.GPU and 'cl_khr_fp64' in d.extensions.split()]
        if not 0 <= index < len(devices):
            raise RuntimeError("No matching OpenCL GPU with cl_khr_fp64")
        self.device = devices[index]
        self.context = cl.Context([self.device])
        self.queue = cl.CommandQueue(self.context)
        self.kernel = cl.Program(self.context, SOURCE).build().pairs

    def __call__(self, t, f, points, weights, k):
        import pyopencl as cl
        flags = cl.mem_flags
        inputs = [cl.Buffer(self.context, flags.READ_ONLY | flags.COPY_HOST_PTR,
                            hostbuf=np.ascontiguousarray(a, dtype=np.float64))
                  for a in (t, f, points, weights)]
        out = np.empty((len(t), len(t)), np.complex128)
        buf = cl.Buffer(self.context, flags.WRITE_ONLY, out.nbytes)
        self.kernel(self.queue, out.shape, None, *inputs, np.float64(k),
                    np.int32(len(weights)), buf)
        cl.enqueue_copy(self.queue, out, buf, is_blocking=True)
        return out


SOURCE = r"""
#pragma OPENCL EXTENSION cl_khr_fp64 : enable
// One work item per ordered pair of half RWGs. No symmetry enforcement.
__kernel void pairs(__global const double2 *tri, __global const double2 *free_pt,
                    __global const double2 *p, __global const double *w,
                    double k, int nq, __global double2 *out) {
    size_t i = get_global_id(0), j = get_global_id(1);
    __global const double2 *s = tri + 3*j;
    double2 a = s[1]-s[0], b = s[2]-s[0];
    double area2 = a.x*b.y - a.y*b.x;
    double2 sum = 0;
    for (int l=0; l<nq; ++l) {
        double2 o = p[nq*i+l], u = o-free_pt[i];
        double base = dot(u, o-free_pt[j])-4/(k*k);
        double singular = 0;
        for (int e=0; e<3; ++e) {
            double2 x = s[e]-o, y = s[(e+1)%3]-o;
            double2 tangent = normalize(s[(e+1)%3]-s[e]);
            double2 normal = (double2)(tangent.y,-tangent.x);
            double h = dot(x,normal), lo = dot(x,tangent), hi = dot(y,tangent);
            double ra = length(x), rb = length(y);
            double d = h == 0 ? 1 : fabs(h);
            double r_inv = asinh(hi/d)-asinh(lo/d);
            double r1 = (hi*rb-lo*ra+h*h*r_inv)/2;
            double r3 = (hi*rb*rb*rb-lo*ra*ra*ra+3*h*h*r1)/4;
            singular += base*h*(r_inv-k*k*r1/6) + dot(u,normal)*(r1-k*k*r3/6);
        }
        double2 v = (double2)(2*singular/area2, 0);
        for (int m=0; m<nq; ++m) {
            double2 delta = p[nq*j+m]-o;
            double r = length(delta);
            double sh = sin(k*r/2);
            double2 residual = r == 0 ? (double2)(0,-k)
                : (double2)(-2*sh*sh/r+k*k*r/2,-sin(k*r)/r);
            v += w[m]*(base+dot(u,delta))*residual;
        }
        sum += w[l]*v;
    }
    out[i*get_global_size(1)+j] = sum;
}
"""
