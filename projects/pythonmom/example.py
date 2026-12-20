"""One GHz free-space strip dipole. Run with --gpu to compare both paths."""
import argparse
import json
from pathlib import Path
import platform
from time import perf_counter
import numpy as np
from pythonmom import __version__, C0, ETA, assemble, dipole, far_field, solve

FREQ = 1e9


def run(m, port, gpu=None):
    timings = []
    for _ in range(6):
        start = perf_counter()
        z = assemble(m, FREQ, gpu)
        timings.append(1000*(perf_counter()-start))
    current, zin = solve(m, z, port)
    b = np.zeros(len(current))
    b[port] = m.lengths[port]
    pin = .5*(1/zin).real
    phi = np.deg2rad(np.arange(361))
    directions = np.column_stack((np.cos(phi), np.sin(phi), 0*phi))
    field = far_field(m, current, FREQ, directions)
    gain = 10*np.log10(4*np.pi*np.linalg.norm(field, axis=1)**2/(2*ETA*pin))
    # Independent angular integration using uniform azimuth and Gauss in cos(theta).
    u, weights = np.polynomial.legendre.leggauss(16)
    az, u = np.meshgrid(np.arange(36)*np.pi/18, u)
    radial = np.sqrt(1-u*u)
    dirs = np.stack((radial*np.cos(az), radial*np.sin(az), u), axis=-1)
    sphere = far_field(m, current, FREQ, dirs.reshape(-1, 3))
    density = np.sum(abs(sphere)**2, axis=1)/(2*ETA)
    prad = 2*np.pi*(weights @ density.reshape(-1, 36).mean(1))
    result = dict(ohm=[zin.real, zin.imag], gain_dBi=max(gain),
                  residual=np.linalg.norm(z@current-b)/np.linalg.norm(b),
                  assembly_ms=np.median(timings[1:]), radiation_ratio=prad/pin,
                  impedance_error_ohm=abs(zin-(89.32572+41.14850j)),
                  gain_error_dB=abs(max(gain)-2.184))
    return result, z, current, gain


def sweep(engine=None):
    """Fixed physical mesh throughout the 800–1200 MHz sweep."""
    m, port = dipole(C0/FREQ)
    output = []
    for frequency in np.linspace(.8e9, 1.2e9, 33):
        _, zin = solve(m, assemble(m, frequency, engine), port)
        output.append(dict(GHz=frequency/1e9, R=zin.real, X=zin.imag))
    return output


def report(use_gpu):
    m, port = dipole(C0/FREQ)
    cpu, z, current, gain = run(m, port)
    limits = dict(impedance_ohm=.5, gain_dB=.01, residual=1e-10,
                  radiation_balance=.005, matrix=1e-10, current=1e-9)
    checks = {}
    result = dict(version=__version__, python=platform.python_version(), numpy=np.__version__,
                  frequency_Hz=FREQ, triangles=len(m.triangles), rwgs=len(m.edges),
                  tolerances=limits, cpu=cpu, checks=checks)
    engine = None
    if use_gpu:
        import pyopencl
        from pythonmom.gpu import OpenCL
        engine = OpenCL()
        gpu, zg, ig, gain = run(m, port, engine)
        result.update(gpu=gpu, pyopencl=pyopencl.VERSION_TEXT, device=engine.device.name,
                      driver=engine.device.driver_version,
                      relative_matrix_error=np.linalg.norm(zg-z)/np.linalg.norm(z),
                      relative_current_error=np.linalg.norm(ig-current)/np.linalg.norm(current),
                      assembly_speedup=cpu['assembly_ms']/gpu['assembly_ms'])
        for key in ('matrix', 'current'):
            checks[key] = bool(result['relative_'+key+'_error'] < limits[key])
    for name in ('cpu', 'gpu'):
        if name in result:
            r = result[name]
            checks[name+'_impedance'] = bool(r['impedance_error_ohm'] < limits['impedance_ohm'])
            checks[name+'_gain'] = bool(r['gain_error_dB'] < limits['gain_dB'])
            checks[name+'_residual'] = bool(r['residual'] < limits['residual'])
            checks[name+'_balance'] = bool(abs(r['radiation_ratio']-1) < limits['radiation_balance'])
    result['sweep'] = sweep(engine)
    result['samples'] = [dict(phi_deg=i, gain_dBi=gain[i]) for i in range(0, 361, 5)]
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--gpu', action='store_true')
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    data = report(args.gpu)
    if args.out:
        args.out.write_text(json.dumps(data, allow_nan=False, indent=2)+'\n', encoding='utf8')
    print(json.dumps({k: v for k, v in data.items() if k != 'samples'}, indent=2))
    if not all(data['checks'].values()):
        raise SystemExit('Validation failed')
