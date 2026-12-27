"""Waveform of a binary lensed by a nearby Kerr black hole, and its mismatch.

The observer sees the direct wave plus the wave scattered by the lens. For on-axis
incidence the scattered polarisations are (f + g) h_+ and (f - g) h_x, with f and g
the scattering amplitudes at the observer's angle. Written with Rajes Ghosh and Anuj
Mishra for Phys. Rev. D 113, 084056 (2026). Needs PyCBC (and LALSuite) for the
waveforms and the match; `scattered_waveform` itself needs only NumPy and SciPy.
"""
import argparse

import numpy as np
from scipy.interpolate import interp1d

from mst_io import read_cpp

G_SI = 6.67430e-11         # m^3 kg^-1 s^-2
C_SI = 2.99792458e8        # m/s
MSUN_SI = 1.9885e30        # kg
MPC_SI = 3.086e22          # m


def scattered_waveform(freqs, hp, hc, amp, theta, lens_mass=100.0, r_sl=100.0, d_so=402.60244):
    """Scattered h_+ and h_x at the observer.

    freqs: frequencies in Hz; hp, hc: waveform at the lens, a distance r_sl from the source;
    amp: Amplitudes at angle theta; lens_mass in solar masses; r_sl in units of
    G M_lens/c^2; d_so: observer-source distance in Mpc. The scattered wave is set to zero
    outside the frequency range of the table.
    """
    gm = G_SI * lens_mass * MSUN_SI
    half_rs = gm / C_SI**2                                  # half the Schwarzschild radius (m)
    f_hz = amp.w / (2 * np.pi * gm / C_SI**3)               # dimensionless w to Hz
    kw = dict(kind="cubic", bounds_error=False, fill_value=0.0)
    f = interp1d(f_hz, amp.f, **kw)(freqs)
    g = interp1d(f_hz, amp.g, **kw)(freqs)
    path = r_sl * half_rs * (1 - np.cos(theta))             # extra path length (m)
    factor = np.exp(2j * np.pi * freqs * path / C_SI) / (d_so * MPC_SI / half_rs)
    return (f + g) * hp * factor, (f - g) * hc * factor


def mismatch(amp, theta, mass1=36.899196999999994, mass2=32.841122, lens_mass=100.0, r_sl=100.0,
             d_so=402.60244, f_low=20.0, f_max=625.0, delta_f=0.25, asd_file=None):
    """1 - match between the observed (direct + scattered) and the direct wave.

    The defaults are a GW150914-like source. asd_file: two columns, frequency and
    amplitude spectral density; a flat spectrum is used without it.
    """
    from pycbc import psd as pypsd
    from pycbc import waveform
    from pycbc.filter import match
    from pycbc.types import FrequencySeries

    args = dict(approximant="IMRPhenomD", mass1=mass1, mass2=mass2, f_lower=f_low, delta_f=delta_f)
    d_sl = r_sl * G_SI * lens_mass * MSUN_SI / C_SI**2 / MPC_SI
    # wave at the lens (source seen at inclination pi) and direct wave at the observer
    hp, hc = waveform.get_fd_waveform(distance=d_sl, inclination=np.pi, f_final=f_max, **args)
    hp_dir, hc_dir = waveform.get_fd_waveform(distance=d_so, inclination=np.pi - theta, **args)
    sp, sc = scattered_waveform(np.array(hp.sample_frequencies), hp.numpy(), hc.numpy(), amp,
                                theta, lens_mass, r_sl, d_so)
    psd = None
    if asd_file is not None:
        freq, asd = np.loadtxt(asd_file, unpack=True)
        psd = pypsd.read.from_numpy_arrays(freq, asd**2, len(hp_dir), delta_f, f_low)
    result = []
    for direct, scattered in ((hp_dir, sp), (hc_dir, sc)):
        total = FrequencySeries(direct.numpy() + scattered, delta_f=direct.delta_f,
                                epoch=direct.epoch)
        result.append(1 - match(total, direct, psd=psd, low_frequency_cutoff=f_low,
                                high_frequency_cutoff=f_max)[0])
    return tuple(result)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("table", help="table of the C++ scattering_amplitudes at angle theta")
    p.add_argument("theta", type=float, help="scattering angle in radians")
    p.add_argument("--asd", help="detector amplitude spectral density (two columns)")
    args = p.parse_args()
    mp, mc = mismatch(read_cpp(args.table), args.theta, asd_file=args.asd)
    print(f"mismatch: plus {mp:.6f}, cross {mc:.6f}")


if __name__ == "__main__":
    main()
