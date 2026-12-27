"""Readers for the tables written by the C and C++ programs.

Based on the analysis notebooks written with Rajes Ghosh and Anuj Mishra for
Saketh, Ghosh & Mishra, Phys. Rev. D 113, 084056 (2026).
"""
from collections import namedtuple

import numpy as np

# w: frequency; absorption: cross section over pi M^2; f, g: scattering amplitudes
# (f after series reduction); f_plain: f without it; f_cesaro2/5: Cesaro-summed f
Amplitudes = namedtuple("Amplitudes", "w absorption f g f_plain f_cesaro2 f_cesaro5")


def parse_complex(x):
    """Convert the C++ output format re+I*im to a complex number."""
    return complex(x.replace("+I*-", "-").replace("I*", "") + "j")


def read_cpp(path):
    """Read a table of the C++ scattering_amplitudes and sum it over l."""
    with open(path) as fh:
        rows = [[parse_complex(x) if "I" in x else complex(x) for x in line.split()]
                for line in fh if line.strip()]
    data = np.array(rows, dtype=np.complex128)
    w = np.unique(data[:, 0].real)
    n_l = np.unique(data[:, 1].real).size
    # rows of one frequency are contiguous: (frequency, l, column)
    total = np.array([data[data[:, 0].real == wi] for wi in w]).sum(axis=1)
    # the Cesaro sums are already summed over l and repeated on every line
    return Amplitudes(w, total[:, 6].real / np.pi, total[:, 12], total[:, 11], total[:, 10],
                      total[:, 13] / n_l, total[:, 14] / n_l)


def read_c(path):
    """Read a procw_* table of the C scattering_amplitudes.

    Returns theta, w and the arrays f and g with shape (theta, w).
    """
    data = np.loadtxt(path)
    theta, w = np.unique(data[:, 0]), np.unique(data[:, 1])
    data = data[np.lexsort((data[:, 1], data[:, 0]))].reshape(theta.size, w.size, 6)
    return theta, w, data[..., 2] + 1j * data[..., 3], data[..., 4] + 1j * data[..., 5]
