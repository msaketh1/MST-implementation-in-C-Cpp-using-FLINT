"""Plots of the scattering of gravitational waves by a Kerr black hole (on-axis incidence).

  angle      differential cross section against angle, from C tables (procw_*)
  frequency  absorption and differential cross section against frequency, from C++ tables
  cesaro     |f| from series reduction and from Cesaro summation, from C++ tables

Files are given as label=path, e.g. "a = 0.99M=results/procw_...txt" (the path is what
follows the last "="). Written with Rajes Ghosh and Anuj Mishra.
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from mst_io import read_c, read_cpp

STYLES = ["-", "--", "-.", ":"]


def plot_angle(files, w0):
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for k, (label, path) in enumerate(files):
        theta, w, f, g = read_c(path)
        i = np.argmin(abs(w - w0))
        ax.plot(np.degrees(theta), abs(f[:, i])**2 + abs(g[:, i])**2,
                STYLES[k % 4], lw=2, label=label)
    ax.set(xlabel=r"$\theta$ (degrees)", ylabel=r"$M^{-2}\,d\sigma/d\Omega$",
           title=rf"$M\omega = {w[i]:g}$")
    ax.set_yscale("log")
    ax.grid(ls="dotted")
    ax.legend()
    return fig


def plot_frequency(files):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.5))
    for k, (label, path) in enumerate(files):
        d = read_cpp(path)
        ax1.plot(d.w, d.absorption, STYLES[k % 4], lw=2, label=label)
        ax2.plot(d.w, abs(d.f)**2 + abs(d.g)**2, STYLES[k % 4], lw=2, label=label)
    ax1.set(xlabel=r"$M\omega$", ylabel=r"$\sigma_a/\pi M^2$")
    ax2.set(xlabel=r"$M\omega$", ylabel=r"$M^{-2}\,d\sigma/d\Omega$")
    for ax in (ax1, ax2):
        ax.grid(ls="dotted")
    ax1.legend()
    return fig


def plot_cesaro(files):
    fig, axes = plt.subplots(1, len(files), figsize=(6 * len(files), 4.5), sharey=True,
                             squeeze=False)
    for ax, (label, path) in zip(axes[0], files):
        d = read_cpp(path)
        ax.loglog(d.w, abs(d.f), color="black", lw=2, label="Series reduction (k=2)")
        ax.loglog(d.w, abs(d.f_cesaro2), color="blue", lw=2, label=r"Cesàro ($\alpha=2$)")
        ax.loglog(d.w, abs(d.f_cesaro5), color="red", lw=2, label=r"Cesàro ($\alpha=5$)")
        ax.set(xlabel=r"$M\omega$", title=label)
        ax.grid(ls="dotted", which="both")
    axes[0][0].set_ylabel(r"$|f|/M$")
    axes[0][0].legend()
    return fig


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("plot", choices=["angle", "frequency", "cesaro"])
    p.add_argument("files", nargs="+", metavar="label=path")
    p.add_argument("-w", type=float, default=1.0, help="frequency for 'angle' (default 1)")
    p.add_argument("-o", default="scattering.png", help="output image")
    args = p.parse_args()
    files = [tuple(x.rsplit("=", 1)) if "=" in x else (x, x) for x in args.files]
    fig = {"angle": lambda: plot_angle(files, args.w),
           "frequency": lambda: plot_frequency(files),
           "cesaro": lambda: plot_cesaro(files)}[args.plot]()
    fig.tight_layout()
    fig.savefig(args.o, dpi=200)


if __name__ == "__main__":
    main()
