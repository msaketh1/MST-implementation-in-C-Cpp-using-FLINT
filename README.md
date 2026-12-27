# MST implementation in C/C++ using FLINT

The Mano–Suzuki–Takasugi (MST) method for perturbations of Kerr black holes, in **C** and
C++, using the arbitrary-precision ball arithmetic of [FLINT](https://flintlib.org).

For a gravitational wave of frequency ω scattering off a black hole of spin *a*, the code
computes, mode by mode,

- the spin-weighted spheroidal eigenvalue λ,
- the renormalised angular momentum ν,
- the ratio of reflected to incident amplitude B<sub>ref</sub>/B<sub>inc</sub> of the
  Teukolsky equation,

and from these the scattering phases, the absorption cross section and the scattering
amplitudes *f*(θ) and *g*(θ).

It is a port of parts of the [Black Hole Perturbation Toolkit](https://bhptoolkit.org)
(BHPT), which is written in Mathematica. Both versions were used for
[Saketh, Ghosh & Mishra, *Strong-field gravitational-wave lensing in the Kerr background*,
Phys. Rev. D 113, 084056 (2026)](https://doi.org/10.1103/9bxg-sqn5)
([arXiv:2511.23110](https://arxiv.org/abs/2511.23110)).

- The **C version** calls FLINT/Arb directly and is the faster of the two.
- The **C++ version** makes full use of the language's object-oriented features: classes with
  overloaded operators manage the FLINT types, so the code reads like the formulae.

![Differential cross section for a = 0.99M and -0.99M](docs/cross_section.png)

*Differential cross section for on-axis incidence at Mω = 1, computed with the C programs:
`examples/cross_section.sh`.*

## C library

Needs [FLINT](https://flintlib.org) ≥ 3.0 (which includes Arb) and LAPACKE. On Ubuntu 24.04:
`apt install libflint-dev liblapacke-dev`.

```bash
make -C c all test
```

One mode, given as `l m w dw k a precision target-precision` for the frequency `w + k*dw`:

```console
$ c/build/mst_point 2 2 0.1 0 0 0.5 128 64
s=-2 l=2 m=2 w=0.1+0*0 a=0.5 (working precision 128 bits)
lambda    = [3.66732071384683668856 +/- 1.16e-21]
nu        = [1.98000073211971788833 +/- 2.82e-21]
Bref/Binc = [-5.48897986447852924886e-5 +/- 8.22e-27] + [4.53176226260751743882e-5 +/- 7.67e-27]*I
```

Each number carries an error bound. If the result is less accurate than the target, the
program starts again with a higher working precision.

A frequency grid, then *f* and *g* at angles between 30° and 180°:

```bash
c/build/mst_scan 2 70 0.1 0.1 10 0.8 0 256 100 1 results
c/build/scattering_amplitudes results/cMST_fg_oa_1_gam_0_lmin_2_lmax_70_wmin_0.1_dw_0.1_pts_10_spin_0.8.txt 150 30 180 0 results
```

Each program prints its arguments when run without any, and `c/include/mst.h` documents the
library.

| Source file | Contents | Counterpart in the BHPT |
|---|---|---|
| `spheroidal.c` | λ from a spherical expansion (LAPACK), refined with Leaver's continued fraction | `SWSHEigenvalueSpectral`, `SWSHEigenvalueLeaver` (SpinWeightedSpheroidalHarmonics) |
| `monodromy.c` | ν from the monodromy of the confluent Heun equation | `νRCHMonodromy` (Teukolsky) |
| `coefficients.c` | MST series coefficients | `α`, `β`, `γ`, `fn` in `MST.m` (Teukolsky) |
| `amplitudes.c` | B<sub>ref</sub>/B<sub>inc</sub>, adaptive precision | `Amplitudes` in `MST.m` (Teukolsky) |
| `harmonics.c` | <sub>s</sub>Y<sub>lm</sub>; Teukolsky–Starobinsky constant | `SpinWeightedSphericalHarmonicY`; the constant is not from the BHPT |
| `continued_fraction.c` | modified Lentz algorithm, secant method | replaces `CF` and `FindRoot` |
| `series_reduction.c` | resummation of the partial-wave series | not from the BHPT |

The BHPT does much more than this: radial functions, sources, fluxes and other methods are
not ported.

## C++ version

Needs FLINT ≥ 3.0, Eigen 3 and a C++20 compiler. `Arb`, `Acb` and `Int` in `cpp/include`
wrap the FLINT types in classes with overloaded operators, so that `mst.hpp` reads like the
formulae.

```bash
make -C cpp
cpp/build/mst_scan 0 2 70 0.1 1.1 11 0.8 results
cpp/build/scattering_amplitudes 0 0.523599 0 results/0_pfMST_oa_Brat_s-2_froml2_tol70_freq_0.1_to_1.1_npoints_11_spin_0.8_arb.txt results
```

It covers on-axis incidence (*m* = 2) and also writes the Cesàro sums that the paper
compares with the series reduction.

## Python scripts

- `plot_scattering.py` plots cross sections and compares series reduction with Cesàro sums.
- `lensed_waveform.py` adds the scattered wave to the direct wave of a binary near the black
  hole and computes the mismatch with PyCBC.
- `mst_io.py` reads the tables of both versions.

```bash
pip install -r python/requirements.txt
python python/plot_scattering.py --help
```

## Checks

- `make -C c test` compares λ, ν and B<sub>ref</sub>/B<sub>inc</sub> with values computed by
  the BHPT in Mathematica (*l* = 50, Mω = 14.1, *a* = 0, and one eigenvalue at spheroidicity
  1.2345), to about 1 part in 10<sup>14</sup>. It also checks energy conservation at spins
  0, 0.8, −0.99 and 0.999.
- For *l* = 2–70, *m* = 2, *a* = 0.8 and −0.99, and four frequencies from Mω = 0.2 to 2, the C
  and C++ versions agree on λ, ν and B<sub>ref</sub>/B<sub>inc</sub> to better than
  2 × 10<sup>−15</sup> (C at 256 bits with a target of 100). With *a* = 0 as well, the
  differential cross sections at θ = 1 and 2.5 rad agree to better than 0.1%; most of the
  difference comes from how the two versions cut off the sums over *l*.
- Speed: for *l* = 2–70, *m* = 2 and nine frequencies from Mω = 0.2 to 1.8, at a target
  accuracy of about 10<sup>−15</sup>, `mst_scan` in C took 10 s at *a* = 0.8 and 8 s at
  *a* = −0.99, on one core of a laptop; the C++ version took 22 s and 37 s.
- Backscattering against [Dolan (2008)](https://arxiv.org/abs/0801.3805): for *a* = 0.999 at
  Mω = 0.945, |*g*(π)|² = 34.8 (Dolan: about 35); for *a* = 0 at Mω = 0.3, 1.205 (about 1.2);
  for *a* = ±0.8 at Mω = 0.01, 1.0326 and 0.9686 (long-wavelength limit 1 + 4*a*ω: 1.032 and
  0.968).

## Limitations

- The programs are for *s* = −2. The library functions take *s*, but only the eigenvalue has
  been tested for another value.
- *f* and *g* are available on-axis only. `mst_scan` can write modes for other angles of
  incidence, but `scattering_amplitudes` does not sum them.
- The C `scattering_amplitudes` evaluates harmonics at the target precision given to
  `mst_scan`. With *l* up to 70, use 100 bits.

## Credits

- **[Black Hole Perturbation Toolkit](https://bhptoolkit.org)**: the basis of this code. The
  algorithms follow its [Teukolsky](https://github.com/BlackHolePerturbationToolkit/Teukolsky)
  and [SpinWeightedSpheroidalHarmonics](https://github.com/BlackHolePerturbationToolkit/SpinWeightedSpheroidalHarmonics)
  packages. This work makes use of the Black Hole Perturbation Toolkit.
- **M. V. S. Saketh**: C and C++ code.
- **Rajes Ghosh** and **Anuj Mishra**, co-authors of the paper: the Python analysis, with
  M. V. S. Saketh. Anuj Mishra also adapted the two C++ programs for batch runs.
- **[FLINT](https://flintlib.org)**, which includes Arb: all arbitrary-precision arithmetic.
- [LAPACK](https://www.netlib.org/lapack/),
  [Eigen](https://eigen.tuxfamily.org) and [PyCBC](https://pycbc.org).
- Claude (Anthropic) was used to clean up the git repository and to make the commits.

The method is due to S. Mano, H. Suzuki and E. Takasugi
([1996](https://doi.org/10.1143/PTP.96.549)) and S. Mano and E. Takasugi
([1997](https://doi.org/10.1143/PTP.97.213)); see the review by
[M. Sasaki and H. Tagoshi](https://doi.org/10.12942/lrr-2003-6).

## Citing

If you use this code, please cite the paper and the packages it builds on:

- M. V. S. Saketh, R. Ghosh and A. Mishra, *Strong-field gravitational-wave lensing in the Kerr
  background*, [Phys. Rev. D 113, 084056 (2026)](https://doi.org/10.1103/9bxg-sqn5).
- Black Hole Perturbation Toolkit, [bhptoolkit.org](https://bhptoolkit.org).
- The FLINT team, *FLINT: Fast Library for Number Theory*, [flintlib.org](https://flintlib.org).
- F. Johansson, *Arb: efficient arbitrary-precision midpoint-radius interval arithmetic*,
  [IEEE Transactions on Computers 66, 1281 (2017)](https://doi.org/10.1109/TC.2017.2690633).

The definitions of *f* and *g* and the series reduction follow S. R. Dolan, *Scattering and
absorption of gravitational plane waves by rotating black holes*,
[Class. Quantum Grav. 25, 235002 (2008)](https://doi.org/10.1088/0264-9381/25/23/235002).

## Licence

MIT, as for the BHPT packages it derives from. See [LICENSE](LICENSE).
