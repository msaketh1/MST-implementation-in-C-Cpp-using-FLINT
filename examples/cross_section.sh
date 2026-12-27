#!/bin/sh
# Differential cross section at M*omega = 1 for spins a = 0.99M and -0.99M,
# computed with the C programs. Run `make -C c` first; needs NumPy and Matplotlib.
set -e
cd "$(dirname "$0")/.."
out=results
for a in 0.99 -0.99; do
  # l = 2..70, w = 1 only, on-axis, 256-bit start precision, 100 accurate bits
  c/build/mst_scan 2 70 1.0 0 0 $a 0 256 100 1 $out
  # 301 angles from 30 to 180 degrees
  c/build/scattering_amplitudes $out/cMST_fg_oa_1_gam_0_lmin_2_lmax_70_wmin_1.0_dw_0_pts_0_spin_$a.txt \
    300 30 180 0 $out
done
name() {
  echo "$out/procw_ths_0.523599_thf_3.141593_in_300_ph_0.000000_cMST_fg_oa_1_gam_0_lmin_2_lmax_70_wmin_1.0_dw_0_pts_0_spin_$1.txt"
}
python3 python/plot_scattering.py angle "a = 0.99M=$(name 0.99)" "a = -0.99M=$(name -0.99)" \
  -w 1 -o $out/cross_section.png
echo "Wrote $out/cross_section.png"
