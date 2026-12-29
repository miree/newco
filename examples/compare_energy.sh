#!/bin/bash
# newco - simulation of nuclear collisions and Coulomb excitation
# Copyright (C) 2024-2026 Michael Reese
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

# Excitation of 80Kr on 197Au at fixed impact parameter as function of the beam energy: compare
#  - the relativistic simulation with the classical ones     (should agree at low energy)
#  - the relativistic simulation with straight line results  (should agree at high energy)
# The matrix elements are small, so that higher order excitation doesn't influence the comparison
cd "$(dirname "$0")/.." && make -s || exit 1

./newco -p 80Kr -t 197Au -b 20 --compare \
	--level 0:0+ --level 0.6166:2+ --level 1.2:1+ \
	--me 0:1:E2:1 --me 0:2:M1:0.1 \
	-E 1 --Emax 10000 --steps 40 > examples/compare_energy.dat || exit 1

cat << EOP | gnuplot
set term pngcairo size 900,1100 font ",11"
set output "examples/compare_energy.png"
set multiplot layout 3,1
set log x
set format x "10^{%L}"
set grid
set xlabel "beam energy [MeV/u]"
set key top center
f = "examples/compare_energy.dat"
set ylabel "ratio to relativistic"
set yrange [0:2]
do for [i=1:2] {
	set title i==1 ? "^{80}Kr on ^{197}Au, b = 20 fm: excitation probability E2, 0^+ to 2^+ (0.6166 MeV)" : "M1, 0^+ to 1^+ (1.2 MeV)"
	c = 17+5*(i-1)
	plot f u 1:(column(c)/column(c+2))   w l lw 2 title "classical", \
	     f u 1:(column(c+1)/column(c+2)) w l lw 2 dt 2 title "classical + magnetic", \
	     f u 1:(column(c+3)/column(c+2)) w l lw 2 title "straight line, numeric", \
	     f u 1:(column(c+4)/column(c+2)) w l lw 2 dt 2 title "straight line, Winther/Alder", \
	     1 w l lc "black" notitle
}
set title "scattering angle (cm system)"
plot f u 1:(\$5/\$11) w l lw 2 title "classical", f u 1:(\$8/\$11) w l lw 2 dt 2 title "classical + magnetic", 1 w l lc "black" notitle
EOP
echo "created examples/compare_energy.dat and examples/compare_energy.png"
