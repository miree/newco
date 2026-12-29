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

newco: *.d gsl_import.c gdc_importc.h
	dmd -O -i newco.d -of=newco

# unit tests, including comparison with analytic results
test: *.d gsl_import.c gdc_importc.h
	dmd -g -unittest -i newco.d -of=newco_test
	./newco_test --DRT-testmode=test-only

clean:
	rm -f *.i *.o newco newco_test
