newco: *.d gsl_import.c gdc_importc.h
	dmd -O -i newco.d -of=newco

# unit tests, including comparison with analytic results
test: *.d gsl_import.c gdc_importc.h
	dmd -g -unittest -i newco.d -of=newco_test
	./newco_test --DRT-testmode=test-only

clean:
	rm -f *.i *.o newco newco_test
