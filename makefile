newco: newco.d gsl_import.c
	dmd -i newco.d 

clean:
	rm -f *.i *.o newco 
