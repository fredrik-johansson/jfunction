# Coefficients of the j-function.  Needs FLINT 3.x (with arb); jcoeff uses
# the mp_real and dfloat modules of the development version (3.7-dev).
FLINT ?= /usr/local
CC ?= gcc
CFLAGS ?= -O2 -march=native -Wall
LIBS = -L$(FLINT)/lib -Wl,-rpath,$(FLINT)/lib -lflint -lgmp -lmpfr -lm -lpthread

all: jseries jcoeff

jseries: jseries.c
	$(CC) $(CFLAGS) -I$(FLINT)/include $< -o $@ $(LIBS)

jcoeff: jcoeff.c
	$(CC) $(CFLAGS) -I$(FLINT)/include $< -o $@ $(LIBS)

check: all
	@sh test/check.sh

clean:
	rm -f jseries jcoeff

.PHONY: all check clean
