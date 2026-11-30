# Builds swa, the reimplementation of swa_lin64/swa_osx, see the header of swa.c
CC      ?= cc
CFLAGS  ?= -O2 -Wall -Wextra
# -ffp-contract=off keeps the single-precision arithmetic of the original mode (-o) exact
CFLAGS  += -ffp-contract=off

swa: swa.c
	$(CC) $(CFLAGS) -o $@ swa.c -lm

clean:
	rm -f swa

.PHONY: clean
