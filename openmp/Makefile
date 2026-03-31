include ../Makefile.inc

# Compiler optimizations
OPT = -O2 -march=native -ffast-math -funroll-loops

# OpenMP library targets

all: lib

dot.o : dot.c
	$(CC) $(CFLAGS) $(OPT) -c dot.c

vvm.o : vvm.c
	$(CC) $(CFLAGS) $(OPT) -c vvm.c

mvv.o : mvv.c
	$(CC) $(CFLAGS) $(OPT) -c mvv.c

mmm.o : mmm.c
	$(CC) $(CFLAGS) $(OPT) -c mmm.c

ils.o : ils.c
	$(CC) $(CFLAGS) $(OPT) -c ils.c

dls.o : dls.c
	$(CC) $(CFLAGS) $(OPT) -c dls.c

lib: mmm.o dls.o dot.o vvm.o mvv.o ils.o
	ar -rc libopenmp_bblas.a mmm.o dls.o dot.o vvm.o mvv.o ils.o
	ranlib libopenmp_bblas.a

# Default Targets for Cleaning up the Environment

clean:
	rm *.o
	touch *.c

pristine:
	make clean
	rm *.a
