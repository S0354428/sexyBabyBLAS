include ../Makefile.inc

#Compiler optimizarions
OPT = -O2 -march=native -ffast-math -funroll-loops

# Pthread library targets 

all: lib

dot.o : dot.c
	$(CC) $(CFLAGS) $(OPT) -c dot.c

vvm.o : vvm.c
	$(CC) $(CFLAGS) $(OPT) -c vvm.c

mvv.o : mvv.c
	$(CC) $(CFLAGS) $(OPT) -c mvv.c

mmm.o : mmm.c
	$(CC) $(CFLAGS) $(OPT) -DSTRIP8 -c mmm.c

ils.o : ils.c
	$(CC) $(CFLAGS) $(OPT) -c ils.c

dlc.o : dlc.c
	$(CC) $(CFLAGS) $(OPT) -c dlc.c

lib: mmm.o dlc.o dot.o vvm.o mvv.o ils.o
	ar -rc libpthreads_bblas.a  mmm.o dlc.o dot.o vvm.o mvv.o ils.o
	ranlib libpthreads_bblas.a

# Default Targets for Cleaning up the Environment

clean :
	rm *.o
	touch *.c

pristine:
	make clean
	rm *.a
