include ../Makefile.inc

#Compiler flags in OPT - optimizations
OPT = -O2 -march=native -ffast-math -funroll-loops -flto

# Timing Library targets 

all: lib

dot.o : dot.c
	$(CC) $(CFLAGS) $(OPT) -c dot.c

vvm.o : vvm.c
	$(CC) $(CFLAGS) $(OPT) -c vvm.c

mvv.o : mvv.c
	$(CC) $(CFLAGS) $(OPT) -c mvv.c

mmm.o : mmm.c
	$(CC) $(CFLAGS) $(OPT) -DSTRIP8 -c mmm.c

dls.o : dls.c
	$(CC) $(CFLAGS) $(OPT) -c dls.c

ils.o : ils.c
	$(CC) $(CFLAGS) $(OPT) -c ils.c

lib: vvm.o mmm.o dls.o ils.o dot.o mvv.o
	ar -rc libserial_bblas.a vvm.o mmm.o dls.o ils.o dot.o mvv.o 
	ranlib libserial_bblas.a

# Default Targets for Cleaning up the Environment

clean :
	rm *.o
	touch *.c

pristine:
	make clean
	rm *.a
