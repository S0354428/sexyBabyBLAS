include ../Makefile.inc

# Pthread library targets 

all: lib

dot.o : dot.c
	$(CC) $(CFLAGS)  -c dot.c

vvm.o : vvm.c
	$(CC) $(CFLAGS)  -c vvm.c

mvv.o : mvv.c
	$(CC) $(CFLAGS)  -c mvv.c

mmm.o : mmm.c
	$(CC) $(CFLAGS)  -c mmm.c

ils.o : ils.c
	$(CC) $(CFLAGS)  -c ils.c

dlc.o : dlc.c
	$(CC) $(CFLAGS)  -c dlc.c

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
