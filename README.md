# Parallel BLAS Kernels

Comparative implementations of dense linear-algebra kernels using serial C, OpenMP, and POSIX threads, with a Fortran driver.

## Build

Requires Make, GCC, gfortran, OpenMP, and pthread support.

```sh
make
```

The top-level Makefile builds the driver, kernel implementations, and timing library.

## Project layout

- `serial/` contains the serial implementations.
- `openmp/` contains OpenMP implementations.
- `pthreads/` contains POSIX-threaded implementations.
- `driver.f90` is the Fortran driver.
