all: dim-cu

CUDA_PATH ?= /usr/local/cuda

FC=f95 -O3 -lcublas
#FC=ifort -O3 -xhost -parallel -lcublas
NV=nvcc -O3

GENCODE = \
-gencode=arch=compute_61,code=sm_61 -gencode=arch=compute_61,code=compute_61 \
-gencode=arch=compute_70,code=sm_70 -gencode=arch=compute_70,code=compute_70 \
-gencode=arch=compute_75,code=sm_75 -gencode=arch=compute_75,code=compute_75 \
-gencode=arch=compute_86,code=sm_86 -gencode=arch=compute_86,code=compute_86

dim-cu: dim_3D.f90 Invariant.f90 rkf_kernel.o fortran_thunking.o Makefile
	$(FC) -o dim-cu dim_3D.f90 rkf_kernel.o fortran_thunking.o -lcudart -lstdc++

rkf_kernel.o: rkf_kernel.cu Makefile
	$(NV) $(GENCODE) -c rkf_kernel.cu

fortran_thunking.o: $(CUDA_PATH)/src/fortran_thunking.c Makefile
	$(NV) $(GENCODE) -DCUBLAS_GFORTRAN -c $(CUDA_PATH)/src/fortran_thunking.c -I$(CUDA_PATH)/src

clean:
	rm -f dim-cu rkf_kernel.o fortran_thunking.o

