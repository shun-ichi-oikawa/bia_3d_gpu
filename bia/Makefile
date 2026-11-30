all: bia

FC = gfortran -O3
GENCODE = \
-gencode=arch=compute_61,code=sm_61 -gencode=arch=compute_61,code=compute_61 \
-gencode=arch=compute_70,code=sm_70 -gencode=arch=compute_70,code=compute_70 \
-gencode=arch=compute_75,code=sm_75 -gencode=arch=compute_75,code=compute_75 \
-gencode=arch=compute_86,code=sm_86 -gencode=arch=compute_86,code=compute_86

NV = nvcc -O3 $(GENCODE)

OBJS = find_dXYUV_kernel.o invariant.o sincos.o

bia: bia.f90 $(OBJS) Makefile
	$(FC) -o bia bia.f90 $(OBJS) -lcublas -lcudart -lstdc++

find_dXYUV_kernel.o: find_dXYUV_kernel.cu bia-rkf.cu Makefile
	$(NV) -c find_dXYUV_kernel.cu

invariant.o: invariant.cu Makefile
	$(NV) -c invariant.cu

sincos.o: sincos.c Makefile
	gcc -O3 -c sincos.c

clean:
	rm -f bia *.o *.mod fort.99
