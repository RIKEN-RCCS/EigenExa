
ONEAPILIBS := $(subst mkl,compiler,$(MKLROOT))/lib

mac:
	mpicxx -O3 -march=native -std=c++20 -Wno-unknown-attributes -Wl,-no_compact_unwind -Llib -lEigenExa -lscalapack-apple -L/usr/local/Cellar/gcc/16.2.0/lib/gcc/current/ -L/usr/local/Cellar/libomp/22.1.8/lib -lgfortran -lmpi_mpifh -lomp -framework Accelerate main.cpp -o main.elf

linux:
	mpiicpx -MMD -MP -O3 -std=c++20 -DEIGENEXA_WITH_MKL -march=native -c main.cpp -o main.o
	mpiicpx main.o -o main.elf -Llib -lEigenExa ${MKLROOT}/lib/intel64/libmkl_scalapack_lp64.a -Wl,--start-group ${MKLROOT}/lib/intel64/libmkl_intel_lp64.a ${MKLROOT}/lib/intel64/libmkl_intel_thread.a ${MKLROOT}/lib/intel64/libmkl_core.a ${MKLROOT}/lib/intel64/libmkl_blacs_intelmpi_lp64.a -Wl,--end-group -liomp5 -lpthread -lm -ldl ${ONEAPILIBS}/libifcore.a ${ONEAPILIBS}/libifport.a

run:
	mpirun -n 4 ./main.elf

clean:
	rm *.o *.d *.elf

.PONY: mac linux run clean
