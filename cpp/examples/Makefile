# The example against an installed EigenExa::PentaSolver (cmake --install;
# README, section 4). Targets per platform, as the README's link lines:
#
#   make linux-mkl       Intel oneAPI: icpx, Intel MPI, MKL (dynamic; ILP64 as the
#                        library installed by ../Makefile.linux; INTEGERS=lp64 for
#                        a library configured without -DEIGENEXA_ILP64=ON)
#   make linux-generic   GCC, Open MPI, OpenBLAS and ScaLAPACK (Ubuntu's packages)
#   make macos           Homebrew: GCC, Open MPI, OpenBLAS, ScaLAPACK
#   make run             4 processes, 2 threads each, n = 10000
#
# EIGENEXA: the install prefix of the library. The compilers, the MPI
# wrapper and the library paths are those of the README; adjust them to the
# machine (e.g. OMPI_CXX for the compiler behind Open MPI's mpicxx on macOS,
# $(MKLROOT)/lib/intel64 with older oneAPI versions).

EIGENEXA ?= ../lib
INTEGERS ?= ilp64
N        ?= 10000

FLAGS    = -std=c++20 -O3 -I$(EIGENEXA)/include -DOMPI_SKIP_MPICXX -DMPICH_SKIP_MPICXX
PENTA    = -L$(EIGENEXA)/lib -lEigenExaPenta

MKL      = -L$(MKLROOT)/lib -lmkl_scalapack_$(INTEGERS) -Wl,--no-as-needed \
           -lmkl_intel_$(INTEGERS) -lmkl_intel_thread -lmkl_core -lmkl_blacs_intelmpi_$(INTEGERS) \
           -liomp5 -lpthread -lm -ldl

linux-mkl:
	mpiicpx $(FLAGS) -qopenmp example.cpp -o example.elf $(PENTA) $(MKL)

linux-generic:
	mpicxx $(FLAGS) -fopenmp example.cpp -o example.elf $(PENTA) -lscalapack-openmpi -lopenblas

macos:
	OMPI_CXX=g++-16 mpicxx $(FLAGS) -fopenmp example.cpp -o example.elf $(PENTA) \
	    -L$(shell brew --prefix scalapack)/lib -lscalapack \
	    -L$(shell brew --prefix openblas)/lib -lopenblas -Wl,-ld_classic

run:
	OMP_NUM_THREADS=2 mpiexec -n 4 ./example.elf $(N)

clean:
	rm -f example.elf

.PHONY: linux-mkl linux-gengeric macos run clean
