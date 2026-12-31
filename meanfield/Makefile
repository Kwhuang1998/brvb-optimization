ifeq ($(shell uname -s),Darwin)
LIBS ?= -framework Accelerate
else
LIBS ?= -llapack -lblas
endif
# Override compiler/options explicitly: make FC=ifx FFLAGS='-O3 -qopenmp'
FC = gfortran
FFLAGS = -O3 -fopenmp -ffree-line-length-none
BUILD = build
BINDIR = bin
PARALLEL = src/square_parallel.f90
MODFLAGS = -I$(BUILD)
CORE = src/square_base.f90 src/square_wick.f90 src/square_opt.f90 src/square_io.f90 $(PARALLEL) src/square_driver.f90
OBJECTS = $(addprefix $(BUILD)/,square_base.o square_wick.o square_opt.o square_io.o $(notdir $(PARALLEL:.f90=.o)) square_driver.o)
PROGRAMS = sqphase square_neel square_stripe square_axial square_diagonal
.PHONY: all test clean debug intel intel-reference intel-mpi mpi lapack-test
all: $(addprefix $(BINDIR)/,$(PROGRAMS))
# A single core build avoids racing over .mod files under make -j.
$(BUILD)/core.stamp: $(CORE) Makefile
	mkdir -p $(BUILD) $(BINDIR)
	cd $(BUILD) && $(FC) $(FFLAGS) -I. -c $(addprefix ../,$(CORE))
	touch $@
$(BINDIR)/%: src/%.f90 $(BUILD)/core.stamp
	$(FC) $(FFLAGS) $(MODFLAGS) $< $(OBJECTS) -o $@
$(BINDIR)/test_kernel: tests/test_kernel.f90 $(BUILD)/core.stamp
	$(FC) $(FFLAGS) $(MODFLAGS) $< $(BUILD)/square_base.o $(BUILD)/square_wick.o $(BUILD)/square_opt.o -o $@
test: $(BINDIR)/test_kernel
	./$(BINDIR)/test_kernel
$(BINDIR)/test_parallel: tests/test_parallel.f90 $(BUILD)/core.stamp
	$(FC) $(FFLAGS) $(MODFLAGS) $< $(BUILD)/square_base.o $(BUILD)/$(notdir $(PARALLEL:.f90=.o)) -o $@

# Recursive make must be sequential here: never combine clean + all with -j.
debug:
	$(MAKE) clean
	$(MAKE) FC=gfortran FFLAGS='-O0 -g -fopenmp -ffree-line-length-none -fcheck=all -fbacktrace -ffpe-trap=invalid,zero,overflow' all test
intel:
	$(MAKE) clean
	$(MAKE) FC=ifx FFLAGS='-O3 -qopenmp -free -extend-source' all test
intel-mpi:
	$(MAKE) FC=mpiifort FFLAGS='-O3 -qopenmp -free -extend-source -fp-model precise' BUILD=build-mpi BINDIR=bin-mpi PARALLEL=src/square_parallel_mpi.f90 all bin-mpi/test_parallel
intel-reference:
	$(MAKE) FC=ifort FFLAGS='-O3 -qopenmp -free -extend-source -fp-model precise' BUILD=build-intel BINDIR=bin-intel all bin-intel/test_kernel
mpi:
	$(MAKE) FC=mpifort BUILD=build-mpi BINDIR=bin-mpi PARALLEL=src/square_parallel_mpi.f90 all
lapack-test: $(BUILD)/core.stamp
	$(FC) $(FFLAGS) $(MODFLAGS) tests/test_colpa.f90 $(BUILD)/square_base.o $(LIBS) -o $(BINDIR)/test_colpa
	./$(BINDIR)/test_colpa
clean:
	rm -rf $(BUILD) $(BINDIR)


BZ = src/soft_points.f90 src/continuum.f90
BZOBJ = $(BUILD)/square_base.o $(BUILD)/soft_points.o $(BUILD)/continuum.o
all: $(BINDIR)/bz_scan
$(BUILD)/bz.stamp: $(BZ) $(BUILD)/core.stamp
	cd $(BUILD) && $(FC) $(FFLAGS) -I. -c $(addprefix ../,$(BZ))
	touch $@
$(BINDIR)/bz_scan: src/bz_scan.f90 $(BUILD)/bz.stamp
	$(FC) $(FFLAGS) $(MODFLAGS) $< $(BZOBJ) -o $@
$(BINDIR)/test_continuum: tests/continuum.f90 $(BUILD)/bz.stamp
	$(FC) $(FFLAGS) $(MODFLAGS) $< $(BZOBJ) -o $@
.PHONY: continuum-test
continuum-test: $(BINDIR)/test_continuum
	./$(BINDIR)/test_continuum
