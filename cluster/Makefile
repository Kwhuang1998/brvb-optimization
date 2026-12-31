ifeq ($(shell uname -s),Darwin)
LIBS ?= -framework Accelerate
else
LIBS ?= -llapack -lblas
endif
FC = gfortran
FFLAGS = -O3 -fopenmp -ffree-line-length-none
SOURCES = src/mf_base.f90 src/mf_parent.f90 src/c9_projection.f90 src/mf_c9_model.f90 src/mf_optimize.f90 src/mf_driver.f90
OBJECTS = build/mf_base.o build/mf_parent.o build/c9_projection.o build/mf_c9_model.o build/mf_optimize.o build/mf_driver.o
all: bin/scan_central bin/evaluate_central bin/parent_probe
build/modules.stamp: $(SOURCES)
	mkdir -p build bin
	cd build && $(FC) $(FFLAGS) -c $(addprefix ../,$(SOURCES))
	touch $@
bin/scan_central: build/modules.stamp app/all_c9.f90
	$(FC) $(FFLAGS) -Ibuild app/all_c9.f90 $(OBJECTS) $(LIBS) -o $@
bin/evaluate_central: build/modules.stamp app/evaluate_c9.f90
	$(FC) $(FFLAGS) -Ibuild app/evaluate_c9.f90 $(OBJECTS) $(LIBS) -o $@
bin/parent_probe: build/modules.stamp app/parent_probe.f90
	$(FC) $(FFLAGS) -Ibuild app/parent_probe.f90 $(OBJECTS) $(LIBS) -o $@
.PHONY: all

.PHONY: test
test: bin/check_central
	./bin/check_central
bin/check_central: build/modules.stamp tests/central.f90
	$(FC) $(FFLAGS) -Ibuild tests/central.f90 $(OBJECTS) $(LIBS) -o $@
