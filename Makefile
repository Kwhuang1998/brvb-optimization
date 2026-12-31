MPIFC ?= mpifort
MPIEXEC ?= mpirun
NP ?= 2
L ?= 6
VMCFLAGS ?= -O3 -ffree-line-length-none -fno-fast-math -ffp-contract=off -fwrapv
SRC = common/model.f90 common/random_stream.f90 common/lbfgs.f90 common/statistics.f90 \
      common/loopgas/coverings.f90 common/loopgas/loop_sample.f90 \
      common/permanent/permanent.f90 common/permanent/spin_sample.f90 \
      common/scan_io.f90 common/optimize.f90
OBJ = $(addprefix build/vmc/,$(notdir $(SRC:.f90=.o)))
LINK = $(MPIFC) $(VMCFLAGS) -Ibuild/vmc
ROUTES = ansatz/permanent ansatz/loopgas amplitude/permanent amplitude/loopgas
.PHONY: all four full full64 meanfield cluster check test $(ROUTES)
all: four full full64 meanfield cluster
four: $(ROUTES)
ansatz/permanent: bin/ansatz-permanent
ansatz/loopgas: bin/ansatz-loopgas-L$(L)
amplitude/permanent: bin/amplitude-permanent
amplitude/loopgas: bin/amplitude-loopgas-L$(L)
build/vmc/.built: $(SRC) Makefile
	mkdir -p build/vmc bin
	cd build/vmc && $(MPIFC) $(VMCFLAGS) -c $(addprefix ../../,$(SRC))
	touch $@
bin/%-permanent: %/permanent/main.f90 build/vmc/.built
	mkdir -p bin
	$(LINK) $< $(OBJ) -o $@
bin/ansatz-loopgas-L%: ansatz/loopgas/main.f90 build/vmc/.built
	mkdir -p bin
	$(LINK) -cpp -DLBOX=$* $< $(OBJ) -o $@
bin/amplitude-loopgas-L%: amplitude/loopgas/main.f90 build/vmc/.built
	mkdir -p bin
	$(LINK) -cpp -DLBOX=$* $< $(OBJ) -o $@
bin/check-vmc: tests/kernels.f90 build/vmc/.built
	mkdir -p bin
	$(LINK) $< $(OBJ) -o $@
bin/check-run: tests/check_run.f90 build/vmc/.built
	mkdir -p bin
	$(LINK) $< -o $@
full: build/full/.built
	@test -x bin/full-amplitude && test -x bin/check-full || bash amplitude/permanent/full/build.sh
build/full/.built: $(wildcard amplitude/permanent/full/*/*.f90) amplitude/permanent/full/build.sh
	bash amplitude/permanent/full/build.sh
	touch $@
full64: build/loop64/.built
	@test -x bin/loop64 && test -x bin/check64 && test -x bin/seed64 && test -x bin/check-guards || bash amplitude/loopgas/full/build.sh
build/loop64/.built: $(wildcard amplitude/loopgas/full/*/*.f90) amplitude/loopgas/full/build.sh
	bash amplitude/loopgas/full/build.sh
	touch $@
meanfield:
	$(MAKE) -C meanfield all
cluster:
	$(MAKE) -C cluster all
check: bin/check-vmc full64 meanfield cluster
	./bin/check-vmc
	./bin/check64
	./bin/check-guards
	$(MAKE) -C meanfield test continuum-test lapack-test
	$(MAKE) -C cluster test
test: check full bin/check-run bin/ansatz-permanent bin/amplitude-permanent bin/ansatz-loopgas-L6 bin/amplitude-loopgas-L6
	NP=$(NP) MPIEXEC="$(MPIEXEC)" bash tests/smoke.sh
