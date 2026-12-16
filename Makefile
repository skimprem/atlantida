# Command line programs (the Python modules are built by meson, see docs/en/user-guide.md).
#   make            build/atlantida and build/prolet
#   make check      regression test against tests/regression/reference
#   make check-python  the same through the Python modules (PYMOD = directory
#                   with atlantida*.so and mprolet*.so, default builddir)
#   make original   the original programs (old_code/) in build/original/

# make has built-in defaults for CXX and FC (FC = f77): replace them unless
# given by the user
ifeq ($(origin CXX),default)
CXX      := g++
endif
ifeq ($(origin FC),default)
FC       := gfortran
endif
BUILD    := build
# -ffp-contract=off: no FMA contraction, the results are reproduced bit for bit
# (override: the required flags are kept when CXXFLAGS/FFLAGS are given on
# the command line, e.g. make CXXFLAGS="-O0 -g")
CXXFLAGS ?= -O2
override CXXFLAGS += -std=c++17 -ffp-contract=off -pthread -Wall -Wextra
FFLAGS   ?= -O2
override FFLAGS   += -ffp-contract=off

ATL_SRC  := $(addprefix src/atlantida/,atlantida.cpp config.cpp delta.cpp synthesis.cpp tables.cpp textio.cpp main.cpp)
ATL_HDR  := $(wildcard src/atlantida/*.hpp)
# order matters: modules before their users
PRO_SRC  := $(addprefix src/prolet/,errors.f90 text.f90 time.f90 eterna.f90 wave_groups.f90 prolet.f90 main.f90)

all: $(BUILD)/atlantida $(BUILD)/prolet

$(BUILD)/atlantida: $(ATL_SRC) $(ATL_HDR) | $(BUILD)
	$(CXX) $(CXXFLAGS) -Isrc/atlantida $(ATL_SRC) -o $@

$(BUILD)/prolet: $(PRO_SRC) | $(BUILD)
	mkdir -p $(BUILD)/prolet-obj
	$(FC) $(FFLAGS) -J$(BUILD)/prolet-obj $(PRO_SRC) -o $@

$(BUILD):
	mkdir -p $@

check: all
	python3 tests/regression/check.py --atlantida $(BUILD)/atlantida --prolet $(BUILD)/prolet

PYMOD ?= builddir
check-python:
	PYTHONPATH=$(PYMOD):. python3 tests/regression/check_python.py
	PYTHONPATH=$(PYMOD):. python3 tests/regression/check_api.py

original:
	sh tests/regression/build_original.sh $(BUILD)/original

clean:
	rm -rf $(BUILD)/atlantida $(BUILD)/prolet $(BUILD)/prolet-obj $(BUILD)/original

.PHONY: all check check-python original clean
