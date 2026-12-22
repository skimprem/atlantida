# Command line programs (the Python modules are built by meson, see docs/en/user-guide.md).
#   make            build/atlantida and build/prolet
#   make check      regression test against tests/regression/reference
#   make check-python  the same through the Python modules (PYMOD = directory
#                   with the modules atlantida and mprolet, default builddir)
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
# Windows: WinLibs (MinGW-w64 GCC) and mingw32-make, with or without sh in PATH.
# -static: the programs do not need the DLLs of GCC.
ifeq ($(OS),Windows_NT)
PYTHON   ?= python
EXE      := .exe
PATHSEP  := ;
MKDIR    := $(PYTHON) -c "import os,sys; os.makedirs(sys.argv[1], exist_ok=True)"
RM_RF    := $(PYTHON) -c "import os,shutil,sys; [shutil.rmtree(p) if os.path.isdir(p) else os.path.exists(p) and os.remove(p) for p in sys.argv[1:]]"
STATIC   := -static
else
PYTHON   ?= python3
EXE      :=
PATHSEP  := :
MKDIR    := mkdir -p
RM_RF    := rm -rf
endif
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

all: $(BUILD)/atlantida$(EXE) $(BUILD)/prolet$(EXE)

$(BUILD)/atlantida$(EXE): $(ATL_SRC) $(ATL_HDR) | $(BUILD)
	$(CXX) $(CXXFLAGS) -Isrc/atlantida $(ATL_SRC) $(STATIC) -o $@

$(BUILD)/prolet$(EXE): $(PRO_SRC) | $(BUILD)
	$(MKDIR) $(BUILD)/prolet-obj
	$(FC) $(FFLAGS) -J$(BUILD)/prolet-obj $(PRO_SRC) $(STATIC) -o $@

$(BUILD):
	$(MKDIR) $@

check: all
	$(PYTHON) tests/regression/check.py --atlantida $(BUILD)/atlantida$(EXE) --prolet $(BUILD)/prolet$(EXE)

PYMOD ?= builddir
check-python: export PYTHONPATH := $(PYMOD)$(PATHSEP).
check-python:
	$(PYTHON) tests/regression/check_python.py
	$(PYTHON) tests/regression/check_api.py

original:
	sh tests/regression/build_original.sh $(BUILD)/original

clean:
	$(RM_RF) $(BUILD)/atlantida$(EXE) $(BUILD)/prolet$(EXE) $(BUILD)/prolet-obj $(BUILD)/original

.PHONY: all check check-python original clean
