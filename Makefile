NAME = prolet

ATLANTIDA = atlantida

#ifeq ($(OS),Windows_NT)
#	FC = ifort
#	EXE = $(NAME).exe
#	OBJ = obj
#else
	FC = gfortran
	EXE = $(NAME)
	OBJ = o
#endif

SRC = ./src/
BUILD = ./test/
FFLAGS = #-fdollar-ok -fbounds-check #-std=f2003


all: prolet  atlantida
	rm -rf *.$(OBJ) *.mod

prolet: $(SRC)mprolet.f90 
	$(FC) $(FFLAGS) -c $(SRC)mprolet.f90
	$(FC) $(FFLAGS) -c $(SRC)main.f90
	$(FC) $(FFLAGS) *.$(OBJ) -o $(BUILD)$(EXE)

atlantida:	$(SRC)atlantida.cpp
	gcc -g $(SRC)atlantida.cpp -lm -o $(BUILD)$(ATLANTIDA)
	rm -rf $(SRC)*.$(OBJ)

# mkdir:
# 	mkdir -p $(BUILD)

ifort: FC = ifort
ifort: all

# gfortran: FC = gfortran
# gfortran: all

debug: FFLAGS := $(FLAGS) -g
debug: all

clean:
	rm -rf *.$(OBJ) *.mod $(EXE)

dataclean:
	rm -rf *.DAT *.PRN fort.*
