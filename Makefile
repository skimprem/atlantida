NAME = prolet

DELTA = delta.exe
DELTA_LAT = delta_lat.exe
ATLANTIDA = atl.exe

#ifeq ($(OS),Windows_NT)
#	FC = ifort
#	EXE = $(NAME).exe
#	OBJ = obj
#else
	FC = gfortran
	EXE = $(NAME).exe
	OBJ = o
#endif

SRC = ./src/
BUILD = ./build/
FFLAGS = #-fdollar-ok -fbounds-check #-std=f2003


all: prolet  atlantida
	rm -rf *.$(OBJ) *.mod

prolet: in_prolet_obj eterna_obj lib32_obj libwin_obj prolet_obj
	$(FC) $(FFLAGS) *.$(OBJ) -o $(BUILD)$(EXE)

#mods: ./modules/*.f90
#	$(FC) $(FFLAGS) -c ./modules/*.f90 

in_prolet_obj: $(SRC)/prolet/prolet/*
	$(FC) $(FFLAGS) -c $(SRC)prolet/prolet/*

eterna_obj: $(SRC)/prolet/eterna/*
	$(FC) $(FFLAGS) -c $(SRC)prolet/eterna/*

lib32_obj: $(SRC)/prolet/lib32/*
	$(FC) $(FFLAGS) -c $(SRC)prolet/lib32/* 

libwin_obj: $(SRC)/prolet/libwin/*
	$(FC) $(FFLAGS) -c $(SRC)prolet/libwin/*

prolet_obj: $(SRC)/prolet/prolet.f90
	$(FC) $(FFLAGS) -c $(SRC)prolet/prolet.f90
	
atlantida:	atlantida_serv delta_lat delta
	rm -rf $(SRC)atlantida/*.$(OBJ)

atlantida_serv:	$(SRC)atlantida/atlantida_serv.cpp
	gcc -g $(SRC)atlantida/atlantida_serv.cpp -lm -o $(BUILD)atlantida/$(ATLANTIDA)

delta_lat:	$(SRC)atlantida/delta_lat.cpp
	gcc -g $(SRC)atlantida/delta_lat.cpp -lm -o $(BUILD)atlantida/$(DELTA_LAT)
	
delta:	$(SRC)atlantida/delta.cpp
	gcc -g $(SRC)atlantida/delta.cpp -lm -o $(BUILD)atlantida/$(DELTA)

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
