ATLANTIDA = atl.exe
DELTA = delta.exe
DELTA_LAT = delta_lat.exe
OBJ = o
ASM = s
EXE = $(ATLANTIDA)
CFLAGS = 

# Собираем основную программу atlantida_serv
$(ATLANTIDA):	atlantida_serv.o $(DELTA_LAT) $(DELTA)
	gcc -g -o $(EXE) atlantida_serv.o

atlantida_serv.o:	atlantida_serv.cpp
	gcc -O0 -g -Wall -c atlantida_serv.cpp
	gcc -masm=intel -g -Wall -c atlantida_serv.cpp -S

# Собираем программу DELTA_LAT.exe
$(DELTA_LAT):	delta_lat.o
	gcc -o $(DELTA_LAT) delta_lat.o

delta_lat.o:	delta_lat.cpp
	gcc -O0 -g -Wall -c delta_lat.cpp
	gcc -masm=intel -g -Wall -c delta_lat.cpp -S

# Собираем программу delta.exe
$(DELTA):	delta.o
	gcc -o $(DELTA) delta.o

delta.o:	delta.cpp
	gcc -O0 -g -Wall -c delta.cpp
	gcc -masm=intel -g -Wall -c delta.cpp -S

clean:
	rm -rf *.$(OBJ) *.$(ASM) $(EXE)