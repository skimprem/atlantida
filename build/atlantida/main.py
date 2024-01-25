# 17.05.2022
# Если этот код работает, то его написал Сухарев-Крылов И.А., а если нет, то я не знаю - кто его написал

"""
В данном файле содержится переписанная в лоб программа atlantida_serv с языка С на Python.
"""
import os
import math
import datetime


def error_end(code):
    if code == "noini":
        input("NO INI.TXT! The program terminated. Press ENTER to continue.\n")
    elif code == "no_ol_rw":
        input("NO subject to computing. OCEAN_LOAD or ROWS must be YES\n")
    elif code == "invalid_lon":
        input("LONGITUDE is not valid! Program terminated..Press ENTER to continue.\n")
    elif code == "invalid_lat":
        input("LATITUDE is not valid! Program terminated..Press ENTER to continue.\n")
    elif code == "invalid_alt":
        input("ALTITUDE is not valid! Program terminated..Press ENTER to continue.\n")
    elif code == "no_ocean_model":
        print("NO OCEAN MODEL! Program terminated..Press ENTER to continue.\n")
    elif code == "no_earth_model":
        print("NO EARTH MODEL! Program terminated..Press ENTER to continue.\n")
    elif code == "no_pg":
        print("NO POINT OR GRID OPTION! Program terminated..Press ENTER to continue.\n")
    elif code == "no_rows_support":
        print("Option ROWS for TILT is not work in this version.\n Program terminated..Press ENTER to continue.\n")
    elif code == "invalid_date_data":
        print("DAY or MONTH or YEAR is not valid! Program terminated..Press ENTER to continue.\n")
    elif code == "8640":
        print("0<STEP<=8640 minutes! Program terminated..Press ENTER to continue.\n")
    elif code == "2460":
        print("STEP>NDAYS*24*60! Program terminated..Press ENTER to continue.\n")
    elif code == "9800":
        print("0<N_DAYS<=9800! Program terminated..Press ENTER to continue.\n")
    elif code == "invalid_freq":
        print("Invalid frequency! Valid is: freq2 > freq1 && freq1 >= 0 && freq2 >= 0")
    elif code == "no_waves":
        print("NO WAVES! Program terminated..Press ENTER to continue.\n")
    elif code == "ivn_lat_swi_csr":
        print("Latitude for this model must be >= -78 deg. Program terminated..Press ENTER to continue.\n")
    elif code == "inv_lat_fes95":
        print("Latitude for this model must be >= -85 deg. Program terminated..Press ENTER to continue.\n")
    elif code == "inv_long_start":
        print("LongStart is not valid! Program terminated..Press ENTER to continue.\n")
    elif code == "inv_long_fin":
        print("LongFin is not valid! Program terminated..Press ENTER to continue.\n")
    elif code == "inv_lat_start":
        print("LatStart is not valid! Program terminated..Press ENTER to continue.\n")
    elif code == "inv_lat_fin":
        print("LatFin is not valid! Program terminated..Press ENTER to continue.\n")
    elif code == "long_start_more_that_fin":
        print("LONGITUDE: LongStart>=LongFin! Program terminated..Press ENTER to continue.\n")
    elif code == "lat_start_more_that_fin":
        print("LATITUDE: LatStart>=LatFin! Program terminated..Press ENTER to continue.\n")
    elif code == "large_step_lat":
        print("Step by latitude is too large! Program terminated..Press ENTER to continue.\n")
    elif code == "large_step_lon":
        print("Step by longitude is too large! Program terminated..Press ENTER to continue.\n")
    elif code == "inv_step":
        print("Step by latitude or longitude is not valid! Program terminated..Press ENTER to continue.\n")
    elif code == "grid_error":
        print("You can calculate only one wave for GRID! Program terminated..Press ENTER to continue.\n")
    elif code == "tilt_not_supported":
        print("TILT GRID is not possible in this version. Press ENTER for exit\n")
    elif code == "file_exist":
        print("Program terminated.. Press ENTER to continue.\n")
    else:
        input("FATAL ERROR without error-code! Program terminated..Press ENTER to continue.\n")
    input()
    exit()


def main():

    # Получим директорию, где расположен скрипт
    path_name = os.path.abspath(os.curdir)
    print("Current Path:", path_name)
    # Путь до ini.txt (пока так убого - предполагаем, что ini лежит рядом с исполняемым файлом)
    ini_path = path_name + "/ini.txt"
    print("Path to INI.txt:", ini_path)
    # Путь до директории с данными
    data_path = "../../data"

    # Проверка существования ini файла
    if not os.path.exists(ini_path):
        error_end("noini")

    # reading for frequency band control (чтение для контроля полосы\диапазона частот)
    ini_file = open(ini_path)
    wall = list(map(int, ini_file.readline().split()))
    print(wall)

    # =================== Начало чтения ini файла
    w = wall    # Это сделано вместо повторного считывания цифр из первой строки файла в отедельные переменные (см ориг)
    params = ini_file.readline().split()
    OL, RW, LD = params[0], params[1], params[2]
    print("Y/N for OCEAN_LOADS, ROWS, LAT_DET from INI.txt:", OL, RW, LD)
    lat_dep, rows_rows = 0, 0
    if LD == "Y":
        lat_dep = 1
    if RW == "Y":
        rows_rows = 1
    if OL == "N" and RW == "N":
        error_end("no_ol_rw")

    # Чтение название станции из ini.txt
    # TODO: spp3 потом назвать нормально как-нибудь. в этой переменной лежит название станции
    spp3 = ini_file.readline()
    print("station name from INI.txt:", spp3)
    stlen = len(spp3) - 1
    print("Length of station name:", stlen)

    # Помещение не более 6 букв названия станции в строку spp4. Если букв меньше, то забиваем "_".
    # TODO: spp4 потом поменять на нормальное имя переменной. spp4 нужна для формирования имени выходного файла
    spp4 = ""
    if stlen < 6:
        for i in range(stlen):
            spp4 += spp3[i]
        for i in range(stlen, 6):
            spp4 += "_"
    elif stlen > 6:
        for i in range(6):
            spp4 += spp3[i]
    elif stlen == 6:
        for i in range(6):
            spp4 += spp3[i]
    else:
        spp4 = "NONAME"
    print("6-char station name:", spp4)

    # Продолжаем чтение ini.txt
    # Чтение широты, долготы и высоты станции. Проверка их значений.
    params = ini_file.readline().split()
    # TODO: изменить имена переменных teta1, lambda1 на нормальные - lat, lon
    teta1, lambda1, alt = float(params[0]), float(params[1]), int(params[2])
    print("LAT LON ALT from INI.txt:", teta1, lambda1, alt)
    if teta1 == 0.0:
        teta1 = 0.0001
    elif teta1 == 90.0:
        teta1 = 89.9999
    elif teta1 == - 90.0:
        teta1 = -89.9999

    if lambda1 > 180.0 or lambda1 < -180.0:
        error_end("invalid_lon")
    if teta1 > 90.0 or teta1 < -90.0:
        error_end("invalid_lat")
    if alt < -9000 or alt > 9000:
        error_end("invalid_alt")

    #  Чтение параметров - G(Т,Г) L(G) Dissip(Y,N) MASCOR(Y,N)
    # TODO: изменить имя переменной на человеческое
    parameters = ini_file.readline()
    print("Parameters of G(Т,Г) L(G) Dissip(Y,N) MASCOR(Y,N) from INI.txt:", parameters)

    # Прочитаем название океанической модели
    ocean_model = ini_file.readline().strip()
    print("Ocean model from INI.txt:", ocean_model)
    # TODO: добавить код и для остальных моделей, тк пока ради теста я добавил только FES2014
    csr3 = 0
    csr4 = 0
    nao99b = 0
    fes95 = 0
    fes2012 = 0
    fes2014 = 0
    swi80 = 0
    n = 0   # Степень разложения полиномов Лежандра
    if ocean_model == "FES2014":
        fes2014 = 1
        n = 1120
    # TODO: вот тут как раз через elif сделать проверку на остальные модели
    else:
        error_end("no_ocean_model")
    print("bool status of CSR3, CSR4, NAO99b, FES95, FES2012, FES2014, SCW80:", fes2014)

    # Прочитаем название модели Земли
    earth_model = ini_file.readline().strip()
    # TODO: добавить код и для остальных моделей, тк пока ради теста я добавил только IASP
    iasp = 0
    prem = 0
    ak15 = 0
    if earth_model[0:4] == "IASP":
        iasp = 1
    # TODO: вот тут как раз через elif сделать проверку на остальные модели
    else:
        error_end("no_earth_model")
    print("bool status of PREM, IASP, AK15:", iasp)

    # Определим - вычисления для точки или для сетки будет выполнять программа
    point, grid = 0, 0
    params = ini_file.readline().strip()
    if params == "P":
        point = 1
    elif params == "G":
        grid = 1
    else:
        error_end("no_pg")
    print("bool status of point, grid:", point, grid)
    lat_start, lat_fin, stept, long_start, long_fin, stepl = map(float, ini_file.readline().split())
    print("Params for GRID:", lat_start, lat_fin, stept, long_start, long_fin, stepl)
    # Какие-то ебливые проверки
    if parameters[0] == "T" and rows_rows == 1:
        error_end("no_rows_support")
    if parameters[0] == "T":
        lat_dep = 0
        rows_rows = 0
    if parameters[0] == "2" or parameters[0] == "3" or parameters[0] == "4" or parameters[0] == "5" or\
       parameters[0] == "6" or parameters[0] == "7" or parameters[0] == "8" or parameters[0] == "9":
        lat_dep = 0

    if rows_rows == 1 and grid != 1 and parameters[0] != "T":
        dd, mm, yyyy, step_min, n_days = map(int, ini_file.readline().split())    # Начальная дата ряда
        freq1, freq2 = map(float, ini_file.readline().split())
        print("DD, MM, YYYY, step, n_days:", dd, mm, yyyy, step_min, n_days)
        print("Freq1, Freq2:", freq1, freq2)
        if (not 0 <= dd < 31) or (not 0 <= mm < 12) or (not 1000 < yyyy <= 9999):
            error_end("invalid_date_data")
        if step_min < 0 or step_min > 8640:
            error_end("8640")
        if step_min > n_days * 24 * 60:
            error_end("2460")
        if n_days < 0 or n_days > 9800:
            error_end("9800")
        if freq1 >= freq2 or freq1 < 0 or freq2 < 0:
            error_end("invalid_freq")
        # расширение заданного диапазона частот до границ интервалов групп волн
        # TODO: добавить код и для остальных моделей, тк пока ради теста я добавил только IASP

        data_file = ''
        if iasp == 1:
            data_file = open(data_path + "/DELTA_LAT/IASP_koef.txt")
        freq1_lst = list()
        freq2_lst = list()
        """
        Не имею ни малейшего (пока) понятия - зачем первые элементы списков ниже делать нулевыми, но так сделно в 
        оригинальном коде атлантиды. (вернее там заполняются массивы с 1, а не с нулевого элемента, который по умолчанию
        равен 0.0000, тк массив объявлен вещественным.
        """
        freq1_lst.append(0.0)
        freq2_lst.append(0.0)
        for i in range(62):
            params = data_file.readline().split()
            num, fq1, fq2, koef = int(params[0]), float(params[1]), float(params[2]), float(params[3])
            freq1_lst.append(fq1)
            freq2_lst.append(fq2)
        print(freq1_lst, "\n", freq2_lst)
        """
        В целом в списках freq1_lst и freq2_lst нет необходимости, тк выполнить операцию, представленную ниже можно
        сразу при чтении файла data_file
        """
        for i in range(1, 63):
            if freq1_lst[i] < freq2:
                if freq2_lst[i] >= freq2 > freq1_lst[i]:
                    freq2 = freq2_lst[i]
                if freq2_lst[i] > freq1 >= freq1_lst[i]:
                    freq1 = freq1_lst[i]
        data_file.close()
        print("Freq1, Freq2:", freq1, freq2)   # Повторно выведем частоты для контроля - шо там происходит в коде

        data_file = open(data_path + "/DELTA_LAT/frequences.txt")
        pw = 0
        for i in range(1, 20):
            if 10 >= i >= 1 or 18 >= i >= 15 or i == 19:
                params = data_file.readline().split()
                if (float(params[1]) < freq1 or float(params[1]) > freq2) and wall[i] == 1:
                    print("The ocean model wave", params[2], "is outside the rows frequency band.\n")
                    pw += 1
                    wall[i] = 0
            if (13 >= i >= 11) or i == 20:
                params = data_file.readline().split()
                if (float(params[1]) < freq1 or float(params[1]) > freq2) and wall[i] == 1:
                    print("The ocean model wave", params[2], "is outside the rows frequency band.\n")
                    pw += 1
                    wall[i] = 0
            if i == 14:
                params = data_file.readline().split()
                if (float(params[1]) < freq1 or float(params[1]) > freq2) and wall[i] == 1:
                    print("The ocean model wave", params[2], "is outside the rows frequency band.\n")
                    pw += 1
                    wall[i] = 0
        data_file.close()
        print(wall)
        if pw > 0:
            print("These waves will exclude from the list of the ocean model!\n")
            input("Press ENTER.\n")
        # =================== Конец чтения ini файла

    nwave = sum(wall)
    print(nwave)
    if nwave == 0 and OL == "Y":
        error_end("no_waves")
    if rows_rows == 1 and grid != 1 and parameters[0] != "T":
        print("Calling delta.exe...")
        os.system('delta.exe')

    # Проверка диапазона широты океанических моделей
    if (swi80 == 1 or csr3 == 1) and (teta1 < -78 or lat_start < -78):
        error_end("ivn_lat_swi_csr")
    if fes95 == 1 and (teta1 < -85 or lat_start < -85):
        error_end("inv_lat_fes95")
    if nao99b == 1 and ((teta1 < -89.75 or lat_start < - 89.75) or (teta1 > 89.75 or lat_fin > 89.75)):
        error_end("inv_lat_nao99b")

    if grid == 1:
        if long_start > 180 or long_start < -180:
            error_end("inv_long_start")
        if long_fin > 180 or long_fin < -180:
            error_end("inv_long_fin")
        if lat_start > 90 or lat_start < -90:
            error_end("inv_lat_start")
        if lat_fin > 90 or lat_fin < -90:
            error_end("inv_lat_fin")
        if long_start >= long_fin:
            error_end("long_start_more_that_fin")
        if lat_start >= lat_fin:
            error_end("lat_start_more_that_fin")
        if (lat_fin - lat_start) <= stept:
            error_end("large_step_lat")
        if (long_fin - long_start) <= stepl:
            error_end("large_step_lon")
        if stept <= 0 or stepl <= 0:
            error_end("inv_step")
        nstep_long = math.floor((long_fin - long_start) / stepl)
        nstep_lat = math.floor((lat_fin - lat_start) / stept)
        print("Step  by long/lat:", nstep_long, nstep_lat)
        if nwave > 1:
            error_end("grid_error")
        lat_start = 90 - lat_fin
        lat_fin = 90 - lat_start
        if long_start < 0:
            long_start += 360
        if wall[0] == 1:
            spp4 += "M2_"
        if wall[1] == 1:
            spp4 += "O1_"
        if wall[2] == 1:
            spp4 += "K1_"
        if wall[3] == 1:
            spp4 += "P1_"
        if wall[4] == 1:
            spp4 += "Q1_"
        if wall[5] == 1:
            spp4 += "K2_"
        if wall[6] == 1:
            spp4 += "N2_"
        if wall[7] == 1:
            spp4 += "S2_"
        if wall[8] == 1:
            spp4 += "J1_"
        if wall[9] == 1:
            spp4 += "MF_"
        if wall[10] == 1:
            spp4 += "2N2"
        if wall[11] == 1:
            spp4 += "FI1"
        if wall[12] == 1:
            spp4 += "PI1"
        if wall[13] == 1:
            spp4 += "SIG"
        if wall[14] == 1:
            spp4 += "T2_"
        if wall[15] == 1:
            spp4 += "L2_"
        if wall[16] == 1:
            spp4 += "S1_"
        if wall[17] == 1:
            spp4 += "R2_"
        if wall[18] == 1:
            spp4 += "M1_"
        if wall[19] == 1:
            spp4 += "OO1"
        spp4 += "_GR"

    if parameters[0] == "T" and grid == 1:
        error_end("tilt_not_supported")
    const2 = 1.0
    # Формируем название выходного файла
    # Модели в названии файла
    # TODO: добавить код и для остальных моделей, тк пока ради теста я добавил только FES2014 и IASP
    if fes2014 == 1:
        spp4 += "_FES14"
    if iasp == 1:
        spp4 += "_IASP"

    # Фаза в названии файла
    if parameters[2] == "L":
        spp4 += "_L"
    elif parameters[2] == "G":
        spp4 += "_G"
    # Диссипация в названии файла
    if parameters[5] == "Y":
        spp4 += "_DY"
    elif parameters[5] == "N":
        spp4 += "_DN"
    # Массовая коррекция в названии файла
    if parameters[8] == "Y":
        spp4 += "_MY"
    elif parameters[8] == "N":
        spp4 += "_MN"
    spp4 += "_LAT"
    """
    Далее я немного изменил код, тк не вижу смысла делать стрёмную муть с кучей переменных. 
    Оригинал ищи в Си коде под комментарием "Лупа и Пупа"
    """
    spp4 += "_DEP_"
    if lat_dep == 1:
        spp4 += "YES"
    elif lat_dep == 0:
        spp4 += "NO_"
    if parameters[0] == "G":
        spp4 += "_GRAV"
    if parameters[0] == "T":
        spp4 += "_TILT"
    if parameters[0] == "2":
        spp4 += "_D__H"
    if parameters[0] == "3":
        spp4 += "_D_SN"
    if parameters[0] == "4":
        spp4 += "_D_WE"
    if parameters[0] == "5":
        spp4 += "_T_SN"
    if parameters[0] == "6":
        spp4 += "_T_WE"
    if parameters[0] == "7":
        spp4 += "_DFXX"
    if parameters[0] == 8:
        spp4 += "_DFYY"
    if parameters[0] == "9":
        spp4 += "_DFXY"
    spp4 += ".grw"
    print("Current file name:", spp4)

    if os.path.isfile("RESULTS/" + spp4):
        # TODO: не забыть поменять константу на ввод с клавы
        # lit = input("FILE " + spp4 + " already exist! Overwrite it? (Y or N): ")
        lit = 'y'
        if lit.upper() != "Y" and lit.upper() != "YES":
            error_end("file_exist")
    if OL == "Y":
        fp = open("RESULTS/" + spp4, "w")
        # TODO: пока наполнение файла и то, как это делается оставлю как в оригинале. (надеюсь, не навеки)
        print("prAntares V0.1 ================================================ ", datetime.datetime.now(), file=fp)
        if point == 1:
            print("\nSTATION:", spp3.strip(), file=fp)
            print("LATITUDE:", teta1, "degrees.", file=fp)
            print("LONGITUDE:", lambda1, "degrees.", file=fp)
            print("HEIGHT:", alt, "metres.", file=fp)
            print("_______________________________________________", file=fp)
        if parameters[0] == "G":
            print("COMPONENT             G  (GRAVITY), nm/s**2", file=fp)
        if parameters[0] == "T":
            print("COMPONENT             T   (TILT),   nRad", file=fp)
        if parameters[0] == 2:
            print("COMPONENT             2  (VERTICAL DISPLACEMENT), mm", file=fp)
        if parameters[0] == 3:
            print("COMPONENT             3  (HORIZONTAL DISPLACEMENT SN), mm", file=fp)
        if parameters[0] == 4:
            print("COMPONENT             4  (HORIZONTAL DISPLACEMENT WE), mm", file=fp)
        if parameters[0] == 5:
            print("COMPONENT             5  (TILT SN), nano radians", file=fp)
        if parameters[0] == 6:
            print("COMPONENT             6  (TILT WE), nano radians", file=fp)
        if parameters[0] == 6:
            print("COMPONENT             7  (HORIZONTAL DEFORMATION XX), nanostrain", file=fp)
        if parameters[0] == 8:
            print("COMPONENT             8  (HORIZONTAL DEFORMATION YY), nanostrain", file=fp)
        if parameters[0] == 9:
            print("COMPONENT             9  (SHEAR  DEFORMATION XY), nanostrain", file=fp)
        if parameters[8] == "Y":
            print("Mass Correction       Y", file=fp)
        elif parameters[8] == "N":
            print("Mass Correction       N", file=fp)
        if parameters[2] == "L":
            print("PHASE is related to   L   (LOCAL),  degrees", file=fp)
        elif parameters[2] == "G":
            print("PHASE is related to   G   (GREENWICH),  degrees", file=fp)
        if parameters[5] == "Y":
            print("DISSIPATION           Y", file=fp)
        elif parameters[5] == "N":
            print("DISSIPATION           N", file=fp)
        if lat_dep == 1:
            print("LATITUDE DEPENDENCE:  YES", file=fp)
        elif lat_dep == 0:
            print("LATITUDE DEPENDENCE:  NO", file=fp)
        # TODO: добавить код и для остальных моделей, тк пока ради теста я добавил только FES2014 и IASP
        # Модели земли (добавить PREM, AK15)
        if iasp == 1:
            print("\nEARTH MODEL:          IASP91", file=fp)
        # TODO: Океанические модели (добавить CSR3, CSR4, NAO99b, FES95, FES2012, SWI80)
        if fes2014 == 1:
            print("OCEAN MODEL:          FES2014", file=fp)
        print("ORDER OF POLYNOMS:    ", n, "\n", file=fp)
        """ Ниже снова идёт проверки по моделям (повторные,  а потому - ненужные), но я оставил как есть, чтобы сохранить 
        порядок строк в выходном файле"""
        if fes2014 == 1:
            print("<------ Input OCEAN MODEL:           FES2014/... ", file=fp)
        if iasp == 1:
            print("<------ Input LOADING DELTAFACTORS: DELTAFACTR/...", file=fp)


if __name__ == "__main__":
    print("!!!!!!!!!!!! ВНИМАНИЕ! Эта версия приложения работает только с IASP и FES2014 !!!!!!!!!!")
    main()
    # input("all done. press enter to exit.")
