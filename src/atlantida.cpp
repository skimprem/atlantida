// Legandre Polinoms+differentials PNKdif + *sin^k ==Полиномы лежандра+Присоединенные полиномы Лежандра
// polar angle teta and longitude lambda are constants
// Нормировка
// Коэффициенты разложения Ank и Bnk в узлах сетки градус на градус
// Порядок разложения n=180;
// Максимальный порядок n=1000;
// function f=1.0;
// ==Legandre polinoms2 continuous
// Precice size of dsigma=sin(teta)dteta*dlambda; sin(teta)=cos(teta)-cos(teta+dteta)
// #include"def.c"
#include <stdio.h>
#include <math.h>
// #include <cmath>
#include <time.h>
#ifdef _WIN32
#include <io.h>
#endif
#include <stdlib.h>
#include <unistd.h>
#include <limits.h> // Для параметра PATH_MAX
#include <string.h> // Для операций со строками

void strrem(char *_pSourceStr, const char *_pDelStr);
void print_fl_array(float *arr, int N);
void print_int_array(int *arr, int N);
void print_char_array(char *arr, int N);

long double PNKdif[1130][1130]; // Производные от Pnk + Pn0
long double PNK[1130][1130];    // Присоединенные полиномы Лежандра + Pn0
long double SN[100][100], EW[100][100];
long double PI = 3.14159265358979323846264338327950288419716939937510582097494459230;
long double CONST = 0.430680029588666; // 2PI*G*ro mcGal/mm
long double ANKC[1130][1130], BNKC[1130][1130], ANKS[1130][1130], BNKS[1130][1130];
long double FC[400][800], FS[400][800], FC_A[400][800], FS_A[400][800];
long double DF[10001], DF1[10001];
char spp4[49], lit, spp6[54], spp61[66], spp22[1000], spp62[66], spp23[1000], spp003[47];

long double P[97000][7][7], C[97000][7][7], A[4][4], B[4], RA[35000], ROR[35000], VS[35000];
float FREQ1[1000], FREQ2[1000], DLT[1000];
char aa1[1000], bb1[1000], cc1[1000], dd1[1000];
long double VALUE1[1205];
long double VALUE2[1205];
long double REZULTS[1205];

int delta_lat(char DataPath[]) {
    long double DATA, LAT1, LAT2, LAT3, DRLAT, lt, LATITUDE;
    char fullpath[1000];
    int NTETA = 901, n, i; // Number of latitudes
    int Nmin = 2, NLAT;
    int NMAX = 1200;
    int md, h;
    FILE *np, *kp, *sp, *rp;

    // Open MODEL.txt and LAT.txt
    sprintf(fullpath, "%s%s", DataPath, "DELTA_LAT/MODEL.txt");
    sp = fopen(fullpath, "r");
    sprintf(fullpath, "%s%s", DataPath, "DELTA_LAT/LAT.txt");
    rp = fopen(fullpath, "r");

    if (sp == NULL || rp == NULL) {
        perror("Error opening MODEL.txt or LAT.txt");
        return 1;
    }

    fscanf(sp, "%d%d", &md, &h);
    fscanf(rp, "%Lf", &lt);
    fclose(sp);
    fclose(rp);

    LATITUDE = fabsl(90.0 - lt);

    // Determine the correct file based on md and h
    if (md == 1 && h == 1) {
        sprintf(fullpath, "%s%s", DataPath, "DELTA_LAT/LLR_IASP91_12H_01DEG_ALL.txt");
    } else if (md == 1 && h == 2) {
        sprintf(fullpath, "%s%s", DataPath, "DELTA_LAT/LLR_IASP91_24H_01DEG_ALL.txt");
    } else if (md == 2 && h == 1) {
        sprintf(fullpath, "%s%s", DataPath, "DELTA_LAT/LLR_PREM_12H_01DEG_ALL.txt");
    } else if (md == 2 && h == 2) {
        sprintf(fullpath, "%s%s", DataPath, "DELTA_LAT/LLR_PREM_24H_01DEG_ALL.txt");
    }

    // Open the selected file
    np = fopen(fullpath, "r");
    if (np == NULL) {
        perror("Error opening data file");
        return 1;
    }

    // Open DELTA.txt for writing
    sprintf(fullpath, "%s%s", DataPath, "DELTA_LAT/DELTA.txt");
    kp = fopen(fullpath, "w");
    if (kp == NULL) {
        perror("Error opening DELTA.txt");
        fclose(np);
        return 1;
    }

    // Calculate LAT1 and NLAT
    LAT1 = LATITUDE * 10.0;
    NLAT = (int)LAT1;
    DRLAT = LAT1 - NLAT * 1.0;

    // Read and process data
    for (n = 0; n <= NLAT - 1; n++) {
        fscanf(np, "%Lf", &LAT2);
        for (i = 0; i <= NMAX; i++) {
            fscanf(np, "%Lf\n", &DATA);
            VALUE1[i] = DATA;
        }
    }

    fscanf(np, "%Lf", &LAT2);
    for (i = 0; i <= NMAX; i++) {
        fscanf(np, "%Lf\n", &DATA);
        VALUE1[i] = DATA;
    }

    fscanf(np, "%Lf", &LAT3);
    for (i = 0; i <= NMAX; i++) {
        fscanf(np, "%Lf\n", &DATA);
        VALUE2[i] = DATA;
    }

    // Calculate results
    for (i = 0; i <= NMAX; i++) {
        REZULTS[i] = ((LATITUDE - LAT2) * VALUE2[i] + (LAT3 - LATITUDE) * VALUE1[i]) / 0.1;
        fprintf(kp, "%d %.10Le\n", i, REZULTS[i]);
    }

    // Close files
    fclose(kp);
    fclose(np);

    return 0;
}


int delta(char IniPath[], char DataPath[])
{
        // int system(const char *);
        char t, aa, bb, cc, dd, spp2[120], OL, ROWS, LD, lit, GG1;
        char fullpath[1000];
        int N, i, j, kol, k, kk, kkk, q, p, NN, ss, ttt, num, ppp;
        float fq1, fq2, koef, koef2, koef3, FREQ_START, FREQ_FIN, LAT, LONG, ALT, h0, hpl, l0, lpl;
        long double TETA, STEP_TETA;
        int PREM, IASP, AK15, LAT_DEP; // кошарота; Шаг; Количество широт
        long double p2, PSI, ga, delta, delta3, delta4, eps, deps;
        long double aaa, bbb, ccc, epsmantle;
        long double T, R, KF1, KF2, KF3, KF4, KF5, KF6, KF7, KF8, KF9, KF10, KF11, KF12, KF13, KF14, KF15, G1, RC, NU, ROC, VSTR;
        long double GM_NORM, RM_NORM, D, F, W, AA, K, S, BB;
        long double DETA, DELTAH, HNORM, H, DELTAT, DELTAR, TNORM, RNORM, K1, L, KB, LB;
        long double N11, N22, G;
        FILE *fp, *lp, *kf, *pr, *tst, *ir;

        printf("delta program ...\n");

        tst = fopen("PROLET.GRW", "w");
        if (tst == NULL)
        {
                perror("Error opening file: ");
        }
        else
        {
                printf("File PROLET.GRW opened for writing\n");
        };
        // mst=fopen("/ATLANTIDA31/my_test.txt","w");
        // Reading of INI.TXT
        ir = fopen(IniPath, "r");
        fgets(spp2, 100, ir);
        fscanf(ir, "%c %c %c\n", &OL, &ROWS, &LD);
        if (LD == 'Y')
                LAT_DEP = 1;
        if (LD == 'N')
                LAT_DEP = 0;

        fgets(spp2, 100, ir);
        fscanf(ir, "%f %f %f\n", &LAT, &LONG, &ALT);

        if (LAT >= 0)
                TETA = (90.0 - LAT) * PI / 180.0;
        if (LAT < 0)
                TETA = (90.0 + LAT) * PI / 180.0;
        LAT = LAT * PI / 180.0;
        // fprintf(tst,"%.5Lf\n",TETA*180.0/PI);
        // if(LAT_DEP==0)  TETA=45.0*PI/180.0;
        // fgets(spp2,100,ir);
        fscanf(ir, "%c", &GG1);
        fgets(spp2, 100, ir);
        fgets(spp2, 100, ir);
        fscanf(ir, "%c", &lit);
        fgets(spp2, 100, ir);
        if (lit == 'P')
                PREM = 1;
        if (lit == 'I')
                IASP = 1;
        if (lit == 'A')
                AK15 = 1;
        fgets(spp2, 100, ir);
        fgets(spp2, 100, ir);
        fgets(spp2, 100, ir);
        fscanf(ir, "%f %f", &FREQ_START, &FREQ_FIN);

        if (PREM == 1 && GG1 == 'G')
        {
                sprintf(fullpath, "%s%s", DataPath, "DELTA_LAT/PREM_koef_NEW.txt");
                NN = 86741;
        }
        if (IASP == 1 && GG1 == 'G')
        {
                sprintf(fullpath, "%s%s", DataPath, "DELTA_LAT/IASP_koef_NEW.txt");
                NN = 86739;
        }
        if (AK15 == 1 && GG1 == 'G')
        {
                sprintf(fullpath, "%s%s", DataPath, "DELTA_LAT/IASP_koef_NEW.txt");
                NN = 86742;
        }

        if (PREM == 1 && GG1 == '2')
        {
                sprintf(fullpath, "%s%s", DataPath, "DELTA_LAT/PREM_koef_NEW_H.txt");
                NN = 86741;
        }
        if (IASP == 1 && GG1 == '2')
        {
                sprintf(fullpath, "%s%s", DataPath, "DELTA_LAT/IASP_koef_NEW_H.txt");
                NN = 86739;
        }
        if (AK15 == 1 && GG1 == '2')
        {
                sprintf(fullpath, "%s%s", DataPath, "DELTA_LAT/IASP_koef_NEW_H.txt");
                NN = 86742;
        }

        if (PREM == 1 && (GG1 == '3' || GG1 == '4'))
        {
                sprintf(fullpath, "%s%s", DataPath, "DELTA_LAT/PREM_koef_NEW_L.txt");
                NN = 86741;
        }
        if (IASP == 1 && (GG1 == '3' || GG1 == '4'))
        {
                sprintf(fullpath, "%s%s", DataPath, "DELTA_LAT/IASP_koef_NEW_L.txt");
                NN = 86739;
        }
        if (AK15 == 1 && (GG1 == '3' || GG1 == '4'))
        {
                sprintf(fullpath, "%s%s", DataPath, "DELTA_LAT/IASP_koef_NEW_L.txt");
                NN = 86742;
        }

        if (PREM == 1 && (GG1 == '5' || GG1 == '6'))
        {
                sprintf(fullpath, "%s%s", DataPath, "DELTA_LAT/PREM_koef_NEW_GAMMA.txt");
                NN = 86741;
        }
        if (IASP == 1 && (GG1 == '5' || GG1 == '6'))
        {
                sprintf(fullpath, "%s%s", DataPath, "DELTA_LAT/IASP_koef_NEW_GAMMA.txt");
                NN = 86739;
        }
        if (AK15 == 1 && (GG1 == '5' || GG1 == '6'))
        {
                sprintf(fullpath, "%s%s", DataPath, "DELTA_LAT/IASP_koef_NEW_GAMMA.txt");
                NN = 86742;
        }

        if (PREM == 1 && (GG1 == '7' || GG1 == '8' || GG1 == '9'))
        {
                sprintf(fullpath, "%s%s", DataPath, "DELTA_LAT/PREM_koef_NEW_H_and_L.txt");
                NN = 86741;
        }
        if (IASP == 1 && (GG1 == '7' || GG1 == '8' || GG1 == '9'))
        {
                sprintf(fullpath, "%s%s", DataPath, "/DELTA_LAT/IASP_koef_NEW_H_and_L.txt");
                NN = 86739;
        }
        kf = fopen(fullpath, "r");

        G1 = 3.0;
        if (IASP == 1)
        {
                ROC = 1.79593681547752;
                VSTR = -1.08830607005315;
                epsmantle = 0.00254733497111952;
        }
        if (PREM == 1)
        {
                ROC = 1.79593681547752;
                VSTR = -1.08830607005315;
                epsmantle = 0.00254733497111952;
        }
        if (AK15 == 1)
        {
                ROC = 1.79593681547752;
                VSTR = -1.08830607005315;
                epsmantle = 0.00254810817950952;
        }

        RC = 0.546225082404646;
        // NU=-0.373374926;
        // ROC=1.79521464253676;
        // VSTR=-1.08786844600213;
        GM_NORM = 1.00;
        RM_NORM = 1.00;

        // if(IASP==1)np=fopen("LLR_IASP91_12H.txt","w");
        // if(PREM==1)np=fopen("LLR_PREM_12H.txt","w");

        // kp=fopen("proverka.txt","w");

        sprintf(fullpath, "%s%s", DataPath, "/DELTA_LAT/nu.txt");
        lp = fopen(fullpath, "r");
        for (i = 1; i <= 34803; i++)
        {
                fscanf(lp, "%Lf %Lf %Lf\n", &aaa, &bbb, &ccc);
                RA[i] = aaa;
                ROR[i] = bbb;
                VS[i] = ccc;
        }
        fclose(lp);

        p2 = (1.0 / 3.0 - cos(TETA) * cos(TETA)); // Знак минус - вторая редакция

        for (N = 2; N <= 4; N++) // Цикл по порядку n
        {
                D = 0.0;
                F = 0.0;
                W = 0.0;
                AA = 0.0;
                K = 0.0;
                S = 0.0;
                BB = 0.0;
                K1 = 0.0;
                L = 0.0;
                DETA = 0.0;
                DELTAH = 0.0;
                HNORM = 0.0;
                H = 0.0;
                DELTAT = 0.0;
                DELTAR = 0.0;
                TNORM = 0.0;
                RNORM = 0.0;
                KB = 0.0;
                LB = 0.0;
                N11 = 0.0;
                N22 = 0.0;
                // N=200;
                N11 = N + 1;
                N22 = N + 2;

                // k=1;
                // j=1;
                // i=1;
                kol = 0;
                T = 0.0;
                R = 0.0;
                KF1 = 0.0;
                KF2 = 0.0;
                KF3 = 0.0;
                KF4 = 0.0;
                KF5 = 0.0;
                KF6 = 0.0;
                KF7 = 0.0;
                KF8 = 0.0;
                KF9 = 0.0;

                if (PREM == 1 && N == 2)
                        sprintf(fullpath, "%s%s", DataPath, "/DELTA_LAT/KF_PREM_12H_LAT_NEW2.txt");
                fp = fopen(fullpath, "rt");
                if (AK15 == 1 && N == 2)
                        sprintf(fullpath, "%s%s", DataPath, "/DELTA_LAT/KF_AK135_12H_LAT_NEW_333_tau.txt");
                fp = fopen(fullpath, "rt");
                if (IASP == 1 && N == 2)
                        sprintf(fullpath, "%s%s", DataPath, "/DELTA_LAT/KF_IASP_12H_LAT_NEW6.txt");
                fp = fopen(fullpath, "rt");
                if (PREM == 1 && N == 3)
                        sprintf(fullpath, "%s%s", DataPath, "/DELTA_LAT/KF_PREM_12H_LAT_NEW_M3_tau.txt");
                fp = fopen(fullpath, "rt");
                if (IASP == 1 && N == 3)
                        sprintf(fullpath, "%s%s", DataPath, "/DELTA_LAT/KF_IASP_12H_LAT_NEW_M3_tau.txt");
                fp = fopen(fullpath, "rt");
                if (AK15 == 1 && N == 3)
                        sprintf(fullpath, "%s%s", DataPath, "/DELTA_LAT/KF_IASP_12H_LAT_NEW_M3_tau.txt");
                fp = fopen(fullpath, "rt");
                if (PREM == 1 && N == 4)
                        sprintf(fullpath, "%s%s", DataPath, "/DELTA_LAT/KF_PREM_12H_LAT_NEW_M4_tau.txt");
                fp = fopen(fullpath, "rt");
                if (IASP == 1 && N == 4)
                        sprintf(fullpath, "%s%s", DataPath, "/DELTA_LAT/KF_IASP_LAT_NEW_M4_tau.txt");
                fp = fopen(fullpath, "rt");
                if (AK15 == 1 && N == 4)
                        sprintf(fullpath, "%s%s", DataPath, "/DELTA_LAT/KF_IASP_LAT_NEW_M4_tau.txt");
                fp = fopen(fullpath, "rt");

                if (N <= 140)
                {
                        NU = 0.0;
                        for (i = 110; i <= 34803; i++)
                        {
                                ss = i - 1;
                                NU = NU - (NU * NU + 2.0 * (1.0 * N + 1.0) * NU / RA[i] + G1 * ROR[i] / VS[i]) * (RA[i] - RA[ss]);
                        }
                }
                if (N > 140)
                        NU = 0.0;

                G = ROC / (N * (2.0 * N + 1.0));
                // printf("n=%d nteta=%d\r",N,ttt);

                for (i = 1; i <= 2; i++)
                {
                        do
                        {
                                fscanf(fp, "%c", &t);
                        } while (t != '\n');
                }
                for (k = 1; k <= NN; k++)
                {
                        for (i = 1; i <= 6; i++)
                        {
                                for (j = 1; j <= 6; j++)
                                {
                                        P[k][i][j] = 0.0;
                                        C[k][i][j] = 0.0;
                                }
                        }
                }

                for (k = 1; k <= NN; k++)
                {

                        fscanf(fp, "%Lf %Lf %Lf %Lf %Lf %Lf %Lf %Lf %Lf %Lf %Lf %Lf %Lf %Lf %Lf %Lf %Lf %Lf %Lf\n", &T, &R, &KF1, &KF2, &KF3, &KF4, &KF5, &KF6, &KF7, &KF8, &KF9, &KF10, &KF11, &KF12, &eps, &deps, &KF13, &KF14, &KF15);
                        // fprintf(kp,"%Le %Le %Le %Le %Le %Le %Le %Le %Le %Le %Le %Le %Le %Le\n",T,R,KF1,KF2,KF3,KF4,KF5,KF6,KF7,KF8,KF9,KF10,KF11,KF12);
                        // KF2=KF2+3.0*KF1*eps*R*p2;

                        KF1 = KF1 * (1 - eps * p2);
                        PSI = KF1 * KF5 * (KF11 - 3.0 * R * KF12) * p2 / 2.0 /*-6.0*eps*p2*/;
                        if (k == 1)
                                VSTR = KF2 + KF10 * p2 + KF12 * (2.0 + 3.0 * p2) / 3.0;
                        if (k == NN)
                                ga = KF2 + KF10 * p2 + KF12 * (2.0 + 3.0 * p2) / 3.0;
                        // deps=0.0;
                        // fprintf(kp,"\n");
                        P[k][1][1] = (1.0 / R) * (1.0 * N - 2.0 * KF3) * T + 1.0;
                        P[k][1][2] = 1.0 * (N * (1.0 * N + 1.0) - PSI) * (1.0 / (R * R)) * KF3 * T / (2.0 * N + 1.0);
                        P[k][1][3] = 0.0;
                        P[k][1][4] = 0.0;
                        P[k][1][5] = 0.0;
                        P[k][1][6] = 1.0 * N * KF4 * T;
                        P[k][2][1] = (-1.0) * (2.0 * N + 1.0) * T;
                        P[k][2][2] = (1.0 / R) * (1.0 * N + 2.0) * T + 1.0;
                        P[k][2][3] = 0.0;
                        P[k][2][4] = 0.0;
                        P[k][2][5] = (1.0 * N / (R * R * KF8)) * T;
                        P[k][2][6] = 0.0;
                        P[k][3][1] = G1 * KF1 * (2.0 * N + 1.0) * T;
                        P[k][3][2] = 0.0;
                        P[k][3][3] = (1.0 * N / R) * T + 1.0;
                        P[k][3][4] = (1.0 / (R * R)) * (1.0 * N + 1.0) * T;
                        P[k][3][5] = 0.0;
                        P[k][3][6] = 0.0;
                        P[k][4][1] = 0.0;                                                           // caiaia ciaea
                        P[k][4][2] = ((PSI - 3.0 * eps * p2) / (N + 1.0) - 1.0 * N) * G1 * KF1 * T; // caiaia ciaea
                        P[k][4][3] = (N)*T;                                                         // caiaia ciaea
                        P[k][4][4] = (N / R) * T + 1.0;                                             // caiaia ciaea
                        P[k][4][5] = 0.0;
                        P[k][4][6] = 0.0;
                        // P[k][5][1]=(-1.0)*((2.0*R*KF6+KF1*R*R*(KF2+KF10*p2+KF12*(2.0+3.0*p2)/3.0))*(2.0*N+1.0)/N)*T;
                        P[k][5][1] = (-1.0) * (2.0 * R * KF6 + KF1 * R * R * (KF2 + KF10 * p2 + KF12 * (2.0 + 3.0 * p2) / 3.0) /*-2.0*KF1*KF12*R*R*sin(TETA)*sin(TETA)*/) * (2.0 * N + 1.0) * T / N;
                        if (N == 2)
                                P[k][5][2] = ((1.0 * N + 1.0) * 2.0 * KF7 + 2.0 * KF8 * (1.0 * N * N + 1.0 * N - 1.0) / N - 4.0 * KF9 * (KF3 / KF4 + KF8) * (PSI) / N - 2.0 * KF1 * R * KF12 * sin(TETA) * sin(TETA) / N) * T; // caiaia ciaea   auei    -6.0*eps*p2*KF8/N
                        if (N == 3)
                                P[k][5][2] = ((1.0 * N + 1.0) * 2.0 * KF7 + 2.0 * KF8 * (1.0 * N * N + 1.0 * N - 1.0) / N - 4.0 * KF9 * (KF3 / KF4 + KF8) * (PSI) / N - KF1 * R * KF12 * (9.0 - 4.0 * cos(TETA) * cos(TETA)) / N) * T;
                        if (N == 4)
                                P[k][5][2] = ((1.0 * N + 1.0) * 2.0 * KF7 + 2.0 * KF8 * (1.0 * N * N + 1.0 * N - 1.0) / N - 4.0 * KF9 * (KF3 / KF4 + KF8) * (PSI) / N - 4.0 * KF1 * R * KF12 * (4.0 - cos(TETA) * cos(TETA)) / N) * T;
                        P[k][5][3] = (-1.0) * KF1 * R * R / N * T;
                        P[k][5][4] = 0.0;
                        P[k][5][5] = (N / R) * T + 1.0; // caiaia ciaea
                        P[k][5][6] = (-1.0) * R * R * KF3 * (2.0 * N + 1.0) * T;
                        if (N == 2)
                                P[k][6][1] = (((4.0 / (R * R)) * KF8 + (4.0 / R) * KF1 * (KF2 + KF10 * p2 + KF12 * (2.0 + 3.0 * p2) / 3.0) + (8.0 / (R * R)) * KF3 * KF8 + 2.0 * KF8 * PSI / (R * R) - 2.0 * KF1 * KF12 / R - 4.0 * KF1 * KF12 * cos(TETA) * cos(TETA) / R) / N) * T;
                        if (N == 3)
                                P[k][6][1] = (((4.0 / (R * R)) * KF8 + (4.0 / R) * KF1 * (KF2 + KF10 * p2 + KF12 * (2.0 + 3.0 * p2) / 3.0) + (8.0 / (R * R)) * KF3 * KF8 + 2.0 * KF8 * PSI / (R * R) - 2.0 * KF1 * KF12 / R - 1.0 * KF1 * KF12 * (9.0 - 4.0 * sin(TETA) * sin(TETA)) / R) / N) * T;
                        if (N == 4)
                                P[k][6][1] = (((4.0 / (R * R)) * KF8 + (4.0 / R) * KF1 * (KF2 + KF10 * p2 + KF12 * (2.0 + 3.0 * p2) / 3.0) + (8.0 / (R * R)) * KF3 * KF8 + 2.0 * KF8 * PSI / (R * R) - 2.0 * KF1 * KF12 / R - 4.0 * KF1 * KF12 * (4.0 - sin(TETA) * sin(TETA)) / R) / N) * T;
                        // P[k][6][1]=((4.0/(R*R)*KF8+4.0/R*KF1*(KF2+KF10*p2+KF12*(2.0+3.0*p2)/3.0)+(8.0/(R*R))*KF3*KF8+2.0*KF8*PSI-2.0*KF1*KF12/R-4.0*KF1*KF12*cos(TETA)*cos(TETA)/R)/N)*T;
                        P[k][6][2] = ((-1.0) / (R * R)) * ((KF1 * (KF2 + KF10 * p2 + KF12 * (2.0 + 3.0 * p2) / 3.0) + (2.0 / R) * KF8 + (4.0 / R) * KF3 * KF8) * (1.0 * N + 1.0 - (PSI) / N) + PSI * KF8 * (2.0 * KF8 / KF1) * KF13 / N) * T / (2.0 * N + 1.0) /*+8.0*KF1*KF12*cos(TETA)*cos(TETA)*T/(R*R*N*(2.0*N+1.0))*/;
                        // P[k][6][2]=((-1.0)/(R*R))*(KF1*(KF2+KF10*p2+KF12*(2.0+3.0*p2)/3.0)+(2.0/R)*KF8+(4.0/R)*KF3*KF8)*((1.0*N+1.0-PSI/N)/(2.0*N+1.0))*T+8.0*KF1*KF12*cos(TETA)*cos(TETA)*T/(R*R*N*(2.0*N+1.0));
                        P[k][6][3] = 0.0;
                        P[k][6][4] = ((-1.0) * KF1 / (R * R)) * (1.0 * N + 1.0) / (1.0 * N * (2.0 * N + 1.0)) * T;
                        P[k][6][5] = ((1.0 / (R * R * R * R)) * N * (1.0 * N + 1.0) / (2.0 * N + 1.0)) * T;
                        P[k][6][6] = (1.0 / R) * (1.0 * N - 4.0 * KF8 * KF4) * T + 1.0; // caiaia ciaea
                }
                // fprintf(kp,"%Le %Le\n",VSTR, ga);
                // for(k=1;k<=NN;k++){for(i=1;i<=6;i++){for(j=1;j<=6;j++){fprintf(kp,"%.17le ",P[k][i][j]);}}fprintf(kp,"\n");}

                kol = k - 1;

                for (i = 1; i <= 6; i++)
                {
                        for (j = 1; j <= 6; j++)
                        {
                                C[NN][i][j] = P[NN][i][j];
                        }
                }

                for (p = NN; p >= 2; p--)
                {
                        q = p - 1;
                        C[q][i][k] = 0.0;
                        for (i = 1; i <= 6; i++)
                        {
                                for (k = 1; k <= 6; k++)
                                {
                                        for (j = 1; j <= 6; j++)
                                        {

                                                C[q][i][k] = C[q][i][k] + P[q][i][j] * C[p][j][k];
                                        }
                                }
                        }
                }

                // for(k=1;k<=NN;k++){for(i=1;i<=6;i++){for(j=1;j<=6;j++){fprintf(kp,"%.17le ",C[k][i][j]);}}fprintf(kp,"\n");}
                T = 0.0;
                R = 0.0;
                // D=((-1.0)/(3.0*N))*(GM_NORM*GM_NORM)*powl(RM_NORM,N11);    for loading
                D = 0.0; // for volume
                F = (RC * (N + RC * NU)) / (N + 1);
                W = ROC * (1.0 - epsmantle * p2) / (N * (2.0 * N + 1));                      // замена знака
                AA = ((2.0 * N + 1) / (N + 1)) * (-ga);                                      //*-ga
                K = G1 * ROC * RC * RC * (1.0 - epsmantle * p2) * ((2.0 * N + 1) / (N + 1)); // замена знака
                S = (ROC * (1.0 - epsmantle * p2) * VSTR) / N;                               // замена знака
                BB = RM_NORM;
                for (i = 1; i <= 3; i++)
                {
                        for (j = 1; j <= 3; j++)
                        {
                                A[i][j] = 0.0;
                        }
                }
                for (j = 1; j <= 3; j++)
                {
                        B[j] = 0.0;
                }
                i = 2;
                A[1][1] = F * C[i][3][1] - K * C[i][1][1] - C[i][4][1];
                A[1][2] = F * C[i][3][2] - K * C[i][1][2] - C[i][4][2];
                A[1][3] = F * (C[i][3][3] - C[i][3][4] * BB) - K * (C[i][1][3] - C[i][1][4] * BB) + C[i][4][4] * BB - C[i][4][3];
                B[1] = AA * (C[i][4][4] + K * C[i][1][4] - F * C[i][3][4]) + D * (C[i][4][6] + K * C[i][1][6] - F * C[i][3][6]);
                A[2][1] = C[i][5][1];
                A[2][2] = C[i][5][2];
                A[2][3] = C[i][5][3] - C[i][5][4] * BB;
                B[2] = (-1.0) * C[i][5][4] * AA - C[i][5][6] * D;
                A[3][1] = (-1.0) * (W * C[i][3][1] + S * C[i][1][1] + C[i][6][1]);
                A[3][2] = (-1.0) * (W * C[i][3][2] + S * C[i][1][2] + C[i][6][2]);
                A[3][3] = (-1.0) * (W * (C[i][3][3] - BB * C[i][3][4]) + S * (C[i][1][3] - BB * C[i][1][4]) + C[i][6][3] - BB * C[i][6][4]);
                // fprintf(np, "W=%.14le C[1][3][3]=%.14le C[1][3][4]=%.14le BB=%.14le S=%.14le C[1][1][3]=%.14le C[1][1][4]=%.14le C[1][6][3]=%.14le C[1][6][4]=%.14le\n",W,C[1][3][3],C[1][3][4],BB,S,C[1][1][3],C[1][1][4],C[1][6][3],C[1][6][4]);
                B[3] = AA * (C[i][6][4] + S * C[i][1][4] + W * C[i][3][4]) + D * (C[i][6][6] + S * C[i][1][6] + W * C[i][3][6]);
                DETA = A[1][1] * (A[2][2] * A[3][3] - A[2][3] * A[3][2]) - A[1][2] * (A[2][1] * A[3][3] - A[2][3] * A[3][1]) + A[1][3] * (A[2][1] * A[3][2] - A[2][2] * A[3][1]);
                DELTAH = B[1] * (A[2][2] * A[3][3] - A[2][3] * A[3][2]) - A[1][2] * (B[2] * A[3][3] - A[2][3] * B[3]) + A[1][3] * (B[2] * A[3][2] - A[2][2] * B[3]);
                HNORM = DELTAH / DETA;
                DELTAT = A[1][1] * (B[2] * A[3][3] - A[2][3] * B[3]) - B[1] * (A[2][1] * A[3][3] - A[2][3] * A[3][1]) + A[1][3] * (A[2][1] * B[3] - B[2] * A[3][1]);
                TNORM = DELTAT / DETA;
                DELTAR = A[1][1] * (A[2][2] * B[3] - B[2] * A[3][2]) - A[1][2] * (A[2][1] * B[3] - B[2] * A[3][1]) + B[1] * (A[2][1] * A[3][2] - A[2][2] * A[3][1]);
                RNORM = DELTAR / DETA;
                H = (HNORM * (2.0 * N + 1)) / powl(RM_NORM, N);
                T = TNORM / powl(RM_NORM, N);
                R = RNORM / powl(RM_NORM, N);
                K1 = R - GM_NORM * RM_NORM;
                L = H;
                // KB=(-1.0)*N*K1*1000;      for loading
                // LB=(-1.0)*L*1000;
                KB = K1; // volume
                LB = L;

                // fprintf(np, "D=%.14le F=%.14le W=%.14le AA=%.14le K=%.14le S=%.14le BB=%.14le\n",D,F,W,AA,K,S,BB);

                /*k=1;
                for(i=1; i<=6; i++)
                        {
                                //fprintf(np,"C = \n");
                                for(j=1; j<=6; j++)
                                {
                                        fprintf(np, "%.14le  ", C[k][i][j]);
                                }
                                //fprintf(np,"\n");
                } */

                /*for(i=1; i<=3; i++)
                        {
                                //fprintf(np,"A= \n");
                                for(j=1; j<=3; j++)
                                {
                                        fprintf(np, "%.14le  ", A[i][j]);
                                }

                }

                fprintf(np,"\n");
                                //fprintf(np,"B = \n");
                                for(j=1; j<=3; j++)
                                {
                                        fprintf(np, "%.14le  ", B[j]);
                                }
                                fprintf(np,"\n"); */

                // fprintf(np, "DETA=%.14le DELTAH=%.14le HNORM=%.14le DELTAT=%.14le TNORM=%.14le DELTAR=%.14le\n",DETA,DELTAH,HNORM,DELTAT,TNORM,DELTAR);
                // fprintf(np, "RNORM=%.14le H=%.14le T=%.14le R=%.14le K1=%.14le L=%.14le\n",RNORM,H,T,R,K1,L);

                // delta=1.0+LB-1.5*KB;
                // fprintf(np, "NO_NUT_CORR %d   %.4Lf %.14Le %.14Le %.14Le %.14Le %.14Le\n",N,TETA*180.0/PI,p2,KB,LB,T,delta);
                // if(N==2) {LB=LB+0.00054; KB=KB+0.00019;}
                if (N == 2)
                {
                        delta = 1.0 + LB - 1.5 * KB;
                }
                if (N == 3)
                {
                        delta3 = 1.0 + (2.0 / 3.0) * LB - (4.0 / 3.0) * KB;
                }
                if (N == 4)
                {
                        delta4 = 1.0 + (1.0 / 2.0) * LB - (5.0 / 4.0) * KB;
                }
                // fprintf(np, "YES NUT CORR%d  %.4Lf %.14Le %.14Le %.14Le %.14Le %.14Le\n",N,TETA*180.0/PI,p2,KB,LB,T,delta);

                // fprintf(fp,"LAYER=%d F=%.16lE G=%.16lE H=%.16lE DELTA=%.16lE DELTAA=%.16lE DELTAB=%.16lE DELAC=%.16lE a=%.26lE b=%.26lE c=%.26lE\n",j,F[i][j],G[i][j],H[i][j],DELTA[i][j],DELTAA[i][j],DELTAB[i][j],DELTAC[i][j],AA[i][j],BB[i][j],CC[i][j]);
                // for(k=1; k<=kol; k++)
                //{
                //	for(i=1; i<=6; i++)
                //	{
                //		for(j=1; j<=6; j++)
                //		{
                //			fprintf(np, "%.14le ", C[k][i][j]);
                //		}

                //	}
                //	fprintf(np,"\n");
                //}
                fclose(fp);
        }

        // fclose(np);

        // Delta-factors of waves calculations
        ppp = 0;
        for (i = 1; i <= 276; i++)
        {
                if (GG1 == 'G' || GG1 == '2' || GG1 == '3' || GG1 == '4' || GG1 == '5' || GG1 == '6')
                {
                        fscanf(kf, "%d %f %f %f %f %f %c%c%c%c\n", &num, &fq1, &fq2, &koef, &koef2, &koef3, &aa, &bb, &cc, &dd);
                }
                if (GG1 == '7' || GG1 == '8' || GG1 == '9')
                {
                        fscanf(kf, "%d %f %f %f %f %f %f %c%c%c%c\n", &num, &fq1, &fq2, &h0, &hpl, &l0, &lpl, &aa, &bb, &cc, &dd);
                }
                FREQ1[i] = fq1;
                FREQ2[i] = fq2;
                aa1[i] = aa;
                bb1[i] = bb;
                cc1[i] = cc;
                dd1[i] = dd;
                // if(i<=2)DLT[i]=koef;
                if (GG1 == 'G')
                {
                        if (i > 73)
                                DLT[i] = koef + koef2 * (1.5 * cos(TETA) * cos(TETA) - 0.5);
                        if (i >= 1 && i <= 73)
                                DLT[i] = koef + koef2 * (3.0 / (4.0 * sqrt(5.0))) * (3.0 - 30.0 * cos(TETA) * cos(TETA) + 35.0 * cos(TETA) * cos(TETA) * cos(TETA) * cos(TETA)) / (3.0 * cos(TETA) * cos(TETA) - 1.0) + koef3 * (2.0 / sqrt(5.0)) / (3.0 * cos(TETA) * cos(TETA) - 1.0);
                        // fprintf(mst,"%d %f %f %f %f %f %c%c%c%c\n",num,FREQ1[i],FREQ2[i],koef, koef2, koef3, aa1[i],bb1[i],cc1[i],dd1[i]);
                }
                if (GG1 == '2' && i <= 274)
                {
                        if (i > 72)
                                DLT[i] = koef + koef2 * (1.5 * cos(TETA) * cos(TETA) - 0.5);
                        if (i >= 1 && i <= 72 && koef > 0.4)
                                DLT[i] = koef;
                        if (i >= 1 && i <= 72 && koef < 0.4)
                                DLT[i] = koef;
                        // fprintf(mst,"%d %f %f %f %f %f %c%c%c%c\n",num,FREQ1[i],FREQ2[i],koef, koef2, koef3, aa1[i],bb1[i],cc1[i],dd1[i]);
                }
                if (GG1 == '3' && i <= 274)
                {
                        if (i >= 1 && i <= 72)
                                DLT[i] = koef + koef2 * (1.5 * cos(TETA) * cos(TETA) - 0.5);
                        if (i > 72 && i <= 172 && koef > 0.04)
                                DLT[i] = koef + 3.0 * koef2 * cos(TETA) * cos(TETA) - 1.25 * koef2 + 0.00061;
                        if (i > 72 && i <= 172 && koef < 0.04)
                                DLT[i] = koef + koef2 * (1.5 * cos(TETA) * cos(TETA) - 0.5);
                        if (i > 72 && koef > 0.04)
                                DLT[i] = koef + koef2 * (1.5 * cos(TETA) * cos(TETA) - 0.5) + 1.5 * koef2 * sin(TETA) * sin(TETA) + 0.0024;
                        if (i > 72 && koef < 0.04)
                                DLT[i] = koef + koef2 * (1.5 * cos(TETA) * cos(TETA) - 0.5);
                        // fprintf(mst,"%d %f %f %f %f %f %c%c%c%c\n",num,FREQ1[i],FREQ2[i],koef, koef2, koef3, aa1[i],bb1[i],cc1[i],dd1[i]);
                }
                if (GG1 == '4' && i <= 274)
                {
                        if (i >= 1 && i <= 72)
                                DLT[i] = 0.0;
                        if (i > 72 && i <= 172 && koef > 0.04)
                                DLT[i] = koef + koef2 * (1.5 * cos(TETA) * cos(TETA) - 0.5) - (1.0 / 3.0) * sqrtl(24.0 * PI / 5.0) * (-0.00022) + 0.00121 * cos(2.0 * TETA);
                        if (i > 72 && i <= 172 && koef < 0.04)
                                DLT[i] = koef + koef2 * (1.5 * cos(TETA) * cos(TETA) - 0.5);
                        if (i > 72 && koef > 0.04)
                                DLT[i] = koef + koef2 * (1.5 * cos(TETA) * cos(TETA) - 0.5) + 0.0024 * cos(TETA) * cos(TETA);
                        if (i > 72 && koef < 0.04)
                                DLT[i] = koef + koef2 * (1.5 * cos(TETA) * cos(TETA) - 0.5);
                        // fprintf(mst,"%d %f %f %f %f %f %c%c%c%c\n",num,FREQ1[i],FREQ2[i],koef, koef2, koef3, aa1[i],bb1[i],cc1[i],dd1[i]);
                }
                if ((GG1 == '5' || GG1 == '6') && i <= 274)
                {
                        DLT[i] = koef + koef2 * (1.5 * cos(TETA) * cos(TETA) - 0.5);
                }
                if (GG1 == '7' && i <= 274)
                {
                        if (i >= 1 && i <= 72 && h0 > 0.5)
                                DLT[i] = 3.0 * l0 * cos(2 * LAT) + h0 * (1.5 * sin(LAT) * sin(LAT) - 0.5) + sqrtl(4.0 * PI / 5.0) * 0.0001; //(20)
                        if (i >= 1 && i <= 72 && h0 < 0.5)
                                DLT[i] = -sqrtl(5.0) * (l0 * (7.5 * sin(LAT) * (2.0 * cos(LAT) * cos(LAT) - sin(LAT) * sin(LAT)) + 1.5 * sin(LAT)) + h0 * (2.5 * sin(LAT) * sin(LAT) * sin(LAT) - 1.5 * sin(LAT))); //(30)
                        if (i > 72 && i <= 172 && h0 > 0.5)
                                DLT[i] = -4.0 * (l0 + lpl / 4.0 - (h0 + hpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) / 4.0 - 3.0 * lpl * cos(2.0 * LAT) + 0.00061) * sin(2.0 * LAT); //(21)
                        if (i > 72 && i <= 172 && h0 < 0.5)
                                DLT[i] = (3.0 * sqrtl(15.0) / 16.0) * (((l0 + lpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * (11.0 - 45.0 * sin(LAT) * sin(LAT)) + (h0 + hpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * (5.0 * sin(LAT) * sin(LAT) - 1.0)) * cos(LAT)); //(31)
                        if (i >= 173 && i <= 271 && h0 > 0.5)
                                DLT[i] = -2.0 * (l0 + lpl + 0.0024) * cos(2.0 * LAT) + (h0 + hpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * cos(LAT) * cos(LAT); //(22)
                        if (i >= 173 && i <= 271 && h0 < 0.5)
                                DLT[i] = (3.0 * sqrtl(3.0) / 2.0) * ((l0 + lpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * (sin(LAT) * (2 * sin(LAT) * sin(LAT) - cos(LAT) * cos(LAT)) - 3.0 * cos(LAT) * sin(2.0 * LAT)) + (h0 + hpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * cos(LAT) * cos(LAT) * sin(LAT)); //(32)
                        if (i > 271)
                                DLT[i] = 3.0 * (l0 + lpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * cos(LAT) * (2.0 * sin(LAT) * sin(LAT) - cos(LAT) * cos(LAT)) + (h0 + hpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * cos(LAT) * cos(LAT) * cos(LAT); //(33)
                        DLT[i] = fabs(DLT[i]);
                        // fprintf(mst,"%d %f %f %f %f %f %c%c%c%c\n",num,FREQ1[i],FREQ2[i],koef, koef2, koef3, aa1[i],bb1[i],cc1[i],dd1[i]);
                        // fprintf(mst,"%d %f %f %f %f %f %f %c%c%c%c\n",num,fq1,fq2,h0, hpl, l0, lpl, aa,bb,cc,dd);
                }

                if (GG1 == '8' && i <= 274)
                {
                        if (i >= 1 && i <= 72 && h0 > 0.5)
                                DLT[i] = -3.0 * l0 * sin(LAT) * sin(LAT) + h0 * (1.5 * sin(LAT) * sin(LAT) - 0.5) + sqrtl(4.0 * PI / 5.0) * 0.0001; //(20)
                        if (i >= 1 && i <= 72 && h0 < 0.5)
                                DLT[i] = -sqrtl(5.0) * (l0 * (-7.5 * sin(LAT) * sin(LAT) * sin(LAT) + 1.5 * sin(LAT)) + h0 * (2.5 * sin(LAT) * sin(LAT) * sin(LAT) - 1.5 * sin(LAT))); //(30)
                        if (i > 72 && i <= 172 && h0 > 0.5)
                                DLT[i] = 2.0 * ((-(l0 + lpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) + sqrtl(24.0 * PI / 5.0) * 0.002 / 3.0 + 0.0012 * cos(2.0 * LAT) - (l0 + 3.0 * lpl * sin(LAT) * sin(LAT) - 1.25 * lpl + 0.00061) * cos(2 * LAT) - 0.00064) * tan(LAT) + (h0 + hpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * cos(LAT) * sin(LAT)); //(21)
                        if (i > 72 && i <= 172 && h0 < 0.5)
                                DLT[i] = (3.0 * sqrtl(15.0) / 16.0) * ((l0 + lpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * (-5.0 * sin(LAT) * sin(LAT) + 1.0 + sin(LAT) * sin(LAT) * (5.0 * sin(LAT) * sin(LAT) - 1.0 - 10.0 * cos(LAT) * cos(LAT))) / cos(LAT) + (h0 + hpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * cos(LAT) * (5.0 * sin(LAT) * sin(LAT) - 1.0)); //(31)
                        if (i >= 173 && i <= 271 && h0 > 0.5)
                                DLT[i] = -4.0 * ((l0 + lpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) + 0.0024 * sin(LAT) * sin(LAT)) + 2.0 * (l0 + lpl + 0.0024) * sin(LAT) * sin(LAT) + (h0 + hpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * cos(LAT) * cos(LAT); //(22)
                        if (i >= 173 && i <= 271 && h0 < 0.5)
                                DLT[i] = (3.0 * sqrtl(3.0) / 2.0) * ((l0 + lpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * sin(LAT) * (-4.0 + 2.0 * sin(LAT) * sin(LAT) - cos(LAT) * cos(LAT)) + (h0 + hpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * cos(LAT) * cos(LAT) * sin(LAT)); //(32)
                        if (i > 271)
                                DLT[i] = 3.0 * (l0 + lpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * cos(LAT) * (-3.0 + sin(LAT) * sin(LAT)) + (h0 + hpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * cos(LAT) * cos(LAT) * cos(LAT); //(33)
                        DLT[i] = fabs(DLT[i]);
                        // fprintf(mst,"%d %f %f %f %f %f %c%c%c%c\n",num,FREQ1[i],FREQ2[i],koef, koef2, koef3, aa1[i],bb1[i],cc1[i],dd1[i]);
                        // fprintf(mst,"%d %f %f %f %f %f %f %c%c%c%c\n",num,fq1,fq2,h0, hpl, l0, lpl, aa,bb,cc,dd);
                }

                if (GG1 == '9' && i <= 274)
                {
                        if (i >= 1 && i <= 72 && h0 > 0.5)
                                DLT[i] = 0.0; //(20)
                        if (i >= 1 && i <= 72 && h0 < 0.5)
                                DLT[i] = 0.0; //(30)
                        if (i > 72 && i <= 172 && h0 > 0.5)
                                DLT[i] = 2.0 * (-(1.5 * lpl + 2.0 * 0.0012) * sin(2.0 * LAT) * sin(LAT) - ((l0 + lpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) - sqrtl(24.0 * PI / 5.0) * 0.002 / 3.0 - 0.0012 * cos(2.0 * LAT) + 0.00064) / cos(LAT) - (l0 + 3.0 * lpl * sin(LAT) * sin(LAT) - 1.25 * lpl + 0.00061) * cos(2.0 * LAT) / cos(LAT)); //(21)
                        if (i > 72 && i <= 172 && h0 < 0.5)
                                DLT[i] = (3.0 * sqrtl(15.0) / 16.0) * 10.0 * (l0 + lpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * sin(2.0 * LAT); //(31)
                        if (i >= 173 && i <= 271 && h0 > 0.5)
                                DLT[i] = 2.0 * ((3.0 * lpl + 2.0 * 0.0024) * cos(LAT) * cos(LAT) * sin(LAT) - 2.0 * (l0 + lpl + 0.0024) * sin(LAT)); //(22)
                        if (i >= 173 && i <= 271 && h0 < 0.5)
                                DLT[i] = 3.0 * sqrtl(3.0) * (l0 + lpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * 2.0 * cos(2.0 * LAT); //(32)
                        if (i > 271)
                                DLT[i] = 6.0 * (l0 + lpl * (1.5 * sin(LAT) * sin(LAT) - 0.5)) * sin(2.0 * LAT); //(33)
                        DLT[i] = fabs(DLT[i]);
                        // fprintf(mst,"%d %f %f %f %f %f %c%c%c%c\n",num,FREQ1[i],FREQ2[i],koef, koef2, koef3, aa1[i],bb1[i],cc1[i],dd1[i]);
                        // fprintf(mst,"%d %f %f %f %f %f %f %c%c%c%c\n",num,fq1,fq2,h0, hpl, l0, lpl, aa,bb,cc,dd);
                }

                if (FREQ1[i] <= FREQ_FIN)
                {
                        if (FREQ_FIN <= FREQ2[i] && FREQ_FIN > FREQ1[i])
                        {
                                FREQ_FIN = FREQ2[i];
                        }
                        if (FREQ_START < FREQ2[i] && FREQ_START >= FREQ1[i])
                        {
                                FREQ_START = FREQ1[i];
                        }
                        // if((FREQ1[i]<FREQ_FIN && FREQ1[i]>=FREQ_START) ||  (FREQ2[i]>FREQ_START && FREQ2[i]<FREQ_FIN)) p++;
                        // if(FREQ_FIN<=FREQ2[i] && FREQ_FIN>FREQ1[i]) {ppp++; goto ffff; } //обе внутри
                        // if(FREQ1[i]<=FREQ_START && FREQ2[i]>FREQ_START && FREQ2[i]<=FREQ_FIN) ppp++;    //левая выпадает или равна, правая внутри или равна правому краю
                        // if(FREQ2[i]>=FREQ_FIN && FREQ1[i]>=FREQ_START && FREQ1[i]<FREQ_FIN) ppp++;
                        // if(FREQ_FIN<=FREQ2[i] && FREQ_FIN>FREQ1[i]) {ppp++; goto ffff; }
                        if (FREQ_START < FREQ2[i] && FREQ_START <= FREQ1[i] && GG1 == 'G')
                                ppp++;
                        if (FREQ_START < FREQ2[i] && FREQ_START <= FREQ1[i] && (GG1 == '2' || GG1 == '3' || GG1 == '4') && i <= 274)
                                ppp++;
                        if (FREQ_START < FREQ2[i] && FREQ_START <= FREQ1[i] && (GG1 == '7' || GG1 == '8' || GG1 == '9') && i <= 274)
                                ppp++;
                        if (FREQ_START < FREQ2[i] && FREQ_START <= FREQ1[i] && (GG1 == '5' || GG1 == '6') && i <= 274)
                                ppp++;
                // if(FREQ_START<FREQ2[i] && FREQ_START>=FREQ1[i]) {ppp++; goto ffff;}
                ffff:;
                }

                // fprintf(tst,"%d %.6f %.6f %.6f %c%c%c%c\n",num,fq1,fq2,koef,aa,bb,cc,dd);
        }
        // ppp=ppp-1;
        // PRINTING
        fprintf(tst, "\n");
        fprintf(tst, "C***\n");
        if (ppp >= 100)
                fprintf(tst, "  %d\n", ppp);
        if (ppp < 100 && ppp >= 10)
                fprintf(tst, "   %d\n", ppp);
        if (ppp < 10)
                fprintf(tst, "    %d\n", ppp);
        for (i = 1; i <= 276; i++)
        {
                // fprintf(tst,"TIDALPARAM=  %.6f  %.6f   %.5f    0.0000 %c%c",FREQ1[i],FREQ2[i],DLT[i],aa1[i],bb1[i]); if(cc1[i]!='x') fprintf(tst,"%c",cc1[i]); if(dd1[i]!='x') fprintf(tst,"%c",dd1[i]); fprintf(tst,"\n");
                // if(FREQ_START>=FREQ1[i] && FREQ_START<FREQ2[i]) fprintf(tst,"%d %.6f %.6f %.6f %c%c%c%c\n",i,FREQ_START,FREQ2[i],DLT[i],aa1[i],bb1[i],cc1[i],dd1[i]);
                if (FREQ1[i] < FREQ_FIN)
                {
                        // if(FREQ_FIN<FREQ2[i] && FREQ_FIN>FREQ1[i] & FREQ_START<FREQ2[i] && FREQ_START>FREQ1[i]) {fprintf(tst,"TIDALPARAM=  %.6f  %.6f   %.5f    0.0000 %c%c",FREQ1[i],FREQ2[i],DLT[i],aa1[i],bb1[i]); if(cc1[i]!='x') fprintf(tst,"%c",cc1[i]); if(dd1[i]!='x') fprintf(tst,"%c",dd1[i]); fprintf(tst,"\n"); goto fff; }
                        if (FREQ_START < FREQ2[i] && FREQ_START <= FREQ1[i] && GG1 == 'G')
                        {
                                fprintf(tst, "TIDALPARAM=  %.6f  %.6f   %.5f    0.0000 %c", FREQ1[i], FREQ2[i], DLT[i], aa1[i]);
                                if (bb1[i] != 'x')
                                        fprintf(tst, "%c", bb1[i]);
                                if (cc1[i] != 'x')
                                        fprintf(tst, "%c", cc1[i]);
                                if (dd1[i] != 'x')
                                        fprintf(tst, "%c", dd1[i]);
                                fprintf(tst, "\n");
                        }
                        if (FREQ_START < FREQ2[i] && FREQ_START <= FREQ1[i] && (GG1 == '2' || GG1 == '3' || GG1 == '4') && i <= 274)
                        {
                                fprintf(tst, "TIDALPARAM=  %.6f  %.6f   %.5f    0.0000 %c", FREQ1[i], FREQ2[i], DLT[i], aa1[i]);
                                if (bb1[i] != 'x')
                                        fprintf(tst, "%c", bb1[i]);
                                if (cc1[i] != 'x')
                                        fprintf(tst, "%c", cc1[i]);
                                if (dd1[i] != 'x')
                                        fprintf(tst, "%c", dd1[i]);
                                fprintf(tst, "\n");
                        }
                        if (FREQ_START < FREQ2[i] && FREQ_START <= FREQ1[i] && (GG1 == '5' || GG1 == '6') && i <= 274)
                        {
                                fprintf(tst, "TIDALPARAM=  %.6f  %.6f   %.5f    0.0000 %c", FREQ1[i], FREQ2[i], DLT[i], aa1[i]);
                                if (bb1[i] != 'x')
                                        fprintf(tst, "%c", bb1[i]);
                                if (cc1[i] != 'x')
                                        fprintf(tst, "%c", cc1[i]);
                                if (dd1[i] != 'x')
                                        fprintf(tst, "%c", dd1[i]);
                                fprintf(tst, "\n");
                        }
                        if (FREQ_START < FREQ2[i] && FREQ_START <= FREQ1[i] && (GG1 == '7' || GG1 == '8' || GG1 == '9') && i <= 274)
                        {
                                fprintf(tst, "TIDALPARAM=  %.6f  %.6f   %.5f    0.0000 %c", FREQ1[i], FREQ2[i], DLT[i], aa1[i]);
                                if (bb1[i] != 'x')
                                        fprintf(tst, "%c", bb1[i]);
                                if (cc1[i] != 'x')
                                        fprintf(tst, "%c", cc1[i]);
                                if (dd1[i] != 'x')
                                        fprintf(tst, "%c", dd1[i]);
                                fprintf(tst, "\n");
                        }
                        // if(FREQ_START<FREQ2[i] && FREQ_START>=FREQ1[i]) {fprintf(tst,"TIDALPARAM=  %.6f  %.6f   %.5f    0.0000 %c%c",FREQ1[i],FREQ2[i],DLT[i],aa1[i],bb1[i]); if(cc1[i]!='x') fprintf(tst,"%c",cc1[i]); if(dd1[i]!='x') fprintf(tst,"%c",dd1[i]); fprintf(tst,"\n"); }
                        // if(FREQ_START<FREQ2[i] && FREQ_START>FREQ1[i]) {fprintf(tst,"TIDALPARAM=  %.6f  %.6f   %.5f    0.0000 %c%c",FREQ_START,FREQ2[i],DLT[i],aa1[i],bb1[i]); if(cc1[i]!='x') fprintf(tst,"%c",cc1[i]); if(dd1[i]!='x') fprintf(tst,"%c",dd1[i]); fprintf(tst,"\n");  }
                        // fff:;
                }
        }
        fclose(kf);
        fclose(tst);
        return 0;
}

// int main()
int main(int argc, char *argv[])
{

        long double FUNCC, FUNCS, FUNCC_A, FUNCS_A, AMPL, AMPL_A, AMPL_SUM, FAZ, FAZ_A, FAZ_SUM, FAZG, CONST2;
        long double NSTEP_LONG, NSTEP_LAT;
        long double AMPL_SN, AMPL_EW, FAZ_SN, FAZ_EW, FAZ_A_SN, FAZ_A_EW;
        long double FUNCC_SN, FUNCS_SN, FUNCC_A_SN, FUNCS_A_SN, FUNCC_EW, FUNCS_EW, FUNCC_A_EW, FUNCS_A_EW, AMPL_A_SN, AMPL_A_EW, AMPL_SUM_SN, AMPL_SUM_EW, FAZ_SUM_SN, FAZ_SUM_EW;
        long double st, st1, GELMERT, st2; // p - P(n+1) & P(n); b - P(n-1);
        long double teta1, lambda1, dteta1, t, p, teta, lambda, stept, stepl, annc, anns, bnnc, bnns, factr, factr1, nnnn, XONDE, dbl = 1.0, LongStart, LongFin, LatStart, LatFin;
        float dlambda1, STEP_MIN, N_DAYS, freq1, freq2, freqw, fq1, fq2, FREQ1[100], FREQ2[100], koef, b1, b2;
        int alt;
        char spp3[16], spp5[50], ocean_model[120], earth_model[120], parameters[200], punkt[120];
        char fullpath[1000];
        char OL, RW, LD, aw, bw, cw, dw, aa, bb, cc, dd;
        int PREM, IASP, AK15, CSR3, CSR4, FES95, SWI80, FES2012, FES2014, NAO99b, POINT, GRID, LAT_DEP, ROWS_ROWS, nmb, wall[22], wnwn, sch, num;
        int w1, w2, w3, w4, w5, w6, w7, w8, w9, w10, w11, w12, w13, w14, w15, w16, w17, w18, w19, w20, nwave, ww, DD, MM, YYYY, pnpn;
        int n; // degree of polinoms
        int i, ii, l, j, ppp, stch1, pw;
        int k, k1, s1, s2, s3, nn, stlen;
        FILE *kpc, *kps, *fp, *lp, *tp, *ltdep, *ltmod, *tst, *fw, *pini, *rezdat, *rezprn, *rezdat1, *rezprn1, *kf;

        // Для игр с путями
        // char PathName[PATH_MAX], IniPath[8192];

        // getcwd(PathName, PATH_MAX); // Получим полный путь до директории с программой
        // printf("Current Path: %s\n", PathName);
        // Путь до ini файла
        // snprintf(IniPath, sizeof IniPath, "%s%s", PathName, "/ini.txt");
        char *IniPath = argv[1];

        printf("Path to ini.txt: %s\n", IniPath);

        // Путь к директории с данными (в будущем легко заменить на аргументы командной строки)

        char *DataPath = argv[2];
        printf("Path to Data: %s\n", DataPath);

        char *OutPath = argv[3];
        printf("Out for Data: %s\n", OutPath);

        // Проверка существования INI.TXT
        if (access(IniPath, 0) == -1)
        {
                printf("NO INI.TXT! The program terminated. Press ENTER to continue.\n");
                getchar();
                goto rg;
        }

        // reading for frequency band control (чтение для контроля полосы\диапазона частот)
        lp = fopen(IniPath, "r");
        for (i = 1; i <= 20; i++)
        {
                fscanf(lp, "%d ", &wnwn);
                wall[i] = wnwn;
        }
        fclose(lp);

        // Начало чтения INI-файла
        lp = fopen(IniPath, "r");
        fscanf(lp, "%d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d\n",
               &w1, &w2, &w3, &w4, &w5, &w6, &w7, &w8, &w9, &w10, &w11, &w12, &w13, &w14, &w15, &w16, &w17, &w18, &w19, &w20); // WAVES

        printf("Waves from INI.txt: %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d\n",
               w1, w2, w3, w4, w5, w6, w7, w8, w9, w10, w11, w12, w13, w14, w15, w16, w17, w18, w19, w20); // WAVES

        fscanf(lp, "%c %c %c\n", &OL, &RW, &LD); // Чтение OCEAN_LOAD ROWS  LAT_DEP
        printf("Y/N for OCEAN_LOADS, ROWS, LAT_DET from INI.txt: %c %c %c\n", OL, RW, LD);

        if (LD == 'Y')
                LAT_DEP = 1;
        if (LD == 'N')
                LAT_DEP = 0;
        if (RW == 'Y')
                ROWS_ROWS = 1;
        if (RW == 'N')
                ROWS_ROWS = 0;
        if (OL == 'N' && RW == 'N')
        {
                printf("NO subject to computing. OCEAN_LOAD or ROWS must be YES\n");
                getchar();
                goto rg;
        }

        i = 0;

        fgets(spp3, 16, lp);
        printf("Station name from ini.txt %s\n", spp3);

        stlen = strlen(spp3) - 1;
        printf("Length of station name: %d\n", stlen);

        if (stlen < 5)
        {
                for (i = 0; i < stlen; i++)
                        spp4[i] = spp3[i];
                for (i = stlen; i <= 5; i++)
                        spp4[i] = '_';
        }
        if (stlen > 5)
        {
                for (i = 0; i <= 5; i++)
                        spp4[i] = spp3[i];
        }
        if (stlen == 5)
        {
                for (i = 0; i <= 4; i++)
                        spp4[i] = spp3[i];
                spp4[i] = '_';
        }
        if (stlen <= 0)
        {
                spp4[0] = 'N';
                spp4[1] = 'O';
                spp4[2] = 'N';
                spp4[3] = 'A';
                spp4[4] = 'M';
                spp4[5] = 'E';
        }

        fscanf(lp, "%Lf %Lf %d\n", &teta1, &lambda1, &alt);
        printf("LAT LON ALT from ini.txt: %Lf %Lf %d\n", teta1, lambda1, alt);

        if (teta1 == 0.0)
                teta1 = 0.0001;
        if (teta1 == 90.0)
                teta1 = 89.9999;
        if (teta1 == -90.0)
                teta1 = -89.9999;

        if (lambda1 > 180.0 || lambda1 < -180.0)
        {
                printf("LONGITUDE is not valid! Program terminated..Press ENTER to continue.\n");
                getchar();
                goto rg;
        }

        if (teta1 > 90.0 || teta1 < -90.0)
        {
                printf("LATITUDE is not valid! Program terminated..Press ENTER to continue.\n");
                getchar();
                goto rg;
        }
        if (alt < -9000 || alt > 9000)
        {
                printf("ALTITUDE is not valid! Program terminated..Press ENTER to continue.\n");
                getchar();
                goto rg;
        }

        fgets(parameters, 100, lp);
        printf("Parameters of G(Т,Г) L(G) Dissip(Y,N) MASCOR(Y,N) from ini.txt: %s\n", parameters);

        fgets(ocean_model, 100, lp);
        printf("Ocean model from ini.txt %s\n", ocean_model);

        CSR3 = 0;
        CSR4 = 0;
        NAO99b = 0;
        FES95 = 0;
        FES2012 = 0;
        FES2014 = 0;
        SWI80 = 0;

        if (ocean_model[0] == 'C' && ocean_model[1] == 'S' && ocean_model[2] == 'R' && ocean_model[3] == '3')
        {
                CSR3 = 1;
                n = 720;
        }
        if (ocean_model[0] == 'C' && ocean_model[1] == 'S' && ocean_model[2] == 'R' && ocean_model[3] == '4')
        {
                CSR4 = 1;
                n = 720;
        }
        if (ocean_model[0] == 'N' && ocean_model[1] == 'A' && ocean_model[2] == 'O' && ocean_model[3] == 'b')
        {
                NAO99b = 1;
                n = 720;
        }
        if (ocean_model[0] == 'F' && ocean_model[1] == 'E' && ocean_model[2] == 'S' && ocean_model[3] == '9' && ocean_model[4] == '5')
        {
                FES95 = 1;
                n = 720;
        }
        if (ocean_model[0] == 'F' && ocean_model[1] == 'E' && ocean_model[2] == 'S' && ocean_model[3] == '2' && ocean_model[4] == '0' && ocean_model[5] == '1' && ocean_model[6] == '2')
        {
                FES2012 = 1;
                n = 1120;
        }

        if (ocean_model[0] == 'F' && ocean_model[1] == 'E' && ocean_model[2] == 'S' && ocean_model[3] == '2' && ocean_model[4] == '0' && ocean_model[5] == '1' && ocean_model[6] == '4')
        {
                FES2014 = 1;
                n = 1120;
        }

        if (ocean_model[0] == 'S' && ocean_model[1] == 'C' && ocean_model[2] == 'W' && ocean_model[3] == '8')
        {
                SWI80 = 1;
                n = 720;
        }

        printf("Bool status of CSR3, CSR4, NAO99b, FES95, FES2012, FES2014, SCW80: %d %d %d %d %d %d %d\n",
               CSR3, CSR4, NAO99b, FES95, FES2012, FES2014, SWI80);

        if (CSR3 == 0 && FES95 == 0 && SWI80 == 0 && FES2012 == 0 && FES2014 == 0 && CSR4 == 0 && NAO99b == 0)
        {
                printf("NO OCEAN MODEL! Program terminated..Press ENTER to continue.\n");
                getchar();
                goto rg;
        }

        fgets(earth_model, 100, lp);

        PREM = 0;
        IASP = 0;
        AK15 = 0;

        if (earth_model[0] == 'P' && earth_model[1] == 'R')
                PREM = 1;
        if (earth_model[0] == 'I' && earth_model[1] == 'A')
                IASP = 1;
        if (earth_model[0] == 'A' && earth_model[1] == 'K')
                AK15 = 1;
        if (PREM == 0 && IASP == 0 && AK15 == 0)
        {
                printf("NO EARTH MODEL! Program terminated..Press ENTER to continue.\n");
                getchar();
                goto rg;
        }
        printf("Bool status of PREM, IASP, AK15: %d %d %d\n", PREM, IASP, AK15);

        fgets(punkt, 100, lp);

        POINT = 0;
        GRID = 0;

        if (punkt[0] == 'P')
                POINT = 1;
        if (punkt[0] == 'G')
                GRID = 1;
        if (POINT == 0 && GRID == 0)
        {
                printf("NO POINT OR GRID OPTION! Program terminated..Press ENTER to continue.\n");
                getchar();
                goto rg;
        }

        fscanf(lp, "%Lf %Lf %Lf %Lf %Lf %Lf\n", &LatStart, &LatFin, &stept, &LongStart, &LongFin, &stepl); // чтение долготы и широты для GRID

        if (parameters[0] == 'T' && ROWS_ROWS == 1)
        {
                printf("Option ROWS for TILT is not work in this version.\n");
                printf("Program terminated..Press ENTER to continue.\n");
                getchar();
                goto rg;
        }
        if (parameters[0] == 'T')
        {
                LAT_DEP = 0;
                ROWS_ROWS = 0;
        }
        if (parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                LAT_DEP = 0;

        if (ROWS_ROWS == 1 && GRID != 1 && parameters[0] != 'T')
        {
                fscanf(lp, "%d %d %d %f %f\n", &DD, &MM, &YYYY, &STEP_MIN, &N_DAYS); // Начальная дата ряда
                fscanf(lp, "%f %f\n", &freq1, &freq2);
                printf("DD, MM, YYYY, step, n_days: %d %d %d %d %d\n",
                       DD, MM, YYYY, STEP_MIN, N_DAYS);
                if (DD <= 0 || DD > 31)
                {
                        printf("DAY is not valid! Program terminated..Press ENTER to continue.\n");
                        getchar();
                        goto rg;
                }
                if (MM <= 0 || MM > 12)
                {
                        printf("MONTH is not valid! Program terminated..Press ENTER to continue.\n");
                        getchar();
                        goto rg;
                }
                if (YYYY < 1000 || YYYY >= 9999)
                {
                        printf("YEAR is not valid! Program terminated..Press ENTER to continue.\n");
                        getchar();
                        goto rg;
                }
                if (STEP_MIN < 0 || STEP_MIN > 8640)
                {
                        printf("0<STEP<=8640 minutes! Program terminated..Press ENTER to continue.\n");
                        getchar();
                        goto rg;
                }
                if (STEP_MIN > N_DAYS * 24 * 60)
                {
                        printf("STEP>NDAYS*24*60! Program terminated..Press ENTER to continue.\n");
                        getchar();
                        goto rg;
                }
                if (N_DAYS < 0 || N_DAYS > 9800)
                {
                        printf("0<N_DAYS<=9800! Program terminated..Press ENTER to continue.\n");
                        getchar();
                        goto rg;
                }
                if (freq1 >= freq2)
                {
                        printf("Frequency2 must be greater then frequency1.\n");
                        printf("Program terminated..Press ENTER to continue.\n");
                        getchar();
                        goto rg;
                }
                if (freq1 < 0)
                {
                        printf("Frequency1 is not valid! Program terminated..Press ENTER to continue.\n");
                        getchar();
                        goto rg;
                }
                if (freq2 < 0)
                {
                        printf("Frequency2 is not valid! Program terminated..Press ENTER to continue.\n");
                        getchar();
                        goto rg;
                }

                if (PREM == 1)
                {
                        sprintf(fullpath, "%s%s", DataPath, "DELTA_LAT/PREM_koef.txt");
                        kf = fopen(fullpath, "r");
                }
                if (IASP == 1)
                {
                        sprintf(fullpath, "%s%s", DataPath, "DELTA_LAT/IASP_koef.txt");
                        kf = fopen(fullpath, "r");
                }
                if (AK15 == 1)
                {
                        sprintf(fullpath, "%s%s", DataPath, "/DELTA_LAT/IASP_koef.txt");
                        kf = fopen(fullpath, "r");
                }

                /*
                В цикл ниже внёс исправление: сделал так, чтобы данные из файла выше считывались коррректно, а то с 25 строчки
                начиналась забивка массивов FREQ1 и FREQ2 одними и теми же числами.
                Все переменные, что тут используются - кроме fq1 и fq2 - ненужные, но они тут есть просто для того, чтобы
                корректно работало считывание данных из строк.
                */

                for (i = 1; i <= 62; i++)
                {
                        if (i < 25)
                                fscanf(kf, "%d %f %f %f %c%c%c%c\n", &num, &fq1, &fq2, &koef, &aa, &bb, &cc, &dd);
                        if (i >= 25 && i <= 52)
                                fscanf(kf, "%d %f %f %f %f %c%c%c%c\n", &num, &fq1, &fq2, &koef, &b1, &aa, &bb, &cc, &dd);
                        if (i > 52)
                                fscanf(kf, "%d %f %f %f %f %f %c%c%c%c\n", &num, &fq1, &fq2, &koef, &b1, &b2, &aa, &bb, &cc, &dd);
                        FREQ1[i] = fq1;
                        FREQ2[i] = fq2;
                }
                // print_fl_array(FREQ1, 63);
                // printf("\n");
                // print_fl_array(FREQ2, 63);

                /*
                В целом в списках FREQ1 и FREQ2 нет необходимости, тк выполнить операцию, представленную ниже можно
                сразу при чтении файла kf. Но в Си коде всё останется как есть. Эти изменения будут в python коде.
                */

                for (i = 1; i <= 62; i++)
                {
                        if (FREQ1[i] < freq2)
                        {
                                if (freq2 <= FREQ2[i] && freq2 > FREQ1[i])
                                        freq2 = FREQ2[i];
                                if (freq1 < FREQ2[i] && freq1 >= FREQ1[i])
                                        freq1 = FREQ1[i];
                        }
                }
                fclose(kf);
                printf("freq1 and freq2: %f %f\n", freq1, freq2);

                sprintf(fullpath, "%s%s", DataPath, "DELTA_LAT/frequences.txt");
                fw = fopen(fullpath, "r");

                if (fw == NULL)
                {
                        perror("Error opening file");
                        return 1;
                }

                pw = 0;
                for (i = 1; i <= 20; i++)
                {
                        if ((i <= 10 && i >= 1) || (i <= 18 && i >= 15) || i == 19)
                        {
                                fscanf(fw, "%d %f %c%c\n", &nmb, &freqw, &aw, &bw);
                                if ((freqw < freq1 || freqw > freq2) && wall[i] == 1)
                                {
                                        printf("The ocean model wave %1c%1c is outside the rows frequency band.\n", aw, bw);
                                        pw++;
                                        wall[i] = 0;
                                }
                        }
                        if ((i <= 13 && i >= 11) || i == 20)
                        {
                                fscanf(fw, "%d %f %c%c%c\n", &nmb, &freqw, &aw, &bw, &cw);
                                if ((freqw < freq1 || freqw > freq2) && wall[i] == 1)
                                {
                                        printf("The ocean model wave %1c%1c%1c is outside the rows frequency band.\n", aw, bw, cw);
                                        pw++;
                                        wall[i] = 0;
                                }
                        }
                        if ((i == 14))
                        {
                                fscanf(fw, "%d %f %c%c%c%c\n", &nmb, &freqw, &aw, &bw, &cw, &dw);
                                if ((freqw < freq1 || freqw > freq2) && wall[i] == 1)
                                {
                                        printf("The ocean model wave %1c%1c%1c%1c is outside the rows frequency band.\n", aw, bw);
                                        pw++;
                                        wall[i] = 0;
                                }
                        }
                }
                fclose(fw);
                w1 = wall[1];
                w2 = wall[2];
                w3 = wall[3];
                w4 = wall[4];
                w5 = wall[5];
                w6 = wall[6];
                w7 = wall[7];
                w8 = wall[8];
                w9 = wall[9];
                w10 = wall[10];
                w11 = wall[11];
                w12 = wall[12];
                w13 = wall[13];
                w14 = wall[14];
                w15 = wall[15];
                w16 = wall[16];
                w17 = wall[17];
                w18 = wall[18];
                w19 = wall[19];
                w20 = wall[20];
                printf("Waves: ");
                print_int_array(wall, 21);
                if (pw > 0)
                {
                        printf("These waves will exclude from the list of the ocean model!\n");
                        printf("Press ENTER.\n");
                        getchar();
                }
        }
        // Маркер красоты # 1 (код выше приведён в +\- божеский вид)

        // Конец чтения INI.TXT
        nwave = w1 + w2 + w3 + w4 + w5 + w6 + w7 + w8 + w9 + w10 + w11 + w12 + w13 + w14 + w15 + w16 + w17 + w18 + w19 + w20;
        printf("Sum of wave: ");
        printf("%d \n", nwave);
        // Вот это бесконечное getchar(); goto rg; заменить на ф-ю выхода
        if (nwave == 0 && OL == 'Y')
        {
                printf("NO WAVES! Program terminated..Press ENTER to continue.\n");
                getchar();
                goto rg;
        }
        if (ROWS_ROWS == 1 && GRID != 1 && parameters[0] != 'T')
                delta(IniPath, DataPath);
        // system("/home/roman/gitrepo/atlantida/build/atlantida/delta.exe");

        // Проверка диапазона широты океанических моделей
        if ((SWI80 == 1 || CSR3 == 1) && (teta1 < -78 || LatStart < -78))
        {
                printf("Latitude for this model must be >= -78 deg.\n");
                printf("Press ENTER for exit");
                getchar();
                goto rg;
        }
        if (FES95 == 1 && (teta1 < -85 || LatStart < -85))
        {
                printf("Latitude for this model must be >= -85 deg.\n");
                printf("Press ENTER for exit");
                getchar();
                goto rg;
        }
        if (NAO99b == 1 && ((teta1 < -89.75 || LatStart < -89.75) || (teta1 > 89.75 || LatFin > 89.75)))
        {
                printf("Latitude for this model must be from -89.75 to 89.75 deg.\n");
                printf("Press ENTER for exit");
                getchar();
                goto rg;
        }

        if (GRID == 1)
        {
                if (LongStart > 180 || LongStart < -180)
                {
                        printf("LongStart is not valid! Program terminated..Press ENTER to continue.\n");
                        getchar();
                        goto rg;
                }
                if (LongFin > 180 || LongFin < -180)
                {
                        printf("LongFin is not valid! Program terminated..Press ENTER to continue.\n");
                        getchar();
                        goto rg;
                }
                if (LatStart > 90 || LatStart < -90)
                {
                        printf("LatStart is not valid! Program terminated..Press ENTER to continue.\n");
                        getchar();
                        goto rg;
                }
                if (LatFin > 90 || LatFin < -90)
                {
                        printf("LatFin is not valid! Program terminated..Press ENTER to continue.\n");
                        getchar();
                        goto rg;
                }
                if (LongStart >= LongFin)
                {
                        printf("LONGITUDE: LongStart>=LongFin! Program terminated..Press ENTER to continue.\n");
                        getchar();
                        goto rg;
                }
                if (LatStart >= LatFin)
                {
                        printf("LATITUDE: LatStart>=LatFin! Program terminated..Press ENTER to continue.\n");
                        getchar();
                        goto rg;
                }
                if ((LatFin - LatStart) <= stept)
                {
                        printf("Step by latitude is too large! Program terminated..Press ENTER to continue.\n");
                        getchar();
                        goto rg;
                }
                if ((LongFin - LongStart) <= stepl)
                {
                        printf("Step by longitude is too large! Program terminated..Press ENTER to continue.\n");
                        getchar();
                        goto rg;
                }
                if (stept <= 0 || stepl <= 0)
                {
                        printf("Step by latitude or longitude is not valid! Program terminated..Press ENTER to continue.\n");
                        getchar();
                        goto rg;
                }
                NSTEP_LONG = floor((LongFin - LongStart) / stepl); // число шагов по долготе
                NSTEP_LAT = floor((LatFin - LatStart) / stept);    // число шагов по широте
                if (nwave > 1)
                {
                        printf("You can calculate only one wave for GRID! Program terminated..Press ENTER to continue.\n");
                        getchar();
                        goto rg;
                }
                LatStart = 90.0 - LatFin;
                LatFin = 90.0 - LatStart;
                if (LongStart < 0)
                        LongStart = LongStart + 360.0;
                spp4[3] = '_';
                spp4[4] = 'G';
                spp4[5] = 'R';
                if (w1 == 1)
                {
                        spp4[0] = 'M';
                        spp4[1] = '2';
                        spp4[2] = '_';
                }
                if (w2 == 1)
                {
                        spp4[0] = 'O';
                        spp4[1] = '1';
                        spp4[2] = '_';
                }
                if (w3 == 1)
                {
                        spp4[0] = 'K';
                        spp4[1] = '1';
                        spp4[2] = '_';
                }
                if (w4 == 1)
                {
                        spp4[0] = 'P';
                        spp4[1] = '1';
                        spp4[2] = '_';
                }
                if (w5 == 1)
                {
                        spp4[0] = 'Q';
                        spp4[1] = '1';
                        spp4[2] = '_';
                }
                if (w6 == 1)
                {
                        spp4[0] = 'K';
                        spp4[1] = '2';
                        spp4[2] = '_';
                }
                if (w7 == 1)
                {
                        spp4[0] = 'N';
                        spp4[1] = '2';
                        spp4[2] = '_';
                }
                if (w8 == 1)
                {
                        spp4[0] = 'S';
                        spp4[1] = '2';
                        spp4[2] = '_';
                }
                if (w9 == 1)
                {
                        spp4[0] = 'J';
                        spp4[1] = '1';
                        spp4[2] = '_';
                }
                if (w10 == 1)
                {
                        spp4[0] = 'M';
                        spp4[1] = 'F';
                        spp4[2] = '_';
                }
                if (w11 == 1)
                {
                        spp4[0] = '2';
                        spp4[1] = 'N';
                        spp4[2] = '2';
                }
                if (w12 == 1)
                {
                        spp4[0] = 'F';
                        spp4[1] = 'I';
                        spp4[2] = '1';
                }
                if (w13 == 1)
                {
                        spp4[0] = 'P';
                        spp4[1] = 'I';
                        spp4[2] = '1';
                }
                if (w14 == 1)
                {
                        spp4[0] = 'S';
                        spp4[1] = 'I';
                        spp4[2] = 'G';
                }
                if (w15 == 1)
                {
                        spp4[0] = 'T';
                        spp4[1] = '2';
                        spp4[2] = '_';
                }
                if (w16 == 1)
                {
                        spp4[0] = 'L';
                        spp4[1] = '2';
                        spp4[2] = '_';
                }
                if (w17 == 1)
                {
                        spp4[0] = 'S';
                        spp4[1] = '1';
                        spp4[2] = '_';
                }
                if (w18 == 1)
                {
                        spp4[0] = 'R';
                        spp4[1] = '2';
                        spp4[2] = '_';
                }
                if (w19 == 1)
                {
                        spp4[0] = 'M';
                        spp4[1] = '1';
                        spp4[2] = '_';
                }
                if (w20 == 1)
                {
                        spp4[0] = 'O';
                        spp4[1] = 'O';
                        spp4[2] = '1';
                }
        }
        if (parameters[0] == 'T' && GRID == 1)
        {
                printf("TILT GRID is not possible in this version\n");
                printf("Press ENTER for exit\n");
                getchar();
                goto rg;
        }
        CONST2 = 1.0;
        // модели в название файла
        if (CSR3 == 1)
        {
                spp4[6] = '_';
                spp4[7] = 'C';
                spp4[8] = 'S';
                spp4[9] = 'R';
                spp4[10] = '3';
                spp4[11] = '0';
        }
        if (CSR4 == 1)
        {
                spp4[6] = '_';
                spp4[7] = 'C';
                spp4[8] = 'S';
                spp4[9] = 'R';
                spp4[10] = '4';
                spp4[11] = '0';
        }
        if (NAO99b == 1)
        {
                spp4[6] = '_';
                spp4[7] = 'N';
                spp4[8] = 'A';
                spp4[9] = 'O';
                spp4[10] = 'b';
                spp4[11] = '_';
        }
        if (FES2012 == 1)
        {
                spp4[6] = '_';
                spp4[7] = 'F';
                spp4[8] = 'E';
                spp4[9] = 'S';
                spp4[10] = '1';
                spp4[11] = '2';
        }
        if (FES2014 == 1)
        {
                spp4[6] = '_';
                spp4[7] = 'F';
                spp4[8] = 'E';
                spp4[9] = 'S';
                spp4[10] = '1';
                spp4[11] = '4';
        }
        if (FES95 == 1)
        {
                spp4[6] = '_';
                spp4[7] = 'F';
                spp4[8] = 'E';
                spp4[9] = 'S';
                spp4[10] = '9';
                spp4[11] = '5';
        }
        if (SWI80 == 1)
        {
                spp4[6] = '_';
                spp4[7] = 'S';
                spp4[8] = 'C';
                spp4[9] = 'W';
                spp4[10] = '8';
                spp4[11] = '0';
        }
        if (PREM == 1)
        {
                spp4[12] = '_';
                spp4[13] = 'P';
                spp4[14] = 'R';
                spp4[15] = 'E';
                spp4[16] = 'M';
        }
        if (IASP == 1)
        {
                spp4[12] = '_';
                spp4[13] = 'I';
                spp4[14] = 'A';
                spp4[15] = 'S';
                spp4[16] = 'P';
        }
        if (AK15 == 1)
        {
                spp4[12] = '_';
                spp4[13] = 'A';
                spp4[14] = 'K';
                spp4[15] = '1';
                spp4[16] = '5';
        }
        // фаза в название файла
        if (parameters[2] == 'L')
        {
                spp4[17] = '_';
                spp4[18] = 'L';
        }
        if (parameters[2] == 'G')
        {
                spp4[17] = '_';
                spp4[18] = 'G';
        }
        // диссипация в название файла
        if (parameters[5] == 'Y')
        {
                spp4[19] = '_';
                spp4[20] = 'D';
                spp4[21] = 'Y';
        }
        if (parameters[5] == 'N')
        {
                spp4[19] = '_';
                spp4[20] = 'D';
                spp4[21] = 'N';
        }
        // массовая коррекция в название файла
        if (parameters[8] == 'Y')
        {
                spp4[22] = '_';
                spp4[23] = 'M';
                spp4[24] = 'Y';
        }
        if (parameters[8] == 'N')
        {
                spp4[22] = '_';
                spp4[23] = 'M';
                spp4[24] = 'N';
        }
        spp4[25] = '_';
        spp4[26] = 'L';
        spp4[27] = 'A';
        spp4[28] = 'T';
        print_char_array(spp4, 29);

        // Назначение директории для файлов результата
        //  Лупа и Пупа
        for (i = 0; i <= 28; i++)
                spp5[i] = spp4[i];
        spp4[0] = 'R';
        spp4[1] = 'E';
        spp4[2] = 'S';
        spp4[3] = 'U';
        spp4[4] = 'L';
        spp4[5] = 'T';
        spp4[6] = 'S';
        spp4[7] = '/';
        ppp = 0;
        for (i = 8; i <= 37; i++)
        {
                spp4[i] = spp5[ppp];
                ppp++;
        }
        for (i = 0; i <= 36; i++)
                spp6[i] = spp4[i];
        spp6[37] = '_';
        spp6[38] = 'D';
        spp6[39] = 'E';
        spp6[40] = 'P';
        spp6[41] = '_';
        if (LAT_DEP == 1)
        {
                spp6[42] = 'Y';
                spp6[43] = 'E';
                spp6[44] = 'S';
        }
        if (LAT_DEP == 0)
        {
                spp6[42] = 'N';
                spp6[43] = 'O';
                spp6[44] = '_';
        }
        if (parameters[0] == 'G')
        {
                spp6[45] = '_';
                spp6[46] = 'G';
                spp6[47] = 'R';
                spp6[48] = 'A';
                spp6[49] = 'V';
        }
        if (parameters[0] == 'T')
        {
                spp6[45] = '_';
                spp6[46] = 'T';
                spp6[47] = 'I';
                spp6[48] = 'L';
                spp6[49] = 'T';
        }
        if (parameters[0] == '2')
        {
                spp6[45] = '_';
                spp6[46] = 'D';
                spp6[47] = '_';
                spp6[48] = '_';
                spp6[49] = 'H';
        }
        if (parameters[0] == '3')
        {
                spp6[45] = '_';
                spp6[46] = 'D';
                spp6[47] = '_';
                spp6[48] = 'S';
                spp6[49] = 'N';
        }
        if (parameters[0] == '4')
        {
                spp6[45] = '_';
                spp6[46] = 'D';
                spp6[47] = '_';
                spp6[48] = 'W';
                spp6[49] = 'E';
        }
        if (parameters[0] == '5')
        {
                spp6[45] = '_';
                spp6[46] = 'T';
                spp6[47] = '_';
                spp6[48] = 'S';
                spp6[49] = 'N';
        }
        if (parameters[0] == '6')
        {
                spp6[45] = '_';
                spp6[46] = 'T';
                spp6[47] = '_';
                spp6[48] = 'W';
                spp6[49] = 'E';
        }
        if (parameters[0] == '7')
        {
                spp6[45] = '_';
                spp6[46] = 'D';
                spp6[47] = 'F';
                spp6[48] = 'X';
                spp6[49] = 'X';
        }
        if (parameters[0] == '8')
        {
                spp6[45] = '_';
                spp6[46] = 'D';
                spp6[47] = 'F';
                spp6[48] = 'Y';
                spp6[49] = 'Y';
        }
        if (parameters[0] == '9')
        {
                spp6[45] = '_';
                spp6[46] = 'D';
                spp6[47] = 'F';
                spp6[48] = 'X';
                spp6[49] = 'Y';
        }
        spp6[50] = '.';
        spp6[51] = 'g';
        spp6[52] = 'r';
        spp6[53] = 'w';
        printf("Output file basename: ");
        print_char_array(spp6, 50);

        if (access(spp6, 0) != -1 && OL == 'Y')
        {
                printf("FILE ");
                printf(spp6);
                printf("\n");
                printf(" already exist!\n");
                printf("Replace it? (Y or N)\n");
                scanf("%c", &lit);
                if (lit != 'Y' && lit != 'y')
                {
                        printf("Program terminated.. Press ENTER to continue.\n");
                        getchar();
                        getchar();
                        goto rg;
                }
        }

        // if (OL == 'Y')

        sprintf(fullpath, "%s%s", OutPath, spp6);
        fp = fopen(fullpath, "w");
        if (fp == NULL)
        {
                perror(fullpath);
                return 1;
        }

        // if (OL == 'N')
        // goto rrrrr;

        fprintf(fp, "ATLANTIDA_VER_3.1 ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ ");
        fprintf(fp, "%s %s\n", __DATE__, __TIME__);
        fprintf(fp, "\n");
        if (POINT == 1)
        {
                fprintf(fp, "STATION: ");
                fputs(spp3, fp);
        }
        if (POINT == 1)
                fprintf(fp, "LATITUDE:  %.4Lf degrees\n", teta1);
        if (POINT == 1)
                fprintf(fp, "LONGITUDE: %.4Lf degrees\n", lambda1);
        if (POINT == 1)
                fprintf(fp, "HEIGHT:  %d metres\n", alt);
        if (POINT == 1)
                fprintf(fp, "____________________________________________");
        if (POINT == 1)
                fprintf(fp, "\n");

        if (parameters[0] == 'G')
                fprintf(fp, "COMPONENT             G  (GRAVITY), nm/s**2\n");
        if (parameters[0] == 'T')
                fprintf(fp, "COMPONENT             T   (TILT),   nRad\n");
        if (parameters[0] == '2')
                fprintf(fp, "COMPONENT             2  (VERTICAL DISPLACEMENT), mm\n");
        if (parameters[0] == '3')
                fprintf(fp, "COMPONENT             3  (HORIZONTAL DISPLACEMENT SN), mm\n");
        if (parameters[0] == '4')
                fprintf(fp, "COMPONENT             4  (HORIZONTAL DISPLACEMENT WE), mm\n");
        if (parameters[0] == '5')
                fprintf(fp, "COMPONENT             5  (TILT SN), nano radians\n");
        if (parameters[0] == '6')
                fprintf(fp, "COMPONENT             6  (TILT WE), nano radians\n");
        if (parameters[0] == '7')
                fprintf(fp, "COMPONENT             7  (HORIZONTAL DEFORMATION XX), nanostrain\n");
        if (parameters[0] == '8')
                fprintf(fp, "COMPONENT             8  (HORIZONTAL DEFORMATION YY), nanostrain\n");
        if (parameters[0] == '9')
                fprintf(fp, "COMPONENT             9  (SHEAR  DEFORMATION XY), nanostrain\n");

        if (parameters[8] == 'Y')
                fprintf(fp, "Mass Correction       Y\n");
        if (parameters[8] == 'N')
                fprintf(fp, "Mass Correction       N\n");
        if (parameters[2] == 'L')
                fprintf(fp, "PHASE is related to   L   (LOCAL),  degrees\n");
        if (parameters[2] == 'G')
                fprintf(fp, "PHASE is related to   G   (GREENWICH),  degrees\n");
        if (parameters[5] == 'Y')
                fprintf(fp, "DISSIPATION           Y\n");
        if (parameters[5] == 'N')
                fprintf(fp, "DISSIPATION           N\n");

        if (LAT_DEP == 1)
                fprintf(fp, "LATITUDE DEPENDENCE:  YES\n");
        if (LAT_DEP == 0)
                fprintf(fp, "LATITUDE DEPENDENCE:  NO\n");

        fprintf(fp, "\n");
        if (PREM == 1)
                fprintf(fp, "EARTH MODEL:          PREM\n");
        if (IASP == 1)
                fprintf(fp, "EARTH MODEL:          IASP91\n");
        if (AK15 == 1)
                fprintf(fp, "EARTH MODEL:          AK135\n");
        if (CSR3 == 1)
                fprintf(fp, "OCEAN MODEL:          CSR3.0\n");
        if (CSR4 == 1)
                fprintf(fp, "OCEAN MODEL:          CSR4.0\n");
        if (NAO99b == 1)
                fprintf(fp, "OCEAN MODEL:          NAO99b.0\n");
        if (FES95 == 1)
                fprintf(fp, "OCEAN MODEL:          FES95.2\n");
        if (FES2012 == 1)
                fprintf(fp, "OCEAN MODEL:          FES2012\n");
        if (FES2014 == 1)
                fprintf(fp, "OCEAN MODEL:          FES2014\n");
        if (SWI80 == 1)
                fprintf(fp, "OCEAN MODEL:          SCW80\n");
        fprintf(fp, "ORDER OF POLYNOMS:    %d\n", n);

        fprintf(fp, "\n");
        if (CSR3 == 1)
                fprintf(fp, "<------ Input OCEAN MODEL:           CSR3/.... \n");
        if (CSR4 == 1)
                fprintf(fp, "<------ Input OCEAN MODEL:           CSR4/.... \n");
        if (NAO99b == 1)
                fprintf(fp, "<------ Input OCEAN MODEL:           NAO99b/.... \n");
        if (FES95 == 1)
                fprintf(fp, "<------ Input OCEAN MODEL:           FES95/... \n");
        if (FES2012 == 1)
                fprintf(fp, "<------ Input OCEAN MODEL:           FES2012/... \n");
        if (FES2014 == 1)
                fprintf(fp, "<------ Input OCEAN MODEL:           FES2014/... \n");
        if (SWI80 == 1)
                fprintf(fp, "<------ Input OCEAN MODEL:           SCW80/... \n");
        if (PREM == 1)
                fprintf(fp, "<------ Input LOADING DELTAFACTORS: DELTAFACTR/...\n");
        if (IASP == 1)
                fprintf(fp, "<------ Input LOADING DELTAFACTORS: DELTAFACTR/...\n");
        if (AK15 == 1)
                fprintf(fp, "<------ Input LOADING DELTAFACTORS: DELTAFACTR/...\n");
        fprintf(fp, "\n");
        if (GRID == 1)
                goto gg;

rrrrr:;
        //  PROLET.INI
        if (ROWS_ROWS == 1 && (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9'))
        {
                pini = fopen("PROLET.INI", "w");
                fprintf(pini, "PROLET.GRW\n");
                fprintf(pini, "\n");
                fprintf(pini, "\n");
                fprintf(pini, "\n");
                for (i = 0; i <= stlen - 1; i++)
                {
                        if (i <= 11)
                                fprintf(pini, "%c", spp3[i]);
                }
                if (stlen < 12)
                {
                        pnpn = 12 - stlen;
                        for (i = 1; i <= pnpn; i++)
                                fprintf(pini, " ");
                }
                if (teta1 < 0.0)
                {
                        if (teta1 > -100.0 && teta1 <= -10.0)
                                fprintf(pini, "   %.5Lf", teta1);
                        if (teta1 > -10.0)
                                fprintf(pini, "    %.5Lf", teta1);
                }
                if (teta1 >= 0.0)
                {
                        if (teta1 < 100.0 && teta1 >= 10.0)
                                fprintf(pini, "    %.5Lf", teta1);
                        if (teta1 < 10.0 && teta1 >= 0.0)
                                fprintf(pini, "     %.5Lf", teta1);
                }
                if (lambda1 < 0.0)
                {
                        if (lambda1 <= -100.0)
                                fprintf(pini, "  %.5Lf", lambda1);
                        if (lambda1 > -100.0 && lambda1 <= -10.0)
                                fprintf(pini, "   %.5Lf", lambda1);
                        if (lambda1 > -10.0)
                                fprintf(pini, "    %.5Lf", lambda1);
                }
                if (lambda1 >= 0.0)
                {
                        if (lambda1 >= 100.0)
                                fprintf(pini, "   %.5Lf", lambda1);
                        if (lambda1 < 100.0 && lambda1 >= 10.0)
                                fprintf(pini, "    %.5Lf", lambda1);
                        if (lambda1 < 10.0 && lambda1 >= 0.0)
                                fprintf(pini, "     %.5Lf", lambda1);
                }
                if (alt >= -9000 && alt <= -1000)
                        fprintf(pini, " %.0Lf.", alt * dbl);
                if (alt > -1000 && alt <= -100)
                        fprintf(pini, "  %.0Lf.", alt * dbl);
                if (alt > -100 && alt <= -10)
                        fprintf(pini, "   %.0Lf.", alt * dbl);
                if (alt > -10 && alt < 0)
                        fprintf(pini, "    %.0Lf.", alt * dbl);
                if (alt == 0)
                        fprintf(pini, "     %.0Lf.", alt * dbl);
                if (alt > 0 && alt < 10)
                        fprintf(pini, "     %.0Lf.", alt * dbl);
                if (alt >= 10 && alt < 100)
                        fprintf(pini, "    %.0Lf.", alt * dbl);
                if (alt >= 100 && alt < 1000)
                        fprintf(pini, "   %.0Lf.", alt * dbl);
                if (alt >= 1000)
                        fprintf(pini, "  %.0Lf.", alt * dbl);
                fprintf(pini, "\n");
                fprintf(pini, "%d", YYYY);
                if (MM >= 10)
                        fprintf(pini, " %d", MM);
                if (MM < 10)
                        fprintf(pini, " 0%d", MM);
                if (DD >= 10)
                        fprintf(pini, " %d", DD);
                if (DD < 10)
                        fprintf(pini, " 0%d", DD);
                fprintf(pini, " 00 ");
                if (N_DAYS >= 1000)
                        fprintf(pini, "%.0f.", N_DAYS);
                if (N_DAYS >= 100 && N_DAYS < 1000)
                        fprintf(pini, " %.0f.", N_DAYS);
                if (N_DAYS >= 10 && N_DAYS < 100)
                        fprintf(pini, "  %.0f.", N_DAYS);
                if (N_DAYS > 0 && N_DAYS < 10)
                        fprintf(pini, "   %.0f.", N_DAYS);
                if (STEP_MIN >= 1000)
                        fprintf(pini, "  %.0f", STEP_MIN);
                if (STEP_MIN >= 100 && STEP_MIN < 1000)
                        fprintf(pini, "   %.0f", STEP_MIN);
                if (STEP_MIN >= 10 && STEP_MIN < 100)
                        fprintf(pini, "    %.0f", STEP_MIN);
                if (STEP_MIN > 0 && STEP_MIN < 10)
                        fprintf(pini, "     %.0f", STEP_MIN);
                if (OL == 'Y')
                        fprintf(pini, " Y");
                if (OL == 'N')
                        fprintf(pini, " N");
                if (parameters[0] == 'G')
                        fprintf(pini, " 0");
                else
                        fprintf(pini, " %c", parameters[0]);
                fclose(pini);
        }
        if (OL == 'N')
                goto ppppp;
        fprintf(fp, "                     SUM             LOAD EFFECT         GRAVITY ATTR.\n");
        fprintf(fp, "WAVE            AMPL     PHASE      AMPL     PHASE      AMPL     PHASE\n");
        fprintf(fp, "C**********\n");
        fprintf(fp, "    %d\n", nwave);
        if (OL == 'Y' && RW == 'Y' && (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9'))
        {
                tst = fopen("PROLET.GRW", "a");
                fprintf(tst, "\n");
                fprintf(tst, "C**********\n");
                fprintf(tst, "   %d\n", nwave);
        }
ppppp:;
        if (LAT_DEP == 1 && parameters[0] == 'G')
        {
                // strcat(DataPath, "/DELTA_LAT/LAT.txt");
                sprintf(fullpath, "%s%s", DataPath, "DELTA_LAT/LAT.txt");
                ltdep = fopen(fullpath, "w");
                // strrem(DataPath, "/DELTA_LAT/LAT.txt");
                fprintf(ltdep, "%.6Lf", teta1);
                fclose(ltdep);
        }

        if (OL == 'N')
                goto ffg;

        stch1 = 0;
        printf(" OCEAN EFFECT CALCULATION:\n");
        printf("\n");
        // CYCLE BY WAVES
        for (ii = 1; ii <= 20; ii++)
        {
                printf("%d", ii);
                ww = 0; // ww1;
                if (CSR3 == 1)
                {
                        if (w3 == 1 && ii == 3)
                        {
                                kpc = fopen("CSR3/CSR3_K1_CS_Pn720.txt", "r");
                                kps = fopen("CSR3/CSR3_K1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  K1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  K1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w6 == 1 && ii == 6)
                        {
                                kpc = fopen("CSR3/CSR3_K2_CS_Pn720.txt", "r");
                                kps = fopen("CSR3/CSR3_K2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  K2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  K2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w1 == 1 && ii == 1)
                        {
                                kpc = fopen("CSR3/CSR3_M2_CS_Pn720.txt", "r");
                                kps = fopen("CSR3/CSR3_M2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  M2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  M2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w7 == 1 && ii == 7)
                        {
                                kpc = fopen("CSR3/CSR3_N2_CS_Pn720.txt", "r");
                                kps = fopen("CSR3/CSR3_N2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  N2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  N2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w2 == 1 && ii == 2)
                        {
                                kpc = fopen("CSR3/CSR3_O1_CS_Pn720.txt", "r");
                                kps = fopen("CSR3/CSR3_O1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  O1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  O1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w4 == 1 && ii == 4)
                        {
                                kpc = fopen("CSR3/CSR3_P1_CS_Pn720.txt", "r");
                                kps = fopen("CSR3/CSR3_P1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  P1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  P1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w5 == 1 && ii == 5)
                        {
                                kpc = fopen("CSR3/CSR3_Q1_CS_Pn720.txt", "r");
                                kps = fopen("CSR3/CSR3_Q1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  Q1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  Q1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w8 == 1 && ii == 8)
                        {
                                kpc = fopen("CSR3/CSR3_S2_CS_Pn720.txt", "r");
                                kps = fopen("CSR3/CSR3_S2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  S2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  S2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                }

                if (CSR4 == 1)
                { // проверено
                        if (w3 == 1 && ii == 3)
                        {
                                kpc = fopen("CSR4/CSR4_K1_CS_Pn720.txt", "r");
                                kps = fopen("CSR4/CSR4_K1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  K1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  K1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w6 == 1 && ii == 6)
                        {
                                kpc = fopen("CSR4/CSR4_K2_CS_Pn720.txt", "r");
                                kps = fopen("CSR4/CSR4_K2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  K2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  K2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w1 == 1 && ii == 1)
                        {
                                kpc = fopen("CSR4/CSR4_M2_CS_Pn720.txt", "r");
                                kps = fopen("CSR4/CSR4_M2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  M2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  M2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w7 == 1 && ii == 7)
                        {
                                kpc = fopen("CSR4/CSR4_N2_CS_Pn720.txt", "r");
                                kps = fopen("CSR4/CSR4_N2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  N2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  N2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w2 == 1 && ii == 2)
                        {
                                kpc = fopen("CSR4/CSR4_O1_CS_Pn720.txt", "r");
                                kps = fopen("CSR4/CSR4_O1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  O1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  O1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w4 == 1 && ii == 4)
                        {
                                kpc = fopen("CSR4/CSR4_P1_CS_Pn720.txt", "r");
                                kps = fopen("CSR4/CSR4_P1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  P1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  P1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w5 == 1 && ii == 5)
                        {
                                kpc = fopen("CSR4/CSR4_Q1_CS_Pn720.txt", "r");
                                kps = fopen("CSR4/CSR4_Q1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  Q1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  Q1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w8 == 1 && ii == 8)
                        {
                                kpc = fopen("CSR4/CSR4_S2_CS_Pn720.txt", "r");
                                kps = fopen("CSR4/CSR4_S2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  S2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  S2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w11 == 1 && ii == 11)
                        {
                                kpc = fopen("CSR4/CSR4_2N2_CS_Pn720.txt", "r");
                                kps = fopen("CSR4/CSR4_2N2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, " 2N2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, " 2N2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w9 == 1 && ii == 9)
                        {
                                kpc = fopen("CSR4/CSR4_J1_CS_Pn720.txt", "r");
                                kps = fopen("CSR4/CSR4_J1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  J1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  J1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w16 == 1 && ii == 16)
                        {
                                kpc = fopen("CSR4/CSR4_L2_CS_Pn720.txt", "r");
                                kps = fopen("CSR4/CSR4_L2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  L2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  L2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w15 == 1 && ii == 15)
                        {
                                kpc = fopen("CSR4/CSR4_T2_CS_Pn720.txt", "r");
                                kps = fopen("CSR4/CSR4_T2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  T2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  T2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w19 == 1 && ii == 19)
                        {
                                kpc = fopen("CSR4/CSR4_M1_CS_Pn720.txt", "r");
                                kps = fopen("CSR4/CSR4_M1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  M1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  M1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w20 == 1 && ii == 20)
                        {
                                kpc = fopen("CSR4/CSR4_OO1_CS_Pn720.txt", "r");
                                kps = fopen("CSR4/CSR4_OO1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, " OO1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, " OO1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                }
                if (NAO99b == 1)
                {
                        teta1 = teta1; // проверено
                        if (w3 == 1 && ii == 3)
                        {
                                kpc = fopen("NAO99b/NAO99b_K1_CS_Pn720.txt", "r");
                                kps = fopen("NAO99b/NAO99b_K1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  K1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  K1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w6 == 1 && ii == 6)
                        {
                                kpc = fopen("NAO99b/NAO99b_K2_CS_Pn720.txt", "r");
                                kps = fopen("NAO99b/NAO99b_K2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  K2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  K2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w1 == 1 && ii == 1)
                        {
                                kpc = fopen("NAO99b/NAO99b_M2_CS_Pn720.txt", "r");
                                kps = fopen("NAO99b/NAO99b_M2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  M2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  M2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w7 == 1 && ii == 7)
                        {
                                kpc = fopen("NAO99b/NAO99b_N2_CS_Pn720.txt", "r");
                                kps = fopen("NAO99b/NAO99b_N2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  N2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  N2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w2 == 1 && ii == 2)
                        {
                                kpc = fopen("NAO99b/NAO99b_O1_CS_Pn720.txt", "r");
                                kps = fopen("NAO99b/NAO99b_O1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  O1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  O1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w4 == 1 && ii == 4)
                        {
                                kpc = fopen("NAO99b/NAO99b_P1_CS_Pn720.txt", "r");
                                kps = fopen("NAO99b/NAO99b_P1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  P1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  P1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w5 == 1 && ii == 5)
                        {
                                kpc = fopen("NAO99b/NAO99b_Q1_CS_Pn720.txt", "r");
                                kps = fopen("NAO99b/NAO99b_Q1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  Q1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  Q1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w8 == 1 && ii == 8)
                        {
                                kpc = fopen("NAO99b/NAO99b_S2_CS_Pn720.txt", "r");
                                kps = fopen("NAO99b/NAO99b_S2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  S2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  S2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w11 == 1 && ii == 11)
                        {
                                kpc = fopen("NAO99b/NAO99b_2N2_CS_Pn720.txt", "r");
                                kps = fopen("NAO99b/NAO99b_2N2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, " 2N2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, " 2N2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w9 == 1 && ii == 9)
                        {
                                kpc = fopen("NAO99b/NAO99b_J1_CS_Pn720.txt", "r");
                                kps = fopen("NAO99b/NAO99b_J1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  J1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  J1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w16 == 1 && ii == 16)
                        {
                                kpc = fopen("NAO99b/NAO99b_L2_CS_Pn720.txt", "r");
                                kps = fopen("NAO99b/NAO99b_L2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  L2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  L2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w15 == 1 && ii == 15)
                        {
                                kpc = fopen("NAO99b/NAO99b_T2_CS_Pn720.txt", "r");
                                kps = fopen("NAO99b/NAO99b_T2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  T2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  T2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                }
                if (FES2012 == 1)
                {
                        teta1 = teta1;
                        if (w3 == 1 && ii == 3)
                        {
                                kpc = fopen("FES2012/FES2012_K1_CS_Pn1120.txt", "r");
                                kps = fopen("FES2012/FES2012_K1_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  K1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  K1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w6 == 1 && ii == 6)
                        {
                                kpc = fopen("FES2012/FES2012_K2_CS_Pn1120.txt", "r");
                                kps = fopen("FES2012/FES2012_K2_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  K2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  K2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w1 == 1 && ii == 1)
                        {
                                kpc = fopen("FES2012/FES2012_M2_CS_Pn1120.txt", "r");
                                kps = fopen("FES2012/FES2012_M2_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  M2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  M2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w7 == 1 && ii == 7)
                        {
                                kpc = fopen("FES2012/FES2012_N2_CS_Pn1120.txt", "r");
                                kps = fopen("FES2012/FES2012_N2_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  N2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  N2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w2 == 1 && ii == 2)
                        {
                                kpc = fopen("FES2012/FES2012_O1_CS_Pn1120.txt", "r");
                                kps = fopen("FES2012/FES2012_O1_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  O1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  O1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w4 == 1 && ii == 4)
                        {
                                kpc = fopen("FES2012/FES2012_P1_CS_Pn1120.txt", "r");
                                kps = fopen("FES2012/FES2012_P1_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  P1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  P1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w5 == 1 && ii == 5)
                        {
                                kpc = fopen("FES2012/FES2012_Q1_CS_Pn1120.txt", "r");
                                kps = fopen("FES2012/FES2012_Q1_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  Q1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  Q1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w8 == 1 && ii == 8)
                        {
                                kpc = fopen("FES2012/FES2012_S2_CS_Pn1120.txt", "r");
                                kps = fopen("FES2012/FES2012_S2_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  S2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  S2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w11 == 1 && ii == 11)
                        {
                                kpc = fopen("FES2012/FES2012_2N2_CS_Pn1120.txt", "r");
                                kps = fopen("FES2012/FES2012_2N2_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, " 2N2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, " 2N2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w9 == 1 && ii == 9)
                        {
                                kpc = fopen("FES2012/FES2012_J1_CS_Pn1120.txt", "r");
                                kps = fopen("FES2012/FES2012_J1_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  J1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  J1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w16 == 1 && ii == 16)
                        {
                                kpc = fopen("FES2012/FES2012_L2_CS_Pn1120.txt", "r");
                                kps = fopen("FES2012/FES2012_L2_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  L2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  L2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w18 == 1 && ii == 18)
                        {
                                kpc = fopen("FES2012/FES2012_R2_CS_Pn1120.txt", "r");
                                kps = fopen("FES2012/FES2012_R2_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  R2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  R2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w17 == 1 && ii == 17)
                        {
                                kpc = fopen("FES2012/FES2012_S1_CS_Pn1120.txt", "r");
                                kps = fopen("FES2012/FES2012_S1_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  S1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  S1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w15 == 1 && ii == 15)
                        {
                                kpc = fopen("FES2012/FES2012_T2_CS_Pn1120.txt", "r");
                                kps = fopen("FES2012/FES2012_T2_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  T2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  T2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                }
                if (FES2014 == 1)
                {
                        teta1 = teta1;
                        printf("FES2014");
                        if (w3 == 1 && ii == 3)
                        {
                                sprintf(fullpath, "%s%s", DataPath, "FES2014/FES2014_K1_CS_Pn1120.txt");
                                kpc = fopen(fullpath, "r");
                                sprintf(fullpath, "%s%s", DataPath, "FES2014/FES2014_K1_SS_Pn1120.txt");
                                kps = fopen(fullpath, "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  K1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  K1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w6 == 1 && ii == 6)
                        {
                                sprintf(fullpath, "%s%s", DataPath, "FES2014/FES2014_K2_CS_Pn1120.txt");
                                kpc = fopen(fullpath, "r");
                                sprintf(fullpath, "%s%s", DataPath, "FES2014/FES2014_K2_SS_Pn1120.txt");
                                kps = fopen(fullpath, "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  K2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  K2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w1 == 1 && ii == 1)
                        {
                                sprintf(fullpath, "%s%s", DataPath, "FES2014/FES2014_M2_CS_Pn1120.txt");
                                kpc = fopen(fullpath, "r");
                                sprintf(fullpath, "%s%s", DataPath, "FES2014/FES2014_M2_SS_Pn1120.txt");
                                kps = fopen(fullpath, "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  M2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  M2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w7 == 1 && ii == 7)
                        {
                                sprintf(fullpath, "%s%s", DataPath, "FES2014/FES2014_N2_CS_Pn1120.txt");
                                kpc = fopen(fullpath, "r");
                                sprintf(fullpath, "%s%s", DataPath, "FES2014/FES2014_N2_SS_Pn1120.txt");
                                kps = fopen(fullpath, "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  N2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  N2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w2 == 1 && ii == 2)
                        {
                                sprintf(fullpath, "%s%s", DataPath, "FES2014/FES2014_O1_CS_Pn1120.txt");
                                kpc = fopen(fullpath, "r");
                                sprintf(fullpath, "%s%s", DataPath, "FES2014/FES2014_O1_SS_Pn1120.txt");
                                kps = fopen(fullpath, "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  O1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  O1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w4 == 1 && ii == 4)
                        {
                                sprintf(fullpath, "%s%s", DataPath, "FES2014/FES2014_P1_CS_Pn1120.txt");
                                kpc = fopen(fullpath, "r");
                                sprintf(fullpath, "%s%s", DataPath, "FES2014/FES2014_P1_SS_Pn1120.txt");
                                kps = fopen(fullpath, "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  P1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  P1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w5 == 1 && ii == 5)
                        {
                                sprintf(fullpath, "%s%s", DataPath, "FES2014/FES2014_Q1_CS_Pn1120.txt");
                                kpc = fopen(fullpath, "r");
                                sprintf(fullpath, "%s%s", DataPath, "FES2014/FES2014_Q1_SS_Pn1120.txt");
                                kps = fopen(fullpath, "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  Q1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  Q1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w8 == 1 && ii == 8)
                        {
                                sprintf(fullpath, "%s%s", DataPath, "FES2014/FES2014_S2_CS_Pn1120.txt");
                                kpc = fopen(fullpath, "r");
                                sprintf(fullpath, "%s%s", DataPath, "FES2014/FES2014_S2_SS_Pn1120.txt");
                                kps = fopen(fullpath, "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  S2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  S2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w11 == 1 && ii == 11)
                        {
                                sprintf(fullpath, "%s%s", DataPath, "FES2014/FES2014_2N2_CS_Pn1120.txt");
                                kpc = fopen(fullpath, "r");
                                sprintf(fullpath, "%s%s", DataPath, "FES2014/FES2014_2N2_SS_Pn1120.txt");
                                kps = fopen(fullpath, "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, " 2N2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, " 2N2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w9 == 1 && ii == 9)
                        {
                                sprintf(fullpath, "%s%s", DataPath, "FES2014/FES2014_J1_CS_Pn1120.txt");
                                kpc = fopen(fullpath, "r");
                                sprintf(fullpath, "%s%s", DataPath, "FES2014/FES2014_J1_SS_Pn1120.txt");
                                kps = fopen(fullpath, "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  J1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  J1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w16 == 1 && ii == 16)
                        {
                                sprintf(fullpath, "%s%s", DataPath, "FES2014/FES2014_L2_CS_Pn1120.txt");
                                kpc = fopen(fullpath, "r");
                                sprintf(fullpath, "%s%s", DataPath, "FES2014/FES2014_L2_SS_Pn1120.txt");
                                kps = fopen(fullpath, "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  L2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  L2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w18 == 1 && ii == 18)
                        {
                                sprintf(fullpath, "%s%s", DataPath, "FES2014/FES2014_R2_CS_Pn1120.txt");
                                kpc = fopen(fullpath, "r");
                                sprintf(fullpath, "%s%s", DataPath, "FES2014/FES2014_R2_SS_Pn1120.txt");
                                kps = fopen(fullpath, "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  R2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  R2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w17 == 1 && ii == 17)
                        {
                                sprintf(fullpath, "%s%s", DataPath, "FES2014/FES2014_S1_CS_Pn1120.txt");
                                kpc = fopen(fullpath, "r");
                                sprintf(fullpath, "%s%s", DataPath, "FES2014/FES2014_S1_SS_Pn1120.txt");
                                kps = fopen(fullpath, "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  S1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  S1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w15 == 1 && ii == 15)
                        {
                                sprintf(fullpath, "%s%s", DataPath, "FES2014/FES2014_T2_CS_Pn1120.txt");
                                kpc = fopen(fullpath, "r");
                                sprintf(fullpath, "%s%s", DataPath, "FES2014/FES2014_T2_SS_Pn1120.txt");
                                kps = fopen(fullpath, "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  T2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  T2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                }
                if (FES95 == 1)
                {
                        if (w9 == 1 && ii == 9)
                        {
                                kpc = fopen("FES95/FES95_J1_CS_Pn720.txt", "r");
                                kps = fopen("FES95/FES95_J1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  J1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  J1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w3 == 1 && ii == 3)
                        {
                                kpc = fopen("FES95/FES95_K1_CS_Pn720.txt", "r");
                                kps = fopen("FES95/FES95_K1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  K1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  K1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w6 == 1 && ii == 6)
                        {
                                kpc = fopen("FES95/FES95_K2_CS_Pn720.txt", "r");
                                kps = fopen("FES95/FES95_K2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  K2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  K2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w1 == 1 && ii == 1)
                        {
                                kpc = fopen("FES95/FES95_M2_CS_Pn720.txt", "r");
                                kps = fopen("FES95/FES95_M2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  M2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  M2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w7 == 1 && ii == 7)
                        {
                                kpc = fopen("FES95/FES95_N2_CS_Pn720.txt", "r");
                                kps = fopen("FES95/FES95_N2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  N2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  N2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w11 == 1 && ii == 11)
                        {
                                kpc = fopen("FES95/FES95_2N2_CS_Pn720.txt", "r");
                                kps = fopen("FES95/FES95_2N2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, " 2N2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, " 2N2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w2 == 1 && ii == 2)
                        {
                                kpc = fopen("FES95/FES95_O1_CS_Pn720.txt", "r");
                                kps = fopen("FES95/FES95_O1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  O1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  O1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w4 == 1 && ii == 4)
                        {
                                kpc = fopen("FES95/FES95_P1_CS_Pn720.txt", "r");
                                kps = fopen("FES95/FES95_P1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  P1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  P1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w12 == 1 && ii == 12)
                        {
                                kpc = fopen("FES95/FES95_PHI_CS_Pn720.txt", "r");
                                kps = fopen("FES95/FES95_PHI_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, " FI1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, " FI1       ");
                                }
                                XONDE = 0.0;
                                ww++;
                        }
                        if (w13 == 1 && ii == 13)
                        {
                                kpc = fopen("FES95/FES95_PI1_CS_Pn720.txt", "r");
                                kps = fopen("FES95/FES95_PI1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, " PI1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, " PI1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w5 == 1 && ii == 5)
                        {
                                kpc = fopen("FES95/FES95_Q1_CS_Pn720.txt", "r");
                                kps = fopen("FES95/FES95_Q1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  Q1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  Q1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w8 == 1 && ii == 8)
                        {
                                kpc = fopen("FES95/FES95_S2_CS_Pn720.txt", "r");
                                kps = fopen("FES95/FES95_S2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  S2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  S2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w14 == 1 && ii == 14)
                        {
                                kpc = fopen("FES95/FES95_SGI_CS_Pn720.txt", "r");
                                kps = fopen("FES95/FES95_SGI_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, " SIG1      ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, " SIG1      ");
                                }
                                XONDE = 0.0;
                                ww++;
                        }
                        if (w15 == 1 && ii == 15)
                        {
                                kpc = fopen("FES95/FES95_T2_CS_Pn720.txt", "r");
                                kps = fopen("FES95/FES95_T2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  T2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  T2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                }
                if (SWI80 == 1)
                {
                        if (w3 == 1 && ii == 3)
                        {
                                kpc = fopen("SCW80/SCW_K1_CS_Pn720.txt", "r");
                                kps = fopen("SCW80/SCW_K1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  K1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  K1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w6 == 1 && ii == 6)
                        {
                                kpc = fopen("SCW80/SCW_K2_CS_Pn720.txt", "r");
                                kps = fopen("SCW80/SCW_K2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  K2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  K2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w1 == 1 && ii == 1)
                        {
                                kpc = fopen("SCW80/SCW_M2_CS_Pn720.txt", "r");
                                kps = fopen("SCW80/SCW_M2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  M2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  M2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w10 == 1 && ii == 10)
                        {
                                kpc = fopen("SCW80/SCW_MF_CS_Pn720.txt", "r");
                                kps = fopen("SCW80/SCW_MF_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  MF       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  MF       ");
                                }
                                XONDE = 0.0;
                                ww++;
                        }
                        if (w7 == 1 && ii == 7)
                        {
                                kpc = fopen("SCW80/SCW_N2_CS_Pn720.txt", "r");
                                kps = fopen("SCW80/SCW_N2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  N2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  N2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w2 == 1 && ii == 2)
                        {
                                kpc = fopen("SCW80/SCW_O1_CS_Pn720.txt", "r");
                                kps = fopen("SCW80/SCW_O1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  O1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  O1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w4 == 1 && ii == 4)
                        {
                                kpc = fopen("SCW80/SCW_P1_CS_Pn720.txt", "r");
                                kps = fopen("SCW80/SCW_P1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  P1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  P1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w5 == 1 && ii == 5)
                        {
                                kpc = fopen("SCW80/SCW_Q1_CS_Pn720.txt", "r");
                                kps = fopen("SCW80/SCW_Q1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  Q1       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  Q1       ");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w8 == 1 && ii == 8)
                        {
                                kpc = fopen("SCW80/SCW_S2_CS_Pn720.txt", "r");
                                kps = fopen("SCW80/SCW_S2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        fprintf(fp, "  S2       ");
                                        if (OL == 'Y' && RW == 'Y')
                                                fprintf(tst, "  S2       ");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                }

                if (ww == 1)
                {
                        stch1 = stch1 + 1;
                        printf(" WAVE %d from %d\r", stch1, nwave);
                }
                if (ww == 0)
                        goto f;

                if (parameters[0] == 'G' && LAT_DEP != 1)
                {
                        if (PREM == 1 && XONDE == 1.0 && parameters[5] == 'Y')
                                sprintf(fullpath, "%s%s", DataPath, "DELTAFACTR/PREM_24h.txt");
                        tp = fopen(fullpath, "r");
                        if (PREM == 1 && XONDE == 2.0 && parameters[5] == 'Y')
                                sprintf(fullpath, "%s%s", DataPath, "DELTAFACTR/PREM_12h.txt");
                        tp = fopen(fullpath, "r");
                        if (PREM == 1 && parameters[5] == 'N')
                                sprintf(fullpath, "%s%s", DataPath, "DELTAFACTR/PREM_1s.txt");
                        tp = fopen(fullpath, "r");
                        if (IASP == 1 && XONDE == 1.0 && parameters[5] == 'Y')
                                sprintf(fullpath, "%s%s", DataPath, "DELTAFACTR/IASP91_24h.txt");
                        tp = fopen(fullpath, "r");
                        if (IASP == 1 && XONDE == 2.0 && parameters[5] == 'Y')
                                sprintf(fullpath, "%s%s", DataPath, "DELTAFACTR/IASP91_12h.txt");
                        tp = fopen(fullpath, "r");
                        if (IASP == 1 && parameters[5] == 'N')
                                sprintf(fullpath, "%s%s", DataPath, "DELTAFACTR/IASP91_1s.txt");
                        tp = fopen(fullpath, "r");
                        if (AK15 == 1 && XONDE == 1.0 && parameters[5] == 'Y')
                                sprintf(fullpath, "%s%s", DataPath, "DELTAFACTR/AK135_24h.txt");
                        tp = fopen(fullpath, "r");
                        if (AK15 == 1 && XONDE == 2.0 && parameters[5] == 'Y')
                                sprintf(fullpath, "%s%s", DataPath, "DELTAFACTR/AK135_12h.txt");
                        tp = fopen(fullpath, "r");
                        // if(AK15==1 && parameters[5]=='N') tp=fopen("DELTAFACTR/IASP91_1s.txt","r");
                }
                if (parameters[0] == '2')
                {
                        if (PREM == 1 && XONDE == 1.0 && parameters[5] == 'Y')
                                sprintf(fullpath, "%s%s", DataPath, "DELTAFACTR/PREM_24H_H.txt");
                        tp = fopen(fullpath, "r");
                        if (PREM == 1 && XONDE == 2.0 && parameters[5] == 'Y')
                                sprintf(fullpath, "%s%s", DataPath, "DELTAFACTR/PREM_12H_H.txt");
                        tp = fopen(fullpath, "r");
                        // if(PREM==1 && parameters[5]=='N') tp=fopen("DELTAFACTR/PREM_1s.txt","r");
                        if (IASP == 1 && XONDE == 1.0 && parameters[5] == 'Y')
                                sprintf(fullpath, "%s%s", DataPath, "DELTAFACTR/IASP91_24H_H.txt");
                        tp = fopen(fullpath, "r");
                        if (IASP == 1 && XONDE == 2.0 && parameters[5] == 'Y')
                                sprintf(fullpath, "%s%s", DataPath, "DELTAFACTR/IASP91_12H_H.txt");
                        tp = fopen(fullpath, "r");
                        if (IASP == 1 && parameters[5] == 'N')
                                sprintf(fullpath, "%s%s", DataPath, "DELTAFACTR/IASP91_1S_H.txt");
                        tp = fopen(fullpath, "r");
                }
                if (parameters[0] == '3' || parameters[0] == '4')
                {
                        if (PREM == 1 && XONDE == 1.0 && parameters[5] == 'Y')
                                sprintf(fullpath, "%s%s", DataPath, "DELTAFACTR/PREM_24H_L.txt");
                        tp = fopen(fullpath, "r");
                        if (PREM == 1 && XONDE == 2.0 && parameters[5] == 'Y')
                                sprintf(fullpath, "%s%s", DataPath, "DELTAFACTR/PREM_12H_L.txt");
                        tp = fopen(fullpath, "r");
                        // if(PREM==1 && parameters[5]=='N') tp=fopen("DELTAFACTR/PREM_1s.txt","r");
                        if (IASP == 1 && XONDE == 1.0 && parameters[5] == 'Y')
                                sprintf(fullpath, "%s%s", DataPath, "DELTAFACTR/IASP91_24H_L.txt");
                        tp = fopen(fullpath, "r");
                        if (IASP == 1 && XONDE == 2.0 && parameters[5] == 'Y')
                                sprintf(fullpath, "%s%s", DataPath, "DELTAFACTR/IASP91_12H_L.txt");
                        tp = fopen(fullpath, "r");
                        // if(IASP==1 && parameters[5]=='N') tp=fopen("DELTAFACTR/IASP91_1S_H.txt","r");
                }

                if (parameters[0] == 'T' || parameters[0] == '5' || parameters[0] == '6')
                {
                        if (PREM == 1 && XONDE < 2.0 && parameters[5] == 'Y')
                                sprintf(fullpath, "%s%s", DataPath, "DELTAFACTR/PREM_24h_tay.txt");
                        tp = fopen(fullpath, "r");
                        if (PREM == 1 && XONDE == 2.0 && parameters[5] == 'Y')
                                sprintf(fullpath, "%s%s", DataPath, "DELTAFACTR/PREM_12h_tay.txt");
                        tp = fopen(fullpath, "r");
                        if (PREM == 1 && parameters[5] == 'N')
                                sprintf(fullpath, "%s%s", DataPath, "DELTAFACTR/PREM_1s_tay.txt");
                        tp = fopen(fullpath, "r");
                        if (IASP == 1 && XONDE < 2.0 && parameters[5] == 'Y')
                                sprintf(fullpath, "%s%s", DataPath, "DELTAFACTR/IASP91_24h_tay.txt");
                        tp = fopen(fullpath, "r");
                        if (IASP == 1 && XONDE == 2.0 && parameters[5] == 'Y')
                                sprintf(fullpath, "%s%s", DataPath, "DELTAFACTR/IASP91_12h_tay.txt");
                        tp = fopen(fullpath, "r");
                        if (IASP == 1 && parameters[5] == 'N')
                                sprintf(fullpath, "%s%s", DataPath, "DELTAFACTR/IASP91_1s_tay.txt");
                        tp = fopen(fullpath, "r");
                }

                if (parameters[0] == 'G' && LAT_DEP == 1)
                {
                        // strcat(DataPath, "/DELTA_LAT/MODEL.txt");
                        if (PREM == 1 && XONDE == 1.0)
                        {
                                sprintf(fullpath, "%s%s", DataPath, "DELTA_LAT/MODEL.txt");
                                ltmod = fopen(fullpath, "w");
                                fprintf(ltmod, "2 2");
                                fclose(ltmod);
                        }
                        if (PREM == 1 && XONDE == 2.0)
                        {
                                sprintf(fullpath, "%s%s", DataPath, "DELTA_LAT/MODEL.txt");
                                ltmod = fopen(fullpath, "w");
                                fprintf(ltmod, "2 1");
                                fclose(ltmod);
                        }
                        if (IASP == 1 && XONDE == 1.0)
                        {
                                sprintf(fullpath, "%s%s", DataPath, "DELTA_LAT/MODEL.txt");
                                ltmod = fopen(fullpath, "w");
                                fprintf(ltmod, "1 2");
                                fclose(ltmod);
                        }
                        if (IASP == 1 && XONDE == 2.0)
                        {
                                sprintf(fullpath, "%s%s", DataPath, "DELTA_LAT/MODEL.txt");
                                ltmod = fopen(fullpath, "w");
                                fprintf(ltmod, "1 1");
                                fclose(ltmod);
                        }
                        // strrem(DataPath, "/DELTA_LAT/MODEL.txt");
                }

                if (parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                {
                        if (PREM == 1 && XONDE == 1.0 && parameters[5] == 'Y')
                                sprintf(fullpath, "%s%s", DataPath, "DELTAFACTR/PREM_24H_DF_DF1.txt");
                        tp = fopen(fullpath, "r");
                        if (PREM == 1 && XONDE == 2.0 && parameters[5] == 'Y')
                                sprintf(fullpath, "%s%s", DataPath, "DELTAFACTR/PREM_12H_DF_DF1.txt");
                        tp = fopen(fullpath, "r");
                        // if(PREM==1 && parameters[5]=='N') tp=fopen("DELTAFACTR/PREM_1s.txt","r");
                        if (IASP == 1 && XONDE == 1.0 && parameters[5] == 'Y')
                                sprintf(fullpath, "%s%s", DataPath, "DELTAFACTR/IASP_24H_DF_DF1.txt");
                        tp = fopen(fullpath, "r");
                        if (IASP == 1 && XONDE == 2.0 && parameters[5] == 'Y')
                                sprintf(fullpath, "%s%s", DataPath, "DELTAFACTR/IASP_12H_DF_DF1.txt");
                        tp = fopen(fullpath, "r");
                        // if(IASP==1 && parameters[5]=='N') tp=fopen("DELTAFACTR/IASP91_1S_H.txt","r");
                }

                // ww1=ww;

                if (LAT_DEP != 1 && parameters[0] < '7')
                {
                        for (i = 0; i <= n; i++)
                        {
                                fscanf(tp, "%d %Lf\n", &nnnn, &factr);
                                DF[i] = factr;
                        }
                        fclose(tp);
                }

                if (LAT_DEP != 1 && parameters[0] >= '7')
                {
                        for (i = 0; i <= n; i++)
                        {
                                fscanf(tp, "%d %Lf %Lf\n", &nnnn, &factr, &factr1);
                                DF[i] = factr;
                                DF1[i] = factr1;
                        }
                        fclose(tp);
                }

                if (LAT_DEP == 1)
                {
                        // fclose(tp);
                        // system("./delta_lat.exe");
                        delta_lat(DataPath);
                        // strcat(DataPath, "/DELTA_LAT/DELTA.txt");
                        sprintf(fullpath, "%s%s", DataPath, "DELTA_LAT/DELTA.txt");
                        tp = fopen(fullpath, "r");
                        // strrem(DataPath, "/DELTA_LAT/DELTA.txt");
                        for (i = 0; i <= n; i++)
                        {
                                fscanf(tp, "%d %Lf\n", &nnnn, &factr);
                                DF[i] = factr;
                        }
                        fclose(tp);
                }

                for (i = 0; i <= n; i++)
                {
                        fscanf(kpc, "%d", &nn);
                        fscanf(kps, "%d", &nn);
                        for (k = 0; k <= i; k++)
                        {
                                fscanf(kpc, " %Lf", &annc);
                                fscanf(kps, " %Lf", &anns);
                                if (i <= n)
                                {
                                        ANKC[i][k] = annc;
                                        ANKS[i][k] = anns;
                                }
                        }
                        fscanf(kpc, "\n");
                        fscanf(kps, "\n");
                }
                fscanf(kpc, "\n");
                fscanf(kps, "\n");

                // MASCOR
                if (parameters[8] == 'Y')
                {
                        ANKC[0][0] = 0;
                        ANKS[0][0] = 0.0;
                }

                for (i = 0; i <= n; i++)
                {
                        fscanf(kpc, "%d", &nn);
                        fscanf(kps, "%d", &nn);
                        for (k = 0; k <= i; k++)
                        {
                                fscanf(kpc, " %Lf", &bnnc);
                                fscanf(kps, " %Lf", &bnns);
                                if (i <= n)
                                {
                                        BNKC[i][k] = bnnc;
                                        BNKS[i][k] = bnns; /*BNKC_A[i][k]=bnnc; BNKS_A[i][k]=bnns;*/
                                }
                        }
                        fscanf(kpc, "\n");
                        fscanf(kps, "\n");
                }

                for (i = 0; i <= n; i++)
                {
                        for (k = 0; k <= n; k++)
                        {
                                PNK[i][k] = 0.0;
                                PNKdif[i][k] = 0.0;
                        }
                }
                FUNCC = 0.0;
                FUNCS = 0.0;
                FUNCC_A = 0.0;
                FUNCS_A = 0.0; // FUNCC_R=0.0; FUNCS_R=0.0;
                FUNCC_SN = 0.0;
                FUNCS_SN = 0.0;
                FUNCC_A_SN = 0.0;
                FUNCS_A_SN = 0.0;
                FUNCC_EW = 0.0;
                FUNCS_EW = 0.0;
                FUNCC_A_EW = 0.0;
                FUNCS_A_EW = 0.0;

                teta = 90.0 - teta1;
                if (lambda1 < 0.0)
                        lambda = 360.0 + lambda1;
                if (lambda1 >= 0.0)
                        lambda = lambda1;

                PNKdif[0][0] = 1.0;
                PNK[0][0] = 1.0;
                PNKdif[1][1] = 1.0;

                t = cosl(teta * PI / 180.);
                st = sinl(teta * PI / 180.);
                st2 = sinl(teta * PI / 180.);
                PNKdif[1][0] = t;
                PNK[1][0] = PNKdif[1][0];
                PNK[1][1] = st;

                if (parameters[0] == 'G')
                {
                        FUNCC = ANKC[0][0] * PNK[0][0] * DF[0] + ANKC[1][0] * PNK[1][0] * DF[1] + (ANKC[1][1] * cosl(lambda * PI / 180.) + BNKC[1][1] * sinl(lambda * PI / 180.)) * PNK[1][1] * DF[1];
                        FUNCS = ANKS[0][0] * PNK[0][0] * DF[0] + ANKS[1][0] * PNK[1][0] * DF[1] + (ANKS[1][1] * cosl(lambda * PI / 180.) + BNKS[1][1] * sinl(lambda * PI / 180.)) * PNK[1][1] * DF[1];
                        FUNCC_A = ANKC[0][0] * PNK[0][0] + ANKC[1][0] * PNK[1][0] / 3.0 + (ANKC[1][1] * cosl(lambda * PI / 180.) + BNKC[1][1] * sinl(lambda * PI / 180.)) * PNK[1][1] / 3.0;
                        FUNCS_A = ANKS[0][0] * PNK[0][0] + ANKS[1][0] * PNK[1][0] / 3.0 + (ANKS[1][1] * cosl(lambda * PI / 180.) + BNKS[1][1] * sinl(lambda * PI / 180.)) * PNK[1][1] / 3.0;
                }

                if (parameters[0] == '2')
                {
                        FUNCC = ANKC[0][0] * PNK[0][0] * DF[0] + ANKC[1][0] * PNK[1][0] * DF[1] + (ANKC[1][1] * cosl(lambda * PI / 180.) + BNKC[1][1] * sinl(lambda * PI / 180.)) * PNK[1][1] * DF[1];
                        FUNCS = ANKS[0][0] * PNK[0][0] * DF[0] + ANKS[1][0] * PNK[1][0] * DF[1] + (ANKS[1][1] * cosl(lambda * PI / 180.) + BNKS[1][1] * sinl(lambda * PI / 180.)) * PNK[1][1] * DF[1];
                }
                if (parameters[0] == '3' && st != 0.0)
                {
                        FUNCC = ANKC[1][0] * st * DF[1] - (ANKC[1][1] * cosl(lambda * PI / 180.) + BNKC[1][1] * sinl(lambda * PI / 180.)) * t * DF[1];
                        FUNCS = ANKS[1][0] * st * DF[1] - (ANKS[1][1] * cosl(lambda * PI / 180.) + BNKS[1][1] * sinl(lambda * PI / 180.)) * t * DF[1];
                }
                if (parameters[0] == '4' && st != 0.0)
                {
                        FUNCC = (-ANKC[1][1] * sinl(lambda * PI / 180.) + BNKC[1][1] * cosl(lambda * PI / 180.)) * PNK[1][1] * DF[1] / st;
                        FUNCS = (-ANKS[1][1] * sinl(lambda * PI / 180.) + BNKS[1][1] * cosl(lambda * PI / 180.)) * PNK[1][1] * DF[1] / st;
                }

                if (parameters[0] == '5' && st != 0.0)
                {
                        FUNCC_SN = ANKC[1][0] * st * DF[1] - (ANKC[1][1] * cosl(lambda * PI / 180.) + BNKC[1][1] * sinl(lambda * PI / 180.)) * t * DF[1];
                        FUNCS_SN = ANKS[1][0] * st * DF[1] - (ANKS[1][1] * cosl(lambda * PI / 180.) + BNKS[1][1] * sinl(lambda * PI / 180.)) * t * DF[1];
                        FUNCC_A_SN = ANKC[1][0] * st / 3.0 - (ANKC[1][1] * cosl(lambda * PI / 180.) + BNKC[1][1] * sinl(lambda * PI / 180.)) * t / 3.0;
                        FUNCS_A_SN = ANKS[1][0] * st / 3.0 - (ANKS[1][1] * cosl(lambda * PI / 180.) + BNKS[1][1] * sinl(lambda * PI / 180.)) * t / 3.0;
                }

                if (parameters[0] == '6' && st != 0.0)
                {
                        FUNCC_EW = (-ANKC[1][1] * sinl(lambda * PI / 180.) + BNKC[1][1] * cosl(lambda * PI / 180.)) * PNK[1][1] * DF[1] / st;
                        FUNCS_EW = (-ANKS[1][1] * sinl(lambda * PI / 180.) + BNKS[1][1] * cosl(lambda * PI / 180.)) * PNK[1][1] * DF[1] / st;
                        FUNCC_A_EW = (-ANKC[1][1] * sinl(lambda * PI / 180.) + BNKC[1][1] * cosl(lambda * PI / 180.)) * PNK[1][1] / (3.0 * st);
                        FUNCS_A_EW = (-ANKS[1][1] * sinl(lambda * PI / 180.) + BNKS[1][1] * cosl(lambda * PI / 180.)) * PNK[1][1] / (3.0 * st);
                }

                if (parameters[0] == 'T' && st != 0.0)
                {
                        // SN-component
                        FUNCC_SN = ANKC[1][0] * st * DF[1] - (ANKC[1][1] * cosl(lambda * PI / 180.) + BNKC[1][1] * sinl(lambda * PI / 180.)) * t * DF[1];
                        FUNCS_SN = ANKS[1][0] * st * DF[1] - (ANKS[1][1] * cosl(lambda * PI / 180.) + BNKS[1][1] * sinl(lambda * PI / 180.)) * t * DF[1];
                        FUNCC_A_SN = ANKC[1][0] * st / 3.0 - (ANKC[1][1] * cosl(lambda * PI / 180.) + BNKC[1][1] * sinl(lambda * PI / 180.)) * t / 3.0;
                        FUNCS_A_SN = ANKS[1][0] * st / 3.0 - (ANKS[1][1] * cosl(lambda * PI / 180.) + BNKS[1][1] * sinl(lambda * PI / 180.)) * t / 3.0;

                        // EW-component
                        FUNCC_EW = (-ANKC[1][1] * sinl(lambda * PI / 180.) + BNKC[1][1] * cosl(lambda * PI / 180.)) * PNK[1][1] * DF[1] / st;
                        FUNCS_EW = (-ANKS[1][1] * sinl(lambda * PI / 180.) + BNKS[1][1] * cosl(lambda * PI / 180.)) * PNK[1][1] * DF[1] / st;
                        FUNCC_A_EW = (-ANKC[1][1] * sinl(lambda * PI / 180.) + BNKC[1][1] * cosl(lambda * PI / 180.)) * PNK[1][1] / (3.0 * st);
                        FUNCS_A_EW = (-ANKS[1][1] * sinl(lambda * PI / 180.) + BNKS[1][1] * cosl(lambda * PI / 180.)) * PNK[1][1] / (3.0 * st);
                }

                if (parameters[0] == '7' && st != 0.0)
                {
                        FUNCC = ANKC[0][0] * PNK[0][0] * DF[0] + ANKC[1][0] * PNK[1][0] * DF[1] + (ANKC[1][1] * cosl(lambda * PI / 180.) + BNKC[1][1] * sinl(lambda * PI / 180.)) * PNK[1][1] * DF[1] - ANKC[1][0] * PNK[1][0] * DF1[1] - (ANKC[1][1] * cosl(lambda * PI / 180.) + BNKC[1][1] * sinl(lambda * PI / 180.)) * PNK[1][1] * DF1[1];
                        FUNCS = +ANKS[0][0] * PNK[0][0] * DF[0] + ANKS[1][0] * PNK[1][0] * DF[1] + (ANKS[1][1] * cosl(lambda * PI / 180.) + BNKS[1][1] * sinl(lambda * PI / 180.)) * PNK[1][1] * DF[1] - ANKS[1][0] * PNK[1][0] * DF1[1] - (ANKS[1][1] * cosl(lambda * PI / 180.) + BNKS[1][1] * sinl(lambda * PI / 180.)) * PNK[1][1] * DF1[1];
                }
                if (parameters[0] == '8' && st != 0.0)
                {
                        FUNCC = ANKC[0][0] * PNK[0][0] * DF[0] + ANKC[1][0] * PNK[1][0] * DF[1] + (ANKC[1][1] * cosl(lambda * PI / 180.) + BNKC[1][1] * sinl(lambda * PI / 180.)) * PNK[1][1] * DF[1] - ANKC[1][0] * t * DF1[1] + (ANKC[1][1] * cosl(lambda * PI / 180.) + BNKC[1][1] * sinl(lambda * PI / 180.)) * PNK[1][1] * DF1[1] * t * t / (st2 * st2) - DF1[1] * (ANKC[1][1] * cosl(lambda * PI / 180.) + BNKC[1][1] * sinl(lambda * PI / 180.)) * PNK[1][1] / (st2 * st2);
                        FUNCS = ANKS[0][0] * PNK[0][0] * DF[0] + ANKS[1][0] * PNK[1][0] * DF[1] + (ANKS[1][1] * cosl(lambda * PI / 180.) + BNKS[1][1] * sinl(lambda * PI / 180.)) * PNK[1][1] * DF[1] - ANKS[1][0] * t * DF1[1] + (ANKS[1][1] * cosl(lambda * PI / 180.) + BNKS[1][1] * sinl(lambda * PI / 180.)) * PNK[1][1] * DF1[1] * t * t / (st2 * st2) - DF1[1] * (ANKS[1][1] * cosl(lambda * PI / 180.) + BNKS[1][1] * sinl(lambda * PI / 180.)) * PNK[1][1] / (st2 * st2);
                }

                if (parameters[0] == '9' && st != 0.0)
                {
                        FUNCC = 2.0 * (-ANKC[1][1] * sinl(lambda * PI / 180.) + BNKC[1][1] * cosl(lambda * PI / 180.)) * DF1[1] * t / st2 - (-ANKC[1][1] * sinl(lambda * PI / 180.) + BNKC[1][1] * cosl(lambda * PI / 180.)) * DF1[1] * t / st2;
                        FUNCS = 2.0 * (-ANKS[1][1] * sinl(lambda * PI / 180.) + BNKS[1][1] * cosl(lambda * PI / 180.)) * DF1[1] * t / st2 - (-ANKS[1][1] * sinl(lambda * PI / 180.) + BNKS[1][1] * cosl(lambda * PI / 180.)) * DF1[1] * t / st2;
                }

                for (i = 2; i <= n; i++) // i<=n;
                {

                        s1 = i - 1;
                        s2 = i - 2;
                        s3 = i + 1;
                        k = 0;
                        if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6')
                        {
                                PNKdif[i][k] = ((2.0 * i - 1.0) * t * PNKdif[s1][k] - (1.0 * i - 1.0) * PNKdif[s2][k]) / (i * 1.0); // Производные
                                PNK[i][k] = PNKdif[i][k];                                                                           // Присоединенные полиномы
                                PNK[s3][k] = ((2.0 * s3 - 1.0) * t * PNKdif[i][k] - (1.0 * s3 - 1.0) * PNKdif[s1][k]) / (s3 * 1.0);
                                PNKdif[s3][k] = PNK[s3][k];
                        }

                        if (parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                        {
                                if (s1 < 0)
                                        PNK[s1][0] = 0.0;
                                if (s2 < 0)
                                        PNK[s2][0] = 0.0;
                                PNK[i][0] = ((2.0 * i - 1.0) * t * PNK[s1][0] - (1.0 * i - 1.0) * PNK[s2][0]) / (1.0 * i);
                        }
                        if (parameters[0] == 'G')
                        {
                                FUNCC = FUNCC + ANKC[i][0] * PNK[i][0] * DF[i];
                                FUNCS = FUNCS + ANKS[i][0] * PNK[i][0] * DF[i];
                                FUNCC_A = FUNCC_A + ANKC[i][0] * PNK[i][0] / (2.0 * i + 1.0);
                                FUNCS_A = FUNCS_A + ANKS[i][0] * PNK[i][0] / (2.0 * i + 1.0);
                        }

                        if (parameters[0] == '2')
                        {
                                FUNCC = FUNCC + ANKC[i][0] * PNK[i][0] * DF[i];
                                FUNCS = FUNCS + ANKS[i][0] * PNK[i][0] * DF[i];
                        }
                        if (parameters[0] == '3')
                        {
                                FUNCC = FUNCC - ANKC[i][0] * (PNK[s3][0] - t * PNK[i][0]) * DF[i] * (1.0 * i + 1.0) / st;
                                FUNCS = FUNCS - ANKS[i][0] * (PNK[s3][0] - t * PNK[i][0]) * DF[i] * (1.0 * i + 1.0) / st;
                        }
                        if (parameters[0] == '4')
                        {
                                FUNCC = FUNCC + BNKC[i][0] * PNK[i][0] * DF[i] / st;
                                FUNCS = FUNCS + BNKS[i][0] * PNK[i][0] * DF[i] / st;
                        }
                        if (parameters[0] == '5')
                        {
                                FUNCC_SN = FUNCC_SN - ANKC[i][0] * (PNK[s3][0] - t * PNK[i][0]) * DF[i] * (1.0 * i + 1.0) / st;
                                FUNCS_SN = FUNCS_SN - ANKS[i][0] * (PNK[s3][0] - t * PNK[i][0]) * DF[i] * (1.0 * i + 1.0) / st;
                                FUNCC_A_SN = FUNCC_A_SN - ANKC[i][0] * (PNK[s3][0] - t * PNK[i][0]) * (1.0 * i + 1.0) / ((2.0 * i + 1.0) * st);
                                FUNCS_A_SN = FUNCS_A_SN - ANKS[i][0] * (PNK[s3][0] - t * PNK[i][0]) * (1.0 * i + 1.0) / ((2.0 * i + 1.0) * st);
                        }
                        if (parameters[0] == '6')
                        {
                                FUNCC_EW = FUNCC_EW + BNKC[i][0] * PNK[i][0] * DF[i] / st;
                                FUNCS_EW = FUNCS_EW + BNKS[i][0] * PNK[i][0] * DF[i] / st;
                                FUNCC_A_EW = FUNCC_A_EW + BNKC[i][0] * PNK[i][0] / ((2.0 * i + 1.0) * st);
                                FUNCS_A_EW = FUNCS_A_EW + BNKS[i][0] * PNK[i][0] / ((2.0 * i + 1.0) * st);
                        }
                        if (parameters[0] == '7')
                        {
                                FUNCC = FUNCC + ANKC[i][0] * PNK[i][0] * DF[i] + ANKC[i][0] * (i * (i * t * t - 1.0) * PNK[i][0] - 2.0 * (i * 1.0 - 1.0) * i * t * PNK[s1][0] + i * (i * 1.0 - 1.0) * PNK[s2][0]) * DF1[i] / (st2 * st2);
                                FUNCS = FUNCS + ANKS[i][0] * PNK[i][0] * DF[i] + ANKS[i][0] * (i * (i * t * t - 1.0) * PNK[i][0] - 2.0 * (i * 1.0 - 1.0) * i * t * PNK[s1][0] + i * (i * 1.0 - 1.0) * PNK[s2][0]) * DF1[i] / (st2 * st2);
                        }
                        if (parameters[0] == '8')
                        {
                                FUNCC = FUNCC + ANKC[i][0] * PNK[i][0] * DF[i] + ANKC[i][0] * DF1[i] * (i * t * PNK[i][0] - i * PNK[s1][0]) * t / (st2 * st2);
                                FUNCS = FUNCS + ANKS[i][0] * PNK[i][0] * DF[i] + ANKS[i][0] * DF1[i] * (i * t * PNK[i][0] - i * PNK[s1][0]) * t / (st2 * st2);
                        }

                        if (parameters[0] == '9')
                        {
                                FUNCC = FUNCC;
                                FUNCS = FUNCS;
                        }

                        if (parameters[0] == 'T' && st != 0.0)
                        {
                                // SN-component
                                FUNCC_SN = FUNCC_SN - ANKC[i][0] * (PNK[s3][0] - t * PNK[i][0]) * DF[i] * (1.0 * i + 1.0) / st;
                                FUNCS_SN = FUNCS_SN - ANKS[i][0] * (PNK[s3][0] - t * PNK[i][0]) * DF[i] * (1.0 * i + 1.0) / st;
                                FUNCC_A_SN = FUNCC_A_SN - ANKC[i][0] * (PNK[s3][0] - t * PNK[i][0]) * (1.0 * i + 1.0) / ((2.0 * i + 1.0) * st);
                                FUNCS_A_SN = FUNCS_A_SN - ANKS[i][0] * (PNK[s3][0] - t * PNK[i][0]) * (1.0 * i + 1.0) / ((2.0 * i + 1.0) * st);

                                // EW-component
                                FUNCC_EW = FUNCC_EW + BNKC[i][0] * PNK[i][0] * DF[i] / st;
                                FUNCS_EW = FUNCS_EW + BNKS[i][0] * PNK[i][0] * DF[i] / st;
                                FUNCC_A_EW = FUNCC_A_EW + BNKC[i][0] * PNK[i][0] / ((2.0 * i + 1.0) * st);
                                FUNCS_A_EW = FUNCS_A_EW + BNKS[i][0] * PNK[i][0] / ((2.0 * i + 1.0) * st);
                        }

                        st1 = st;

                        for (k = 1; k <= i; k++)
                        {

                                k1 = k - 1;
                                if (parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                                {
                                        if (s1 < k)
                                                PNK[s1][k] = 0.0;
                                        if (s2 < k)
                                                PNK[s2][k] = 0.0;
                                        if (i > k)
                                                PNK[i][k] = ((2.0 * i - 1.0) * t * PNK[s1][k] - (1.0 * i + 1.0 * k - 1.0) * PNK[s2][k]) / (1.0 * i - 1.0 * k);
                                        if (i == k)
                                                PNK[i][k] = PNK[s1][k1] * (2.0 * i - 1.0) * st2;
                                }

                                if (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6')
                                {
                                        if (k > s1)
                                                PNKdif[s1][k] = 0.0;
                                        if (k > s2)
                                                PNKdif[s2][k] = 0.0;
                                        if (k > s3)
                                                PNKdif[s3][k] = 0.0;
                                        PNKdif[i][k] = (k * (2.0 * i - 1.0) * PNKdif[s1][k1] + (2.0 * i - 1.0) * t * PNKdif[s1][k] - (1.0 * i - 1.0) * PNKdif[s2][k]) / (i * 1.0);    // Производные
                                        PNK[i][k] = PNKdif[i][k] * st1;                                                                                                               // Присоединенные полиномы
                                        PNKdif[s3][k] = (k * (2.0 * s3 - 1.0) * PNKdif[i][k1] + (2.0 * s3 - 1.0) * t * PNKdif[i][k] - (1.0 * s3 - 1.0) * PNKdif[s1][k]) / (s3 * 1.0); // Производные
                                        PNK[s3][k] = PNKdif[s3][k] * st1;
                                }

                                if (parameters[0] == 'G')
                                {
                                        FUNCC = FUNCC + (ANKC[i][k] * cosl(k * lambda * PI / 180.) + BNKC[i][k] * sinl(k * lambda * PI / 180.)) * PNK[i][k] * DF[i];
                                        FUNCS = FUNCS + (ANKS[i][k] * cosl(k * lambda * PI / 180.) + BNKS[i][k] * sinl(k * lambda * PI / 180.)) * PNK[i][k] * DF[i];
                                        FUNCC_A = FUNCC_A + (ANKC[i][k] * cosl(k * lambda * PI / 180.) + BNKC[i][k] * sinl(k * lambda * PI / 180.)) * PNK[i][k] / (2.0 * i + 1.0);
                                        FUNCS_A = FUNCS_A + (ANKS[i][k] * cosl(k * lambda * PI / 180.) + BNKS[i][k] * sinl(k * lambda * PI / 180.)) * PNK[i][k] / (2.0 * i + 1.0);
                                }

                                if (parameters[0] == '2')
                                {
                                        FUNCC = FUNCC + (ANKC[i][k] * cosl(k * lambda * PI / 180.) + BNKC[i][k] * sinl(k * lambda * PI / 180.)) * PNK[i][k] * DF[i];
                                        FUNCS = FUNCS + (ANKS[i][k] * cosl(k * lambda * PI / 180.) + BNKS[i][k] * sinl(k * lambda * PI / 180.)) * PNK[i][k] * DF[i];
                                }

                                if (parameters[0] == '3')
                                {
                                        FUNCC = FUNCC - (ANKC[i][k] * cosl(k * lambda * PI / 180.) + BNKC[i][k] * sinl(k * lambda * PI / 180.)) * ((i - k + 1.0) * PNK[s3][k] - (i + 1) * t * PNK[i][k]) * DF[i] / st;
                                        FUNCS = FUNCS - (ANKS[i][k] * cosl(k * lambda * PI / 180.) + BNKS[i][k] * sinl(k * lambda * PI / 180.)) * ((i - k + 1.0) * PNK[s3][k] - (i + 1) * t * PNK[i][k]) * DF[i] / st;
                                }

                                if (parameters[0] == '4')
                                {
                                        FUNCC = FUNCC + (-ANKC[i][k] * k * sinl(k * lambda * PI / 180.) + BNKC[i][k] * k * cosl(k * lambda * PI / 180.)) * PNK[i][k] * DF[i] / st;
                                        FUNCS = FUNCS + (-ANKS[i][k] * k * sinl(k * lambda * PI / 180.) + BNKS[i][k] * k * cosl(k * lambda * PI / 180.)) * PNK[i][k] * DF[i] / st;
                                }

                                if (parameters[0] == '5' && st != 0.0)
                                {
                                        FUNCC_SN = FUNCC_SN - (ANKC[i][k] * cosl(k * lambda * PI / 180.) + BNKC[i][k] * sinl(k * lambda * PI / 180.)) * ((i - k + 1.0) * PNK[s3][k] - (i + 1) * t * PNK[i][k]) * DF[i] / st;
                                        FUNCS_SN = FUNCS_SN - (ANKS[i][k] * cosl(k * lambda * PI / 180.) + BNKS[i][k] * sinl(k * lambda * PI / 180.)) * ((i - k + 1.0) * PNK[s3][k] - (i + 1) * t * PNK[i][k]) * DF[i] / st;
                                        FUNCC_A_SN = FUNCC_A_SN - (ANKC[i][k] * cosl(k * lambda * PI / 180.) + BNKC[i][k] * sinl(k * lambda * PI / 180.)) * ((i - k + 1.0) * PNK[s3][k] - (i + 1) * t * PNK[i][k]) / ((2.0 * i + 1.0) * st);
                                        FUNCS_A_SN = FUNCS_A_SN - (ANKS[i][k] * cosl(k * lambda * PI / 180.) + BNKS[i][k] * sinl(k * lambda * PI / 180.)) * ((i - k + 1.0) * PNK[s3][k] - (i + 1) * t * PNK[i][k]) / ((2.0 * i + 1.0) * st);
                                }
                                if (parameters[0] == '6' && st != 0.0)
                                {
                                        FUNCC_EW = FUNCC_EW + (-ANKC[i][k] * k * sinl(k * lambda * PI / 180.) + BNKC[i][k] * k * cosl(k * lambda * PI / 180.)) * PNK[i][k] * DF[i] / st;
                                        FUNCS_EW = FUNCS_EW + (-ANKS[i][k] * k * sinl(k * lambda * PI / 180.) + BNKS[i][k] * k * cosl(k * lambda * PI / 180.)) * PNK[i][k] * DF[i] / st;
                                        FUNCC_A_EW = FUNCC_A_EW + (-ANKC[i][k] * k * sinl(k * lambda * PI / 180.) + BNKC[i][k] * k * cosl(k * lambda * PI / 180.)) * PNK[i][k] / ((2.0 * i + 1.0) * st);
                                        FUNCS_A_EW = FUNCS_A_EW + (-ANKS[i][k] * k * sinl(k * lambda * PI / 180.) + BNKS[i][k] * k * cosl(k * lambda * PI / 180.)) * PNK[i][k] / ((2.0 * i + 1.0) * st);
                                }
                                if (parameters[0] == '7')
                                {
                                        FUNCC = FUNCC + (ANKC[i][k] * cosl(k * lambda * PI / 180.) + BNKC[i][k] * sinl(k * lambda * PI / 180.)) * DF[i] * PNK[i][k] + (ANKC[i][k] * cosl(k * lambda * PI / 180.) + BNKC[i][k] * sinl(k * lambda * PI / 180.)) * DF1[i] * (1.0 * i * (1.0 * i * t * t - 1.0) * PNK[i][k] - 2.0 * (1.0 * i - 1.0) * (1.0 * i + 1.0 * k) * t * PNK[s1][k] + (1.0 * i + 1.0 * k) * (1.0 * i + 1.0 * k - 1.0) * PNK[s2][k]) / (st2 * st2);
                                        FUNCS = FUNCS + (ANKS[i][k] * cosl(k * lambda * PI / 180.) + BNKS[i][k] * sinl(k * lambda * PI / 180.)) * DF[i] * PNK[i][k] + (ANKS[i][k] * cosl(k * lambda * PI / 180.) + BNKS[i][k] * sinl(k * lambda * PI / 180.)) * DF1[i] * (1.0 * i * (1.0 * i * t * t - 1.0) * PNK[i][k] - 2.0 * (1.0 * i - 1.0) * (1.0 * i + 1.0 * k) * t * PNK[s1][k] + (1.0 * i + 1.0 * k) * (1.0 * i + 1.0 * k - 1.0) * PNK[s2][k]) / (st2 * st2);
                                }
                                if (parameters[0] == '8')
                                {
                                        FUNCC = FUNCC + (ANKC[i][k] * cosl(k * lambda * PI / 180.) + BNKC[i][k] * sinl(k * lambda * PI / 180.)) * DF[i] * PNK[i][k] - DF1[i] * (k * k * ANKC[i][k] * cosl(k * lambda * PI / 180.) + k * k * BNKC[i][k] * sinl(k * lambda * PI / 180.)) * PNK[i][k] / (st2 * st2) + DF1[i] * (ANKC[i][k] * cosl(k * lambda * PI / 180.) + BNKC[i][k] * sinl(k * lambda * PI / 180.)) * (i * t * PNK[i][k] - (1.0 * i + 1.0 * k) * PNK[s1][k]) * t / (st2 * st2);
                                        FUNCS = FUNCS + (ANKS[i][k] * cosl(k * lambda * PI / 180.) + BNKS[i][k] * sinl(k * lambda * PI / 180.)) * DF[i] * PNK[i][k] - DF1[i] * (k * k * ANKS[i][k] * cosl(k * lambda * PI / 180.) + k * k * BNKS[i][k] * sinl(k * lambda * PI / 180.)) * PNK[i][k] / (st2 * st2) + DF1[i] * (ANKS[i][k] * cosl(k * lambda * PI / 180.) + BNKS[i][k] * sinl(k * lambda * PI / 180.)) * (i * t * PNK[i][k] - (1.0 * i + 1.0 * k) * PNK[s1][k]) * t / (st2 * st2);
                                }

                                if (parameters[0] == '9')
                                {
                                        FUNCC = FUNCC + 2.0 * DF1[i] * (-k * ANKC[i][k] * sinl(k * lambda * PI / 180.) + k * BNKC[i][k] * cosl(k * lambda * PI / 180.)) * (i * t * PNK[i][k] - (1.0 * i + 1.0 * k) * PNK[s1][k]) / (st2 * st2) - DF1[i] * (-k * ANKC[i][k] * sinl(k * lambda * PI / 180.) + k * BNKC[i][k] * cosl(k * lambda * PI / 180.)) * PNK[i][k] * t / (st2 * st2);
                                        FUNCS = FUNCS + 2.0 * DF1[i] * (-k * ANKS[i][k] * sinl(k * lambda * PI / 180.) + k * BNKS[i][k] * cosl(k * lambda * PI / 180.)) * (i * t * PNK[i][k] - (1.0 * i + 1.0 * k) * PNK[s1][k]) / (st2 * st2) - DF1[i] * (-k * ANKS[i][k] * sinl(k * lambda * PI / 180.) + k * BNKS[i][k] * cosl(k * lambda * PI / 180.)) * PNK[i][k] * t / (st2 * st2);
                                }
                                if (parameters[0] == 'T' && st != 0.0)
                                {
                                        // SN-component
                                        FUNCC_SN = FUNCC_SN - (ANKC[i][k] * cosl(k * lambda * PI / 180.) + BNKC[i][k] * sinl(k * lambda * PI / 180.)) * ((i - k + 1.0) * PNK[s3][k] - (i + 1) * t * PNK[i][k]) * DF[i] / st;
                                        FUNCS_SN = FUNCS_SN - (ANKS[i][k] * cosl(k * lambda * PI / 180.) + BNKS[i][k] * sinl(k * lambda * PI / 180.)) * ((i - k + 1.0) * PNK[s3][k] - (i + 1) * t * PNK[i][k]) * DF[i] / st;
                                        FUNCC_A_SN = FUNCC_A_SN - (ANKC[i][k] * cosl(k * lambda * PI / 180.) + BNKC[i][k] * sinl(k * lambda * PI / 180.)) * ((i - k + 1.0) * PNK[s3][k] - (i + 1) * t * PNK[i][k]) / ((2.0 * i + 1.0) * st);
                                        FUNCS_A_SN = FUNCS_A_SN - (ANKS[i][k] * cosl(k * lambda * PI / 180.) + BNKS[i][k] * sinl(k * lambda * PI / 180.)) * ((i - k + 1.0) * PNK[s3][k] - (i + 1) * t * PNK[i][k]) / ((2.0 * i + 1.0) * st);

                                        // EW-component
                                        FUNCC_EW = FUNCC_EW + (-ANKC[i][k] * k * sinl(k * lambda * PI / 180.) + BNKC[i][k] * k * cosl(k * lambda * PI / 180.)) * PNK[i][k] * DF[i] / st;
                                        FUNCS_EW = FUNCS_EW + (-ANKS[i][k] * k * sinl(k * lambda * PI / 180.) + BNKS[i][k] * k * cosl(k * lambda * PI / 180.)) * PNK[i][k] * DF[i] / st;
                                        FUNCC_A_EW = FUNCC_A_EW + (-ANKC[i][k] * k * sinl(k * lambda * PI / 180.) + BNKC[i][k] * k * cosl(k * lambda * PI / 180.)) * PNK[i][k] / ((2.0 * i + 1.0) * st);
                                        FUNCS_A_EW = FUNCS_A_EW + (-ANKS[i][k] * k * sinl(k * lambda * PI / 180.) + BNKS[i][k] * k * cosl(k * lambda * PI / 180.)) * PNK[i][k] / ((2.0 * i + 1.0) * st);
                                }

                                p = st1;
                                st1 = p * st;
                        }
                }

                if (parameters[0] == 'G')
                {
                        FUNCC = FUNCC * 10.0;
                        FUNCS = FUNCS * 10.0;
                        FUNCC_A = FUNCC_A * CONST;
                        FUNCS_A = FUNCS_A * CONST;
                        AMPL = sqrtl(FUNCC * FUNCC + FUNCS * FUNCS) * CONST2;
                        AMPL_A = sqrtl(FUNCC_A * FUNCC_A + FUNCS_A * FUNCS_A) * CONST2;
                        AMPL_SUM = sqrtl((FUNCC_A + FUNCC) * (FUNCC_A + FUNCC) + (FUNCS_A + FUNCS) * (FUNCS_A + FUNCS)) * CONST2;
                        FAZ = atan2l(FUNCS, FUNCC) * 180.0 / PI;

                        if (XONDE == 1 && teta1 < 0.0)
                        {
                                FAZ = FAZ - 180.0;
                        }
                        // printf("%Lf",teta1);
                        FAZ = 180.0 - FAZ;
                        if (FAZ < 0.0)
                                FAZ = FAZ + 360.0;
                        if (FAZ > 360.0)
                                FAZ = FAZ - 360.0;
                        if (parameters[2] == 'L')
                        {
                                FAZ = FAZ - XONDE * lambda1;
                        }
                        if (FAZ < 0.0)
                                FAZ = FAZ + 360.0;
                        if (FAZ < 0.0)
                                FAZ = FAZ + 360.0;

                        FAZ_A = atan2l(FUNCS_A, FUNCC_A) * 180.0 / PI;
                        if (XONDE == 1 && teta1 < 0.0)
                        {
                                FAZ_A = FAZ_A - 180.0;
                        }
                        FAZ_A = 180.0 - FAZ_A;
                        if (FAZ_A < 0.0)
                                FAZ_A = FAZ_A + 360.0;
                        if (FAZ_A > 360.0)
                                FAZ_A = FAZ_A - 360.0;
                        if (parameters[2] == 'L')
                        {
                                FAZ_A = FAZ_A - XONDE * lambda1;
                        }
                        if (FAZ_A < 0.0)
                                FAZ_A = FAZ_A + 360.0;
                        if (FAZ_A < 0.0)
                                FAZ_A = FAZ_A + 360.0;

                        FAZ_SUM = atan2l((FUNCS_A + FUNCS), (FUNCC_A + FUNCC)) * 180.0 / PI;
                        if (XONDE == 1 && teta1 < 0.0)
                        {
                                FAZ_SUM = FAZ_SUM - 180.0;
                        }
                        FAZ_SUM = 180.0 - FAZ_SUM;
                        if (parameters[2] == 'L')
                        {
                                FAZ_SUM = FAZ_SUM - XONDE * lambda1;
                        }
                        if (FAZ_SUM < 0.0)
                                FAZ_SUM = FAZ_SUM + 360.0;
                        if (FAZ_SUM < 0.0)
                                FAZ_SUM = FAZ_SUM + 360.0;
                }

                if (parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4')
                {
                        FUNCC = FUNCC * 1.0;
                        FUNCS = FUNCS * 1.0;
                        AMPL = sqrtl(FUNCC * FUNCC + FUNCS * FUNCS) * CONST2;
                        FAZ = atan2l(FUNCS, FUNCC) * 180.0 / PI;
                        FAZG = FAZ;
                        if (parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4')
                        {
                                FAZ = FAZ - 180.0;
                        } // upward

                        if (XONDE == 1 && teta1 < 0.0)
                        {
                                FAZ = FAZ - 180.0;
                        }
                        if (FAZ < 0.0)
                                FAZ = FAZ + 360.0;
                        if (FAZ > 360.0)
                                FAZ = FAZ - 360.0;
                        if (parameters[2] == 'L')
                        {
                                FAZ = -FAZ - XONDE * lambda1;
                        }
                        if (parameters[2] == 'G')
                        {
                                FAZ = FAZG;
                        }
                        if (FAZ < 0.0)
                                FAZ = FAZ + 360.0;
                        if (FAZ < 0.0)
                                FAZ = FAZ + 360.0;
                        if (FAZ < 0.0)
                                FAZ = FAZ + 360.0;
                }

                if (parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                {
                        FUNCC = FUNCC * 1.0;
                        FUNCS = FUNCS * 1.0;
                        AMPL = sqrtl(FUNCC * FUNCC + FUNCS * FUNCS);
                        FAZ = atan2l(FUNCS, FUNCC) * 180.0 / PI;
                        FAZG = FAZ;

                        if (XONDE == 1 && teta1 < 0.0)
                        {
                                FAZ = FAZ - 180.0;
                        }
                        if (FAZ < 0.0)
                                FAZ = FAZ + 360.0;
                        if (FAZ < 0.0)
                                FAZ = FAZ + 360.0;
                        if (FAZ > 360.0)
                                FAZ = FAZ - 360.0;
                        if (parameters[2] == 'L')
                        {
                                FAZ = -FAZ - XONDE * lambda1;
                        }
                        if (parameters[2] == 'G')
                        {
                                FAZ = FAZG;
                        }
                        if (FAZ < 0.0)
                                FAZ = FAZ + 360.0;
                        if (FAZ < 0.0)
                                FAZ = FAZ + 360.0;
                        if (FAZ < 0.0)
                                FAZ = FAZ + 360.0;
                }
                GELMERT = 978032.7 * (1.0 + 0.0053024 * sin(teta1 * PI / 180.0) * sin(teta1 * PI / 180.0) + 0.0000058 * sin(2.0 * teta1 * PI / 180.0) * sin(2.0 * teta1 * PI / 180.0));
                if (parameters[0] == '5')
                {
                        // SN-component
                        FUNCC_SN = FUNCC_SN * 10.0;
                        FUNCS_SN = FUNCS_SN * 10.0;
                        FUNCC_A_SN = FUNCC_A_SN * CONST * 2.0;
                        FUNCS_A_SN = FUNCS_A_SN * CONST * 2.0;
                        AMPL_SN = sqrtl(FUNCC_SN * FUNCC_SN + FUNCS_SN * FUNCS_SN) * CONST2;
                        AMPL_A_SN = sqrtl(FUNCC_A_SN * FUNCC_A_SN + FUNCS_A_SN * FUNCS_A_SN) * CONST2;
                        AMPL_SUM_SN = sqrtl((FUNCC_A_SN + FUNCC_SN) * (FUNCC_A_SN + FUNCC_SN) + (FUNCS_A_SN + FUNCS_SN) * (FUNCS_A_SN + FUNCS_SN)) * CONST2;
                        AMPL_SN = AMPL_SN * 1.0E+9 / GELMERT;
                        AMPL_A_SN = AMPL_A_SN * 1.0E+9 / GELMERT;
                        AMPL_SUM_SN = AMPL_SUM_SN * 1.0E+9 / GELMERT;
                        FAZ_SN = atan2l(FUNCS_SN, FUNCC_SN) * 180.0 / PI;
                        if (XONDE == 1 && teta1 < 0.0)
                        {
                                FAZ_SN = FAZ_SN - 180.0;
                        }
                        if (parameters[2] == 'L')
                        {
                                FAZ_SN = -FAZ_SN - XONDE * lambda1;
                        }
                        if (FAZ_SN < 0.0)
                                FAZ_SN = FAZ_SN + 360.0;

                        FAZ_A_SN = atan2l(FUNCS_A_SN, FUNCC_A_SN) * 180.0 / PI;
                        if (XONDE == 1 && teta1 < 0.0)
                        {
                                FAZ_A_SN = FAZ_A_SN - 180.0;
                        }
                        if (parameters[2] == 'L')
                        {
                                FAZ_A_SN = -FAZ_A_SN - XONDE * lambda1;
                        }
                        if (FAZ_A_SN < 0.0)
                                FAZ_A_SN = FAZ_A_SN + 360.0;

                        FAZ_SUM_SN = atan2l((FUNCS_A_SN + FUNCS_SN), (FUNCC_A_SN + FUNCC_SN)) * 180.0 / PI - 180.0;
                        if (XONDE == 1 && teta1 < 0.0)
                        {
                                FAZ_SUM_SN = FAZ_SUM_SN - 180.0;
                        }
                        if (parameters[2] == 'L')
                        {
                                FAZ_SUM_SN = -FAZ_SUM_SN - XONDE * lambda1;
                        }
                        if (FAZ_SUM_SN < 0.0)
                                FAZ_SUM_SN = FAZ_SUM_SN + 360.0;

                        AMPL = AMPL_SUM_SN / 1000.0;
                        FAZ = FAZ_SUM_SN;
                        if (FAZ < 0.0)
                                FAZ = FAZ + 360.0;
                }

                if (parameters[0] == '6')
                {
                        // EW-component
                        FUNCC_EW = FUNCC_EW * 10.0;
                        FUNCS_EW = FUNCS_EW * 10.0;
                        FUNCC_A_EW = FUNCC_A_EW * CONST * 2.0;
                        FUNCS_A_EW = FUNCS_A_EW * CONST * 2.0;
                        AMPL_EW = sqrtl(FUNCC_EW * FUNCC_EW + FUNCS_EW * FUNCS_EW) * CONST2;
                        AMPL_A_EW = sqrtl(FUNCC_A_EW * FUNCC_A_EW + FUNCS_A_EW * FUNCS_A_EW) * CONST2;
                        AMPL_SUM_EW = sqrtl((FUNCC_A_EW + FUNCC_EW) * (FUNCC_A_EW + FUNCC_EW) + (FUNCS_A_EW + FUNCS_EW) * (FUNCS_A_EW + FUNCS_EW)) * CONST2;
                        AMPL_EW = AMPL_EW * 1.0E+9 / GELMERT;
                        AMPL_A_EW = AMPL_A_EW * 1.0E+9 / GELMERT;
                        AMPL_SUM_EW = AMPL_SUM_EW * 1.0E+9 / GELMERT;
                        FAZ_EW = atan2l(FUNCS_EW, FUNCC_EW) * 180.0 / PI;
                        if (XONDE == 1 && teta1 < 0.0)
                        {
                                FAZ_EW = FAZ_EW - 180.0;
                        }
                        if (parameters[2] == 'L')
                        {
                                FAZ_EW = -FAZ_EW - XONDE * lambda1;
                        }
                        if (FAZ_EW < 0.0)
                                FAZ_EW = FAZ_EW + 360.0;

                        FAZ_A_EW = atan2l(FUNCS_A_EW, FUNCC_A_EW) * 180.0 / PI;
                        if (XONDE == 1 && teta1 < 0.0)
                        {
                                FAZ_A_EW = FAZ_A_EW - 180.0;
                        }
                        if (parameters[2] == 'L')
                        {
                                FAZ_A_EW = -FAZ_A_EW - XONDE * lambda1;
                        }
                        if (FAZ_A_EW < 0.0)
                                FAZ_A_EW = FAZ_A_EW + 360.0;

                        FAZ_SUM_EW = atan2l((FUNCS_A_EW + FUNCS_EW), (FUNCC_A_EW + FUNCC_EW)) * 180.0 / PI - 180.0;
                        if (XONDE == 1 && teta1 < 0.0)
                        {
                                FAZ_SUM_EW = FAZ_SUM_EW - 180.0;
                        }
                        if (parameters[2] == 'L')
                        {
                                FAZ_SUM_EW = -FAZ_SUM_EW - XONDE * lambda1;
                        }
                        if (FAZ_SUM_EW < 0.0)
                                FAZ_SUM_EW = FAZ_SUM_EW + 360.0;

                        AMPL = AMPL_SUM_EW / 1000.0;
                        FAZ = FAZ_SUM_EW;
                        if (FAZ < 0.0)
                                FAZ = FAZ + 360.0;
                }

                if (parameters[0] == 'T')
                {
                        // SN-component
                        FUNCC_SN = FUNCC_SN * 10.0;
                        FUNCS_SN = FUNCS_SN * 10.0;
                        FUNCC_A_SN = FUNCC_A_SN * CONST * 2.0;
                        FUNCS_A_SN = FUNCS_A_SN * CONST * 2.0;
                        AMPL_SN = sqrtl(FUNCC_SN * FUNCC_SN + FUNCS_SN * FUNCS_SN) * CONST2;
                        AMPL_A_SN = sqrtl(FUNCC_A_SN * FUNCC_A_SN + FUNCS_A_SN * FUNCS_A_SN) * CONST2;
                        AMPL_SUM_SN = sqrtl((FUNCC_A_SN + FUNCC_SN) * (FUNCC_A_SN + FUNCC_SN) + (FUNCS_A_SN + FUNCS_SN) * (FUNCS_A_SN + FUNCS_SN)) * CONST2;
                        AMPL_SN = AMPL_SN * 1.0E+9 / GELMERT;
                        AMPL_A_SN = AMPL_A_SN * 1.0E+9 / GELMERT;
                        AMPL_SUM_SN = AMPL_SUM_SN * 1.0E+9 / GELMERT;
                        FAZ_SN = atan2l(FUNCS_SN, FUNCC_SN) * 180.0 / PI;
                        if (parameters[2] == 'L')
                        {
                                FAZ_SN = -FAZ_SN - XONDE * lambda1;
                        }
                        if (FAZ_SN < 0.0)
                                FAZ_SN = FAZ_SN + 360.0;

                        FAZ_A_SN = atan2l(FUNCS_A_SN, FUNCC_A_SN) * 180.0 / PI;

                        if (parameters[2] == 'L')
                        {
                                FAZ_A_SN = -FAZ_A_SN - XONDE * lambda1;
                        }
                        if (FAZ_A_SN < 0.0)
                                FAZ_A_SN = FAZ_A_SN + 360.0;

                        FAZ_SUM_SN = atan2l((FUNCS_A_SN + FUNCS_SN), (FUNCC_A_SN + FUNCC_SN)) * 180.0 / PI;

                        if (parameters[2] == 'L')
                        {
                                FAZ_SUM_SN = -FAZ_SUM_SN - XONDE * lambda1;
                        }
                        if (FAZ_SUM_SN < 0.0)
                                FAZ_SUM_SN = FAZ_SUM_SN + 360.0;

                        SN[ii][1] = AMPL_SUM_SN;
                        SN[ii][2] = FAZ_SUM_SN;
                        SN[ii][3] = AMPL_SN;
                        SN[ii][4] = FAZ_SN;
                        SN[ii][5] = AMPL_A_SN;
                        SN[ii][6] = FAZ_A_SN;

                        // EW-component
                        FUNCC_EW = FUNCC_EW * 10.0;
                        FUNCS_EW = FUNCS_EW * 10.0;
                        FUNCC_A_EW = FUNCC_A_EW * CONST * 2.0;
                        FUNCS_A_EW = FUNCS_A_EW * CONST * 2.0;
                        AMPL_EW = sqrtl(FUNCC_EW * FUNCC_EW + FUNCS_EW * FUNCS_EW) * CONST2;
                        AMPL_A_EW = sqrtl(FUNCC_A_EW * FUNCC_A_EW + FUNCS_A_EW * FUNCS_A_EW) * CONST2;
                        AMPL_SUM_EW = sqrtl((FUNCC_A_EW + FUNCC_EW) * (FUNCC_A_EW + FUNCC_EW) + (FUNCS_A_EW + FUNCS_EW) * (FUNCS_A_EW + FUNCS_EW)) * CONST2;
                        AMPL_EW = AMPL_EW * 1.0E+9 / GELMERT;
                        AMPL_A_EW = AMPL_A_EW * 1.0E+9 / GELMERT;
                        AMPL_SUM_EW = AMPL_SUM_EW * 1.0E+9 / GELMERT;
                        FAZ_EW = atan2l(FUNCS_EW, FUNCC_EW) * 180.0 / PI;

                        if (parameters[2] == 'L')
                        {
                                FAZ_EW = -FAZ_EW - XONDE * lambda1;
                        }
                        if (FAZ_EW < 0.0)
                                FAZ_EW = FAZ_EW + 360.0;

                        FAZ_A_EW = atan2l(FUNCS_A_EW, FUNCC_A_EW) * 180.0 / PI;

                        if (parameters[2] == 'L')
                        {
                                FAZ_A_EW = -FAZ_A_EW - XONDE * lambda1;
                        }
                        if (FAZ_A_EW < 0.0)
                                FAZ_A_EW = FAZ_A_EW + 360.0;

                        FAZ_SUM_EW = atan2l((FUNCS_A_EW + FUNCS_EW), (FUNCC_A_EW + FUNCC_EW)) * 180.0 / PI;

                        if (parameters[2] == 'L')
                        {
                                FAZ_SUM_EW = -FAZ_SUM_EW - XONDE * lambda1;
                        }
                        if (FAZ_SUM_EW < 0.0)
                                FAZ_SUM_EW = FAZ_SUM_EW + 360.0;
                }
                EW[ii][1] = AMPL_SUM_EW;
                EW[ii][2] = FAZ_SUM_EW;
                EW[ii][3] = AMPL_EW;
                EW[ii][4] = FAZ_EW;
                EW[ii][5] = AMPL_A_EW;
                EW[ii][6] = FAZ_A_EW;

                if (parameters[0] == 'G')
                {
                        if (10.0 * AMPL_SUM < 10)
                                fprintf(fp, "    %3.4Lf", 10.0 * AMPL_SUM);
                        if (10.0 * AMPL_SUM >= 10 && 10.0 * AMPL_SUM < 100)
                                fprintf(fp, "   %3.4Lf", 10.0 * AMPL_SUM);
                        if (10.0 * AMPL_SUM >= 100)
                                fprintf(fp, "  %3.4Lf", 10.0 * AMPL_SUM);
                        if (FAZ_SUM < 10)
                                fprintf(fp, "    %3.4Lf", FAZ_SUM);
                        if (FAZ_SUM >= 10 && FAZ_SUM < 100)
                                fprintf(fp, "   %3.4Lf", FAZ_SUM);
                        if (FAZ_SUM >= 100)
                                fprintf(fp, "  %3.4Lf", FAZ_SUM);

                        if (FAZ < 0)
                                FAZ = FAZ + 360.0;

                        if (10.0 * AMPL < 10)
                                fprintf(fp, "    %3.4Lf", 10.0 * AMPL);
                        if (10.0 * AMPL >= 10 && 10.0 * AMPL < 100)
                                fprintf(fp, "   %3.4Lf", 10.0 * AMPL);
                        if (10.0 * AMPL >= 100)
                                fprintf(fp, "  %3.4Lf", 10.0 * AMPL);
                        if (FAZ < 10)
                                fprintf(fp, "    %3.4Lf", FAZ);
                        if (FAZ >= 10 && FAZ < 100)
                                fprintf(fp, "   %3.4Lf", FAZ);
                        if (FAZ >= 100)
                                fprintf(fp, "  %3.4Lf", FAZ);

                        if (FAZ_A < 0)
                                FAZ_A = FAZ_A + 360.0;
                        if (10.0 * AMPL_A < 10)
                                fprintf(fp, "    %3.4Lf", 10.0 * AMPL_A);
                        if (10.0 * AMPL_A >= 10 && 10.0 * AMPL_A < 100)
                                fprintf(fp, "   %3.4Lf", 10.0 * AMPL_A);
                        if (10.0 * AMPL_A >= 100)
                                fprintf(fp, "  %3.4Lf", 10.0 * AMPL_A);
                        if (FAZ_A < 10)
                                fprintf(fp, "    %3.4Lf", FAZ_A);
                        if (FAZ_A >= 10 && FAZ_A < 100)
                                fprintf(fp, "   %3.4Lf", FAZ_A);
                        if (FAZ_A >= 100)
                                fprintf(fp, "  %3.4Lf", FAZ_A);

                        fprintf(fp, "\n");
                }

                if (parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6')
                {
                        if (FAZ < 0)
                                FAZ = FAZ + 360.0;

                        if (AMPL < 10)
                                fprintf(fp, "    %3.4Lf", AMPL);
                        if (AMPL >= 10 && AMPL < 100)
                                fprintf(fp, "   %3.4Lf", AMPL);
                        if (AMPL >= 100)
                                fprintf(fp, "  %3.4Lf", AMPL);
                        if (FAZ < 10)
                                fprintf(fp, "    %3.4Lf", FAZ);
                        if (FAZ >= 10 && FAZ < 100)
                                fprintf(fp, "   %3.4Lf", FAZ);
                        if (FAZ >= 100)
                                fprintf(fp, "  %3.4Lf", FAZ);

                        fprintf(fp, "\n");
                }
                if (OL == 'Y' && RW == 'Y')
                {
                        if (parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6')
                        {
                                if (AMPL < 10)
                                        fprintf(tst, "    %3.4Lf", AMPL);
                                if (AMPL >= 10 && AMPL < 100)
                                        fprintf(tst, "   %3.4Lf", AMPL);
                                if (AMPL >= 100)
                                        fprintf(tst, "  %3.4Lf", AMPL);
                                if (FAZ < 10)
                                        fprintf(tst, "    %3.4Lf", FAZ);
                                if (FAZ >= 10 && FAZ < 100)
                                        fprintf(tst, "   %3.4Lf", FAZ);
                                if (FAZ >= 100)
                                        fprintf(tst, "  %3.4Lf", FAZ);
                                fprintf(tst, "\n");
                        }
                }

                if (parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                {
                        if (FAZ < 0)
                                FAZ = FAZ + 360.0;

                        if (AMPL < 10)
                                fprintf(fp, "    %3.4Lf", AMPL);
                        if (AMPL >= 10 && AMPL < 100)
                                fprintf(fp, "   %3.4Lf", AMPL);
                        if (AMPL >= 100)
                                fprintf(fp, "  %3.4Lf", AMPL);
                        if (FAZ < 10)
                                fprintf(fp, "    %3.4Lf", FAZ);
                        if (FAZ >= 10 && FAZ < 100)
                                fprintf(fp, "   %3.4Lf", FAZ);
                        if (FAZ >= 100)
                                fprintf(fp, "  %3.4Lf", FAZ);

                        fprintf(fp, "\n");
                }
                if (OL == 'Y' && RW == 'Y')
                {
                        if (parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                        {
                                if (AMPL < 10)
                                        fprintf(tst, "    %3.4Lf", AMPL);
                                if (AMPL >= 10 && AMPL < 100)
                                        fprintf(tst, "   %3.4Lf", AMPL);
                                if (AMPL >= 100)
                                        fprintf(tst, "  %3.4Lf", AMPL);
                                if (FAZ < 10)
                                        fprintf(tst, "    %3.4Lf", FAZ);
                                if (FAZ >= 10 && FAZ < 100)
                                        fprintf(tst, "   %3.4Lf", FAZ);
                                if (FAZ >= 100)
                                        fprintf(tst, "  %3.4Lf", FAZ);
                                fprintf(tst, "\n");
                        }
                }

                if (OL == 'Y' && RW == 'Y')
                {
                        if (parameters[0] == 'G')
                        {
                                if (10.0 * AMPL_SUM < 10.0)
                                        fprintf(tst, "    %3.4Lf", 10.0 * AMPL_SUM);
                                if (10.0 * AMPL_SUM >= 10 && 10.0 * AMPL_SUM < 100)
                                        fprintf(tst, "   %3.4Lf", 10.0 * AMPL_SUM);
                                if (10.0 * AMPL_SUM >= 100)
                                        fprintf(tst, "  %3.4Lf", 10.0 * AMPL_SUM);
                                if (FAZ_SUM < 10)
                                        fprintf(tst, "    %3.4Lf", FAZ_SUM);
                                if (FAZ_SUM >= 10 && FAZ_SUM < 100)
                                        fprintf(tst, "   %3.4Lf", FAZ_SUM);
                                if (FAZ_SUM >= 100)
                                        fprintf(tst, "  %3.4Lf", FAZ_SUM);
                                fprintf(tst, "\n");
                        }
                }

                fclose(kpc);
                fclose(kps);
                // fclose(tp);

        f:;
        }
        // FIN CYCLE BY WAVES

        if (RW == 'Y')
                fclose(tst);

        if (parameters[0] == 'T')
        {

                // SN-component

                if (parameters[0] == 'T')
                {
                        fprintf(fp, "SN-component\n");
                        for (k = 1; k <= 20; k++)
                        {
                                if (CSR3 == 1)
                                {
                                        if (w3 == 1 && k == 3)
                                        {
                                                fprintf(fp, "  K1       ");
                                        }
                                        if (w6 == 1 && k == 6)
                                        {
                                                fprintf(fp, "  K2       ");
                                        }
                                        if (w1 == 1 && k == 1)
                                        {
                                                fprintf(fp, "  M2       ");
                                        }
                                        if (w7 == 1 && k == 7)
                                        {
                                                fprintf(fp, "  N2       ");
                                        }
                                        if (w2 == 1 && k == 2)
                                        {
                                                fprintf(fp, "  O1       ");
                                        }
                                        if (w4 == 1 && k == 4)
                                        {
                                                fprintf(fp, "  P1       ");
                                        }
                                        if (w5 == 1 && k == 5)
                                        {
                                                fprintf(fp, "  Q1       ");
                                        }
                                        if (w8 == 1 && k == 8)
                                        {
                                                fprintf(fp, "  S2       ");
                                        }
                                }
                                if (CSR4 == 1)
                                {
                                        if (w3 == 1 && k == 3)
                                        {
                                                fprintf(fp, "  K1       ");
                                        }
                                        if (w6 == 1 && k == 6)
                                        {
                                                fprintf(fp, "  K2       ");
                                        }
                                        if (w1 == 1 && k == 1)
                                        {
                                                fprintf(fp, "  M2       ");
                                        }
                                        if (w7 == 1 && k == 7)
                                        {
                                                fprintf(fp, "  N2       ");
                                        }
                                        if (w2 == 1 && k == 2)
                                        {
                                                fprintf(fp, "  O1       ");
                                        }
                                        if (w4 == 1 && k == 4)
                                        {
                                                fprintf(fp, "  P1       ");
                                        }
                                        if (w5 == 1 && k == 5)
                                        {
                                                fprintf(fp, "  Q1       ");
                                        }
                                        if (w8 == 1 && k == 8)
                                        {
                                                fprintf(fp, "  S2       ");
                                        }
                                        if (w11 == 1 && k == 11)
                                        {
                                                fprintf(fp, "  2N2      ");
                                        }
                                        if (w9 == 1 && k == 9)
                                        {
                                                fprintf(fp, "  J1       ");
                                        }
                                        if (w16 == 1 && k == 16)
                                        {
                                                fprintf(fp, "  L2       ");
                                        }
                                        if (w15 == 1 && k == 15)
                                        {
                                                fprintf(fp, "  T2       ");
                                        }
                                        if (w19 == 1 && k == 19)
                                        {
                                                fprintf(fp, "  M1       ");
                                        }
                                        if (w20 == 1 && k == 20)
                                        {
                                                fprintf(fp, " OO1       ");
                                        }
                                }
                                if (NAO99b == 1)
                                {
                                        if (w3 == 1 && k == 3)
                                        {
                                                fprintf(fp, "  K1       ");
                                        }
                                        if (w6 == 1 && k == 6)
                                        {
                                                fprintf(fp, "  K2       ");
                                        }
                                        if (w1 == 1 && k == 1)
                                        {
                                                fprintf(fp, "  M2       ");
                                        }
                                        if (w7 == 1 && k == 7)
                                        {
                                                fprintf(fp, "  N2       ");
                                        }
                                        if (w2 == 1 && k == 2)
                                        {
                                                fprintf(fp, "  O1       ");
                                        }
                                        if (w4 == 1 && k == 4)
                                        {
                                                fprintf(fp, "  P1       ");
                                        }
                                        if (w5 == 1 && k == 5)
                                        {
                                                fprintf(fp, "  Q1       ");
                                        }
                                        if (w8 == 1 && k == 8)
                                        {
                                                fprintf(fp, "  S2       ");
                                        }
                                        if (w11 == 1 && k == 11)
                                        {
                                                fprintf(fp, "  2N2      ");
                                        }
                                        if (w9 == 1 && k == 9)
                                        {
                                                fprintf(fp, "  J1       ");
                                        }
                                        if (w16 == 1 && k == 16)
                                        {
                                                fprintf(fp, "  L2       ");
                                        }
                                        if (w15 == 1 && k == 15)
                                        {
                                                fprintf(fp, "  T2       ");
                                        }
                                }

                                if (FES2012 == 1)
                                {
                                        if (w3 == 1 && k == 3)
                                        {
                                                fprintf(fp, "  K1       ");
                                        }
                                        if (w6 == 1 && k == 6)
                                        {
                                                fprintf(fp, "  K2       ");
                                        }
                                        if (w1 == 1 && k == 1)
                                        {
                                                fprintf(fp, "  M2       ");
                                        }
                                        if (w7 == 1 && k == 7)
                                        {
                                                fprintf(fp, "  N2       ");
                                        }
                                        if (w2 == 1 && k == 2)
                                        {
                                                fprintf(fp, "  O1       ");
                                        }
                                        if (w4 == 1 && k == 4)
                                        {
                                                fprintf(fp, "  P1       ");
                                        }
                                        if (w5 == 1 && k == 5)
                                        {
                                                fprintf(fp, "  Q1       ");
                                        }
                                        if (w8 == 1 && k == 8)
                                        {
                                                fprintf(fp, "  S2       ");
                                        }
                                        if (w9 == 1 && k == 9)
                                        {
                                                fprintf(fp, "  J1       ");
                                        }
                                        if (w11 == 1 && k == 11)
                                        {
                                                fprintf(fp, "  2N2      ");
                                        }
                                        if (w15 == 1 && k == 15)
                                        {
                                                fprintf(fp, "  T2       ");
                                        }
                                        if (w16 == 1 && k == 16)
                                        {
                                                fprintf(fp, "  L2       ");
                                        }
                                        if (w17 == 1 && k == 17)
                                        {
                                                fprintf(fp, "  S1       ");
                                        }
                                        if (w18 == 1 && k == 18)
                                        {
                                                fprintf(fp, "  R2       ");
                                        }
                                }

                                if (FES2014 == 1)
                                {
                                        if (w3 == 1 && k == 3)
                                        {
                                                fprintf(fp, "  K1       ");
                                        }
                                        if (w6 == 1 && k == 6)
                                        {
                                                fprintf(fp, "  K2       ");
                                        }
                                        if (w1 == 1 && k == 1)
                                        {
                                                fprintf(fp, "  M2       ");
                                        }
                                        if (w7 == 1 && k == 7)
                                        {
                                                fprintf(fp, "  N2       ");
                                        }
                                        if (w2 == 1 && k == 2)
                                        {
                                                fprintf(fp, "  O1       ");
                                        }
                                        if (w4 == 1 && k == 4)
                                        {
                                                fprintf(fp, "  P1       ");
                                        }
                                        if (w5 == 1 && k == 5)
                                        {
                                                fprintf(fp, "  Q1       ");
                                        }
                                        if (w8 == 1 && k == 8)
                                        {
                                                fprintf(fp, "  S2       ");
                                        }
                                        if (w9 == 1 && k == 9)
                                        {
                                                fprintf(fp, "  J1       ");
                                        }
                                        if (w11 == 1 && k == 11)
                                        {
                                                fprintf(fp, "  2N2      ");
                                        }
                                        if (w15 == 1 && k == 15)
                                        {
                                                fprintf(fp, "  T2       ");
                                        }
                                        if (w16 == 1 && k == 16)
                                        {
                                                fprintf(fp, "  L2       ");
                                        }
                                        if (w17 == 1 && k == 17)
                                        {
                                                fprintf(fp, "  S1       ");
                                        }
                                        if (w18 == 1 && k == 18)
                                        {
                                                fprintf(fp, "  R2       ");
                                        }
                                }

                                if (FES95 == 1)
                                {
                                        if (w9 == 1 && k == 9)
                                        {
                                                fprintf(fp, "  J1       ");
                                        }
                                        if (w3 == 1 && k == 3)
                                        {
                                                fprintf(fp, "  K1       ");
                                        }
                                        if (w6 == 1 && k == 6)
                                        {
                                                fprintf(fp, "  K2       ");
                                        }
                                        if (w1 == 1 && k == 1)
                                        {
                                                fprintf(fp, "  M2       ");
                                        }
                                        if (w7 == 1 && k == 7)
                                        {
                                                fprintf(fp, "  N2       ");
                                        }
                                        if (w11 == 1 && k == 11)
                                        {
                                                fprintf(fp, " 2N2       ");
                                        }
                                        if (w2 == 1 && k == 2)
                                        {
                                                fprintf(fp, "  O1       ");
                                        }
                                        if (w4 == 1 && k == 4)
                                        {
                                                fprintf(fp, "  P1       ");
                                        }
                                        if (w12 == 1 && k == 12)
                                        {
                                                fprintf(fp, " PHI       ");
                                        }
                                        if (w13 == 1 && k == 13)
                                        {
                                                fprintf(fp, " PI1       ");
                                        }
                                        if (w5 == 1 && k == 5)
                                        {
                                                fprintf(fp, "  Q1       ");
                                        }
                                        if (w8 == 1 && k == 8)
                                        {
                                                fprintf(fp, "  S2       ");
                                        }
                                        if (w14 == 1 && k == 14)
                                        {
                                                fprintf(fp, " SGI       ");
                                        }
                                        if (w15 == 1 && k == 15)
                                        {
                                                fprintf(fp, "  T2       ");
                                        }
                                }

                                if (SWI80 == 1)
                                {
                                        if (w3 == 1 && k == 3)
                                        {
                                                fprintf(fp, "  K1       ");
                                        }
                                        if (w6 == 1 && k == 6)
                                        {
                                                fprintf(fp, "  K2       ");
                                        }
                                        if (w1 == 1 && k == 1)
                                        {
                                                fprintf(fp, "  M2       ");
                                        }
                                        if (w10 == 1 && k == 10)
                                        {
                                                fprintf(fp, "  MF       ");
                                        }
                                        if (w7 == 1 && k == 7)
                                        {
                                                fprintf(fp, "  N2       ");
                                        }
                                        if (w2 == 1 && k == 2)
                                        {
                                                fprintf(fp, "  O1       ");
                                        }
                                        if (w4 == 1 && k == 4)
                                        {
                                                fprintf(fp, "  P1       ");
                                        }
                                        if (w5 == 1 && k == 5)
                                        {
                                                fprintf(fp, "  Q1       ");
                                        }
                                        if (w8 == 1 && k == 8)
                                        {
                                                fprintf(fp, "  S2       ");
                                        }
                                }
                                if (SN[k][1] != 0.0)
                                {
                                        if (10.0 * SN[k][1] / 10000.0 < 10)
                                                fprintf(fp, "  %.5Lf", 10.0 * SN[k][1] / 10000.0);
                                        if (10.0 * SN[k][1] / 10000.0 >= 10 && 10.0 * SN[k][1] / 10000.0 < 100)
                                                fprintf(fp, " %3.5Lf", 10.0 * SN[k][1] / 10000.0);
                                        if (10.0 * SN[k][1] / 10000.0 >= 100)
                                                fprintf(fp, "%3.5Lf", 10.0 * SN[k][1] / 10000.0);
                                        if (SN[k][2] < 0.0)
                                                SN[k][2] = SN[k][2] + 360.0;
                                        if (SN[k][2] < 10.0)
                                                fprintf(fp, "     %.4Lf", SN[k][2]);
                                        if (SN[k][2] >= 10.0 && SN[k][2] < 100.0)
                                                fprintf(fp, "    %.4Lf", SN[k][2]);
                                        if (SN[k][2] >= 100.0)
                                                fprintf(fp, "   %.4Lf", SN[k][2]);

                                        if (10.0 * SN[k][3] / 10000.0 < 10)
                                                fprintf(fp, "   %3.5Lf", 10.0 * SN[k][3] / 10000.0);
                                        if (10.0 * SN[k][3] / 10000.0 >= 10 && 10.0 * SN[k][3] / 10000.0 < 100)
                                                fprintf(fp, "  %3.5Lf", 10.0 * SN[k][3] / 10000.0);
                                        if (10.0 * SN[k][3] / 10000.0 >= 100)
                                                fprintf(fp, "   %3.5Lf", 10.0 * SN[k][3] / 10000.0);
                                        if (SN[k][4] < 0.0)
                                                SN[k][4] = SN[k][4] + 360.0;
                                        if (SN[k][4] < 10)
                                                fprintf(fp, "    %3.4Lf", SN[k][4]);
                                        if (SN[k][4] >= 10 && SN[k][4] < 100)
                                                fprintf(fp, "   %3.4Lf", SN[k][4]);
                                        if (SN[k][4] >= 100)
                                                fprintf(fp, "  %3.4Lf", SN[k][4]);
                                        // fprintf(fp,"        %3.4Lf    %3.4Lf",10.0*AMPL, FAZ);

                                        if (10.0 * SN[k][5] / 10000.0 < 10)
                                                fprintf(fp, "   %3.5Lf", 10.0 * SN[k][5] / 10000.0);
                                        if (10.0 * SN[k][5] / 10000.0 >= 10 && 10.0 * SN[k][5] / 10000.0 < 100)
                                                fprintf(fp, "  %3.5Lf", 10.0 * SN[k][5] / 10000.0);
                                        if (10.0 * SN[k][5] / 10000.0 >= 100)
                                                fprintf(fp, "% 3.5Lf", 10.0 * SN[k][5] / 10000.0);
                                        if (SN[k][6] < 0.0)
                                                SN[k][6] = SN[k][6] + 360.0;
                                        if (SN[k][6] < 10)
                                                fprintf(fp, "    %3.4Lf", SN[k][6]);
                                        if (SN[k][6] >= 10 && SN[k][6] < 100)
                                                fprintf(fp, "   %3.4Lf", SN[k][6]);
                                        if (SN[k][6] >= 100)
                                                fprintf(fp, "  %3.4Lf", SN[k][6]);

                                        fprintf(fp, "\n");
                                }
                        }
                        fprintf(fp, "\n"); // last
                        // EW-component
                        fprintf(fp, "EW-component\n");
                        for (k = 1; k <= 20; k++)
                        {
                                if (CSR3 == 1)
                                {
                                        if (w3 == 1 && k == 3)
                                        {
                                                fprintf(fp, "  K1       ");
                                        }
                                        if (w6 == 1 && k == 6)
                                        {
                                                fprintf(fp, "  K2       ");
                                        }
                                        if (w1 == 1 && k == 1)
                                        {
                                                fprintf(fp, "  M2       ");
                                        }
                                        if (w7 == 1 && k == 7)
                                        {
                                                fprintf(fp, "  N2       ");
                                        }
                                        if (w2 == 1 && k == 2)
                                        {
                                                fprintf(fp, "  O1       ");
                                        }
                                        if (w4 == 1 && k == 4)
                                        {
                                                fprintf(fp, "  P1       ");
                                        }
                                        if (w5 == 1 && k == 5)
                                        {
                                                fprintf(fp, "  Q1       ");
                                        }
                                        if (w8 == 1 && k == 8)
                                        {
                                                fprintf(fp, "  S2       ");
                                        }
                                }

                                if (CSR4 == 1)
                                {
                                        if (w3 == 1 && k == 3)
                                        {
                                                fprintf(fp, "  K1       ");
                                        }
                                        if (w6 == 1 && k == 6)
                                        {
                                                fprintf(fp, "  K2       ");
                                        }
                                        if (w1 == 1 && k == 1)
                                        {
                                                fprintf(fp, "  M2       ");
                                        }
                                        if (w7 == 1 && k == 7)
                                        {
                                                fprintf(fp, "  N2       ");
                                        }
                                        if (w2 == 1 && k == 2)
                                        {
                                                fprintf(fp, "  O1       ");
                                        }
                                        if (w4 == 1 && k == 4)
                                        {
                                                fprintf(fp, "  P1       ");
                                        }
                                        if (w5 == 1 && k == 5)
                                        {
                                                fprintf(fp, "  Q1       ");
                                        }
                                        if (w8 == 1 && k == 8)
                                        {
                                                fprintf(fp, "  S2       ");
                                        }
                                        if (w11 == 1 && k == 11)
                                        {
                                                fprintf(fp, "  2N2      ");
                                        }
                                        if (w9 == 1 && k == 9)
                                        {
                                                fprintf(fp, "  J1       ");
                                        }
                                        if (w16 == 1 && k == 16)
                                        {
                                                fprintf(fp, "  L2       ");
                                        }
                                        if (w15 == 1 && k == 15)
                                        {
                                                fprintf(fp, "  T2       ");
                                        }
                                        if (w19 == 1 && k == 19)
                                        {
                                                fprintf(fp, "  M1       ");
                                        }
                                        if (w20 == 1 && k == 20)
                                        {
                                                fprintf(fp, " OO1       ");
                                        }
                                }
                                if (NAO99b == 1)
                                {
                                        if (w3 == 1 && k == 3)
                                        {
                                                fprintf(fp, "  K1       ");
                                        }
                                        if (w6 == 1 && k == 6)
                                        {
                                                fprintf(fp, "  K2       ");
                                        }
                                        if (w1 == 1 && k == 1)
                                        {
                                                fprintf(fp, "  M2       ");
                                        }
                                        if (w7 == 1 && k == 7)
                                        {
                                                fprintf(fp, "  N2       ");
                                        }
                                        if (w2 == 1 && k == 2)
                                        {
                                                fprintf(fp, "  O1       ");
                                        }
                                        if (w4 == 1 && k == 4)
                                        {
                                                fprintf(fp, "  P1       ");
                                        }
                                        if (w5 == 1 && k == 5)
                                        {
                                                fprintf(fp, "  Q1       ");
                                        }
                                        if (w8 == 1 && k == 8)
                                        {
                                                fprintf(fp, "  S2       ");
                                        }
                                        if (w11 == 1 && k == 11)
                                        {
                                                fprintf(fp, "  2N2      ");
                                        }
                                        if (w9 == 1 && k == 9)
                                        {
                                                fprintf(fp, "  J1       ");
                                        }
                                        if (w16 == 1 && k == 16)
                                        {
                                                fprintf(fp, "  L2       ");
                                        }
                                        if (w15 == 1 && k == 15)
                                        {
                                                fprintf(fp, "  T2       ");
                                        }
                                }

                                if (FES2012 == 1)
                                {
                                        if (w3 == 1 && k == 3)
                                        {
                                                fprintf(fp, "  K1       ");
                                        }
                                        if (w6 == 1 && k == 6)
                                        {
                                                fprintf(fp, "  K2       ");
                                        }
                                        if (w1 == 1 && k == 1)
                                        {
                                                fprintf(fp, "  M2       ");
                                        }
                                        if (w7 == 1 && k == 7)
                                        {
                                                fprintf(fp, "  N2       ");
                                        }
                                        if (w2 == 1 && k == 2)
                                        {
                                                fprintf(fp, "  O1       ");
                                        }
                                        if (w4 == 1 && k == 4)
                                        {
                                                fprintf(fp, "  P1       ");
                                        }
                                        if (w5 == 1 && k == 5)
                                        {
                                                fprintf(fp, "  Q1       ");
                                        }
                                        if (w8 == 1 && k == 8)
                                        {
                                                fprintf(fp, "  S2       ");
                                        }
                                        if (w9 == 1 && k == 9)
                                        {
                                                fprintf(fp, "  J1       ");
                                        }
                                        if (w11 == 1 && k == 11)
                                        {
                                                fprintf(fp, "  2N2      ");
                                        }
                                        if (w15 == 1 && k == 15)
                                        {
                                                fprintf(fp, "  T2       ");
                                        }
                                        if (w16 == 1 && k == 16)
                                        {
                                                fprintf(fp, "  L2       ");
                                        }
                                        if (w17 == 1 && k == 17)
                                        {
                                                fprintf(fp, "  S1       ");
                                        }
                                        if (w18 == 1 && k == 18)
                                        {
                                                fprintf(fp, "  R2       ");
                                        }
                                }

                                if (FES2014 == 1)
                                {
                                        if (w3 == 1 && k == 3)
                                        {
                                                fprintf(fp, "  K1       ");
                                        }
                                        if (w6 == 1 && k == 6)
                                        {
                                                fprintf(fp, "  K2       ");
                                        }
                                        if (w1 == 1 && k == 1)
                                        {
                                                fprintf(fp, "  M2       ");
                                        }
                                        if (w7 == 1 && k == 7)
                                        {
                                                fprintf(fp, "  N2       ");
                                        }
                                        if (w2 == 1 && k == 2)
                                        {
                                                fprintf(fp, "  O1       ");
                                        }
                                        if (w4 == 1 && k == 4)
                                        {
                                                fprintf(fp, "  P1       ");
                                        }
                                        if (w5 == 1 && k == 5)
                                        {
                                                fprintf(fp, "  Q1       ");
                                        }
                                        if (w8 == 1 && k == 8)
                                        {
                                                fprintf(fp, "  S2       ");
                                        }
                                        if (w9 == 1 && k == 9)
                                        {
                                                fprintf(fp, "  J1       ");
                                        }
                                        if (w11 == 1 && k == 11)
                                        {
                                                fprintf(fp, "  2N2      ");
                                        }
                                        if (w15 == 1 && k == 15)
                                        {
                                                fprintf(fp, "  T2       ");
                                        }
                                        if (w16 == 1 && k == 16)
                                        {
                                                fprintf(fp, "  L2       ");
                                        }
                                        if (w17 == 1 && k == 17)
                                        {
                                                fprintf(fp, "  S1       ");
                                        }
                                        if (w18 == 1 && k == 18)
                                        {
                                                fprintf(fp, "  R2       ");
                                        }
                                }

                                if (FES95 == 1)
                                {
                                        if (w9 == 1 && k == 9)
                                        {
                                                fprintf(fp, "  J1       ");
                                        }
                                        if (w3 == 1 && k == 3)
                                        {
                                                fprintf(fp, "  K1       ");
                                        }
                                        if (w6 == 1 && k == 6)
                                        {
                                                fprintf(fp, "  K2       ");
                                        }
                                        if (w1 == 1 && k == 1)
                                        {
                                                fprintf(fp, "  M2       ");
                                        }
                                        if (w7 == 1 && k == 7)
                                        {
                                                fprintf(fp, "  N2       ");
                                        }
                                        if (w11 == 1 && k == 11)
                                        {
                                                fprintf(fp, " 2N2       ");
                                        }
                                        if (w2 == 1 && k == 2)
                                        {
                                                fprintf(fp, "  O1       ");
                                        }
                                        if (w4 == 1 && k == 4)
                                        {
                                                fprintf(fp, "  P1       ");
                                        }
                                        if (w12 == 1 && k == 12)
                                        {
                                                fprintf(fp, " PHI       ");
                                        }
                                        if (w13 == 1 && k == 13)
                                        {
                                                fprintf(fp, " PI1       ");
                                        }
                                        if (w5 == 1 && k == 5)
                                        {
                                                fprintf(fp, "  Q1       ");
                                        }
                                        if (w8 == 1 && k == 8)
                                        {
                                                fprintf(fp, "  S2       ");
                                        }
                                        if (w14 == 1 && k == 14)
                                        {
                                                fprintf(fp, " SGI       ");
                                        }
                                        if (w15 == 1 && k == 15)
                                        {
                                                fprintf(fp, "  T2       ");
                                        }
                                }

                                if (SWI80 == 1)
                                {
                                        if (w3 == 1 && k == 3)
                                        {
                                                fprintf(fp, "  K1       ");
                                        }
                                        if (w6 == 1 && k == 6)
                                        {
                                                fprintf(fp, "  K2       ");
                                        }
                                        if (w1 == 1 && k == 1)
                                        {
                                                fprintf(fp, "  M2       ");
                                        }
                                        if (w10 == 1 && k == 10)
                                        {
                                                fprintf(fp, "  MF       ");
                                        }
                                        if (w7 == 1 && k == 7)
                                        {
                                                fprintf(fp, "  N2       ");
                                        }
                                        if (w2 == 1 && k == 2)
                                        {
                                                fprintf(fp, "  O1       ");
                                        }
                                        if (w4 == 1 && k == 4)
                                        {
                                                fprintf(fp, "  P1       ");
                                        }
                                        if (w5 == 1 && k == 5)
                                        {
                                                fprintf(fp, "  Q1       ");
                                        }
                                        if (w8 == 1 && k == 8)
                                        {
                                                fprintf(fp, "  S2       ");
                                        }
                                }

                                if (EW[k][1] != 0.0)
                                {
                                        if (10.0 * EW[k][1] / 10000.0 < 10)
                                                fprintf(fp, "  %.5Lf", 10.0 * EW[k][1] / 10000.0);
                                        if (10.0 * EW[k][1] / 10000.0 >= 10 && 10.0 * EW[k][1] / 10000.0 < 100)
                                                fprintf(fp, " %3.5Lf", 10.0 * EW[k][1] / 10000.0);
                                        if (10.0 * EW[k][1] / 10000.0 >= 100)
                                                fprintf(fp, "%3.5Lf", 10.0 * EW[k][1] / 10000.0);
                                        if (EW[k][2] < 0.0)
                                                EW[k][2] = EW[k][2] + 360.0;
                                        if (EW[k][2] < 10.0)
                                                fprintf(fp, "     %.4Lf", EW[k][2]);
                                        if (EW[k][2] >= 10.0 && EW[k][2] < 100.0)
                                                fprintf(fp, "    %.4Lf", EW[k][2]);
                                        if (EW[k][2] >= 100.0)
                                                fprintf(fp, "   %.4Lf", EW[k][2]);

                                        if (10.0 * EW[k][3] / 10000.0 < 10.0)
                                                fprintf(fp, "   %3.5Lf", 10.0 * EW[k][3] / 10000.0);
                                        if (10.0 * EW[k][3] / 10000.0 >= 10.0 && 10.0 * EW[k][3] / 10000.0 < 100.0)
                                                fprintf(fp, "  %3.5Lf", 10.0 * EW[k][3] / 10000.0);
                                        if (10.0 * EW[k][3] / 10000.0 >= 100)
                                                fprintf(fp, " %3.5Lf", 10.0 * EW[k][3] / 10000.0);
                                        if (EW[k][4] < 0.0)
                                                EW[k][4] = EW[k][4] + 360.0;
                                        if (EW[k][4] < 10)
                                                fprintf(fp, "    %3.4Lf", EW[k][4]);
                                        if (EW[k][4] >= 10 && EW[k][4] < 100)
                                                fprintf(fp, "   %3.4Lf", EW[k][4]);
                                        if (EW[k][4] >= 100)
                                                fprintf(fp, "  %3.4Lf", EW[k][4]);

                                        if (10.0 * EW[k][5] / 10000.0 < 10)
                                                fprintf(fp, "   %3.5Lf", 10.0 * EW[k][5] / 10000.0);
                                        if (10.0 * EW[k][5] / 10000.0 >= 10 && 10.0 * EW[k][5] / 10000.0 < 100)
                                                fprintf(fp, "  %3.5Lf", 10.0 * EW[k][5] / 10000.0);
                                        if (10.0 * EW[k][5] / 10000.0 >= 100)
                                                fprintf(fp, "% 3.5Lf", 10.0 * EW[k][5] / 10000.0);
                                        if (EW[k][6] < 0.0)
                                                EW[k][6] = EW[k][6] + 360.0;
                                        if (EW[k][6] < 10)
                                                fprintf(fp, "    %3.4Lf", EW[k][6]);
                                        if (EW[k][6] >= 10 && EW[k][6] < 100)
                                                fprintf(fp, "   %3.4Lf", EW[k][6]);
                                        if (EW[k][6] >= 100)
                                                fprintf(fp, "  %3.4Lf", EW[k][6]);

                                        fprintf(fp, "\n");
                                }
                        }
                }
        }

        fclose(fp);
        fclose(lp);
ffg:;

        if (ROWS_ROWS == 1 && parameters[0] == 'G')
        {
                printf("\n");
                printf("\n");
                printf("ROWS calculation. Please wait.");
        }
        if (ROWS_ROWS == 1 && (parameters[0] == 'G' || parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '5' || parameters[0] == '6' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9'))
        {
                if (parameters[0] == 'G')
                        // system("/home/roman/gitrepo/atlantida/build/prolet --ini PROLET.INI --grw PROLET.GRW --common ../data/common/");
                        // system("bash ./run.sh");
                        return 1;
                if (parameters[0] == '2' || parameters[0] == '3' || parameters[0] == '4' || parameters[0] == '7' || parameters[0] == '8' || parameters[0] == '9')
                        // system("/home/roman/gitrepo/atlantida/build/prolet --ini PROLET.INI --grw PROLET.GRW --common ../data/common/");
                        // system("bash ./run.sh");
                        return 1;
                if (parameters[0] == '5' || parameters[0] == '6')
                        // system("/home/roman/gitrepo/atlantida/build/prolet --ini PROLET.INI --grw PROLET.GRW --common ../data/common/");
                        // system("bash ./run.sh");
                        return 1;
                if (OL == 'N')
                {
                        for (i = 0; i <= 27; i++)
                                spp003[i] = spp6[i];
                        if (parameters[0] == 'G')
                        {
                                spp003[28] = 'G';
                                spp003[29] = 'R';
                                spp003[30] = 'A';
                                spp003[31] = 'V';
                        }
                        if (parameters[0] == '2')
                        {
                                spp003[28] = 'D';
                                spp003[29] = '_';
                                spp003[30] = 'H';
                                spp003[31] = '_';
                        }
                        if (parameters[0] == '3')
                        {
                                spp003[28] = 'D';
                                spp003[29] = '_';
                                spp003[30] = 'S';
                                spp003[31] = 'N';
                        }
                        if (parameters[0] == '4')
                        {
                                spp003[28] = 'D';
                                spp003[29] = '_';
                                spp003[30] = 'W';
                                spp003[31] = 'E';
                        }
                        if (parameters[0] == '5')
                        {
                                spp003[28] = 'T';
                                spp003[29] = '_';
                                spp003[30] = 'S';
                                spp003[31] = 'N';
                        }
                        if (parameters[0] == '6')
                        {
                                spp003[28] = 'T';
                                spp003[29] = '_';
                                spp003[30] = 'W';
                                spp003[31] = 'E';
                        }
                        if (parameters[0] == '7')
                        {
                                spp003[28] = 'S';
                                spp003[29] = '_';
                                spp003[30] = 'X';
                                spp003[31] = 'X';
                        }
                        if (parameters[0] == '8')
                        {
                                spp003[28] = 'S';
                                spp003[29] = '_';
                                spp003[30] = 'Y';
                                spp003[31] = 'Y';
                        }
                        if (parameters[0] == '9')
                        {
                                spp003[28] = 'S';
                                spp003[29] = '_';
                                spp003[30] = 'X';
                                spp003[31] = 'Y';
                        }
                        if (LAT_DEP == 1)
                        {
                                spp003[32] = '_';
                                spp003[33] = 'L';
                                spp003[34] = 'A';
                                spp003[35] = 'T';
                                spp003[36] = '_';
                                spp003[37] = 'D';
                                spp003[38] = 'E';
                                spp003[39] = 'P';
                                spp003[40] = '_';
                                spp003[41] = 'Y';
                                spp003[42] = 'E';
                                spp003[43] = 'S';
                        }
                        if (LAT_DEP == 0)
                        {
                                spp003[32] = '_';
                                spp003[33] = 'L';
                                spp003[34] = 'A';
                                spp003[35] = 'T';
                                spp003[36] = '_';
                                spp003[37] = 'D';
                                spp003[38] = 'E';
                                spp003[39] = 'P';
                                spp003[40] = '_';
                                spp003[41] = '_';
                                spp003[42] = 'N';
                                spp003[43] = 'O';
                        }
                }
                // Перенос и переименование файлов DAT и PRN
                for (i = 0; i <= 53; i++)
                        spp61[i] = spp6[i];
                spp61[51] = 'd';
                spp61[52] = 'a';
                spp61[53] = 't';
                spp003[44] = '.';
                spp003[45] = 'd';
                spp003[46] = 'a';
                spp003[47] = 't';
                rezdat = fopen("RESULTS.DAT", "r");
                if (rezdat == NULL) {
                        perror("Error opening file RESULTS.DAT");
                        return 1;
                }
                if (OL == 'Y')
                {
                        rezdat1 = fopen(spp61, "w");
                }
                if (OL == 'N')
                {
                        rezdat1 = fopen(spp003, "w");
                }
                sch = 1;
                while (fgets(spp22, 500, rezdat))
                {
                        fputs(spp22, rezdat1);
                        if (sch == 13 && LAT_DEP == 1)
                                fprintf(rezdat1, "LATITUDE DEPENDENCE:  YES\n");
                        if (sch == 13 && LAT_DEP == 0)
                                fprintf(rezdat1, "LATITUDE DEPENDENCE:   NO\n");
                        sch++;
                }
                fclose(rezdat);
                fclose(rezdat1);
                // remove("RESULTS.DAT");

                for (i = 0; i <= 53; i++)
                        spp62[i] = spp6[i];
                spp62[51] = 'p';
                spp62[52] = 'r';
                spp62[53] = 'n';
                spp003[44] = '.';
                spp003[45] = 'p';
                spp003[46] = 'r';
                spp003[47] = 'n';
                rezprn = fopen("RESULTS.PRN", "r");
                if (OL == 'Y')
                {
                        rezprn1 = fopen(spp62, "w");
                }
                if (OL == 'N')
                {
                        rezprn1 = fopen(spp003, "w");
                }
                sch = 1;
                while (fgets(spp23, 700, rezprn))
                {
                        if (sch != 11)
                                fputs(spp23, rezprn1);
                        if (sch == 8 && LAT_DEP == 1)
                        {
                                fprintf(rezprn1, "LATITUDE DEPENDENCE:  YES\n");
                                fprintf(rezprn1, "\n");
                        }
                        if (sch == 8 && LAT_DEP == 0)
                        {
                                fprintf(rezprn1, "LATITUDE DEPENDENCE:   NO\n");
                                fprintf(rezprn1, "\n");
                        }
                        sch++;
                }
                fclose(rezprn);
                fclose(rezprn1);
                // remove("RESULTS.PRN");
                // remove("PROLET.GRW");
                // remove("PROLET.INI");
        }

gg:;

        // CALCULATING BY GRID
        if (POINT == 1)
                goto rg;

        // printf("%d %d\n",w4,PREM);

        for (ii = 1; ii <= 16; ii++) // CYCLE BY WAVES
        {

                ww = 0;
                if (CSR3 == 1)
                {
                        if (w3 == 1 && ii == 3)
                        {
                                kpc = fopen("CSR3/CSR3_K1_CS_Pn720.txt", "r");
                                kps = fopen("CSR3/CSR3_K1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  K1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w6 == 1 && ii == 6)
                        {
                                kpc = fopen("CSR3/CSR3_K2_CS_Pn720.txt", "r");
                                kps = fopen("CSR3/CSR3_K2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  K2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w1 == 1 && ii == 1)
                        {
                                kpc = fopen("CSR3/CSR3_M2_CS_Pn720.txt", "r");
                                kps = fopen("CSR3/CSR3_M2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  M2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w7 == 1 && ii == 7)
                        {
                                kpc = fopen("CSR3/CSR3_N2_CS_Pn720.txt", "r");
                                kps = fopen("CSR3/CSR3_N2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  N2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w2 == 1 && ii == 2)
                        {
                                kpc = fopen("CSR3/CSR3_O1_CS_Pn720.txt", "r");
                                kps = fopen("CSR3/CSR3_O1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  O1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w4 == 1 && ii == 4)
                        {
                                kpc = fopen("CSR3/CSR3_P1_CS_Pn720.txt", "r");
                                kps = fopen("CSR3/CSR3_P1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  P1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w5 == 1 && ii == 5)
                        {
                                kpc = fopen("CSR3/CSR3_Q1_CS_Pn720.txt", "r");
                                kps = fopen("CSR3/CSR3_Q1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  Q1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w8 == 1 && ii == 8)
                        {
                                kpc = fopen("CSR3/CSR3_S2_CS_Pn720.txt", "r");
                                kps = fopen("CSR3/CSR3_S2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  S2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                }

                if (CSR4 == 1)
                {
                        if (w3 == 1 && ii == 3)
                        {
                                kpc = fopen("CSR4/CSR4_K1_CS_Pn720.txt", "r");
                                kps = fopen("CSR4/CSR4_K1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  K1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w6 == 1 && ii == 6)
                        {
                                kpc = fopen("CSR4/CSR4_K2_CS_Pn720.txt", "r");
                                kps = fopen("CSR4/CSR4_K2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  K2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w1 == 1 && ii == 1)
                        {
                                kpc = fopen("CSR4/CSR4_M2_CS_Pn720.txt", "r");
                                kps = fopen("CSR4/CSR4_M2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  M2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w7 == 1 && ii == 7)
                        {
                                kpc = fopen("CSR4/CSR4_N2_CS_Pn720.txt", "r");
                                kps = fopen("CSR4/CSR4_N2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  N2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w2 == 1 && ii == 2)
                        {
                                kpc = fopen("CSR4/CSR4_O1_CS_Pn720.txt", "r");
                                kps = fopen("CSR4/CSR4_O1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  O1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w4 == 1 && ii == 4)
                        {
                                kpc = fopen("CSR4/CSR4_P1_CS_Pn720.txt", "r");
                                kps = fopen("CSR4/CSR4_P1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  P1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w5 == 1 && ii == 5)
                        {
                                kpc = fopen("CSR4/CSR4_Q1_CS_Pn720.txt", "r");
                                kps = fopen("CSR4/CSR4_Q1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  Q1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w8 == 1 && ii == 8)
                        {
                                kpc = fopen("CSR4/CSR4_S2_CS_Pn720.txt", "r");
                                kps = fopen("CSR4/CSR4_S2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  S2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w11 == 1 && ii == 11)
                        {
                                kpc = fopen("CSR4/CSR4_2N2_CS_Pn720.txt", "r");
                                kps = fopen("CSR4/CSR4_2N2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, " 2N2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w9 == 1 && ii == 9)
                        {
                                kpc = fopen("CSR4/CSR4_J1_CS_Pn720.txt", "r");
                                kps = fopen("CSR4/CSR4_J1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  J1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w16 == 1 && ii == 16)
                        {
                                kpc = fopen("CSR4/CSR4_L2_CS_Pn720.txt", "r");
                                kps = fopen("CSR4/CSR4_L2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  L2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w15 == 1 && ii == 15)
                        {
                                kpc = fopen("CSR4/CSR4_T2_CS_Pn720.txt", "r");
                                kps = fopen("CSR4/CSR4_T2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  T2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w19 == 1 && ii == 19)
                        {
                                kpc = fopen("CSR4/CSR4_M1_CS_Pn720.txt", "r");
                                kps = fopen("CSR4/CSR4_M1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  M1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w20 == 1 && ii == 20)
                        {
                                kpc = fopen("CSR4/CSR4_OO1_CS_Pn720.txt", "r");
                                kps = fopen("CSR4/CSR4_OO1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, " OO1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                }

                if (NAO99b == 1)
                {
                        if (w3 == 1 && ii == 3)
                        {
                                kpc = fopen("NAO99b/NAO99b_K1_CS_Pn720.txt", "r");
                                kps = fopen("NAO99b/NAO99b_K1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  K1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w6 == 1 && ii == 6)
                        {
                                kpc = fopen("NAO99b/NAO99b_K2_CS_Pn720.txt", "r");
                                kps = fopen("NAO99b/NAO99b_K2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  K2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w1 == 1 && ii == 1)
                        {
                                kpc = fopen("NAO99b/NAO99b_M2_CS_Pn720.txt", "r");
                                kps = fopen("NAO99b/NAO99b_M2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  M2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w7 == 1 && ii == 7)
                        {
                                kpc = fopen("NAO99b/NAO99b_N2_CS_Pn720.txt", "r");
                                kps = fopen("NAO99b/NAO99b_N2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  N2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w2 == 1 && ii == 2)
                        {
                                kpc = fopen("NAO99b/NAO99b_O1_CS_Pn720.txt", "r");
                                kps = fopen("NAO99b/NAO99b_O1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  O1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w4 == 1 && ii == 4)
                        {
                                kpc = fopen("NAO99b/NAO99b_P1_CS_Pn720.txt", "r");
                                kps = fopen("NAO99b/NAO99b_P1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  P1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w5 == 1 && ii == 5)
                        {
                                kpc = fopen("NAO99b/NAO99b_Q1_CS_Pn720.txt", "r");
                                kps = fopen("NAO99b/NAO99b_Q1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  Q1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w8 == 1 && ii == 8)
                        {
                                kpc = fopen("NAO99b/NAO99b_S2_CS_Pn720.txt", "r");
                                kps = fopen("NAO99b/NAO99b_S2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  S2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w11 == 1 && ii == 11)
                        {
                                kpc = fopen("NAO99b/NAO99b_2N2_CS_Pn720.txt", "r");
                                kps = fopen("NAO99b/NAO99b_2N2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, " 2N2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w9 == 1 && ii == 9)
                        {
                                kpc = fopen("NAO99b/NAO99b_J1_CS_Pn720.txt", "r");
                                kps = fopen("NAO99b/NAO99b_J1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  J1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w16 == 1 && ii == 16)
                        {
                                kpc = fopen("NAO99b/NAO99b_L2_CS_Pn720.txt", "r");
                                kps = fopen("NAO99b/NAO99b_L2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  L2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w15 == 1 && ii == 15)
                        {
                                kpc = fopen("NAO99b/NAO99b_T2_CS_Pn720.txt", "r");
                                kps = fopen("NAO99b/NAO99b_T2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  T2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                }
                if (FES2012 == 1)
                {
                        teta1 = teta1;
                        if (w3 == 1 && ii == 3)
                        {
                                kpc = fopen("FES2012/FES2012_K1_CS_Pn1120.txt", "r");
                                kps = fopen("FES2012/FES2012_K1_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  K1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w6 == 1 && ii == 6)
                        {
                                kpc = fopen("FES2012/FES2012_K2_CS_Pn1120.txt", "r");
                                kps = fopen("FES2012/FES2012_K2_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  K2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w1 == 1 && ii == 1)
                        {
                                kpc = fopen("FES2012/FES2012_M2_CS_Pn1120.txt", "r");
                                kps = fopen("FES2012/FES2012_M2_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  M2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w7 == 1 && ii == 7)
                        {
                                kpc = fopen("FES2012/FES2012_N2_CS_Pn1120.txt", "r");
                                kps = fopen("FES2012/FES2012_N2_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  N2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w2 == 1 && ii == 2)
                        {
                                kpc = fopen("FES2012/FES2012_O1_CS_Pn1120.txt", "r");
                                kps = fopen("FES2012/FES2012_O1_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  O1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w4 == 1 && ii == 4)
                        {
                                kpc = fopen("FES2012/FES2012_P1_CS_Pn1120.txt", "r");
                                kps = fopen("FES2012/FES2012_P1_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  P1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w5 == 1 && ii == 5)
                        {
                                kpc = fopen("FES2012/FES2012_Q1_CS_Pn1120.txt", "r");
                                kps = fopen("FES2012/FES2012_Q1_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  Q1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w8 == 1 && ii == 8)
                        {
                                kpc = fopen("FES2012/FES2012_S2_CS_Pn1120.txt", "r");
                                kps = fopen("FES2012/FES2012_S2_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  S2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w11 == 1 && ii == 11)
                        {
                                kpc = fopen("FES2012/FES2012_2N2_CS_Pn1120.txt", "r");
                                kps = fopen("FES2012/FES2012_2N2_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, " 2N2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w9 == 1 && ii == 9)
                        {
                                kpc = fopen("FES2012/FES2012_J1_CS_Pn1120.txt", "r");
                                kps = fopen("FES2012/FES2012_J1_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  J1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w16 == 1 && ii == 16)
                        {
                                kpc = fopen("FES2012/FES2012_L2_CS_Pn1120.txt", "r");
                                kps = fopen("FES2012/FES2012_L2_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  L2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w18 == 1 && ii == 18)
                        {
                                kpc = fopen("FES2012/FES2012_R2_CS_Pn1120.txt", "r");
                                kps = fopen("FES2012/FES2012_R2_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  R2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w17 == 1 && ii == 17)
                        {
                                kpc = fopen("FES2012/FES2012_S1_CS_Pn1120.txt", "r");
                                kps = fopen("FES2012/FES2012_S1_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  S1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w15 == 1 && ii == 15)
                        {
                                kpc = fopen("FES2012/FES2012_T2_CS_Pn1120.txt", "r");
                                kps = fopen("FES2012/FES2012_T2_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  T2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                }

                if (FES2014 == 1)
                {
                        teta1 = teta1;
                        if (w3 == 1 && ii == 3)
                        {
                                kpc = fopen("FES2014/FES2014_K1_CS_Pn1120.txt", "r");
                                kps = fopen("FES2014/FES2014_K1_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  K1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w6 == 1 && ii == 6)
                        {
                                kpc = fopen("FES2014/FES2014_K2_CS_Pn1120.txt", "r");
                                kps = fopen("FES2014/FES2014_K2_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  K2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w1 == 1 && ii == 1)
                        {
                                kpc = fopen("FES2014/FES2014_M2_CS_Pn1120.txt", "r");
                                kps = fopen("FES2014/FES2014_M2_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  M2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w7 == 1 && ii == 7)
                        {
                                kpc = fopen("FES2014/FES2014_N2_CS_Pn1120.txt", "r");
                                kps = fopen("FES2014/FES2014_N2_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  N2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w2 == 1 && ii == 2)
                        {
                                kpc = fopen("FES2014/FES2014_O1_CS_Pn1120.txt", "r");
                                kps = fopen("FES2014/FES2014_O1_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  O1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w4 == 1 && ii == 4)
                        {
                                kpc = fopen("FES2014/FES2014_P1_CS_Pn1120.txt", "r");
                                kps = fopen("FES2014/FES2014_P1_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  P1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w5 == 1 && ii == 5)
                        {
                                kpc = fopen("FES2014/FES2014_Q1_CS_Pn1120.txt", "r");
                                kps = fopen("FES2014/FES2014_Q1_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  Q1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w8 == 1 && ii == 8)
                        {
                                kpc = fopen("FES2014/FES2014_S2_CS_Pn1120.txt", "r");
                                kps = fopen("FES2014/FES2014_S2_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  S2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w11 == 1 && ii == 11)
                        {
                                kpc = fopen("FES2014/FES2014_2N2_CS_Pn1120.txt", "r");
                                kps = fopen("FES2014/FES2014_2N2_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, " 2N2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w9 == 1 && ii == 9)
                        {
                                kpc = fopen("FES2014/FES2014_J1_CS_Pn1120.txt", "r");
                                kps = fopen("FES2014/FES2014_J1_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  J1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w16 == 1 && ii == 16)
                        {
                                kpc = fopen("FES2014/FES2014_L2_CS_Pn1120.txt", "r");
                                kps = fopen("FES2014/FES2014_L2_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  L2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w18 == 1 && ii == 18)
                        {
                                kpc = fopen("FES2014/FES2014_R2_CS_Pn1120.txt", "r");
                                kps = fopen("FES2014/FES2014_R2_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  R2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w17 == 1 && ii == 17)
                        {
                                kpc = fopen("FES2014/FES2014_S1_CS_Pn1120.txt", "r");
                                kps = fopen("FES2014/FES2014_S1_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  S1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w15 == 1 && ii == 15)
                        {
                                kpc = fopen("FES2014/FES2014_T2_CS_Pn1120.txt", "r");
                                kps = fopen("FES2014/FES2014_T2_SS_Pn1120.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  T2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                }

                if (FES95 == 1)
                {
                        if (w9 == 1 && ii == 9)
                        {
                                kpc = fopen("FES95/FES95_J1_CS_Pn720.txt", "r");
                                kps = fopen("FES95/FES95_J1_SS_Pn720.txt", "r");
                                fprintf(fp, "  J1       \n");
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w3 == 1 && ii == 3)
                        {
                                kpc = fopen("FES95/FES95_K1_CS_Pn720.txt", "r");
                                kps = fopen("FES95/FES95_K1_SS_Pn720.txt", "r");
                                fprintf(fp, "  K1       \n");
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w6 == 1 && ii == 6)
                        {
                                kpc = fopen("FES95/FES95_K2_CS_Pn720.txt", "r");
                                kps = fopen("FES95/FES95_K2_SS_Pn720.txt", "r");
                                fprintf(fp, "  K2       \n");
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w1 == 1 && ii == 1)
                        {
                                kpc = fopen("FES95/FES95_M2_CS_Pn720.txt", "r");
                                kps = fopen("FES95/FES95_M2_SS_Pn720.txt", "r");
                                fprintf(fp, "  M2       \n");
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w7 == 1 && ii == 7)
                        {
                                kpc = fopen("FES95/FES95_N2_CS_Pn720.txt", "r");
                                kps = fopen("FES95/FES95_N2_SS_Pn720.txt", "r");
                                fprintf(fp, "  N2       \n");
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w11 == 1 && ii == 11)
                        {
                                kpc = fopen("FES95/FES95_2N2_CS_Pn720.txt", "r");
                                kps = fopen("FES95/FES95_2N2_SS_Pn720.txt", "r");
                                fprintf(fp, " 2N2       \n");
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w2 == 1 && ii == 2)
                        {
                                kpc = fopen("FES95/FES95_O1_CS_Pn720.txt", "r");
                                kps = fopen("FES95/FES95_O1_SS_Pn720.txt", "r");
                                fprintf(fp, "  O1       \n");
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w4 == 1 && ii == 4)
                        {
                                kpc = fopen("FES95/FES95_P1_CS_Pn720.txt", "r");
                                kps = fopen("FES95/FES95_P1_SS_Pn720.txt", "r");
                                fprintf(fp, "  P1       \n");
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w12 == 1 && ii == 12)
                        {
                                kpc = fopen("FES95/FES95_PHI_CS_Pn720.txt", "r");
                                kps = fopen("FES95/FES95_PHI_SS_Pn720.txt", "r");
                                fprintf(fp, " PHI1       \n");
                                XONDE = 0.0;
                                ww++;
                        }
                        if (w13 == 1 && ii == 13)
                        {
                                kpc = fopen("FES95/FES95_PI1_CS_Pn720.txt", "r");
                                kps = fopen("FES95/FES95_PI1_SS_Pn720.txt", "r");
                                fprintf(fp, " PI1       \n");
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w5 == 1 && ii == 5)
                        {
                                kpc = fopen("FES95/FES95_Q1_CS_Pn720.txt", "r");
                                kps = fopen("FES95/FES95_Q1_SS_Pn720.txt", "r");
                                fprintf(fp, "  Q1       \n");
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w8 == 1 && ii == 8)
                        {
                                kpc = fopen("FES95/FES95_S2_CS_Pn720.txt", "r");
                                kps = fopen("FES95/FES95_S2_SS_Pn720.txt", "r");
                                fprintf(fp, "  S2       \n");
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w14 == 1 && ii == 14)
                        {
                                kpc = fopen("FES95/FES95_SGI_CS_Pn720.txt", "r");
                                kps = fopen("FES95/FES95_SGI_SS_Pn720.txt", "r");
                                fprintf(fp, " SIG1       \n");
                                XONDE = 0.0;
                                ww++;
                        }
                        if (w15 == 1 && ii == 15)
                        {
                                kpc = fopen("FES95/FES95_T2_CS_Pn720.txt", "r");
                                kps = fopen("FES95/FES95_T2_SS_Pn720.txt", "r");
                                fprintf(fp, "  T2       \n");
                                XONDE = 2.0;
                                ww++;
                        }
                }

                if (SWI80 == 1)
                {
                        if (w3 == 1 && ii == 3)
                        {
                                kpc = fopen("SCW80/SCW_K1_CS_Pn720.txt", "r");
                                kps = fopen("SCW80/SCW_K1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  K1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w6 == 1 && ii == 6)
                        {
                                kpc = fopen("SCW80/SCW_K2_CS_Pn720.txt", "r");
                                kps = fopen("SCW80/SCW_K2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  K2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w1 == 1 && ii == 1)
                        {
                                kpc = fopen("SCW80/SCW_M2_CS_Pn720.txt", "r");
                                kps = fopen("SCW80/SCW_M2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  M2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w10 == 1 && ii == 10)
                        {
                                kpc = fopen("SCW80/SCW_MF_CS_Pn720.txt", "r");
                                kps = fopen("SCW80/SCW_MF_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  MF       \n");
                                }
                                XONDE = 0.0;
                                ww++;
                        }
                        if (w7 == 1 && ii == 7)
                        {
                                kpc = fopen("SCW80/SCW_N2_CS_Pn720.txt", "r");
                                kps = fopen("SCW80/SCW_N2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  N2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                        if (w2 == 1 && ii == 2)
                        {
                                kpc = fopen("SCW80/SCW_O1_CS_Pn720.txt", "r");
                                kps = fopen("SCW80/SCW_O1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  O1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w4 == 1 && ii == 4)
                        {
                                kpc = fopen("SCW80/SCW_P1_CS_Pn720.txt", "r");
                                kps = fopen("SCW80/SCW_P1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  P1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w5 == 1 && ii == 5)
                        {
                                kpc = fopen("SCW80/SCW_Q1_CS_Pn720.txt", "r");
                                kps = fopen("SCW80/SCW_Q1_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  Q1       \n");
                                }
                                XONDE = 1.0;
                                ww++;
                        }
                        if (w8 == 1 && ii == 8)
                        {
                                kpc = fopen("SCW80/SCW_S2_CS_Pn720.txt", "r");
                                kps = fopen("SCW80/SCW_S2_SS_Pn720.txt", "r");
                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "  S2       \n");
                                }
                                XONDE = 2.0;
                                ww++;
                        }
                }
                if (ww == 0)
                        goto ff;

                if (parameters[0] == 'G')
                {
                        if (PREM == 1 && XONDE == 1.0 && parameters[5] == 'Y')
                                tp = fopen("DELTAFACTR/PREM_24h.txt", "r");
                        if (PREM == 1 && XONDE == 2.0 && parameters[5] == 'Y')
                                tp = fopen("DELTAFACTR/PREM_12h.txt", "r");
                        if (PREM == 1 && parameters[5] == 'N')
                                tp = fopen("DELTAFACTR/PREM_1s.txt", "r");
                        if (IASP == 1 && XONDE == 1.0 && parameters[5] == 'Y')
                                tp = fopen("DELTAFACTR/IASP91_24h.txt", "r");
                        if (IASP == 1 && XONDE == 2.0 && parameters[5] == 'Y')
                                tp = fopen("DELTAFACTR/IASP91_12h.txt", "r");
                        if (IASP == 1 && parameters[5] == 'N')
                                tp = fopen("DELTAFACTR/IASP91_1s.txt", "r");
                }

                if (parameters[0] == 'G' && LAT_DEP == 1)
                {
                        // strcat(DataPath, "/DELTA_LAT/MODEL.txt");
                        if (PREM == 1 && XONDE == 1.0)
                        {
                                ltmod = fopen("DELTA_LAT/MODEL.txt", "w");
                                fprintf(ltmod, "2 2");
                                fclose(ltmod);
                        }
                        if (PREM == 1 && XONDE == 2.0)
                        {
                                ltmod = fopen("DELTA_LAT/MODEL.txt", "w");
                                fprintf(ltmod, "2 1");
                                fclose(ltmod);
                        }
                        if (IASP == 1 && XONDE == 1.0)
                        {
                                ltmod = fopen("DELTA_LAT/MODEL.txt", "w");
                                fprintf(ltmod, "1 2");
                                fclose(ltmod);
                        }
                        if (IASP == 1 && XONDE == 2.0)
                        {
                                ltmod = fopen("DELTA_LAT/MODEL.txt", "w");
                                fprintf(ltmod, "1 1");
                                fclose(ltmod);
                        }
                        // strrem(DataPath, "/DELTA_LAT/MODEL.txt");
                }
                if (parameters[0] == '2' && LAT_DEP != 1)
                {
                        if (PREM == 1 && XONDE == 1.0 && parameters[5] == 'Y')
                                tp = fopen("DELTAFACTR/PREM_24H_H.txt", "r");
                        if (PREM == 1 && XONDE == 2.0 && parameters[5] == 'Y')
                                tp = fopen("DELTAFACTR/PREM_12H_H.txt", "r");

                        if (IASP == 1 && XONDE == 1.0 && parameters[5] == 'Y')
                                tp = fopen("DELTAFACTR/IASP91_24H_H.txt", "r");
                        if (IASP == 1 && XONDE == 2.0 && parameters[5] == 'Y')
                                tp = fopen("DELTAFACTR/IASP91_12H_H.txt", "r");
                        if (IASP == 1 && parameters[5] == 'N')
                                tp = fopen("DELTAFACTR/IASP91_1S_H.txt", "r");
                }
                if (LAT_DEP != 1)
                {
                        for (i = 0; i <= n; i++)
                        {
                                fscanf(tp, "%d %Lf\n", &nnnn, &factr);
                                DF[i] = factr;
                        }
                        fclose(tp);
                }

                for (i = 0; i <= n; i++)
                {
                        fscanf(kpc, "%d", &nn);
                        fscanf(kps, "%d", &nn);
                        for (k = 0; k <= i; k++)
                        {
                                fscanf(kpc, "%Lf", &annc);
                                fscanf(kps, "%Lf", &anns);
                                if (i <= n)
                                {
                                        ANKC[i][k] = annc;
                                        ANKS[i][k] = anns;
                                }
                        }
                        fscanf(kpc, "\n");
                        fscanf(kps, "\n");
                }
                fscanf(kpc, "\n");
                fscanf(kps, "\n");

                for (i = 0; i <= n; i++)
                {
                        fscanf(kpc, "%d", &nn);
                        fscanf(kps, "%d", &nn);
                        for (k = 0; k <= i; k++)
                        {
                                fscanf(kpc, "%Lf", &bnnc);
                                fscanf(kps, "%Lf", &bnns);
                                if (i <= n)
                                {
                                        BNKC[i][k] = bnnc;
                                        BNKS[i][k] = bnns;
                                }
                        }
                        fscanf(kpc, "\n");
                        fscanf(kps, "\n");
                }

                // MASCOR
                if (parameters[8] == 'Y')
                {
                        ANKC[0][0] = 0;
                        ANKS[0][0] = 0.0;
                }

                PNKdif[0][0] = 1.0;
                PNK[0][0] = 1.0;
                PNKdif[1][1] = 1.0;

                teta = LatStart;

                for (l = 0; l <= NSTEP_LAT; l++)
                { // cycle by colatitude

                        t = cosl(teta * PI / 180.);
                        st = sinl(teta * PI / 180.);

                        // strcat(DataPath, "/DELTA_LAT/LAT.txt");
                        if (LAT_DEP == 1)
                        {
                                ltdep = fopen("DELTA_LAT/LAT.txt", "w");
                                fprintf(ltdep, "%.6Lf", teta);
                                fclose(ltdep);
                        }
                        if (LAT_DEP == 0)
                        {
                                ltdep = fopen("DELTA_LAT/LAT.txt", "w");
                                fprintf(ltdep, "%.6Lf", teta);
                                fclose(ltdep);
                        }
                        // strrem(DataPath, "/DELTA_LAT/LAT.txt");
                        if (LAT_DEP == 1 && parameters[0] == 'G')
                        {
                                fclose(tp);
                                // strcat(DataPath, "/DELTA_LAT/DELTA.txt");
                                tp = fopen("DELTA_LAT/DELTA.txt", "r");
                                // strrem(DataPath, "/DELTA_LAT/DELTA.txt");
                                for (i = 0; i <= n; i++)
                                {
                                        fscanf(tp, "%d %Lf\n", &nnnn, &factr);
                                        DF[i] = factr;
                                }
                                fclose(tp);
                        }
                        PNKdif[1][0] = t;
                        PNK[1][0] = PNKdif[1][0];
                        PNK[1][1] = st;
                        printf("Processing.... %.0Lf%\r", l * 100.0 / NSTEP_LAT);
                        lambda = LongStart;
                        for (j = 0; j <= NSTEP_LONG; j++)
                        {
                                if (parameters[0] == 'G')
                                {
                                        FC[l][j] = ANKC[0][0] * PNK[0][0] * DF[0] + ANKC[1][0] * PNK[1][0] * DF[1] + (ANKC[1][1] * cosl(lambda * PI / 180.) + BNKC[1][1] * sinl(lambda * PI / 180.)) * PNK[1][1] * DF[1];
                                        FS[l][j] = ANKS[0][0] * PNK[0][0] * DF[0] + ANKS[1][0] * PNK[1][0] * DF[1] + (ANKS[1][1] * cosl(lambda * PI / 180.) + BNKS[1][1] * sinl(lambda * PI / 180.)) * PNK[1][1] * DF[1];
                                        FC_A[l][j] = ANKC[0][0] * PNK[0][0] + ANKC[1][0] * PNK[1][0] / 3.0 + (ANKC[1][1] * cosl(lambda * PI / 180.) + BNKC[1][1] * sinl(lambda * PI / 180.)) * PNK[1][1] / 3.0;
                                        FS_A[l][j] = ANKS[0][0] * PNK[0][0] + ANKS[1][0] * PNK[1][0] / 3.0 + (ANKS[1][1] * cosl(lambda * PI / 180.) + BNKS[1][1] * sinl(lambda * PI / 180.)) * PNK[1][1] / 3.0;
                                }
                                if (parameters[0] == '2')
                                {
                                        FC[l][j] = ANKC[0][0] * PNK[0][0] * DF[0] + ANKC[1][0] * PNK[1][0] * DF[1] + (ANKC[1][1] * cosl(lambda * PI / 180.) + BNKC[1][1] * sinl(lambda * PI / 180.)) * PNK[1][1] * DF[1];
                                        FS[l][j] = ANKS[0][0] * PNK[0][0] * DF[0] + ANKS[1][0] * PNK[1][0] * DF[1] + (ANKS[1][1] * cosl(lambda * PI / 180.) + BNKS[1][1] * sinl(lambda * PI / 180.)) * PNK[1][1] * DF[1];
                                }

                                lambda = lambda + stepl;
                        }

                        for (i = 2; i <= n; i++) // i<=n; n=360
                        {

                                s1 = i - 1;
                                s2 = i - 2;
                                k = 0;
                                PNKdif[i][k] = ((2.0 * i - 1.0) * t * PNKdif[s1][k] - (1.0 * i - 1.0) * PNKdif[s2][k]) / (i * 1.0); // Производные
                                PNK[i][k] = PNKdif[i][k];                                                                           // Присоединенные полиномы

                                lambda = LongStart;
                                for (j = 0; j <= NSTEP_LONG; j++)
                                { // cycle by longitude
                                        if (parameters[0] == 'G')
                                        {
                                                FC[l][j] = FC[l][j] + ANKC[i][0] * PNK[i][0] * DF[i];
                                                FS[l][j] = FS[l][j] + ANKS[i][0] * PNK[i][0] * DF[i];
                                                FC_A[l][j] = FC_A[l][j] + ANKC[i][0] * PNK[i][0] / (2.0 * i + 1.0);
                                                FS_A[l][j] = FS_A[l][j] + ANKS[i][0] * PNK[i][0] / (2.0 * i + 1.0);
                                        }
                                        if (parameters[0] == '2')
                                        {
                                                FC[l][j] = FC[l][j] + ANKC[i][0] * PNK[i][0] * DF[i];
                                                FS[l][j] = FS[l][j] + ANKS[i][0] * PNK[i][0] * DF[i];
                                        }

                                        lambda = lambda + stepl;
                                }
                                st1 = st;

                                for (k = 1; k <= i; k++)
                                {
                                        k1 = k - 1;
                                        if (k > s1)
                                                PNKdif[s1][k] = 0.0;
                                        if (k > s2)
                                                PNKdif[s2][k] = 0.0;
                                        PNKdif[i][k] = (k * (2.0 * i - 1.0) * PNKdif[s1][k1] + (2.0 * i - 1.0) * t * PNKdif[s1][k] - (1.0 * i - 1.0) * PNKdif[s2][k]) / (i * 1.0); // Производные
                                        PNK[i][k] = PNKdif[i][k] * st1;                                                                                                            // Присоединенные полиномы

                                        lambda = LongStart;

                                        for (j = 0; j <= NSTEP_LONG; j++)
                                        { // cycle by longitude
                                                if (parameters[0] == 'G')
                                                {
                                                        FC[l][j] = FC[l][j] + (ANKC[i][k] * cosl(k * lambda * PI / 180.) + BNKC[i][k] * sinl(k * lambda * PI / 180.)) * PNK[i][k] * DF[i];
                                                        FS[l][j] = FS[l][j] + (ANKS[i][k] * cosl(k * lambda * PI / 180.) + BNKS[i][k] * sinl(k * lambda * PI / 180.)) * PNK[i][k] * DF[i];
                                                        FC_A[l][j] = FC_A[l][j] + (ANKC[i][k] * cosl(k * lambda * PI / 180.) + BNKC[i][k] * sinl(k * lambda * PI / 180.)) * PNK[i][k] / (2.0 * i + 1.0);
                                                        FS_A[l][j] = FS_A[l][j] + (ANKS[i][k] * cosl(k * lambda * PI / 180.) + BNKS[i][k] * sinl(k * lambda * PI / 180.)) * PNK[i][k] / (2.0 * i + 1.0);
                                                }
                                                if (parameters[0] == '2')
                                                {
                                                        FC[l][j] = FC[l][j] + (ANKC[i][k] * cosl(k * lambda * PI / 180.) + BNKC[i][k] * sinl(k * lambda * PI / 180.)) * PNK[i][k] * DF[i];
                                                        FS[l][j] = FS[l][j] + (ANKS[i][k] * cosl(k * lambda * PI / 180.) + BNKS[i][k] * sinl(k * lambda * PI / 180.)) * PNK[i][k] * DF[i];
                                                }
                                                lambda = lambda + stepl;
                                        }
                                        p = st1;
                                        st1 = p * st;
                                }
                        }
                        teta = teta + stept; // polar angle;

                } // FIN CYCLE BY LATITUDE

                // PRINTING
                fprintf(fp, "Longitude Latitude       AMPLITUDE                  PHASE\n");
                teta1 = LatFin;
                dlambda1 = stepl;
                dteta1 = stept;
                for (l = 0; l <= NSTEP_LAT; l++)
                {

                        lambda1 = LongStart;
                        for (j = 0; j <= NSTEP_LONG; j++)
                        {
                                if (parameters[0] == 'G')
                                {
                                        FC[l][j] = FC[l][j] * 10.0;
                                        FS[l][j] = FS[l][j] * 10.0;
                                        FC_A[l][j] = FC_A[l][j] * CONST;
                                        FS_A[l][j] = FS_A[l][j] * CONST;
                                        AMPL = sqrtl((FC[l][j] + FC_A[l][j]) * (FC[l][j] + FC_A[l][j]) + (FS[l][j] + FS_A[l][j]) * (FS[l][j] + FS_A[l][j]));
                                        FAZ = atan2l(FS[l][j] + FS_A[l][j], FC[l][j] + FC_A[l][j]) * 180.0 / PI;
                                        if (XONDE == 1 && teta1 < 0.0)
                                        {
                                                FAZ = FAZ - 180.0;
                                        }
                                        if (XONDE == 0 && teta1 <= 90 && teta1 >= 35.2666666)
                                        {
                                                FAZ = FAZ - 180.0;
                                        }
                                        if (XONDE == 0 && teta1 >= -90 && teta1 <= -35.2666666)
                                        {
                                                FAZ = FAZ - 180.0;
                                        }
                                        if (FAZ < 0.0)
                                                FAZ = FAZ + 360.0;
                                        FAZ = 180.0 - FAZ;
                                        if (parameters[2] == 'L')
                                        {
                                                FAZ = FAZ - XONDE * lambda1;
                                        }
                                        if (FAZ > 360.0)
                                                FAZ = FAZ - 360.0;
                                        if (FAZ < 0.0)
                                                FAZ = FAZ + 360.0;
                                }

                                if (parameters[0] == '2')
                                {
                                        FC[l][j] = FC[l][j] * 1.0;
                                        FS[l][j] = FS[l][j] * 1.0;
                                        AMPL = sqrtl(FC[l][j] * FC[l][j] + FS[l][j] * FS[l][j]) * CONST2;
                                        FAZ = atan2l(FS[l][j], FC[l][j]) * 180.0 / PI;
                                        if (XONDE == 1 && teta1 < 0.0)
                                        {
                                                FAZ = FAZ - 180.0;
                                        }
                                        if (XONDE == 0 && teta1 <= 90 && teta1 >= 35.2666666)
                                        {
                                                FAZ = FAZ - 180.0;
                                        }
                                        if (XONDE == 0 && teta1 >= -90 && teta1 <= -35.2666666)
                                        {
                                                FAZ = FAZ - 180.0;
                                        }
                                        if (FAZ < 0.0)
                                                FAZ = FAZ + 360.0;
                                        if (FAZ > 360.0)
                                                FAZ = FAZ - 360.0;
                                        if (parameters[2] == 'L')
                                        {
                                                FAZ = -FAZ - XONDE * lambda1;
                                        }
                                        if (FAZ < 0.0)
                                                FAZ = FAZ + 360.0;
                                }

                                if (parameters[0] == 'G')
                                {
                                        fprintf(fp, "%Lf %Lf %.18Le %.18Le\n", lambda1, teta1, 10.0 * AMPL, FAZ);
                                }
                                if (parameters[0] == '2')
                                {
                                        fprintf(fp, "%Lf %Lf %.18Le %.18Le\n", lambda1, teta1, AMPL, FAZ);
                                }
                                lambda1 = lambda1 + dlambda1;
                                if (lambda1 > 180.0)
                                        lambda1 = lambda1 - 360.0;
                        }
                        teta1 = teta1 - dteta1;
                }
        ff:;
        }
        // FINE CYCLE BY WAVES

rg:;
        return 0;
};

void strrem(char *_pSourceStr, const char *_pDelStr)
{
        char *pTmpStr;

        pTmpStr = strstr(_pSourceStr, _pDelStr);

        strcpy(pTmpStr, pTmpStr + strlen(_pDelStr));
};

void print_fl_array(float *arr, int N)
{
        int i;
        for (i = 0; i < N; i++)
                printf("%f ", *arr++);
        printf("\n");
}

void print_int_array(int *arr, int N)
{
        int i;
        for (i = 0; i < N; i++)
                printf("%d ", *arr++);
        printf("\n");
}

void print_char_array(char *arr, int N)
{
        int i;
        for (i = 0; i < N; i++)
                printf("%c", *arr++);
        printf("\n");
}