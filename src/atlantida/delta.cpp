#include <stdio.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>
long double P[97000][7][7], C[97000][7][7], A[4][4], B[4], RA[35000], ROR[35000], VS[35000];
long double PI = 3.14159265358979323846264338327950288419716939937510582097494459230;
float FREQ1[1000], FREQ2[1000], DLT[1000];
char aa1[1000], bb1[1000], cc1[1000], dd1[1000];

int main()
{
	// int system(const char *);
	char t, aa, bb, cc, dd, spp2[120], OL, ROWS, LD, lit, GG1;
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

	printf("delta.exe program ...\n");

	tst = fopen("PROLET.GRW", "w");
	if (tst == NULL) {
		perror("Error opening file: ");
	} else {
		printf("File PROLET.GRW opened for writing\n");
	};
	// mst=fopen("/ATLANTIDA31/my_test.txt","w");
	// Reading of INI.TXT
	ir = fopen("ini.txt", "r");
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
		kf = fopen("DELTA_LAT/PREM_koef_NEW.txt", "r");
		NN = 86741;
	}
	if (IASP == 1 && GG1 == 'G')
	{
		kf = fopen("DELTA_LAT/IASP_koef_NEW.txt", "r");
		NN = 86739;
	}
	if (AK15 == 1 && GG1 == 'G')
	{
		kf = fopen("DELTA_LAT/IASP_koef_NEW.txt", "r");
		NN = 86742;
	}

	if (PREM == 1 && GG1 == '2')
	{
		kf = fopen("DELTA_LAT/PREM_koef_NEW_H.txt", "r");
		NN = 86741;
	}
	if (IASP == 1 && GG1 == '2')
	{
		kf = fopen("DELTA_LAT/IASP_koef_NEW_H.txt", "r");
		NN = 86739;
	}
	if (AK15 == 1 && GG1 == '2')
	{
		kf = fopen("DELTA_LAT/IASP_koef_NEW_H.txt", "r");
		NN = 86742;
	}

	if (PREM == 1 && (GG1 == '3' || GG1 == '4'))
	{
		kf = fopen("DELTA_LAT/PREM_koef_NEW_L.txt", "r");
		NN = 86741;
	}
	if (IASP == 1 && (GG1 == '3' || GG1 == '4'))
	{
		kf = fopen("DELTA_LAT/IASP_koef_NEW_L.txt", "r");
		NN = 86739;
	}
	if (AK15 == 1 && (GG1 == '3' || GG1 == '4'))
	{
		kf = fopen("DELTA_LAT/IASP_koef_NEW_L.txt", "r");
		NN = 86742;
	}

	if (PREM == 1 && (GG1 == '5' || GG1 == '6'))
	{
		kf = fopen("DELTA_LAT/PREM_koef_NEW_GAMMA.txt", "r");
		NN = 86741;
	}
	if (IASP == 1 && (GG1 == '5' || GG1 == '6'))
	{
		kf = fopen("DELTA_LAT/IASP_koef_NEW_GAMMA.txt", "r");
		NN = 86739;
	}
	if (AK15 == 1 && (GG1 == '5' || GG1 == '6'))
	{
		kf = fopen("DELTA_LAT/IASP_koef_NEW_GAMMA.txt", "r");
		NN = 86742;
	}

	if (PREM == 1 && (GG1 == '7' || GG1 == '8' || GG1 == '9'))
	{
		kf = fopen("DELTA_LAT/PREM_koef_NEW_H_and_L.txt", "r");
		NN = 86741;
	}
	if (IASP == 1 && (GG1 == '7' || GG1 == '8' || GG1 == '9'))
	{
		kf = fopen("DELTA_LAT/IASP_koef_NEW_H_and_L.txt", "r");
		NN = 86739;
	}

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

	lp = fopen("DELTA_LAT/nu.txt", "r");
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
			fp = fopen("DELTA_LAT/KF_PREM_12H_LAT_NEW2.txt", "rt");
		if (AK15 == 1 && N == 2)
			fp = fopen("DELTA_LAT/KF_AK135_12H_LAT_NEW_333_tau.txt", "rt");
		if (IASP == 1 && N == 2)
			fp = fopen("DELTA_LAT/KF_IASP_12H_LAT_NEW6.txt", "rt");
		if (PREM == 1 && N == 3)
			fp = fopen("DELTA_LAT/KF_PREM_12H_LAT_NEW_M3_tau.txt", "rt");
		if (IASP == 1 && N == 3)
			fp = fopen("DELTA_LAT/KF_IASP_12H_LAT_NEW_M3_tau.txt", "rt");
		if (AK15 == 1 && N == 3)
			fp = fopen("DELTA_LAT/KF_IASP_12H_LAT_NEW_M3_tau.txt", "rt");
		if (PREM == 1 && N == 4)
			fp = fopen("DELTA_LAT/KF_PREM_12H_LAT_NEW_M4_tau.txt", "rt");
		if (IASP == 1 && N == 4)
			fp = fopen("DELTA_LAT/KF_IASP_LAT_NEW_M4_tau.txt", "rt");
		if (AK15 == 1 && N == 4)
			fp = fopen("DELTA_LAT/KF_IASP_LAT_NEW_M4_tau.txt", "rt");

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
			P[k][4][1] = 0.0;															// caiaia ciaea
			P[k][4][2] = ((PSI - 3.0 * eps * p2) / (N + 1.0) - 1.0 * N) * G1 * KF1 * T; // caiaia ciaea
			P[k][4][3] = (N)*T;															// caiaia ciaea
			P[k][4][4] = (N / R) * T + 1.0;												// caiaia ciaea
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
		W = ROC * (1.0 - epsmantle * p2) / (N * (2.0 * N + 1));						 // замена знака
		AA = ((2.0 * N + 1) / (N + 1)) * (-ga);										 //*-ga
		K = G1 * ROC * RC * RC * (1.0 - epsmantle * p2) * ((2.0 * N + 1) / (N + 1)); // замена знака
		S = (ROC * (1.0 - epsmantle * p2) * VSTR) / N;								 // замена знака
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