#include <stdio.h>
#include <math.h>
#include <stdlib.h>
long double VALUE1[1205];
long double VALUE2[1205];
long double REZULTS[1205];

main()
{
    long double DATA;
    int NTETA = 901, n, i; // Number of latitudes
    int Nmin = 2, NLAT;
    int NMAX = 1200;
    int md, h;
    long double LAT1, LAT2, LAT3, DRLAT;
    long double lt, LATITUDE;
    FILE *np, *kp, *sp, *rp;

    // lp=fopen("/ATLANTIDA31/ATLANTIDA31/DELTA_LAT/proverka.txt","w");
    sp = fopen("DELTA_LAT/MODEL.txt", "r");
    rp = fopen("DELTA_LAT/LAT.txt", "r");
    fscanf(sp, "%d%d", &md, &h);
    fscanf(rp, "%Lf", &lt);
    LATITUDE = lt;
    if (LATITUDE < 0)
        LATITUDE = -LATITUDE;
    LATITUDE = 90.0 - LATITUDE;
    fclose(sp);
    fclose(rp);

    if (md == 1 && h == 1)
    {
        np = fopen("DELTA_LAT/LLR_IASP91_12H_01DEG_ALL.txt", "r");
    }
    if (md == 1 && h == 2)
    {
        np = fopen("DELTA_LAT/LLR_IASP91_24H_01DEG_ALL.txt", "r");
    }
    if (md == 2 && h == 1)
    {
        np = fopen("DELTA_LAT/LLR_PREM_12H_01DEG_ALL.txt", "r");
    }
    if (md == 2 && h == 2)
    {
        np = fopen("DELTA_LAT/LLR_PREM_24H_01DEG_ALL.txt", "r");
    }
    kp = fopen("DELTA_LAT/DELTA.txt", "w");

    LAT1 = LATITUDE * 10.0;
    NLAT = (int)LAT1;
    DRLAT = LAT1 - NLAT * 1.0;
    // fprintf(lp,"%d %d %Lf %Lf %d %Lf\n",md,h,lt, LATITUDE,NLAT, DRLAT);

    for (n = 0; n <= NLAT - 1; n++)
    {
        // fscanf(np,"\n");
        fscanf(np, "%Lf", &LAT2);
        // fprintf(lp,"%.7Lf\n",LAT2);
        for (i = 0; i <= NMAX; i++)
        {
            fscanf(np, "%Lf\n", &DATA);
            VALUE1[i] = DATA;
        }
    }
    fscanf(np, "%Lf", &LAT2);
    // fprintf(lp,"%.7Lf\n",LAT2);
    for (i = 0; i <= NMAX; i++)
    {
        fscanf(np, "%Lf\n", &DATA);
        VALUE1[i] = DATA;
    }
    fscanf(np, "%Lf", &LAT3);
    // fprintf(lp,"%.7Lf\n",LAT3);
    for (i = 0; i <= NMAX; i++)
    {
        fscanf(np, "%Lf\n", &DATA);
        VALUE2[i] = DATA;
    }
    // fprintf(lp,"%f",LAT2);
    for (i = 0; i <= NMAX; i++)
    {
        REZULTS[i] = ((LATITUDE - LAT2) * VALUE2[i] + (LAT3 - LATITUDE) * VALUE1[i]) / 0.1;
        fprintf(kp, "%d %.10Le\n", i, REZULTS[i]);
    }

    // fprintf(lp,"  %.10Lf %.10Lf\n",LATITUDE-LAT2,LAT3-LATITUDE);
    // fprintf(lp,"\n"); fprintf(lp,"  %.10Lf %.10Lf %.10Lf\n",LAT2,LAT3,LATITUDE);
    // for(i=0;i<=NMAX;i++){fprintf(lp,"%d %.10Le %.10Le %.10Le\n",i,VALUE1[i], VALUE2[i], REZULTS[i]);}
    fclose(kp);
    fclose(np);
    // fclose(lp);
    // return 0;
    // exit(0);
}
