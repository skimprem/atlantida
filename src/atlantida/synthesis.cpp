// Spherical harmonic synthesis of the ocean loading effects at a point.
//
// The original evaluated the associated Legendre functions anew for every
// wave and called cosl/sinl(k*lambda) eight times for every term (n = 1120:
// ~10 million calls per wave).  Here the functions are computed once per
// station and the trigonometric values once per longitude; the order of all
// floating point operations of the sums is that of the original, so the
// results are identical to the last bit.
#include <cmath>

#include "internal.hpp"

namespace atlantida {

char legendre_family(char component) {
    return (component == '7' || component == '8' || component == '9') ? 'B' : 'A';
}

// Family A (components G, 2..6, T): the recursion of the original for the
// "derivatives" D(i,k) = d^k P_i / dt^k; P(i,k) = D(i,k) * sin^k(teta), where
// sin^k is accumulated by repeated multiplication.  Degrees 0..n+1.
// Family B (components 7, 8, 9): the usual recursion in i at fixed k and the
// diagonal P(k,k) = P(k-1,k-1) * (2k-1) * sin(teta).  Degrees 0..n.
Legendre legendre(char family, real t, real st, int n) {
    Legendre L;
    L.t = t;
    L.st = st;
    const real st2 = st;
    if (family == 'A') {
        const int top = n + 1;
        Triangle D(top);
        L.p = Triangle(top);
        Triangle& P = L.p;
        D.at(0, 0) = 1.0;
        P.at(0, 0) = 1.0;
        D.at(1, 1) = 1.0;
        D.at(1, 0) = t;
        P.at(1, 0) = D(1, 0);
        P.at(1, 1) = st;
        std::vector<real> stk(top + 1);  // sin^k(teta) as in the original
        stk[1] = st;
        for (int k = 2; k <= top; ++k) {
            const real p = stk[k - 1];
            stk[k] = p * st;
        }
        for (int i = 2; i <= top; i++) {
            const int s1 = i - 1, s2 = i - 2;
            D.at(i, 0) = ((2.0 * i - 1.0) * t * D(s1, 0) - (1.0 * i - 1.0) * D(s2, 0)) / (i * 1.0);
            P.at(i, 0) = D(i, 0);
            for (int k = 1; k <= i; k++) {
                const int k1 = k - 1;
                // D(s1,k) and D(s2,k) above the diagonal are zero
                D.at(i, k) = (k * (2.0 * i - 1.0) * D(s1, k1) + (2.0 * i - 1.0) * t * D(s1, k) - (1.0 * i - 1.0) * D(s2, k)) / (i * 1.0);
                P.at(i, k) = D(i, k) * stk[k];
            }
        }
    } else {
        L.p = Triangle(n);
        Triangle& P = L.p;
        P.at(0, 0) = 1.0;
        P.at(1, 0) = t;
        P.at(1, 1) = st;
        for (int i = 2; i <= n; i++) {
            const int s1 = i - 1, s2 = i - 2;
            P.at(i, 0) = ((2.0 * i - 1.0) * t * P(s1, 0) - (1.0 * i - 1.0) * P(s2, 0)) / (1.0 * i);
            for (int k = 1; k <= i; k++) {
                const int k1 = k - 1;
                if (i > k)
                    P.at(i, k) = ((2.0 * i - 1.0) * t * P(s1, k) - (1.0 * i + 1.0 * k - 1.0) * P(s2, k)) / (1.0 * i - 1.0 * k);
                else
                    P.at(i, k) = P(s1, k1) * (2.0 * i - 1.0) * st2;
            }
        }
    }
    return L;
}

LonTable lon_table(real lambda, int n) {
    LonTable t;
    t.c.resize(n + 1);
    t.s.resize(n + 1);
    for (int k = 0; k <= n; ++k) {
        t.c[k] = cosl(k * lambda * PI / 180.);
        t.s[k] = sinl(k * lambda * PI / 180.);
    }
    return t;
}

Coefficients read_coefficients(const fs::path& data, const OceanModelInfo& m, int wave,
                               bool mass_correction) {
    const int n = m.degree;
    const std::string stem = std::string(m.prefix) + "_" + WAVES[wave].file_tag;
    const std::string suffix = "_Pn" + std::to_string(n) + ".txt";
    Coefficients c{Triangle(n), Triangle(n), Triangle(n), Triangle(n)};
    // CS file: ANKC block, then BNKC block; SS file: ANKS, BNKS.  Each row
    // starts with its degree.
    auto read_file = [&](const fs::path& path, Triangle& a, Triangle& b) {
        TokenReader r(path);
        for (Triangle* t : {&a, &b}) {
            for (int i = 0; i <= n; i++) {
                r.int_value();
                for (int k = 0; k <= i; k++) t->at(i, k) = r.real_value();
            }
        }
    };
    read_file(data / m.dir / (stem + "_CS" + suffix), c.ac, c.bc);
    read_file(data / m.dir / (stem + "_SS" + suffix), c.as, c.bs);
    if (mass_correction) {  // MASCOR
        c.ac.at(0, 0) = 0;
        c.as.at(0, 0) = 0.0;
    }
    return c;
}

// The expressions are those of the original with
//   ANKC[i][k] -> AC(i,k), PNK[i][k] -> P(i,k), cosl(k*lambda*PI/180.) -> C[k]
// (equal values; the duplicated subexpressions are evaluated once).
Sums synthesize(char comp, const Coefficients& cf, const Legendre& L, const LonTable& lon,
                const DegreeFactors& f, int n) {
    const Triangle &AC = cf.ac, &AS = cf.as, &BC = cf.bc, &BS = cf.bs, &P = L.p;
    const real t = L.t, st = L.st, st2 = L.st;
    const real* C = lon.c.data();
    const real* S = lon.s.data();
    const real* DF = f.df.data();
    const real* DF1 = f.df1.empty() ? nullptr : f.df1.data();
    Sums r;
    real &FUNCC = r.fc, &FUNCS = r.fs, &FUNCC_A = r.fc_a, &FUNCS_A = r.fs_a;
    real &FUNCC_SN = r.fc_sn, &FUNCS_SN = r.fs_sn, &FUNCC_A_SN = r.fc_a_sn, &FUNCS_A_SN = r.fs_a_sn;
    real &FUNCC_EW = r.fc_ew, &FUNCS_EW = r.fs_ew, &FUNCC_A_EW = r.fc_a_ew, &FUNCS_A_EW = r.fs_a_ew;
    const bool sn = comp == '5' || comp == 'T';
    const bool ew = comp == '6' || comp == 'T';
    if ((comp >= '7' && comp <= '9') && !DF1) throw Error("DF1 missing");

    // ---- degrees 0 and 1
    {
        const real c1 = C[1], s1 = S[1];
        const real XC = AC(1, 1) * c1 + BC(1, 1) * s1;  // (ANKC[1][1]*cos + BNKC[1][1]*sin)
        const real XS = AS(1, 1) * c1 + BS(1, 1) * s1;
        const real YC = -AC(1, 1) * s1 + BC(1, 1) * c1;  // (-ANKC[1][1]*sin + BNKC[1][1]*cos)
        const real YS = -AS(1, 1) * s1 + BS(1, 1) * c1;
        switch (comp) {
            case 'G':
                FUNCC = AC(0, 0) * P(0, 0) * DF[0] + AC(1, 0) * P(1, 0) * DF[1] + XC * P(1, 1) * DF[1];
                FUNCS = AS(0, 0) * P(0, 0) * DF[0] + AS(1, 0) * P(1, 0) * DF[1] + XS * P(1, 1) * DF[1];
                FUNCC_A = AC(0, 0) * P(0, 0) + AC(1, 0) * P(1, 0) / 3.0 + XC * P(1, 1) / 3.0;
                FUNCS_A = AS(0, 0) * P(0, 0) + AS(1, 0) * P(1, 0) / 3.0 + XS * P(1, 1) / 3.0;
                break;
            case '2':
                FUNCC = AC(0, 0) * P(0, 0) * DF[0] + AC(1, 0) * P(1, 0) * DF[1] + XC * P(1, 1) * DF[1];
                FUNCS = AS(0, 0) * P(0, 0) * DF[0] + AS(1, 0) * P(1, 0) * DF[1] + XS * P(1, 1) * DF[1];
                break;
            case '3':
                if (st != 0.0) {
                    FUNCC = AC(1, 0) * st * DF[1] - XC * t * DF[1];
                    FUNCS = AS(1, 0) * st * DF[1] - XS * t * DF[1];
                }
                break;
            case '4':
                if (st != 0.0) {
                    FUNCC = YC * P(1, 1) * DF[1] / st;
                    FUNCS = YS * P(1, 1) * DF[1] / st;
                }
                break;
            case '7':
                if (st != 0.0) {
                    FUNCC = AC(0, 0) * P(0, 0) * DF[0] + AC(1, 0) * P(1, 0) * DF[1] + XC * P(1, 1) * DF[1] - AC(1, 0) * P(1, 0) * DF1[1] - XC * P(1, 1) * DF1[1];
                    FUNCS = +AS(0, 0) * P(0, 0) * DF[0] + AS(1, 0) * P(1, 0) * DF[1] + XS * P(1, 1) * DF[1] - AS(1, 0) * P(1, 0) * DF1[1] - XS * P(1, 1) * DF1[1];
                }
                break;
            case '8':
                if (st != 0.0) {
                    FUNCC = AC(0, 0) * P(0, 0) * DF[0] + AC(1, 0) * P(1, 0) * DF[1] + XC * P(1, 1) * DF[1] - AC(1, 0) * t * DF1[1] + XC * P(1, 1) * DF1[1] * t * t / (st2 * st2) - DF1[1] * XC * P(1, 1) / (st2 * st2);
                    FUNCS = AS(0, 0) * P(0, 0) * DF[0] + AS(1, 0) * P(1, 0) * DF[1] + XS * P(1, 1) * DF[1] - AS(1, 0) * t * DF1[1] + XS * P(1, 1) * DF1[1] * t * t / (st2 * st2) - DF1[1] * XS * P(1, 1) / (st2 * st2);
                }
                break;
            case '9':
                if (st != 0.0) {
                    FUNCC = 2.0 * YC * DF1[1] * t / st2 - YC * DF1[1] * t / st2;
                    FUNCS = 2.0 * YS * DF1[1] * t / st2 - YS * DF1[1] * t / st2;
                }
                break;
        }
        if (sn && st != 0.0) {
            FUNCC_SN = AC(1, 0) * st * DF[1] - XC * t * DF[1];
            FUNCS_SN = AS(1, 0) * st * DF[1] - XS * t * DF[1];
            FUNCC_A_SN = AC(1, 0) * st / 3.0 - XC * t / 3.0;
            FUNCS_A_SN = AS(1, 0) * st / 3.0 - XS * t / 3.0;
        }
        if (ew && st != 0.0) {
            FUNCC_EW = YC * P(1, 1) * DF[1] / st;
            FUNCS_EW = YS * P(1, 1) * DF[1] / st;
            FUNCC_A_EW = YC * P(1, 1) / (3.0 * st);
            FUNCS_A_EW = YS * P(1, 1) / (3.0 * st);
        }
    }

    // ---- degrees 2..n
    for (int i = 2; i <= n; i++) {
        const int s1 = i - 1, s2 = i - 2, s3 = i + 1;
        // order k = 0
        switch (comp) {
            case 'G':
                FUNCC = FUNCC + AC(i, 0) * P(i, 0) * DF[i];
                FUNCS = FUNCS + AS(i, 0) * P(i, 0) * DF[i];
                FUNCC_A = FUNCC_A + AC(i, 0) * P(i, 0) / (2.0 * i + 1.0);
                FUNCS_A = FUNCS_A + AS(i, 0) * P(i, 0) / (2.0 * i + 1.0);
                break;
            case '2':
                FUNCC = FUNCC + AC(i, 0) * P(i, 0) * DF[i];
                FUNCS = FUNCS + AS(i, 0) * P(i, 0) * DF[i];
                break;
            case '3':
                FUNCC = FUNCC - AC(i, 0) * (P(s3, 0) - t * P(i, 0)) * DF[i] * (1.0 * i + 1.0) / st;
                FUNCS = FUNCS - AS(i, 0) * (P(s3, 0) - t * P(i, 0)) * DF[i] * (1.0 * i + 1.0) / st;
                break;
            case '4':
                FUNCC = FUNCC + BC(i, 0) * P(i, 0) * DF[i] / st;
                FUNCS = FUNCS + BS(i, 0) * P(i, 0) * DF[i] / st;
                break;
            case '7':
                FUNCC = FUNCC + AC(i, 0) * P(i, 0) * DF[i] + AC(i, 0) * (i * (i * t * t - 1.0) * P(i, 0) - 2.0 * (i * 1.0 - 1.0) * i * t * P(s1, 0) + i * (i * 1.0 - 1.0) * P(s2, 0)) * DF1[i] / (st2 * st2);
                FUNCS = FUNCS + AS(i, 0) * P(i, 0) * DF[i] + AS(i, 0) * (i * (i * t * t - 1.0) * P(i, 0) - 2.0 * (i * 1.0 - 1.0) * i * t * P(s1, 0) + i * (i * 1.0 - 1.0) * P(s2, 0)) * DF1[i] / (st2 * st2);
                break;
            case '8':
                FUNCC = FUNCC + AC(i, 0) * P(i, 0) * DF[i] + AC(i, 0) * DF1[i] * (i * t * P(i, 0) - i * P(s1, 0)) * t / (st2 * st2);
                FUNCS = FUNCS + AS(i, 0) * P(i, 0) * DF[i] + AS(i, 0) * DF1[i] * (i * t * P(i, 0) - i * P(s1, 0)) * t / (st2 * st2);
                break;
        }
        if (comp == '5' || (comp == 'T' && st != 0.0)) {
            FUNCC_SN = FUNCC_SN - AC(i, 0) * (P(s3, 0) - t * P(i, 0)) * DF[i] * (1.0 * i + 1.0) / st;
            FUNCS_SN = FUNCS_SN - AS(i, 0) * (P(s3, 0) - t * P(i, 0)) * DF[i] * (1.0 * i + 1.0) / st;
            FUNCC_A_SN = FUNCC_A_SN - AC(i, 0) * (P(s3, 0) - t * P(i, 0)) * (1.0 * i + 1.0) / ((2.0 * i + 1.0) * st);
            FUNCS_A_SN = FUNCS_A_SN - AS(i, 0) * (P(s3, 0) - t * P(i, 0)) * (1.0 * i + 1.0) / ((2.0 * i + 1.0) * st);
        }
        if (comp == '6' || (comp == 'T' && st != 0.0)) {
            FUNCC_EW = FUNCC_EW + BC(i, 0) * P(i, 0) * DF[i] / st;
            FUNCS_EW = FUNCS_EW + BS(i, 0) * P(i, 0) * DF[i] / st;
            FUNCC_A_EW = FUNCC_A_EW + BC(i, 0) * P(i, 0) / ((2.0 * i + 1.0) * st);
            FUNCS_A_EW = FUNCS_A_EW + BS(i, 0) * P(i, 0) / ((2.0 * i + 1.0) * st);
        }

        // orders k = 1..i
        for (int k = 1; k <= i; k++) {
            const real XC = AC(i, k) * C[k] + BC(i, k) * S[k];
            const real XS = AS(i, k) * C[k] + BS(i, k) * S[k];
            switch (comp) {
                case 'G':
                    FUNCC = FUNCC + XC * P(i, k) * DF[i];
                    FUNCS = FUNCS + XS * P(i, k) * DF[i];
                    FUNCC_A = FUNCC_A + XC * P(i, k) / (2.0 * i + 1.0);
                    FUNCS_A = FUNCS_A + XS * P(i, k) / (2.0 * i + 1.0);
                    break;
                case '2':
                    FUNCC = FUNCC + XC * P(i, k) * DF[i];
                    FUNCS = FUNCS + XS * P(i, k) * DF[i];
                    break;
                case '3':
                    FUNCC = FUNCC - XC * ((i - k + 1.0) * P(s3, k) - (i + 1) * t * P(i, k)) * DF[i] / st;
                    FUNCS = FUNCS - XS * ((i - k + 1.0) * P(s3, k) - (i + 1) * t * P(i, k)) * DF[i] / st;
                    break;
                case '4':
                    FUNCC = FUNCC + (-AC(i, k) * k * S[k] + BC(i, k) * k * C[k]) * P(i, k) * DF[i] / st;
                    FUNCS = FUNCS + (-AS(i, k) * k * S[k] + BS(i, k) * k * C[k]) * P(i, k) * DF[i] / st;
                    break;
                case '7':
                    FUNCC = FUNCC + XC * DF[i] * P(i, k) + XC * DF1[i] * (1.0 * i * (1.0 * i * t * t - 1.0) * P(i, k) - 2.0 * (1.0 * i - 1.0) * (1.0 * i + 1.0 * k) * t * P(s1, k) + (1.0 * i + 1.0 * k) * (1.0 * i + 1.0 * k - 1.0) * P(s2, k)) / (st2 * st2);
                    FUNCS = FUNCS + XS * DF[i] * P(i, k) + XS * DF1[i] * (1.0 * i * (1.0 * i * t * t - 1.0) * P(i, k) - 2.0 * (1.0 * i - 1.0) * (1.0 * i + 1.0 * k) * t * P(s1, k) + (1.0 * i + 1.0 * k) * (1.0 * i + 1.0 * k - 1.0) * P(s2, k)) / (st2 * st2);
                    break;
                case '8':
                    FUNCC = FUNCC + XC * DF[i] * P(i, k) - DF1[i] * (k * k * AC(i, k) * C[k] + k * k * BC(i, k) * S[k]) * P(i, k) / (st2 * st2) + DF1[i] * XC * (i * t * P(i, k) - (1.0 * i + 1.0 * k) * P(s1, k)) * t / (st2 * st2);
                    FUNCS = FUNCS + XS * DF[i] * P(i, k) - DF1[i] * (k * k * AS(i, k) * C[k] + k * k * BS(i, k) * S[k]) * P(i, k) / (st2 * st2) + DF1[i] * XS * (i * t * P(i, k) - (1.0 * i + 1.0 * k) * P(s1, k)) * t / (st2 * st2);
                    break;
                case '9': {
                    const real ZC = -k * AC(i, k) * S[k] + k * BC(i, k) * C[k];
                    const real ZS = -k * AS(i, k) * S[k] + k * BS(i, k) * C[k];
                    FUNCC = FUNCC + 2.0 * DF1[i] * ZC * (i * t * P(i, k) - (1.0 * i + 1.0 * k) * P(s1, k)) / (st2 * st2) - DF1[i] * ZC * P(i, k) * t / (st2 * st2);
                    FUNCS = FUNCS + 2.0 * DF1[i] * ZS * (i * t * P(i, k) - (1.0 * i + 1.0 * k) * P(s1, k)) / (st2 * st2) - DF1[i] * ZS * P(i, k) * t / (st2 * st2);
                    break;
                }
            }
            if (sn && st != 0.0) {
                FUNCC_SN = FUNCC_SN - XC * ((i - k + 1.0) * P(s3, k) - (i + 1) * t * P(i, k)) * DF[i] / st;
                FUNCS_SN = FUNCS_SN - XS * ((i - k + 1.0) * P(s3, k) - (i + 1) * t * P(i, k)) * DF[i] / st;
                FUNCC_A_SN = FUNCC_A_SN - XC * ((i - k + 1.0) * P(s3, k) - (i + 1) * t * P(i, k)) / ((2.0 * i + 1.0) * st);
                FUNCS_A_SN = FUNCS_A_SN - XS * ((i - k + 1.0) * P(s3, k) - (i + 1) * t * P(i, k)) / ((2.0 * i + 1.0) * st);
            }
            if (ew && st != 0.0) {
                const real YC = -AC(i, k) * k * S[k] + BC(i, k) * k * C[k];
                const real YS = -AS(i, k) * k * S[k] + BS(i, k) * k * C[k];
                FUNCC_EW = FUNCC_EW + YC * P(i, k) * DF[i] / st;
                FUNCS_EW = FUNCS_EW + YS * P(i, k) * DF[i] / st;
                FUNCC_A_EW = FUNCC_A_EW + YC * P(i, k) / ((2.0 * i + 1.0) * st);
                FUNCS_A_EW = FUNCS_A_EW + YS * P(i, k) / ((2.0 * i + 1.0) * st);
            }
        }
    }
    return r;
}

}  // namespace atlantida
