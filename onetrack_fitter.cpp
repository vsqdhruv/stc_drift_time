// onetrack_fitter.cpp   g++ -O2 -o onetrack_fitter onetrack_fitter.cpp && ./onetrack_fitter
#include <cstdint>
#include <cstdio>
#include <cmath>
#include <fstream>

int main() {
    std::ifstream in("onetrack.raw", std::ios::binary);
    uint16_t raw[8];
    in.read(reinterpret_cast<char*>(raw), sizeof(raw));
    if (!in) { std::printf("open or read failed\n"); return 1;}

    // unpack file, indexing by layer
    double x[8], y[8], t[8];
    for (int k=0; k<8; k++) {
        uint16_t w = raw[k];
        int layer  = w & 0x7;
        int wire   = (w >> 3) & 0x7;
        int tdc    = w >> 6;

        x[layer] = layer;                     // cm
        y[layer] = wire + 0.5 * (layer % 2);  // cm
        t[layer] = tdc * 0.5;                 // ns
    }
    
    // create N matrix, N = M^T M, 3x3 mat
    double Sxx=0, Sxy=0, Syy = 0, Sx = 0, Sy = 0;
    for (int i=0; i<8; i++) {
        Sxx +=  x[i] *  x[i];
        Sxy +=  x[i] * -y[i];
        Syy += -y[i] * -y[i];
        Sx  +=  x[i];
        Sy  += -y[i];
    }

    double A = Sxx, B = Sxy, C = Sx, D = Syy, E = Sy, F = 8.0;

    // create inverse of N matrix, N^-1
    // start with cofactors C_ij
    double C_00 = D*F - E*E;
    double C_01 = E*C - B*F;
    double C_02 = B*E - C*D;
    double C_11 = A*F - C*C;
    double C_12 = C*B - A*E;
    double C_22 = A*D - B*B;
    double determinant = A*C_00 + B*C_01 + C*C_02;

    // construct matrix and divide through by determinant
    double Ninv[3][3] = {{C_00, C_01, C_02}, {C_01, C_11, C_12}, {C_02, C_12, C_22}};
    for (int i=0; i<3; i++)
        for (int j=0; j<3; j++)
            Ninv[i][j] /= determinant;

    double sumt2 = 0;
    for (int i=0; i<8; i++) sumt2 += t[i]*t[i];

    double bestR = 1e30, nextR = 1e30, best_u[3] = {0,0,0};
    int bestMask = -1;

    for (int mask=0; mask<128; mask++) {
        double T[8];
        T[0] = t[0];
        for (int i=1; i<8; i++) 
            T[i] = ((mask >> (i-1)) & 1 ? -1.0 : 1.0) * t[i];

        double q[3] = {0,0,0};
        for (int i=0; i<8; i++){
            q[0] += x[i] * T[i];
            q[1] += -y[i] * T[i];
            q[2] += T[i];
        }
        double u[3];
        for (int r=0; r<3; r++)
            u[r] = Ninv[r][0]*q[0] + Ninv[r][1]*q[1] + Ninv[r][2]*q[2];

        double R = sumt2 - (q[0]*u[0] + q[1]*u[1] + q[2]*u[2]);

        if (best_u[1] < 0)
            for (int r = 0; r < 3; ++r) best_u[r] = -best_u[r];

        // plausibility: drift distance <= 0.5 cm on every hit
        double v = 1.0 / std::sqrt(u[0]*u[0] + u[1]*u[1]);
        bool ok = true;
        for (int i = 0; i < 8; ++i) if (v * t[i] > 0.5) ok = false;
        if (!ok) continue;

        if (R < bestR) {
            nextR = bestR; bestR = R; bestMask = mask;
            for (int r = 0; r < 3; ++r) best_u[r] = u[r];
        } else if (R < nextR) nextR = R;
    }

    double v = 1.0 / std::sqrt(best_u[0]*best_u[0] + best_u[1]*best_u[1]);
    double theta = std::atan2(best_u[0], best_u[1]) * 180.0 / M_PI;
    double bb = best_u[2] * v;
    std::printf("mask=%d  R_best=%g  R_next=%g\n", bestMask, bestR, nextR);
    std::printf("v = %g cm/ns = %g um/ns\n", v, v * 1e4);
    std::printf("theta = %g deg,  b = %g cm\n", theta, bb);

}

