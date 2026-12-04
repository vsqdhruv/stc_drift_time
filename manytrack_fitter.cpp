// manytrack_fitter.cpp   g++ -O2 -o manytrack_fitter manytrack_fitter.cpp && ./manytrack_fitter manytracks.raw > fits.txt
// fits all 1,000,000 tracks manytracks.raw
// returns drift velocity v [um/ns], angle theta [deg], line offset [b], and best and next-best fit residual sum of squares

#include <cstdint>
#include <cstdio>
#include <cmath>
#include <fstream>

constexpr int    NHIT     = 8;    // hits per event, one per layer
constexpr double TDC_NS   = 0.5;  // ns per TDC count
constexpr double T_OFFSET = 0.25; // centre of TDC quantisation bin ([0,0.5] / 2)
constexpr double MAX_R    = 0.5;  // [cm] max drift distance of electron (wire spacing / 2)
constexpr double PI       = 3.14159265358979323846;

struct Fit {double v, theta, intercept, R_best, R_next;};

bool fitEvent(const uint16_t raw[NHIT], Fit &out) {
    // unpack raw file, index by layer
    double x[NHIT], y[NHIT], t[NHIT];
    bool zero[NHIT];

    for (int k=0; k<NHIT; k++) {
        uint16_t w = raw[k];    
        int layer  = w & 0x7;                    // bits 0-2
        int wire   = (w >> 3) & 0x7;             // bits 3-5
        int tdc    = w >> 6;                     // bits 6-15
 
        x[layer]    = layer;                     // cm
        y[layer]    = wire + 0.5 * (layer % 2);  // cm, odd layers offset by 0.5cm
        t[layer]    = tdc * TDC_NS + T_OFFSET;   // ns
        zero[layer] = (tdc == 0);                // check on whether a hit is on top of a wire -- in this case sign is meaningless
    }

    // create N matrix, N = M^T M, (3x3), rows of M are (x_i, -y_i, 1)
    double Sxx=0, Sxy=0, Syy = 0, Sx = 0, Sy = 0;
    for (int i=0; i<NHIT; i++) {
        Sxx +=  x[i] *  x[i];
        Sxy +=  x[i] * -y[i];
        Syy += -y[i] * -y[i];
        Sx  +=  x[i];
        Sy  += -y[i];
    }

    // N = [[Sxx, Sxy, Sx], [Sxy, Syy, Sy], [Sx, Sy, NHIT]] -- symmetric and (n,n), nicely invertible
    double A = Sxx, B = Sxy, C = Sx, D = Syy, E = Sy, F = NHIT;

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

    // sum t_i^2, same for every sign pattern (s_i^2=1)
    double sumt2 = 0;
    for (int i=0; i<NHIT; i++) sumt2 += t[i]*t[i];

    // fix sign of hits with tdc = 0 (flipping sign gives duplicate result)
    // if hit 0 has tdc = 0, fix first hit with nonzero tdc value (removes global sign flip, which gives duplicate result)
    int fixMask = 0;
    for (int i=1; i<NHIT; i++)
         if (zero[i]) fixMask |= 1 << (i - 1);
    if (zero[0])                        
        for (int i=1; i<NHIT; i++)
            if (!zero[i]) { fixMask |= 1 << (i - 1); break; }

    // initialising best and next-bestr residual variable, and best-fit parameters variable
    double bestR = 1e30, nextR = 1e30, best_u[3] = {0,0,0};
    int bestMask = -1;

    // loop over sign patterns
    for (int mask=0; mask<128; mask++) {
        if (mask & fixMask) continue;

        double T[NHIT];
        double s[NHIT];
        s[0] = +1;

        for (int i=1; i<NHIT; i++)
            s[i] = ((mask >> (i-1)) & 1) ? -1.0 : 1.0;

        // signed times, T = [s_i * t_i] = M u
        for (int i=0; i<NHIT; i++) 
            T[i] = s[i] * t[i];

        // q = M^T T
        double q[3] = {0,0,0};
        for (int i=0; i<NHIT; i++){
            q[0] += x[i] * T[i];
            q[1] += -y[i] * T[i];
            q[2] += T[i];
        }

        // least-squares solution u = [A, B, C] = N^-1 q = (M^T M)^-1 M^T T
        double u[3];
        for (int r=0; r<3; r++)
            u[r] = Ninv[r][0]*q[0] + Ninv[r][1]*q[1] + Ninv[r][2]*q[2];

        // residual sum of squares -- clamped to remove negatives from rounding errors in floating point arithmetic
        double R = sumt2 - (q[0]*u[0] + q[1]*u[1] + q[2]*u[2]);
        R = std::fmax(R, 0.0);
        
       // reject v -> infinity (A=B=0)
        double a2b2 = u[0]*u[0] + u[1]*u[1];
        if (a2b2 < 1e-12) continue;
        // plausibility: drift distance <= 0.5 cm on every hit
        double v = 1.0 / std::sqrt(a2b2);
        bool ok = true;
        for (int i=0; i<NHIT; i++) if (v * t[i] > MAX_R) ok = false;
        if (!ok) continue;

        // keep best R and next-best R
        if (R < bestR) {
            nextR = bestR; bestR = R; bestMask = mask;
            for (int r=0; r<3; r++) best_u[r] = u[r];
        } else if (R < nextR) nextR = R;
    }

    // no plausible fit rejection
    if (bestMask < 0) return false;

    // fix overall sign such that cos(theta) !> 0
    if (best_u[1] < 0)
            for (int r=0; r<3; r++) best_u[r] = -best_u[r];

    // v = 1/sqrt(A^2 + B^2), theta = atan2(A, B), b = C v
    double v = 1.0 / std::sqrt(best_u[0]*best_u[0] + best_u[1]*best_u[1]);
    double theta = std::atan2(best_u[0], best_u[1]) * 180.0 / PI;
    if (!std::isfinite(v) || !std::isfinite(theta)) return false;
    double b = best_u[2] * v;

    out.v = v;
    out.theta = theta;
    out.intercept = b;
    out.R_best = bestR;
    out.R_next = nextR;
    return true;
}

int main(int argc, char *argv[]) {
    // open raw file, file name from argument, "manytracks.raw" is default
    const char* fn = (argc > 1) ? argv[1] : "manytracks.raw";
    std::ifstream in(fn, std::ios::binary);
    if (!in) {std::fprintf(stderr,"cannot open %s\n", fn); return 1;}

    uint16_t raw[NHIT];
    long nRead = 0;  // events read
    long nGood = 0;  // events with valid fit
    long nZero = 0;  // good events with a tdc = 0 hit (diagnostic metric)
    Fit f;

    while (in.read(reinterpret_cast<char*>(raw), sizeof(raw))) {
        nRead++;
        if (!fitEvent(raw, f)) continue; // no plausible fit, reject
        bool hasZero = false;
        for (int k = 0; k < NHIT; k++)
            if ((raw[k] >> 6) == 0) hasZero = true;   // TDC bits are 6-15
        if (hasZero) nZero++;
        nGood++;

        // one line per good event to stdout (redirected to fits.txt)
        // columns: v [um/ns], theta [deg], b [cm], Rbest [ns^2], Rnext [ns^2]
        std::printf("%.6f %.6f %.6f %.6g %.6g\n",
                    f.v * 1e4, f.theta, f.intercept, f.R_best, f.R_next);
    }

    // summary to stderr so does not end up in fits.txt
    std::fprintf(stderr, "read %ld, kept %ld, with tdc==0: %ld\n", nRead, nGood, nZero);
}
