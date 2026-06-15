// Stationary-ensemble test of three eddy formulations against DNS at every
// wall-normal location in dns_ref_Re590_half.txt. A single draw per realisation
// feeds all models, so the comparison reflects only the kernel shape.
//
//   1) "turbulentSyntheticEddyInlet"
//        gamma = max(1, sqrt(lambda2/(lambda0+lambda1))), alpha as in overview.pdf.
//        c1 = 1/sqrt(V_eddy), c_global = sqrt(315/16 * V0 / N).
//        Kernel:  u'^P = q .* (rp x alpha),  q = sigma(1-|rp|^2)
//
//   2) "v2312"   OpenFOAM-v2312 turbulentDFSEMInlet.
//        gamma in {1, sqrt2, ..., sqrt8} with C2 from Table 1 in the PCR paper 
//        (0.1007/s10494-013-9488-2), tried in random order. 
//        alpha from Eq. 13, c1 = mean(sigma)*min(sigma)/prod(sigma),
//        c_global = sqrt(10 V0 / N).
//        Kernel:  q_i = sigma_i(1 - rp_i^2) componentwise.
//
//   3) "PCR"      Poletto-Craft-Revell 2013 formulas. Same gamma table, alpha,
//        c1, and c_global as v2312, but scalar kernel q_i = sigma_i (1 - |rp|^2).
//
// Eddies whose parameter construction fails (mostly DFSEM near the wall)
// contribute zero and are excluded from the per-model average. The success
// counts (n_tsei, n_dfsV, n_dfsP, n_tot) are written as extra CSV columns.
//
// Output:
//   dfsem_results.csv    one row per DNS wall-distance:
//     r, Ruu_dns..Rww_dns, Ruu_tsei..Rww_tsei, Ruu_dfsV..Rww_dfsV,
//     Ruu_dfsP..Rww_dfsP, n_tsei, n_dfsV, n_dfsP, n_tot
//   dfsem_benchmark.txt  convergence benchmark at one buffer-region row.
//
// Build:  g++ -O3 -std=c++17 DFSEM_MonteCarlo.cpp -o DFSEM_MonteCarlo
// Run:    ./DFSEM_MonteCarlo [M]    (default M = 200000)

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using Vec3 = std::array<double, 3>;
using Mat3 = std::array<Vec3, 3>;

static const double PI = 3.14159265358979323846;

// ---- symmetric 3x3 eigendecomposition (Jacobi), ascending eigenvalues.
static void eigSym3(const Mat3& A_in, Vec3& lam, Mat3& V)
{
    Mat3 A = A_in;
    V = {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}};
    for (int sweep = 0; sweep < 50; ++sweep) {
        const double off =
            std::fabs(A[0][1]) + std::fabs(A[0][2]) + std::fabs(A[1][2]);
        if (off < 1e-14) break;
        for (int p = 0; p < 2; ++p) {
            for (int q = p + 1; q < 3; ++q) {
                const double apq = A[p][q];
                if (std::fabs(apq) < 1e-18) continue;
                const double theta = (A[q][q] - A[p][p]) / (2.0 * apq);
                double t;
                if (std::fabs(theta) > 1e16) t = 0.5 / theta;
                else
                    t = (theta >= 0 ? 1.0 : -1.0) /
                        (std::fabs(theta) + std::sqrt(theta * theta + 1.0));
                const double c = 1.0 / std::sqrt(1.0 + t * t);
                const double s = t * c;
                A[p][p] -= t * apq;
                A[q][q] += t * apq;
                A[p][q] = A[q][p] = 0.0;
                for (int i = 0; i < 3; ++i) {
                    if (i == p || i == q) continue;
                    const double aip = A[i][p];
                    const double aiq = A[i][q];
                    A[i][p] = A[p][i] = c * aip - s * aiq;
                    A[i][q] = A[q][i] = s * aip + c * aiq;
                }
                for (int i = 0; i < 3; ++i) {
                    const double vip = V[i][p];
                    const double viq = V[i][q];
                    V[i][p] = c * vip - s * viq;
                    V[i][q] = s * vip + c * viq;
                }
            }
        }
    }
    int idx[3] = {0, 1, 2};
    Vec3 d = {A[0][0], A[1][1], A[2][2]};
    std::sort(idx, idx + 3, [&](int a, int b) { return d[a] < d[b]; });
    Vec3 lamS;
    Mat3 VS;
    for (int j = 0; j < 3; ++j) {
        lamS[j] = d[idx[j]];
        for (int i = 0; i < 3; ++i) VS[i][j] = V[i][idx[j]];
    }
    lam = lamS;
    V = VS;
}

static Vec3 mulT(const Mat3& V, const Vec3& x)
{
    return {V[0][0] * x[0] + V[1][0] * x[1] + V[2][0] * x[2],
            V[0][1] * x[0] + V[1][1] * x[1] + V[2][1] * x[2],
            V[0][2] * x[0] + V[1][2] * x[1] + V[2][2] * x[2]};
}
static Vec3 mul(const Mat3& V, const Vec3& x)
{
    return {V[0][0] * x[0] + V[0][1] * x[1] + V[0][2] * x[2],
            V[1][0] * x[0] + V[1][1] * x[1] + V[1][2] * x[2],
            V[2][0] * x[0] + V[2][1] * x[1] + V[2][2] * x[2]};
}
static Vec3 cross(const Vec3& a, const Vec3& b)
{
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0]};
}

// Principal-frame kernel used by turbulentSyntheticEddyInlet BC and PCR.
//   rp = V^T (probe - x_k) / sigma          (componentwise division)
//   if |rp| >= 1 -> 0
//   q_i  = sigma_i * (1 - |rp|^2)                 (scalar (1-|rp|^2) * sigma vector)
//   u'^P = q .* (rp x alpha),   u'^G = c1 * V * u'^P
static Vec3 uPrimeKernel_principal(const Vec3& xk_to_probe, const Mat3& V,
                                    const Vec3& sigma, const Vec3& alpha,
                                    double c1)
{
    Vec3 rp = mulT(V, xk_to_probe);
    for (int i = 0; i < 3; ++i) rp[i] /= sigma[i];
    const double r2 = rp[0] * rp[0] + rp[1] * rp[1] + rp[2] * rp[2];
    if (r2 >= 1.0) return {0, 0, 0};
    const double s = 1.0 - r2;
    Vec3 q = {sigma[0] * s, sigma[1] * s, sigma[2] * s};
    Vec3 ra = cross(rp, alpha);
    Vec3 up = {q[0] * ra[0], q[1] * ra[1], q[2] * ra[2]};
    Vec3 u = mul(V, up);
    return {c1 * u[0], c1 * u[1], c1 * u[2]};
}

// OpenFOAM-v2312 kernel:
//   r  = (probe - x_k) / sigma              (global frame, componentwise)
//   if |r| >= 1 -> 0
//   rp = V^T * r                         (rotation of scaled vector)
//   q_i = sigma_i (1 - rp_i^2)                 (componentwise, not scalar)
//   u'^P = q .* (rp x alpha),   u'^G = c1 * V * u'^P
static Vec3 uPrimeKernel_v2312(const Vec3& xk_to_probe, const Mat3& V,
                                const Vec3& sigma, const Vec3& alpha,
                                double c1)
{
    Vec3 r = {xk_to_probe[0] / sigma[0], xk_to_probe[1] / sigma[1],
              xk_to_probe[2] / sigma[2]};
    const double r2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
    if (r2 >= 1.0) return {0, 0, 0};
    Vec3 rp = mulT(V, r);
    Vec3 q = {sigma[0] * (1.0 - rp[0] * rp[0]),
              sigma[1] * (1.0 - rp[1] * rp[1]),
              sigma[2] * (1.0 - rp[2] * rp[2])};
    Vec3 ra = cross(rp, alpha);
    Vec3 up = {q[0] * ra[0], q[1] * ra[1], q[2] * ra[2]};
    Vec3 u = mul(V, up);
    return {c1 * u[0], c1 * u[1], c1 * u[2]};
}

// ============================================================
//  Parameter constructors
// ============================================================

static bool turbulentSyntheticEddyInletParams(const Vec3& lam, double sigmaX, const Vec3& eps,
                         Vec3& sigma, Vec3& alpha, double& c1)
{
    if (lam[2] <= 0.0 || lam[2] > 8.0 * (lam[0] + lam[1])) return false;
    const double gamma =
        std::max(1.0, std::sqrt(lam[2] / (lam[0] + lam[1])));
    sigma[2] = sigmaX;
    sigma[0] = sigmaX / gamma;
    sigma[1] = sigmaX / gamma;
    const Vec3 s2 = {sigma[0] * sigma[0], sigma[1] * sigma[1],
                     sigma[2] * sigma[2]};
    const double a0sq = lam[2] / s2[2] - lam[0] / s2[0] + lam[1] / s2[1];
    const double a1sq = lam[0] / s2[0] - lam[1] / s2[1] + lam[2] / s2[2];
    const double a2sq = lam[1] / s2[1] - lam[2] / s2[2] + lam[0] / s2[0];
    alpha[0] = eps[0] * std::sqrt(std::max(0.0, a0sq));
    alpha[1] = eps[1] * std::sqrt(std::max(0.0, a1sq));
    alpha[2] = eps[2] * std::sqrt(std::max(0.0, a2sq));
    const double V_eddy = (4.0 * PI / 3.0) * sigma[0] * sigma[1] * sigma[2];
    c1 = 1.0 / std::sqrt(V_eddy);
    return true;
}

static const int    DFSEM_G2[8] = {1, 2, 3, 4, 5, 6, 7, 8};
static const double DFSEM_C2[8] = {2.0,   1.875, 1.737, 1.75,
                                   0.91,  0.825, 0.806, 1.5};

static bool dfsemParams(const Vec3& lam, double sigmaX, const Vec3& eps,
                        std::mt19937& rng, Vec3& sigma, Vec3& alpha,
                        double& c1)
{
    int order[8] = {0, 1, 2, 3, 4, 5, 6, 7};
    std::shuffle(order, order + 8, rng);
    for (int tk = 0; tk < 8; ++tk) {
        const int    g2 = DFSEM_G2[order[tk]];
        const double c2 = DFSEM_C2[order[tk]];
        const double gamma = std::sqrt(double(g2));
        sigma[2] = sigmaX;
        sigma[0] = sigmaX / gamma;
        sigma[1] = sigmaX / gamma;
        const Vec3 s2 = {sigma[0] * sigma[0], sigma[1] * sigma[1],
                         sigma[2] * sigma[2]};
        const double slos2 =
            lam[0] / s2[0] + lam[1] / s2[1] + lam[2] / s2[2];
        const double x0 = (slos2 - 2.0 * lam[0] / s2[0]) / (2.0 * c2);
        const double x1 = (slos2 - 2.0 * lam[1] / s2[1]) / (2.0 * c2);
        const double x2 = (slos2 - 2.0 * lam[2] / s2[2]) / (2.0 * c2);
        if (x0 < 0 || x1 < 0 || x2 < 0) continue;
        alpha[0] = eps[0] * std::sqrt(x0);
        alpha[1] = eps[1] * std::sqrt(x1);
        alpha[2] = eps[2] * std::sqrt(x2);
        const double mean_s = (sigma[0] + sigma[1] + sigma[2]) / 3.0;
        const double prod_s = sigma[0] * sigma[1] * sigma[2];
        const double min_s = std::min({sigma[0], sigma[1], sigma[2]});
        c1 = mean_s * min_s / prod_s;
        return true;
    }
    return false;
}

// ============================================================
//  Stationary ensemble for all three formulations.
// ============================================================
struct AllR {
    Mat3 tsei, dfsV, dfsP;
    long long n_tsei, n_dfsV, n_dfsP, n_tot;
};

static AllR runStationary(const Mat3& Rtarget, double sigmaX, long long M,
                          std::mt19937& rng)
{
    Vec3 lam;
    Mat3 V;
    eigSym3(Rtarget, lam, V);

    const double L = sigmaX;
    const double V_box = std::pow(2.0 * L, 3);
    const double c_tsei = std::sqrt(315.0 / 16.0 * V_box);
    const double c_dfs = std::sqrt(10.0 * V_box);

    std::uniform_real_distribution<double> uni(-L, L);
    std::bernoulli_distribution coin(0.5);

    Mat3 acc_tsei  = {Vec3{0, 0, 0}, Vec3{0, 0, 0}, Vec3{0, 0, 0}};
    Mat3 acc_dfsV = {Vec3{0, 0, 0}, Vec3{0, 0, 0}, Vec3{0, 0, 0}};
    Mat3 acc_dfsP = {Vec3{0, 0, 0}, Vec3{0, 0, 0}, Vec3{0, 0, 0}};
    long long n_tsei = 0, n_dfsV = 0, n_dfsP = 0;

    for (long long m = 0; m < M; ++m) {
        Vec3 xk = {uni(rng), uni(rng), uni(rng)};
        Vec3 eps = {coin(rng) ? 1.0 : -1.0, coin(rng) ? 1.0 : -1.0,
                    coin(rng) ? 1.0 : -1.0};
        Vec3 xk_to_probe = {-xk[0], -xk[1], -xk[2]};

        Vec3 sigma, alpha;
        double c1;

        // turbulentSyntheticEddyInlet
        Vec3 u_tsei = {0, 0, 0};
        if (turbulentSyntheticEddyInletParams(lam, sigmaX, eps, sigma, alpha, c1)) {
            u_tsei = uPrimeKernel_principal(xk_to_probe, V, sigma, alpha, c1);
            ++n_tsei;
        }
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                acc_tsei[i][j] += (c_tsei * u_tsei[i]) * (c_tsei * u_tsei[j]);

        // both PCR and v2312 DFSEMs use the same draw, differing only in the kernel shape.
        Vec3 u_dfsV = {0, 0, 0};
        Vec3 u_dfsP = {0, 0, 0};
        if (dfsemParams(lam, sigmaX, eps, rng, sigma, alpha, c1)) {
            u_dfsV = uPrimeKernel_v2312    (xk_to_probe, V, sigma, alpha, c1);
            u_dfsP = uPrimeKernel_principal(xk_to_probe, V, sigma, alpha, c1);
            ++n_dfsV;
            ++n_dfsP;
        }
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                acc_dfsV[i][j] += (c_dfs * u_dfsV[i]) * (c_dfs * u_dfsV[j]);
                acc_dfsP[i][j] += (c_dfs * u_dfsP[i]) * (c_dfs * u_dfsP[j]);
            }
    }

    AllR out;
    const double inv_tsei  = (n_tsei  > 0) ? 1.0 / double(n_tsei ) : 0.0;
    const double inv_dfsV = (n_dfsV > 0) ? 1.0 / double(n_dfsV) : 0.0;
    const double inv_dfsP = (n_dfsP > 0) ? 1.0 / double(n_dfsP) : 0.0;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            out.tsei [i][j] = acc_tsei [i][j] * inv_tsei;
            out.dfsV[i][j] = acc_dfsV[i][j] * inv_dfsV;
            out.dfsP[i][j] = acc_dfsP[i][j] * inv_dfsP;
        }
    out.n_tsei = n_tsei;
    out.n_dfsV = n_dfsV;
    out.n_dfsP = n_dfsP;
    out.n_tot = M;
    return out;
}

static double frobErr(const Mat3& A, const Mat3& B)
{
    double s = 0;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) s += (A[i][j] - B[i][j]) *
                                          (A[i][j] - B[i][j]);
    return std::sqrt(s);
}
static double frobNorm(const Mat3& A)
{
    double s = 0;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) s += A[i][j] * A[i][j];
    return std::sqrt(s);
}

int main(int argc, char** argv)
{
    // Read the DNS input and write the results in the current directory.
    const std::string HERE = "";
    const std::string DNS_PATH = HERE + "dns_ref_Re590_half.txt";

    long long M = 200000;
    double    sigmaX = 1.0;
    bool      useLfromDNS = false;
    double    Lscale = 1.0;     // multiplier applied to |L| when useLfromDNS
    if (argc > 1) M      = std::atoll(argv[1]);
    if (argc > 2) {
        // If argv[2] starts with "L" or "l", read sigma_X from the DNS L column.
        // An optional multiplier follows (e.g. "L0.01" -> sigma_X = 0.01*|L|).
        std::string s = argv[2];
        if (!s.empty() && (s[0] == 'L' || s[0] == 'l')) {
            useLfromDNS = true;
            if (s.size() > 1) Lscale = std::atof(s.c_str() + 1);
        } else {
            sigmaX = std::atof(argv[2]);
        }
    }
    // Tag output filenames so different sweeps don't clobber.
    std::string tag;
    if (useLfromDNS) {
        char buf[64];
        std::snprintf(buf, sizeof(buf), "_Lfromdns_x%g", Lscale);
        tag = buf;
    } else if (sigmaX != 1.0) {
        char buf[64];
        std::snprintf(buf, sizeof(buf), "_sx%g", sigmaX);
        tag = buf;
    }
    const std::string OUT_PATH   = HERE + "dfsem_results"   + tag + ".csv";
    const std::string BENCH_PATH = HERE + "dfsem_benchmark" + tag + ".txt";

    std::ifstream fin(DNS_PATH);
    if (!fin) { std::cerr << "Cannot open " << DNS_PATH << "\n"; return 1; }
    std::ofstream fout(OUT_PATH);
    fout << "r,Ruu_dns,Ruv_dns,Ruw_dns,Rvv_dns,Rvw_dns,Rww_dns,"
            "Ruu_tsei,Ruv_tsei,Ruw_tsei,Rvv_tsei,Rvw_tsei,Rww_tsei,"
            "Ruu_dfsV,Ruv_dfsV,Ruw_dfsV,Rvv_dfsV,Rvw_dfsV,Rww_dfsV,"
            "Ruu_dfsP,Ruv_dfsP,Ruw_dfsP,Rvv_dfsP,Rvw_dfsP,Rww_dfsP,"
            "n_tsei,n_dfsV,n_dfsP,n_tot\n";
    fout.setf(std::ios::scientific);
    fout.precision(8);

    std::mt19937 rng(20260515);

    Mat3 R_bench{}; double r_bench = -1.0;
    const double r_bench_target = 0.1;

    std::string line;
    int row = 0;
    double total_t = 0;

    while (std::getline(fin, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        double r, U, L_, Ruu, Ruv, Ruw, Rvv, Rvw, Rww;
        if (!(iss >> r >> U >> L_ >> Ruu >> Ruv >> Ruw >> Rvv >> Rvw >> Rww))
            continue;
        Mat3 R = {Vec3{Ruu, Ruv, Ruw}, Vec3{Ruv, Rvv, Rvw},
                  Vec3{Ruw, Rvw, Rww}};
        const double tr = Ruu + Rvv + Rww;

        AllR Rs = {Mat3{Vec3{0, 0, 0}, Vec3{0, 0, 0}, Vec3{0, 0, 0}},
                   Mat3{Vec3{0, 0, 0}, Vec3{0, 0, 0}, Vec3{0, 0, 0}},
                   Mat3{Vec3{0, 0, 0}, Vec3{0, 0, 0}, Vec3{0, 0, 0}},
                   0, 0, 0, 0};
        const double sigmaX_row =
            useLfromDNS ? std::max(1e-6, Lscale * std::fabs(L_)) : sigmaX;
        if (tr > 1e-12) {
            auto t0 = std::chrono::steady_clock::now();
            Rs = runStationary(R, sigmaX_row, M, rng);
            auto t1 = std::chrono::steady_clock::now();
            total_t += std::chrono::duration<double>(t1 - t0).count();
        }
        if (r_bench < 0 && r >= r_bench_target) {
            r_bench = r;
            R_bench = R;
        }
        fout << r << "," << Ruu << "," << Ruv << "," << Ruw << "," << Rvv
             << "," << Rvw << "," << Rww << ","
             << Rs.tsei[0][0]  << "," << Rs.tsei[0][1]  << ","
             << Rs.tsei[0][2]  << "," << Rs.tsei[1][1]  << ","
             << Rs.tsei[1][2]  << "," << Rs.tsei[2][2]  << ","
             << Rs.dfsV[0][0] << "," << Rs.dfsV[0][1] << ","
             << Rs.dfsV[0][2] << "," << Rs.dfsV[1][1] << ","
             << Rs.dfsV[1][2] << "," << Rs.dfsV[2][2] << ","
             << Rs.dfsP[0][0] << "," << Rs.dfsP[0][1] << ","
             << Rs.dfsP[0][2] << "," << Rs.dfsP[1][1] << ","
             << Rs.dfsP[1][2] << "," << Rs.dfsP[2][2] << ","
             << Rs.n_tsei << "," << Rs.n_dfsV << "," << Rs.n_dfsP << ","
             << Rs.n_tot << "\n";
        row++;
        if (row % 10 == 0)
            std::cerr << "row " << row << "  r=" << r
                      << "  acceptances tsei/dfsV/dfsP = "
                      << Rs.n_tsei << "/" << Rs.n_dfsV << "/" << Rs.n_dfsP
                      << " of " << Rs.n_tot << "\n";
    }

    // Convergence benchmark at one buffer-region row, three sample sizes.
    if (r_bench > 0) {
        std::ofstream f(BENCH_PATH);
        f << "# DFSEM stationary benchmark at r=" << r_bench << "\n";
        f << "# tr(R_target) = "
          << R_bench[0][0] + R_bench[1][1] + R_bench[2][2] << "\n";
        f << "# method     samples    wall_s     relErr_F   acceptance\n";
        const long long Ms[3] = {M, 4 * M, 16 * M};
        for (int k = 0; k < 3; ++k) {
            auto t0 = std::chrono::steady_clock::now();
            AllR Rs = runStationary(R_bench, sigmaX, Ms[k], rng);
            auto t1 = std::chrono::steady_clock::now();
            const double dt_s =
                std::chrono::duration<double>(t1 - t0).count();
            const double rN = frobNorm(R_bench);
            f << "TSEI       " << Ms[k] << "  " << dt_s << "  "
              << frobErr(Rs.tsei,  R_bench) / rN << "  "
              << double(Rs.n_tsei)  / double(Ms[k]) << "\n";
            f << "v2312      " << Ms[k] << "  " << dt_s << "  "
              << frobErr(Rs.dfsV, R_bench) / rN << "  "
              << double(Rs.n_dfsV) / double(Ms[k]) << "\n";
            f << "PCR        " << Ms[k] << "  " << dt_s << "  "
              << frobErr(Rs.dfsP, R_bench) / rN << "  "
              << double(Rs.n_dfsP) / double(Ms[k]) << "\n";
        }
        std::cerr << "wrote " << BENCH_PATH << "\n";
    }
    std::cerr << "wrote " << OUT_PATH << " (" << row << " rows, M=" << M
              << ")  total wall time " << total_t << " s\n";
    return 0;
}
