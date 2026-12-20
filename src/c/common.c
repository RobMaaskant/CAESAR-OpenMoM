#include "common.h"
#include <float.h>
#include <pthread.h>
#include <limits.h>
#include <stddef.h>

#if defined(_WIN32)
#include <windows.h>
#elif defined(__APPLE__)
#include <sys/types.h>
#include <sys/sysctl.h>
#else
#include <unistd.h>
#endif

const double w7[7] = {0.225000000000000, 0.132394152788506, 0.132394152788506, 0.132394152788506,
                      0.125939180544827, 0.125939180544827, 0.125939180544827};
const double w4[4] = {-0.562500000000000, 0.520833333333333, 0.520833333333333, 0.520833333333333};
const double w3[3] = {0.333333333333333, 0.333333333333333, 0.333333333333333};
const double w1[1] = {1.000000000000000};

const double QuadPoints7[7][3] = {{0.333333333333333, 0.333333333333333, 0.333333333333333},
                                  {0.059715871789770, 0.470142064105115, 0.470142064105115},
                                  {0.470142064105115, 0.059715871789770, 0.470142064105115},
                                  {0.470142064105115, 0.470142064105115, 0.059715871789770},
                                  {0.797426985353087, 0.101286507323456, 0.101286507323456},
                                  {0.101286507323456, 0.797426985353087, 0.101286507323456},
                                  {0.101286507323456, 0.101286507323456, 0.797426985353087}};
const double QuadPoints4[4][3] = {{0.333333333333333, 0.333333333333333, 0.333333333333333},
                                  {0.600000000000000, 0.200000000000000, 0.200000000000000},
                                  {0.200000000000000, 0.600000000000000, 0.200000000000000},
                                  {0.200000000000000, 0.200000000000000, 0.600000000000000}};
const double QuadPoints3[3][3] = {{0.666666666666667, 0.166666666666667, 0.166666666666667},
                                  {0.166666666666667, 0.666666666666667, 0.166666666666667},
                                  {0.166666666666667, 0.166666666666667, 0.666666666666667}};
const double QuadPoints1[1][3] = {{0.333333333333333, 0.333333333333333, 0.333333333333333}};

// Composite rule: integrate each of the three centroid subtriangles with seven points.
const double w21[21] = {0.07500000000000008,  0.044131384262835381, 0.044131384262835381, 0.044131384262835381,
                        0.041979726848275715, 0.041979726848275715, 0.041979726848275715, 0.07500000000000008,
                        0.044131384262835381, 0.044131384262835381, 0.044131384262835381, 0.041979726848275715,
                        0.041979726848275715, 0.041979726848275715, 0.07500000000000008,  0.044131384262835381,
                        0.044131384262835381, 0.044131384262835381, 0.041979726848275715, 0.041979726848275715,
                        0.041979726848275715};
const double QuadPoints21[21][3] = {{0.44444444444444442, 0.44444444444444442, 0.1111111111111111},
                                    {0.21642989315814165, 0.6268560854734867, 0.15671402136837165},
                                    {0.6268560854734867, 0.21642989315814165, 0.15671402136837165},
                                    {0.49004735470170502, 0.49004735470170502, 0.019905290596589999},
                                    {0.83118915446090569, 0.13504867643127466, 0.033762169107818665},
                                    {0.13504867643127466, 0.83118915446090569, 0.033762169107818665},
                                    {0.36709550244115163, 0.36709550244115163, 0.26580899511769562},
                                    {0.1111111111111111, 0.44444444444444442, 0.44444444444444442},
                                    {0.15671402136837165, 0.21642989315814165, 0.6268560854734867},
                                    {0.15671402136837165, 0.6268560854734867, 0.21642989315814165},
                                    {0.019905290596589999, 0.49004735470170502, 0.49004735470170502},
                                    {0.033762169107818665, 0.83118915446090569, 0.13504867643127466},
                                    {0.033762169107818665, 0.13504867643127466, 0.83118915446090569},
                                    {0.26580899511769562, 0.36709550244115163, 0.36709550244115163},
                                    {0.44444444444444442, 0.1111111111111111, 0.44444444444444442},
                                    {0.6268560854734867, 0.15671402136837165, 0.21642989315814165},
                                    {0.21642989315814165, 0.15671402136837165, 0.6268560854734867},
                                    {0.49004735470170502, 0.019905290596589999, 0.49004735470170502},
                                    {0.13504867643127466, 0.033762169107818665, 0.83118915446090569},
                                    {0.83118915446090569, 0.033762169107818665, 0.13504867643127466},
                                    {0.36709550244115163, 0.26580899511769562, 0.36709550244115163}};

void crossProduct(const double a[3], const double b[3], double r[3]) {
    const double x = a[1] * b[2] - a[2] * b[1];
    const double y = a[2] * b[0] - a[0] * b[2];
    const double z = a[0] * b[1] - a[1] * b[0];
    r[0]           = x;
    r[1]           = y;
    r[2]           = z;
}

void crossProduct_complex(const complex double a[3], const double b[3], complex double r[3]) {
    const complex double x = a[1] * b[2] - a[2] * b[1];
    const complex double y = a[2] * b[0] - a[0] * b[2];
    const complex double z = a[0] * b[1] - a[1] * b[0];
    r[0]                   = x;
    r[1]                   = y;
    r[2]                   = z;
}

double norm(const double v[]) {
    return hypot(hypot(v[0], v[1]), v[2]);
}

int getNumberOfCores(void) {
#if defined(_WIN32)
    SYSTEM_INFO info;
    GetSystemInfo(&info);
    return info.dwNumberOfProcessors ? (int)info.dwNumberOfProcessors : 1;
#elif defined(__APPLE__)
    int n      = 1;
    size_t len = sizeof(n);
    if (sysctlbyname("hw.logicalcpu", &n, &len, NULL, 0) || n < 1) n = 1;
    return n;
#else
    long n = sysconf(_SC_NPROCESSORS_ONLN);
    return n > 0 && n <= INT_MAX ? (int)n : 1;
#endif
}

complex double G_dynamic(complex double k, double R, unsigned int L) {
    if (R < 0 || !isfinite(R) || L > MOM_MAX_SINGULAR_TERMS) return NAN;
    if (R == 0) return L ? -I * k / (4 * M_PI) : NAN;
    const complex double z = -I * k * R;
    if (L == 0) return cexp(z) / (4 * M_PI * R);
    if (cabs(z) <= 2.0) {
        /* Retain the non-subtracted Taylor terms directly. Forming
         * exp(z)-1 at small z would lose its real part to cancellation. */
        complex double t = -I * k, sum = t;
        for (unsigned int n = 2; n < 160; ++n) {
            t *= z / n;
            if ((n & 1u) || n >= 2 * L) sum += t;
            if (n > 2 * L + 4 && cabs(t) <= DBL_EPSILON * cabs(sum)) break;
        }
        return sum / (4 * M_PI);
    }
    complex double t = 1.0, sum = t;
    for (unsigned int l = 1; l < L; ++l) {
        t *= z * z / ((double)(2 * l) * (2 * l - 1));
        sum += t;
    }
    return (cexp(z) - sum) / (4 * M_PI * R);
}

void G_dynamic_grad(complex double k, double R, const double Rhat[3], complex double G[3], unsigned int L) {
    complex double a;
    if (R < 0 || !isfinite(R) || L > MOM_MAX_SINGULAR_TERMS || (R == 0 && L < 2)) {
        G[0] = G[1] = G[2] = NAN;
        return;
    }
    if (R == 0) {
        G[0] = G[1] = G[2] = 0.0;
        return;
    }
    const complex double z = -I * k * R;
    if (L && cabs(z) <= 2.0) {
        /* q_n=(-ik)^n R^(n-2)/n!: derivative is (n-1)q_n.
         * This avoids cancellation of the two 1/R^2 contributions. */
        complex double t = -k * k / 2.0, sum = (L == 1 ? t : 0.0);
        for (unsigned int n = 3; n < 160; ++n) {
            t *= z / n;
            if ((n & 1u) || n >= 2 * L) sum += (n - 1) * t;
            if (n > 2 * L + 4 && (n - 1) * cabs(t) <= DBL_EPSILON * cabs(sum)) break;
        }
        a = sum / (4 * M_PI);
    } else {
        complex double t = 1.0, sum = (L ? -1.0 : 0.0);
        for (unsigned int l = 1; l < L; ++l) {
            t *= z * z / ((double)(2 * l) * (2 * l - 1));
            sum += (2 * l - 1) * t;
        }
        a = ((z - 1.0) * cexp(z) - sum) / (4 * M_PI * R * R);
    }
    for (int d = 0; d < 3; ++d)
        G[d] = a * Rhat[d];
}

void LineRule(unsigned int n, double x[], double w[]) {
    for (unsigned int i = 0; i < (n + 1) / 2; ++i) {
        double z = cos(M_PI * ((double)i + 0.75) / ((double)n + 0.5)), derivative = 0.0;
        for (unsigned int iter = 0; iter < 40; ++iter) {
            double p0 = 1.0, p1 = z;
            for (unsigned int j = 2; j <= n; ++j) {
                double next = ((2.0 * j - 1.0) * z * p1 - (j - 1.0) * p0) / j;
                p0          = p1;
                p1          = next;
            }
            if (n == 1) {
                p0 = 1.0;
                p1 = z;
            }
            derivative  = n * (z * p1 - p0) / (z * z - 1.0);
            double step = p1 / derivative;
            z -= step;
            if (fabs(step) < 3e-16) break;
        }
        /* Re-evaluate derivative at the final root. */
        double p0 = 1.0, p1 = z;
        for (unsigned int j = 2; j <= n; ++j) {
            double next = ((2.0 * j - 1.0) * z * p1 - (j - 1.0) * p0) / j;
            p0          = p1;
            p1          = next;
        }
        derivative   = n * (z * p1 - p0) / (z * z - 1.0);
        x[i]         = (1.0 - z) / 2.0;
        x[n - 1 - i] = (1.0 + z) / 2.0;
        w[i] = w[n - 1 - i] = 1.0 / ((1.0 - z * z) * derivative * derivative);
    }
}

// Higher orders for near interactions. Construct once, then read only.
static pthread_once_t RulesReady = PTHREAD_ONCE_INIT;
static double w64[64], QuadPoints64[64][3];
static double w144[144], QuadPoints144[144][3];
static double w256[256], QuadPoints256[256][3];
static double w576[576], QuadPoints576[576][3];
static double w192[192], QuadPoints192[192][3];
static double w768[768], QuadPoints768[768][3];
static double w1728[1728], QuadPoints1728[1728][3];

static void TriangleRule(unsigned int n, bool graded, double w[], double pts[][3]) {
    double x[24], weights[24];
    LineRule(n, x, weights);
    unsigned int j = 0;
    for (unsigned int edge = 0; edge < (graded ? 3u : 1u); edge++) {
        for (unsigned int a = 0; a < n; a++) {
            double u = x[a];
            for (unsigned int b = 0; b < n; b++, j++) {
                double v = x[b];
                if (graded) {
                    // Map three centroid fans with t = u^4 to resolve edge singularities.
                    double t               = u * u * u * u;
                    pts[j][edge]           = (1 - t) * (1 - v) + t / 3;
                    pts[j][(edge + 1) % 3] = (1 - t) * v + t / 3;
                    pts[j][(edge + 2) % 3] = t / 3;
                    w[j]                   = (8.0 / 3) * u * u * u * (1 - t) * weights[a] * weights[b];
                } else {
                    pts[j][0] = 1 - u;
                    pts[j][1] = u * (1 - v);
                    pts[j][2] = u * v;
                    w[j]      = 2 * u * weights[a] * weights[b];
                }
            }
        }
    }
}

static void InitRules(void) {
    TriangleRule(8, false, w64, QuadPoints64);
    TriangleRule(12, false, w144, QuadPoints144);
    TriangleRule(16, false, w256, QuadPoints256);
    TriangleRule(24, false, w576, QuadPoints576);
    TriangleRule(8, true, w192, QuadPoints192);
    TriangleRule(16, true, w768, QuadPoints768);
    TriangleRule(24, true, w1728, QuadPoints1728);
}

static QuadRule SelectRule(unsigned int *n) {
    QuadRule q;
    switch (*n) {
    case 1:
        q.w   = w1;
        q.Pts = QuadPoints1;
        break;
    case 3:
        q.w   = w3;
        q.Pts = QuadPoints3;
        break;
    case 4:
        q.w   = w4;
        q.Pts = QuadPoints4;
        break;
    case 7:
        q.w   = w7;
        q.Pts = QuadPoints7;
        break;
    case 21:
        q.w   = w21;
        q.Pts = QuadPoints21;
        break;
    case 64:
        q.w   = w64;
        q.Pts = QuadPoints64;
        break;
    case 144:
        q.w   = w144;
        q.Pts = QuadPoints144;
        break;
    case 192:
        q.w   = w192;
        q.Pts = QuadPoints192;
        break;
    case 256:
        q.w   = w256;
        q.Pts = QuadPoints256;
        break;
    case 576:
        q.w   = w576;
        q.Pts = QuadPoints576;
        break;
    case 768:
        q.w   = w768;
        q.Pts = QuadPoints768;
        break;
    case 1728:
        q.w   = w1728;
        q.Pts = QuadPoints1728;
        break;
    default:
        *n    = 1;
        q.w   = w1;
        q.Pts = QuadPoints1;
        break;
    }
    return q;
}

IntSetting GetIntegrationSettings(double R, double (*plan)[4], int rows) {
    IntSetting s = {1, 1, 0, {w1, QuadPoints1}, {w1, QuadPoints1}, true};
    for (int i = 0; i < rows; ++i) {
        if (R < plan[i][0]) {
            s.OrderObs = (unsigned int)plan[i][1];
            s.OrderSrc = (unsigned int)plan[i][2];
            s.NumTerms = (unsigned int)plan[i][3];
            s.Default  = false;
            break;
        }
    }
    /* A centroid-self pair must never execute the singular far-field
     * shortcut, even with an empty plan or an explicitly unsplit row. */
    if (R == 0.0) {
        if (s.OrderObs < 7) s.OrderObs = 7;
        if (s.OrderSrc < 7) s.OrderSrc = 7;
        if (s.NumTerms < 2) s.NumTerms = 2;
        s.Default = false;
    }
    if (s.OrderObs > 21 || s.OrderSrc > 21) pthread_once(&RulesReady, InitRules);
    s.RuleObs = SelectRule(&s.OrderObs);
    s.RuleSrc = SelectRule(&s.OrderSrc);
    return s;
}

unsigned long long Factorial(int n) {
    if (n < 0 || n > 20) return 0;
    unsigned long long r = 1;
    for (int i = 2; i <= n; ++i)
        r *= (unsigned int)i;
    return r;
}

static long double DotL(const double a[3], const double b[3]) {
    return (long double)a[0] * b[0] + (long double)a[1] * b[1] + (long double)a[2] * b[2];
}

static long double ZeroProduct(long double x, long double y) {
    return x == 0.0L ? 0.0L : x * y;
}

void ComputeSingularTerms(const double q1[], const double q2[], const double q3[], const double normal[],
                          const double rp[], const double q[], double K1n[], double K2n[][3], double K4n[][3],
                          unsigned int L) {
    /* Surface-divergence recurrences, n=2l-1:
     * J_l(e)=int_e R^n dl, B_l=sum_e m_e J_l(e), d_e=(a_e-rho).m_e.
     * K1_n=(sum d_e J_l+n h^2 K1_(n-2))/(n+2), n>=1;
     * K2_n=B_(l+1)/(n+2)+(rho-q)K1_n;
     * K3_n=n h normal K1_(n-2)-B_l; K4_n=K3_n x (rp-q).
     * The n=-1 base uses the solid angle. All edge moment storage has
     * L+2 rows: K2 at l=L genuinely needs J_(L+1).
     */
    if (L > MOM_MAX_SINGULAR_TERMS) {
        K1n[0] = NAN;
        for (int d = 0; d < 3; ++d)
            K2n[0][d] = K4n[0][d] = NAN;
        return;
    }
    double n[3], e1[3], e2[3], cross[3];
    const double normalLength = norm(normal);
    for (int d = 0; d < 3; ++d) {
        e1[d] = q2[d] - q1[d];
        e2[d] = q3[d] - q1[d];
    }
    crossProduct(e1, e2, cross);
    const double area2 = norm(cross);
    if (!(area2 > 0 && normalLength > 0) || !isfinite(area2) || !isfinite(normalLength)) {
        for (unsigned int l = 0; l <= L; ++l) {
            K1n[l] = NAN;
            for (int d = 0; d < 3; ++d)
                K2n[l][d] = K4n[l][d] = NAN;
        }
        return;
    }
    for (int d = 0; d < 3; ++d)
        n[d] = normal[d] / normalLength;
    const double orientation = DotL(cross, n) >= 0 ? 1.0 : -1.0;
    const double *vertex[3]  = {q1, q2, q3};
    double delta[3], rminusq[3];
    for (int d = 0; d < 3; ++d) {
        delta[d]   = rp[d] - q1[d];
        rminusq[d] = rp[d] - q[d];
    }
    long double h             = DotL(delta, n);
    const long double scale   = fmax(norm(e1), norm(e2));
    const long double geomEps = 32.0L * DBL_EPSILON * scale;
    /* Resolve a point represented on the plane as the symmetric trace.
     * The tolerance scales with mesh units. */
    if (fabsl(h) <= geomEps) h = 0;
    long double J[MOM_MAX_SINGULAR_TERMS + 2][3];
    long double B[MOM_MAX_SINGULAR_TERMS + 2][3] = {{0}};
    long double distance[3], K1[MOM_MAX_SINGULAR_TERMS + 1];
    for (int edge = 0; edge < 3; ++edge) {
        const double *a = vertex[edge], *b = vertex[(edge + 1) % 3];
        double e[3], m[3], da[3];
        for (int d = 0; d < 3; ++d) {
            e[d]  = b[d] - a[d];
            da[d] = a[d] - rp[d];
        }
        const double length = norm(e);
        for (int d = 0; d < 3; ++d)
            e[d] /= length;
        crossProduct(e, n, m);
        for (int d = 0; d < 3; ++d)
            m[d] *= orientation;
        const long double sm = DotL(da, e), sp = sm + length;
        long double de = DotL(da, m);
        if (fabsl(de) <= geomEps) de = 0;
        distance[edge]       = de;
        const long double a2 = de * de + h * h, aa = sqrtl(a2);
        const long double Rm = hypotl(sm, aa), Rp = hypotl(sp, aa);
        if (aa > 0)
            J[0][edge] = asinhl(sp / aa) - asinhl(sm / aa);
        else if (sm > 0)
            J[0][edge] = log1pl((long double)length / sm);
        else if (sp < 0)
            J[0][edge] = log1pl(-(long double)length / sp);
        else
            J[0][edge] = INFINITY; /* Point on this closed edge. */
        long double pm = Rm, pp = Rp;
        for (unsigned int l = 1; l <= L + 1; ++l) {
            J[l][edge] = (sp * pp - sm * pm + (2 * l - 1) * ZeroProduct(a2, J[l - 1][edge])) / (2 * l);
            pm *= Rm * Rm;
            pp *= Rp * Rp;
        }
        for (unsigned int l = 0; l <= L + 1; ++l)
            for (int d = 0; d < 3; ++d)
                B[l][d] += ZeroProduct(m[d], J[l][edge]);
    }
    long double signedOmega = 0;
    if (h != 0) {
        /* Stable solid-angle formula; sign is determined by h because
         * the moment is independent of the supplied vertex winding. */
        double v[3][3];
        long double len[3];
        for (int j = 0; j < 3; ++j) {
            for (int d = 0; d < 3; ++d)
                v[j][d] = vertex[j][d] - rp[d];
            len[j] = sqrtl(DotL(v[j], v[j]));
        }
        const long double den = len[0] * len[1] * len[2] + DotL(v[0], v[1]) * len[2] + DotL(v[1], v[2]) * len[0] +
                                DotL(v[2], v[0]) * len[1];
        const long double omega = 2 * atan2l(fabsl(h) * (long double)area2, den);
        signedOmega             = copysignl(omega, h);
    }
    for (unsigned int l = 0; l <= L; ++l) {
        long double boundary = 0;
        for (int j = 0; j < 3; ++j)
            boundary += ZeroProduct(distance[j], J[l][j]);
        if (l == 0)
            K1[l] = boundary - h * signedOmega;
        else
            K1[l] = (boundary + (2 * l - 1) * h * h * K1[l - 1]) / (2 * l + 1);
        K1n[l] = (double)K1[l];
        long double K3[3];
        for (int d = 0; d < 3; ++d) {
            const long double normalTerm = l == 0 ? -n[d] * signedOmega : (2 * l - 1) * h * n[d] * K1[l - 1];
            K3[d]                        = normalTerm - B[l][d];
            K2n[l][d] = (double)(B[l + 1][d] / (2 * l + 1) + ((long double)rminusq[d] - h * n[d]) * K1[l]);
        }
        K4n[l][0] = (double)(ZeroProduct(rminusq[2], K3[1]) - ZeroProduct(rminusq[1], K3[2]));
        K4n[l][1] = (double)(ZeroProduct(rminusq[0], K3[2]) - ZeroProduct(rminusq[2], K3[0]));
        K4n[l][2] = (double)(ZeroProduct(rminusq[1], K3[0]) - ZeroProduct(rminusq[0], K3[1]));
    }
}

// MATLAB input validation. No MATLAB API calls inside FillMatrix.
#if defined(MX_HAS_INTERLEAVED_COMPLEX) && MX_HAS_INTERLEAVED_COMPLEX
#error "Build these separate-complex MEX sources with mex -R2017b."
#endif

static void MomRequire(int condition, const char *message) {
    if (!condition) mexErrMsgIdAndTxt("MoM:invalidInput", "%s", message);
}

static void MomRealArray(const mxArray *a, const char *message) {
    MomRequire(mxIsDouble(a) && !mxIsComplex(a) && !mxIsSparse(a) && mxGetNumberOfDimensions(a) == 2, message);
    const double *x = mxGetPr(a);
    for (mwSize i = 0; i < mxGetNumberOfElements(a); ++i)
        MomRequire(isfinite(x[i]), "Geometry and real parameters must be finite.");
}

static void MomUIntArray(const mxArray *a, const char *message) {
    MomRequire(mxGetClassID(a) == mxUINT32_CLASS && !mxIsComplex(a) && !mxIsSparse(a) &&
                   mxGetNumberOfDimensions(a) == 2,
               message);
}

static void MomIndexVector(const mxArray *a, mwSize count) {
    MomUIntArray(a, "Index selections must be full uint32 vectors (zero-based).");
    MomRequire(mxGetM(a) == 1 || mxGetN(a) == 1 || mxGetNumberOfElements(a) == 0,
               "Index selections must be vectors.");
    const unsigned int *v = (const unsigned int *)mxGetData(a);
    for (mwSize i = 0; i < mxGetNumberOfElements(a); ++i)
        MomRequire(v[i] < count, "A selected RWG index is out of range (indices are zero-based).");
    MomRequire(mxGetNumberOfElements(a) <= UINT_MAX, "Too many selected RWGs for this gateway.");
}

complex double MomComplexScalar(const mxArray *a, const char *name) {
    MomRequire(mxIsDouble(a) && !mxIsSparse(a) && mxGetNumberOfElements(a) == 1, name);
    const double re   = mxGetPr(a)[0];
    const double *im  = mxGetPi(a);
    const double imag = im ? im[0] : 0.0;
    MomRequire(isfinite(re) && isfinite(imag), "Complex scalar parameters must be finite.");
    return re + I * imag;
}

static void CheckGeometry(int checkSupports, const mxArray *nodes, const mxArray *normals, const mxArray *areas,
                          const mxArray *rwgs, const mxArray *lengths, const mxArray *sources,
                          const mxArray *observations) {
    MomRealArray(nodes, "Nodes must be a real full double 3-by-Nv matrix.");
    MomRealArray(normals, "Normals must be a real full double 3-by-Nt matrix.");
    MomRealArray(areas, "Areas must be a real full double vector.");
    MomRealArray(lengths, "RWG_l must be a real full double vector.");
    MomUIntArray(rwgs, "RWGs must be a full uint32 6-by-Nb matrix.");
    MomRequire(mxGetM(nodes) == 3 && mxGetM(normals) == 3 && mxGetM(rwgs) == 6,
               "Geometry layout is Nodes(3,Nv), Normals(3,Nt), RWGs(6,Nb).");
    const mwSize nv = mxGetN(nodes), nt = mxGetN(normals), nb = mxGetN(rwgs);
    MomRequire(nv <= INT_MAX && nt <= INT_MAX && nb <= UINT_MAX,
               "Mesh dimensions exceed the integer ranges used by the kernels.");
    MomRequire((mxGetM(areas) == 1 || mxGetN(areas) == 1 || !nt) &&
                   (mxGetM(lengths) == 1 || mxGetN(lengths) == 1 || !nb),
               "Areas and RWG_l must be vectors.");
    MomRequire(mxGetNumberOfElements(areas) == nt && mxGetNumberOfElements(lengths) == nb,
               "Areas and RWG_l lengths must match triangle and RWG counts.");
    const double *A = mxGetPr(areas), *ell = mxGetPr(lengths);
    const double(*normal)[3]  = (const double (*)[3])mxGetData(normals);
    const double(*v)[3]       = (const double (*)[3])mxGetData(nodes);
    const unsigned int(*b)[6] = (const unsigned int (*)[6])mxGetData(rwgs);
    for (mwSize t = 0; t < nt; ++t) {
        MomRequire(A[t] > 0.0, "Every triangle area must be positive.");
        MomRequire(fabs(norm(normal[t]) - 1.0) <= 1e-8, "Triangle normals must have unit length.");
    }
    for (mwSize i = 0; i < nb; ++i) {
        MomRequire(ell[i] > 0.0, "Every RWG edge length must be positive.");
        for (int j = 0; j < 4; ++j)
            MomRequire(b[i][j] < nv, "An RWG node index is out of range.");
        MomRequire(b[i][0] != b[i][1] && b[i][0] != b[i][3] && b[i][2] != b[i][1] && b[i][2] != b[i][3],
                   "Each RWG free vertex must differ from both shared-edge endpoints.");
        MomRequire(b[i][4] < nt && b[i][5] < nt && b[i][4] != b[i][5],
                   "Each full RWG must reference two distinct valid triangles.");
        double e[3];
        for (int d = 0; d < 3; ++d)
            e[d] = v[b[i][1]][d] - v[b[i][3]][d];
        MomRequire(fabs(norm(e) - ell[i]) <= 1e-8 * ell[i],
                   "RWG_l disagrees with the edge between RWG node rows 2 and 4.");
        if (!checkSupports) continue;
        /* Seven-input local-reaction gateways have no Tris array. Rebuild
         * each support side from its free vertex and the shared edge so
         * they receive the same area/normal checks as the field gateways. */
        for (int side = 0; side < 2; ++side) {
            const unsigned int t     = b[i][4 + side];
            const double *freeVertex = v[b[i][2 * side]];
            double u[3], w[3], cross[3];
            for (int d = 0; d < 3; ++d) {
                u[d] = v[b[i][1]][d] - freeVertex[d];
                w[d] = v[b[i][3]][d] - freeVertex[d];
            }
            crossProduct(u, w, cross);
            const double twiceArea = norm(cross);
            MomRequire(twiceArea > 0.0 && fabs(twiceArea - 2.0 * A[t]) <= 2e-8 * A[t],
                       "An RWG support triangle is degenerate or Areas disagrees with Nodes/RWGs.");
            double normalDot = 0.0;
            for (int d = 0; d < 3; ++d)
                normalDot += cross[d] * normal[t][d] / twiceArea;
            MomRequire(fabs(fabs(normalDot) - 1.0) <= 1e-8,
                       "A supplied normal is not perpendicular to its RWG support triangle.");
        }
    }
    MomIndexVector(sources, nb);
    MomIndexVector(observations, nb);
}

void MomValidateGeometry(const mxArray *nodes, const mxArray *normals, const mxArray *areas, const mxArray *rwgs,
                         const mxArray *lengths, const mxArray *sources, const mxArray *observations) {
    CheckGeometry(1, nodes, normals, areas, rwgs, lengths, sources, observations);
}

void MomValidateFieldInputs(const mxArray *const a[], int electric) {
    CheckGeometry(0, a[0], a[3], a[4], a[5], a[6], a[7], a[8]);
    MomUIntArray(a[1], "Tris must be a full uint32 3-by-Nt matrix.");
    MomRealArray(a[2], "Tri_rc must be a real full double 3-by-Nt matrix.");
    const mwSize nt = mxGetN(a[3]), nv = mxGetN(a[0]), nb = mxGetN(a[5]);
    MomRequire(mxGetM(a[1]) == 3 && mxGetN(a[1]) == nt && mxGetM(a[2]) == 3 && mxGetN(a[2]) == nt,
               "Tris and Tri_rc must have dimensions 3-by-Nt.");
    const unsigned int(*tr)[3] = (const unsigned int (*)[3])mxGetData(a[1]);
    const unsigned int(*b)[6]  = (const unsigned int (*)[6])mxGetData(a[5]);
    const double(*v)[3]        = (const double (*)[3])mxGetData(a[0]);
    const double(*rc)[3]       = (const double (*)[3])mxGetData(a[2]);
    const double(*normal)[3]   = (const double (*)[3])mxGetData(a[3]);
    const double *area         = mxGetPr(a[4]);
    for (mwSize t = 0; t < nt; ++t) {
        for (int j = 0; j < 3; ++j)
            MomRequire(tr[t][j] < nv, "A triangle node index is out of range.");
        double u[3], w[3], cross[3];
        for (int d = 0; d < 3; ++d) {
            u[d] = v[tr[t][1]][d] - v[tr[t][0]][d];
            w[d] = v[tr[t][2]][d] - v[tr[t][0]][d];
        }
        crossProduct(u, w, cross);
        const double twiceArea = norm(cross);
        MomRequire(twiceArea > 0.0 && fabs(twiceArea - 2.0 * area[t]) <= 2e-8 * area[t],
                   "A triangle is degenerate or Areas disagrees with Nodes/Tris.");
        double normalDot = 0.0;
        for (int d = 0; d < 3; ++d)
            normalDot += cross[d] * normal[t][d] / twiceArea;
        MomRequire(fabs(fabs(normalDot) - 1.0) <= 1e-8, "A supplied normal is not perpendicular to its triangle.");
        const double lengthScale = fmax(norm(u), norm(w));
        for (int d = 0; d < 3; ++d) {
            const double center = (v[tr[t][0]][d] + v[tr[t][1]][d] + v[tr[t][2]][d]) / 3.0;
            MomRequire(fabs(center - rc[t][d]) <= 1e-8 * lengthScale + 1e-14 * fabs(center),
                       "Tri_rc disagrees with the triangle centroids.");
        }
    }
    for (mwSize i = 0; i < nb; ++i) {
        for (int side = 0; side < 2; ++side) {
            const unsigned int t           = b[i][4 + side];
            const unsigned int expected[3] = {b[i][2 * side], b[i][1], b[i][3]};
            for (int j = 0; j < 3; ++j) {
                int found = 0;
                for (int h = 0; h < 3; ++h)
                    found |= (expected[j] == tr[t][h]);
                MomRequire(found, "RWG free vertices/shared edge do not match their support triangles.");
            }
        }
    }
    if (electric) {
        const complex double wavenumber = MomComplexScalar(a[9], "k must be a scalar double.");
        MomRequire(cabs(wavenumber) > 0.0,
                   "Electric reactions require nonzero k; use a controlled low-frequency limit.");
    }
}

static int MomSupportedOrder(unsigned int n) {
    return n == 1 || n == 3 || n == 4 || n == 7 || n == 21 || n == 64 || n == 144 || n == 256 || n == 576 ||
           n == 192 || n == 768 || n == 1728;
}

/* The caller owns the returned buffer and frees it after worker completion. */
double (*MomReadPlan(const mxArray *a, unsigned int *rows))[4] {
    MomRequire(mxIsDouble(a) && !mxIsComplex(a) && !mxIsSparse(a) && mxGetNumberOfDimensions(a) == 2,
               "IntegrationPlan must be a real full double P-by-4 matrix.");
    MomRequire(mxGetN(a) == 4 || mxGetNumberOfElements(a) == 0,
               "IntegrationPlan rows must be [distance,nObs,nSrc,L]; use P-by-4, not its transpose.");
    MomRequire(mxGetM(a) <= INT_MAX, "IntegrationPlan has too many rows.");
    *rows              = mxGetNumberOfElements(a) == 0 ? 0 : (unsigned int)mxGetM(a);
    const double *data = mxGetPr(a);
    double(*plan)[4]   = (double (*)[4])mxCalloc(*rows ? *rows : 1, sizeof(*plan));
    for (unsigned int i = 0; i < *rows; ++i) {
        for (unsigned int j = 0; j < 4; ++j)
            plan[i][j] = data[i + (size_t)(*rows) * j];
        MomRequire(plan[i][0] > 0.0 && !isnan(plan[i][0]) && (i == 0 || plan[i][0] > plan[i - 1][0]),
                   "IntegrationPlan thresholds must be positive and strictly increasing; final Inf is allowed.");
        for (unsigned int j = 1; j <= 2; ++j)
            MomRequire(isfinite(plan[i][j]) && plan[i][j] >= 1 && plan[i][j] <= 1728 &&
                           floor(plan[i][j]) == plan[i][j] && MomSupportedOrder((unsigned int)plan[i][j]),
                       "Supported triangle point counts: 1,3,4,7,21,64,144,256,576,192,768,1728.");
        MomRequire(isfinite(plan[i][3]) && plan[i][3] >= 0 && plan[i][3] <= 16 && floor(plan[i][3]) == plan[i][3],
                   "L must be an integer from 0 to 16.");
    }
    return plan;
}
