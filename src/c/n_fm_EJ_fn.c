// Computes <n x f_m, E^J(f_n)> including all triangle contour terms.
#include "mex.h"
#include "common.h"
#include <pthread.h> // Only the main thread may call the MATLAB API.

typedef struct {
    unsigned int mStart;
    unsigned int mStop;
    unsigned int nStart;
    unsigned int nStop;
    double *real;
    double *imag;
} ThreadStruct;

// Global input variables
double (*Nodes)[3];
unsigned int (*Tris)[3];
double (*Tri_rc)[3];
double (*Normals)[3];
double *Areas;
unsigned int (*RWGs)[6];
double *RWG_l;
unsigned int *SourceRWGs;
mwSize N;
unsigned int *ObservationRWGs;
mwSize M;
complex double k;
complex double eta;
double (*IntegrationPlan)[4];
unsigned int NoOfRows;

void *FillMatrix(void *);

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {

    // Check input and output arguments
    if (nrhs != 12) {
        mexErrMsgIdAndTxt("MATLAB:invalidNumInputs", "Invalid number of input arguments. Expected 12.");
    }
    if (nlhs > 1) {
        mexErrMsgIdAndTxt("MATLAB:maxlhs", "At most one output argument is allowed.");
    }

    MomValidateFieldInputs(prhs, 1);

    // Set pointers to the global input variables
    Nodes           = (double (*)[3])mxGetData(prhs[0]);
    Tris            = (unsigned int (*)[3])mxGetData(prhs[1]);
    Tri_rc          = (double (*)[3])mxGetData(prhs[2]);
    Normals         = (double (*)[3])mxGetData(prhs[3]);
    Areas           = (double *)mxGetData(prhs[4]);
    RWGs            = (unsigned int (*)[6])mxGetData(prhs[5]);
    RWG_l           = (double *)mxGetData(prhs[6]);
    SourceRWGs      = (unsigned int *)mxGetData(prhs[7]);
    N               = mxGetNumberOfElements(prhs[7]);
    ObservationRWGs = (unsigned int *)mxGetData(prhs[8]);
    M               = mxGetNumberOfElements(prhs[8]);
    k               = MomComplexScalar(prhs[9], "k must be a scalar double.");
    eta             = MomComplexScalar(prhs[10], "eta must be a scalar double.");
    IntegrationPlan = MomReadPlan(prhs[11], &NoOfRows);

    // Allocate memory for global output variable and point to it
    plhs[0]      = mxCreateDoubleMatrix(M, N, mxCOMPLEX);
    double *real = mxGetPr(plhs[0]);
    double *imag = mxGetPi(plhs[0]);

    int NoOfAvailableProcs = getNumberOfCores();
    if (NoOfAvailableProcs < 1) NoOfAvailableProcs = 1;
    mwSize workItems = M > N ? M : N;
    if (M == 0 || N == 0) {
        mxFree(IntegrationPlan);
        return;
    }
    if ((mwSize)NoOfAvailableProcs > workItems) NoOfAvailableProcs = (int)workItems;
    int ReturnCode;

    pthread_t Threads[NoOfAvailableProcs];
    ThreadStruct ThreadData[NoOfAvailableProcs];
    bool ThreadStarted[NoOfAvailableProcs];
    for (int n = 0; n < NoOfAvailableProcs; n++) {
        if (M > N) {
            ThreadData[n].mStart = n * M / NoOfAvailableProcs;
            ThreadData[n].mStop  = (n + 1) * M / NoOfAvailableProcs;
            ThreadData[n].nStart = 0;
            ThreadData[n].nStop  = N;
            ThreadData[n].real   = real;
            ThreadData[n].imag   = imag;
        } else {
            ThreadData[n].mStart = 0;
            ThreadData[n].mStop  = M;
            ThreadData[n].nStart = n * N / NoOfAvailableProcs;
            ThreadData[n].nStop  = (n + 1) * N / NoOfAvailableProcs;
            ThreadData[n].real   = real;
            ThreadData[n].imag   = imag;
        }

        if (NoOfAvailableProcs == 1) {
            ThreadStarted[n] = false;
            FillMatrix(&ThreadData[n]);
            continue;
        }
        ReturnCode       = pthread_create(&Threads[n], NULL, FillMatrix, (void *)&ThreadData[n]);
        ThreadStarted[n] = (ReturnCode == 0);
        if (!ThreadStarted[n]) FillMatrix((void *)&ThreadData[n]);
    }

    bool JoinFailed = false;
    for (int n = 0; n < NoOfAvailableProcs; n++) {
        if (ThreadStarted[n]) {
            ReturnCode = pthread_join(Threads[n], NULL);
            if (ReturnCode != 0) JoinFailed = true;
        }
    }
    if (JoinFailed) mexErrMsgIdAndTxt("MoM:threadJoin", "Could not join a worker thread.");
    mxFree(IntegrationPlan);
    IntegrationPlan = NULL;
}

static unsigned int ContourOrder(IntSetting settings) {
    if (settings.OrderObs == 192) return 16;
    if (settings.OrderObs == 768) return 32;
    if (settings.OrderObs == 1728) return 48;
    if (settings.Default) return 1;
    if (settings.OrderObs <= 4) return 4;
    if (settings.OrderObs <= 21) return 12;
    if (settings.OrderObs <= 64) return 16;
    if (settings.OrderObs <= 144) return 24;
    if (settings.OrderObs <= 256) return 32;
    return 48;
}

static unsigned int UpdateContourRule(IntSetting Settings, double x[], double w[]) {
    unsigned int Order = ContourOrder(Settings);
    LineRule(Order, x, w);
    if (Settings.OrderObs == 192 || Settings.OrderObs == 768 || Settings.OrderObs == 1728) {
        // Grade both endpoints and include the change of variable in w.
        for (unsigned int j = 0; j < Order; j++) {
            double t = x[j];
            x[j]     = t * t * t * (10.0 + t * (-15.0 + 6.0 * t));
            w[j] *= 30.0 * t * t * (1.0 - t) * (1.0 - t);
        }
    }
    return Order;
}

// Scalar potential along one observation edge. Midpoint sampling alone
// misses the variation near an edge or vertex shared with the source.
static complex double ContourIntegral(const double a[], const double b[], const double m[], const double n[],
                                      const double p[], const double q[], const double q1n[], const double q2n[],
                                      const double q3n[], const double Normal[], double Area, IntSetting Settings,
                                      unsigned int Order, const double x[], const double w[]) {

    double K1n[MOM_MAX_SINGULAR_TERMS + 1];
    double K2n[MOM_MAX_SINGULAR_TERMS + 1][3];
    double K4n[MOM_MAX_SINGULAR_TERMS + 1][3];
    double rp[3], rq[3], TempVec[3], TempVec2[3];
    complex double Integral   = 0.0;
    const complex double k_sq = k * k;

    for (unsigned int j = 0; j < Order; j++) {
        for (int d = 0; d < 3; d++) {
            rp[d]      = (1.0 - x[j]) * a[d] + x[j] * b[d];
            TempVec[d] = rp[d] - p[d];
        }
        crossProduct(n, TempVec, TempVec2);

        complex double G_static2 = 0.0;
        complex double Factor    = 1.0;
        if (Settings.NumTerms > 0) {
            if (Settings.NumTerms > 0) {
                ComputeSingularTerms(q1n, q2n, q3n, Normal, rp, q, K1n, K2n, K4n, Settings.NumTerms);
            }
            for (unsigned int l = 0; l < Settings.NumTerms; l++) {
                if (l > 0) Factor *= -k_sq / ((2 * l) * (2 * l - 1));
                G_static2 += Factor * K1n[l];
            }
            G_static2 /= 4.0 * M_PI * Area;
        }

        complex double G = G_static2;
        for (unsigned int i = 0; i < Settings.OrderSrc; i++) {
            const double *Pt = Settings.RuleSrc.Pts[i];
            for (int d = 0; d < 3; d++) {
                rq[d]      = Pt[0] * q1n[d] + Pt[1] * q2n[d] + Pt[2] * q3n[d];
                TempVec[d] = rp[d] - rq[d];
            }
            G += Settings.RuleSrc.w[i] * G_dynamic(k, norm(TempVec), Settings.NumTerms);
        }
        Integral += w[j] * (TempVec2[0] * m[0] + TempVec2[1] * m[1] + TempVec2[2] * m[2]) * G;
    }
    return Integral;
}

void *FillMatrix(void *arg) {

    ThreadStruct *ThreadData = (ThreadStruct *)arg;

    unsigned int mStart, mStop, nStart, nStop;
    mStart = ThreadData->mStart;
    mStop  = ThreadData->mStop;
    nStart = ThreadData->nStart;
    nStop  = ThreadData->nStop;

    // Create additional (local) program variables
    unsigned int Index;
    double Temp;
    double TempVec[3];
    double TempVec2[3];
    complex double cTemp;

    int TmPlus;
    int TmMinus;
    double lm;

    int TnPlus;
    int TnMinus;
    double ln;

    double n_p[3];
    double r1p[3];
    double r2p[3];
    double r3p[3];
    double r23p[3];
    double r31p[3];
    double r21p[3];
    double L1p;
    double L2p;
    double L3p;
    double r1cp[3];
    double r2cp[3];
    double r3cp[3];
    double m1p[3];
    double m2p[3];
    double m3p[3];

    double n_m[3];
    double r1m[3];
    double r2m[3];
    double r3m[3];
    double r23m[3];
    double r31m[3];
    double r21m[3];
    double L1m;
    double L2m;
    double L3m;
    double r1cm[3];
    double r2cm[3];
    double r3cm[3];
    double m1m[3];
    double m2m[3];
    double m3m[3];

    double rp[3];
    double rq[3];
    double p[3];
    double q[3];
    double R;
    complex double G;
    complex double G_static1[3];
    double q1m[3];
    double q2m[3];
    double q3m[3];
    double q1n[3];
    double q2n[3];
    double q3n[3];
    double Normal[3];
    double Area;

    complex double Factor;

    complex double k_sq = k * k;

    IntSetting Settings;

    complex double MatEl;
    mwSize Count;

    // Cache the contour rule locally for each worker.
    unsigned int LastOrder = 0, Order = 0;
    double x[48], w[48];

    for (unsigned int m = mStart; m < mStop; m++) {
        TmPlus  = RWGs[ObservationRWGs[m]][4];
        n_p[0]  = Normals[TmPlus][0];
        n_p[1]  = Normals[TmPlus][1];
        n_p[2]  = Normals[TmPlus][2];
        Index   = Tris[TmPlus][0];
        r1p[0]  = Nodes[Index][0];
        r1p[1]  = Nodes[Index][1];
        r1p[2]  = Nodes[Index][2];
        Index   = Tris[TmPlus][1];
        r2p[0]  = Nodes[Index][0];
        r2p[1]  = Nodes[Index][1];
        r2p[2]  = Nodes[Index][2];
        Index   = Tris[TmPlus][2];
        r3p[0]  = Nodes[Index][0];
        r3p[1]  = Nodes[Index][1];
        r3p[2]  = Nodes[Index][2];
        r23p[0] = r2p[0] - r3p[0];
        r23p[1] = r2p[1] - r3p[1];
        r23p[2] = r2p[2] - r3p[2];
        L1p     = norm(r23p);
        r1cp[0] = 0.5 * (r2p[0] + r3p[0]);
        r1cp[1] = 0.5 * (r2p[1] + r3p[1]);
        r1cp[2] = 0.5 * (r2p[2] + r3p[2]);
        r31p[0] = r3p[0] - r1p[0];
        r31p[1] = r3p[1] - r1p[1];
        r31p[2] = r3p[2] - r1p[2];
        L2p     = norm(r31p);
        r2cp[0] = 0.5 * (r3p[0] + r1p[0]);
        r2cp[1] = 0.5 * (r3p[1] + r1p[1]);
        r2cp[2] = 0.5 * (r3p[2] + r1p[2]);
        r21p[0] = r2p[0] - r1p[0];
        r21p[1] = r2p[1] - r1p[1];
        r21p[2] = r2p[2] - r1p[2];
        L3p     = norm(r21p);
        r3cp[0] = 0.5 * (r2p[0] + r1p[0]);
        r3cp[1] = 0.5 * (r2p[1] + r1p[1]);
        r3cp[2] = 0.5 * (r2p[2] + r1p[2]);
        crossProduct(r23p, r21p, TempVec);
        crossProduct(TempVec, r23p, m1p);
        Temp   = norm(m1p);
        m1p[0] = m1p[0] / Temp;
        m1p[1] = m1p[1] / Temp;
        m1p[2] = m1p[2] / Temp;
        crossProduct(r23p, r31p, TempVec);
        crossProduct(TempVec, r31p, m2p);
        Temp   = norm(m2p);
        m2p[0] = m2p[0] / Temp;
        m2p[1] = m2p[1] / Temp;
        m2p[2] = m2p[2] / Temp;
        crossProduct(r21p, r31p, TempVec);
        crossProduct(r21p, TempVec, m3p);
        Temp   = norm(m3p);
        m3p[0] = m3p[0] / Temp;
        m3p[1] = m3p[1] / Temp;
        m3p[2] = m3p[2] / Temp;

        TmMinus = RWGs[ObservationRWGs[m]][5];
        n_m[0]  = Normals[TmMinus][0];
        n_m[1]  = Normals[TmMinus][1];
        n_m[2]  = Normals[TmMinus][2];
        Index   = Tris[TmMinus][0];
        r1m[0]  = Nodes[Index][0];
        r1m[1]  = Nodes[Index][1];
        r1m[2]  = Nodes[Index][2];
        Index   = Tris[TmMinus][1];
        r2m[0]  = Nodes[Index][0];
        r2m[1]  = Nodes[Index][1];
        r2m[2]  = Nodes[Index][2];
        Index   = Tris[TmMinus][2];
        r3m[0]  = Nodes[Index][0];
        r3m[1]  = Nodes[Index][1];
        r3m[2]  = Nodes[Index][2];
        r23m[0] = r2m[0] - r3m[0];
        r23m[1] = r2m[1] - r3m[1];
        r23m[2] = r2m[2] - r3m[2];
        L1m     = norm(r23m);
        r1cm[0] = 0.5 * (r2m[0] + r3m[0]);
        r1cm[1] = 0.5 * (r2m[1] + r3m[1]);
        r1cm[2] = 0.5 * (r2m[2] + r3m[2]);
        r31m[0] = r3m[0] - r1m[0];
        r31m[1] = r3m[1] - r1m[1];
        r31m[2] = r3m[2] - r1m[2];
        L2m     = norm(r31m);
        r2cm[0] = 0.5 * (r3m[0] + r1m[0]);
        r2cm[1] = 0.5 * (r3m[1] + r1m[1]);
        r2cm[2] = 0.5 * (r3m[2] + r1m[2]);
        r21m[0] = r2m[0] - r1m[0];
        r21m[1] = r2m[1] - r1m[1];
        r21m[2] = r2m[2] - r1m[2];
        L3m     = norm(r21m);
        r3cm[0] = 0.5 * (r2m[0] + r1m[0]);
        r3cm[1] = 0.5 * (r2m[1] + r1m[1]);
        r3cm[2] = 0.5 * (r2m[2] + r1m[2]);
        crossProduct(r23m, r21m, TempVec);
        crossProduct(TempVec, r23m, m1m);
        Temp   = norm(m1m);
        m1m[0] = m1m[0] / Temp;
        m1m[1] = m1m[1] / Temp;
        m1m[2] = m1m[2] / Temp;
        crossProduct(r23m, r31m, TempVec);
        crossProduct(TempVec, r31m, m2m);
        Temp   = norm(m2m);
        m2m[0] = m2m[0] / Temp;
        m2m[1] = m2m[1] / Temp;
        m2m[2] = m2m[2] / Temp;
        crossProduct(r21m, r31m, TempVec);
        crossProduct(r21m, TempVec, m3m);
        Temp   = norm(m3m);
        m3m[0] = m3m[0] / Temp;
        m3m[1] = m3m[1] / Temp;
        m3m[2] = m3m[2] / Temp;

        lm = RWG_l[ObservationRWGs[m]];

        for (unsigned int n = nStart; n < nStop; n++) {
            TnPlus  = RWGs[SourceRWGs[n]][4];
            TnMinus = RWGs[SourceRWGs[n]][5];
            ln      = RWG_l[SourceRWGs[n]];

            MatEl = 0.0 + I * 0.0;
            Count = n * M + m;

            // Consider contributions to Tm⁺ from Tn⁺
            rp[0] = Tri_rc[TmPlus][0];
            rp[1] = Tri_rc[TmPlus][1];
            rp[2] = Tri_rc[TmPlus][2];

            rq[0] = Tri_rc[TnPlus][0];
            rq[1] = Tri_rc[TnPlus][1];
            rq[2] = Tri_rc[TnPlus][2];

            TempVec[0] = rp[0] - rq[0];
            TempVec[1] = rp[1] - rq[1];
            TempVec[2] = rp[2] - rq[2];

            R = norm(TempVec);

            Index = RWGs[ObservationRWGs[m]][0];
            p[0]  = Nodes[Index][0];
            p[1]  = Nodes[Index][1];
            p[2]  = Nodes[Index][2];

            Index = RWGs[SourceRWGs[n]][0];
            q[0]  = Nodes[Index][0];
            q[1]  = Nodes[Index][1];
            q[2]  = Nodes[Index][2];

            cTemp = -0.25 * I * k * eta * lm * ln;

            Settings = GetIntegrationSettings(R, IntegrationPlan, NoOfRows);

            if (Settings.Default) {
                G           = cexp(-I * k * R) / (4.0 * M_PI * R);
                TempVec2[0] = rp[0] - p[0];
                TempVec2[1] = rp[1] - p[1];
                TempVec2[2] = rp[2] - p[2];
                crossProduct(n_p, TempVec2, TempVec);
                MatEl += cTemp *
                         (TempVec[0] * (rq[0] - q[0]) + TempVec[1] * (rq[1] - q[1]) + TempVec[2] * (rq[2] - q[2])) *
                         G;

                rp[0]       = r1cp[0];
                rp[1]       = r1cp[1];
                rp[2]       = r1cp[2];
                TempVec[0]  = rp[0] - rq[0];
                TempVec[1]  = rp[1] - rq[1];
                TempVec[2]  = rp[2] - rq[2];
                R           = norm(TempVec);
                G           = cexp(-I * k * R) / (4.0 * M_PI * R);
                TempVec2[0] = rp[0] - p[0];
                TempVec2[1] = rp[1] - p[1];
                TempVec2[2] = rp[2] - p[2];
                crossProduct(n_p, TempVec2, TempVec);
                MatEl += 2 * cTemp / (k * k * Areas[TmPlus]) * L1p *
                         (TempVec[0] * m1p[0] + TempVec[1] * m1p[1] + TempVec[2] * m1p[2]) * G;

                rp[0]       = r2cp[0];
                rp[1]       = r2cp[1];
                rp[2]       = r2cp[2];
                TempVec[0]  = rp[0] - rq[0];
                TempVec[1]  = rp[1] - rq[1];
                TempVec[2]  = rp[2] - rq[2];
                R           = norm(TempVec);
                G           = cexp(-I * k * R) / (4.0 * M_PI * R);
                TempVec2[0] = rp[0] - p[0];
                TempVec2[1] = rp[1] - p[1];
                TempVec2[2] = rp[2] - p[2];
                crossProduct(n_p, TempVec2, TempVec);
                MatEl += 2 * cTemp / (k * k * Areas[TmPlus]) * L2p *
                         (TempVec[0] * m2p[0] + TempVec[1] * m2p[1] + TempVec[2] * m2p[2]) * G;

                rp[0]       = r3cp[0];
                rp[1]       = r3cp[1];
                rp[2]       = r3cp[2];
                TempVec[0]  = rp[0] - rq[0];
                TempVec[1]  = rp[1] - rq[1];
                TempVec[2]  = rp[2] - rq[2];
                R           = norm(TempVec);
                G           = cexp(-I * k * R) / (4.0 * M_PI * R);
                TempVec2[0] = rp[0] - p[0];
                TempVec2[1] = rp[1] - p[1];
                TempVec2[2] = rp[2] - p[2];
                crossProduct(n_p, TempVec2, TempVec);
                MatEl += 2 * cTemp / (k * k * Areas[TmPlus]) * L3p *
                         (TempVec[0] * m3p[0] + TempVec[1] * m3p[1] + TempVec[2] * m3p[2]) * G;
            } else {
                double K1n[Settings.NumTerms + 1];
                double K2n[Settings.NumTerms + 1][3];
                double K4n[Settings.NumTerms + 1][3];

                Index  = Tris[TmPlus][0];
                q1m[0] = Nodes[Index][0];
                q1m[1] = Nodes[Index][1];
                q1m[2] = Nodes[Index][2];

                Index  = Tris[TmPlus][1];
                q2m[0] = Nodes[Index][0];
                q2m[1] = Nodes[Index][1];
                q2m[2] = Nodes[Index][2];

                Index  = Tris[TmPlus][2];
                q3m[0] = Nodes[Index][0];
                q3m[1] = Nodes[Index][1];
                q3m[2] = Nodes[Index][2];

                Index  = Tris[TnPlus][0];
                q1n[0] = Nodes[Index][0];
                q1n[1] = Nodes[Index][1];
                q1n[2] = Nodes[Index][2];

                Index  = Tris[TnPlus][1];
                q2n[0] = Nodes[Index][0];
                q2n[1] = Nodes[Index][1];
                q2n[2] = Nodes[Index][2];

                Index  = Tris[TnPlus][2];
                q3n[0] = Nodes[Index][0];
                q3n[1] = Nodes[Index][1];
                q3n[2] = Nodes[Index][2];

                Normal[0] = Normals[TnPlus][0];
                Normal[1] = Normals[TnPlus][1];
                Normal[2] = Normals[TnPlus][2];

                Area = Areas[TnPlus];

                for (unsigned int j = 0; j < Settings.OrderObs; j++) {
                    rp[0] = Settings.RuleObs.Pts[j][0] * q1m[0] + Settings.RuleObs.Pts[j][1] * q2m[0] +
                            Settings.RuleObs.Pts[j][2] * q3m[0];
                    rp[1] = Settings.RuleObs.Pts[j][0] * q1m[1] + Settings.RuleObs.Pts[j][1] * q2m[1] +
                            Settings.RuleObs.Pts[j][2] * q3m[1];
                    rp[2] = Settings.RuleObs.Pts[j][0] * q1m[2] + Settings.RuleObs.Pts[j][1] * q2m[2] +
                            Settings.RuleObs.Pts[j][2] * q3m[2];

                    if (Settings.NumTerms > 0) {
                        ComputeSingularTerms(q1n, q2n, q3n, Normal, rp, q, K1n, K2n, K4n, Settings.NumTerms);
                    }

                    G_static1[0] = 0.0 + 0.0 * I;
                    G_static1[1] = 0.0 + 0.0 * I;
                    G_static1[2] = 0.0 + 0.0 * I;
                    Factor       = 1.0 + 0.0 * I;
                    for (int l = 0; l < (int)(Settings.NumTerms); l++) {
                        if (l > 0) {
                            Factor *= -(k_sq / ((2 * l) * (2 * l - 1)));
                        }
                        G_static1[0] += Factor * K2n[l][0];
                        G_static1[1] += Factor * K2n[l][1];
                        G_static1[2] += Factor * K2n[l][2];
                    }
                    G_static1[0] /= (4 * M_PI * Area);
                    G_static1[1] /= (4 * M_PI * Area);
                    G_static1[2] /= (4 * M_PI * Area);

                    TempVec2[0] = rp[0] - p[0];
                    TempVec2[1] = rp[1] - p[1];
                    TempVec2[2] = rp[2] - p[2];

                    crossProduct(n_p, TempVec2, TempVec2);

                    for (unsigned int i = 0; i < Settings.OrderSrc; i++) {
                        rq[0] = Settings.RuleSrc.Pts[i][0] * q1n[0] + Settings.RuleSrc.Pts[i][1] * q2n[0] +
                                Settings.RuleSrc.Pts[i][2] * q3n[0];
                        rq[1] = Settings.RuleSrc.Pts[i][0] * q1n[1] + Settings.RuleSrc.Pts[i][1] * q2n[1] +
                                Settings.RuleSrc.Pts[i][2] * q3n[1];
                        rq[2] = Settings.RuleSrc.Pts[i][0] * q1n[2] + Settings.RuleSrc.Pts[i][1] * q2n[2] +
                                Settings.RuleSrc.Pts[i][2] * q3n[2];

                        TempVec[0] = rp[0] - rq[0];
                        TempVec[1] = rp[1] - rq[1];
                        TempVec[2] = rp[2] - rq[2];

                        R = norm(TempVec);

                        G = G_dynamic(k, R, Settings.NumTerms);

                        MatEl += Settings.RuleSrc.w[i] * Settings.RuleObs.w[j] * cTemp *
                                 (TempVec2[0] * (rq[0] - q[0]) + TempVec2[1] * (rq[1] - q[1]) +
                                  TempVec2[2] * (rq[2] - q[2])) *
                                 G;
                    }
                    MatEl += cTemp * Settings.RuleObs.w[j] *
                             (TempVec2[0] * G_static1[0] + TempVec2[1] * G_static1[1] + TempVec2[2] * G_static1[2]);
                }

                // Integrate all three edges of the observation triangle.
                if (LastOrder != Settings.OrderObs) {
                    LastOrder = Settings.OrderObs;
                    Order     = UpdateContourRule(Settings, x, w);
                }
                Factor = 2.0 * cTemp / (k_sq * Areas[TmPlus]);
                MatEl +=
                    Factor * L1p *
                    ContourIntegral(r2p, r3p, m1p, n_p, p, q, q1n, q2n, q3n, Normal, Area, Settings, Order, x, w);
                MatEl +=
                    Factor * L2p *
                    ContourIntegral(r3p, r1p, m2p, n_p, p, q, q1n, q2n, q3n, Normal, Area, Settings, Order, x, w);
                MatEl +=
                    Factor * L3p *
                    ContourIntegral(r1p, r2p, m3p, n_p, p, q, q1n, q2n, q3n, Normal, Area, Settings, Order, x, w);
            }

            // Consider contributions to Tm⁺ from Tn⁻
            rp[0] = Tri_rc[TmPlus][0];
            rp[1] = Tri_rc[TmPlus][1];
            rp[2] = Tri_rc[TmPlus][2];

            rq[0] = Tri_rc[TnMinus][0];
            rq[1] = Tri_rc[TnMinus][1];
            rq[2] = Tri_rc[TnMinus][2];

            TempVec[0] = rp[0] - rq[0];
            TempVec[1] = rp[1] - rq[1];
            TempVec[2] = rp[2] - rq[2];

            R = norm(TempVec);

            Index = RWGs[ObservationRWGs[m]][0];
            p[0]  = Nodes[Index][0];
            p[1]  = Nodes[Index][1];
            p[2]  = Nodes[Index][2];

            Index = RWGs[SourceRWGs[n]][2];
            q[0]  = Nodes[Index][0];
            q[1]  = Nodes[Index][1];
            q[2]  = Nodes[Index][2];

            cTemp = 0.25 * I * k * eta * lm * ln;

            Settings = GetIntegrationSettings(R, IntegrationPlan, NoOfRows);

            if (Settings.Default) {
                G           = cexp(-I * k * R) / (4.0 * M_PI * R);
                TempVec2[0] = rp[0] - p[0];
                TempVec2[1] = rp[1] - p[1];
                TempVec2[2] = rp[2] - p[2];
                crossProduct(n_p, TempVec2, TempVec);
                MatEl += cTemp *
                         (TempVec[0] * (rq[0] - q[0]) + TempVec[1] * (rq[1] - q[1]) + TempVec[2] * (rq[2] - q[2])) *
                         G;

                rp[0]       = r1cp[0];
                rp[1]       = r1cp[1];
                rp[2]       = r1cp[2];
                TempVec[0]  = rp[0] - rq[0];
                TempVec[1]  = rp[1] - rq[1];
                TempVec[2]  = rp[2] - rq[2];
                R           = norm(TempVec);
                G           = cexp(-I * k * R) / (4.0 * M_PI * R);
                TempVec2[0] = rp[0] - p[0];
                TempVec2[1] = rp[1] - p[1];
                TempVec2[2] = rp[2] - p[2];
                crossProduct(n_p, TempVec2, TempVec);
                MatEl += 2 * cTemp / (k * k * Areas[TmPlus]) * L1p *
                         (TempVec[0] * m1p[0] + TempVec[1] * m1p[1] + TempVec[2] * m1p[2]) * G;

                rp[0]       = r2cp[0];
                rp[1]       = r2cp[1];
                rp[2]       = r2cp[2];
                TempVec[0]  = rp[0] - rq[0];
                TempVec[1]  = rp[1] - rq[1];
                TempVec[2]  = rp[2] - rq[2];
                R           = norm(TempVec);
                G           = cexp(-I * k * R) / (4.0 * M_PI * R);
                TempVec2[0] = rp[0] - p[0];
                TempVec2[1] = rp[1] - p[1];
                TempVec2[2] = rp[2] - p[2];
                crossProduct(n_p, TempVec2, TempVec);
                MatEl += 2 * cTemp / (k * k * Areas[TmPlus]) * L2p *
                         (TempVec[0] * m2p[0] + TempVec[1] * m2p[1] + TempVec[2] * m2p[2]) * G;

                rp[0]       = r3cp[0];
                rp[1]       = r3cp[1];
                rp[2]       = r3cp[2];
                TempVec[0]  = rp[0] - rq[0];
                TempVec[1]  = rp[1] - rq[1];
                TempVec[2]  = rp[2] - rq[2];
                R           = norm(TempVec);
                G           = cexp(-I * k * R) / (4.0 * M_PI * R);
                TempVec2[0] = rp[0] - p[0];
                TempVec2[1] = rp[1] - p[1];
                TempVec2[2] = rp[2] - p[2];
                crossProduct(n_p, TempVec2, TempVec);
                MatEl += 2 * cTemp / (k * k * Areas[TmPlus]) * L3p *
                         (TempVec[0] * m3p[0] + TempVec[1] * m3p[1] + TempVec[2] * m3p[2]) * G;
            } else {
                double K1n[Settings.NumTerms + 1];
                double K2n[Settings.NumTerms + 1][3];
                double K4n[Settings.NumTerms + 1][3];

                Index  = Tris[TmPlus][0];
                q1m[0] = Nodes[Index][0];
                q1m[1] = Nodes[Index][1];
                q1m[2] = Nodes[Index][2];

                Index  = Tris[TmPlus][1];
                q2m[0] = Nodes[Index][0];
                q2m[1] = Nodes[Index][1];
                q2m[2] = Nodes[Index][2];

                Index  = Tris[TmPlus][2];
                q3m[0] = Nodes[Index][0];
                q3m[1] = Nodes[Index][1];
                q3m[2] = Nodes[Index][2];

                Index  = Tris[TnMinus][0];
                q1n[0] = Nodes[Index][0];
                q1n[1] = Nodes[Index][1];
                q1n[2] = Nodes[Index][2];

                Index  = Tris[TnMinus][1];
                q2n[0] = Nodes[Index][0];
                q2n[1] = Nodes[Index][1];
                q2n[2] = Nodes[Index][2];

                Index  = Tris[TnMinus][2];
                q3n[0] = Nodes[Index][0];
                q3n[1] = Nodes[Index][1];
                q3n[2] = Nodes[Index][2];

                Normal[0] = Normals[TnMinus][0];
                Normal[1] = Normals[TnMinus][1];
                Normal[2] = Normals[TnMinus][2];

                Area = Areas[TnMinus];

                for (unsigned int j = 0; j < Settings.OrderObs; j++) {
                    rp[0] = Settings.RuleObs.Pts[j][0] * q1m[0] + Settings.RuleObs.Pts[j][1] * q2m[0] +
                            Settings.RuleObs.Pts[j][2] * q3m[0];
                    rp[1] = Settings.RuleObs.Pts[j][0] * q1m[1] + Settings.RuleObs.Pts[j][1] * q2m[1] +
                            Settings.RuleObs.Pts[j][2] * q3m[1];
                    rp[2] = Settings.RuleObs.Pts[j][0] * q1m[2] + Settings.RuleObs.Pts[j][1] * q2m[2] +
                            Settings.RuleObs.Pts[j][2] * q3m[2];

                    if (Settings.NumTerms > 0) {
                        ComputeSingularTerms(q1n, q2n, q3n, Normal, rp, q, K1n, K2n, K4n, Settings.NumTerms);
                    }

                    G_static1[0] = 0.0 + 0.0 * I;
                    G_static1[1] = 0.0 + 0.0 * I;
                    G_static1[2] = 0.0 + 0.0 * I;
                    Factor       = 1.0 + 0.0 * I;
                    for (int l = 0; l < (int)(Settings.NumTerms); l++) {
                        if (l > 0) {
                            Factor *= -(k_sq / ((2 * l) * (2 * l - 1)));
                        }
                        G_static1[0] += Factor * K2n[l][0];
                        G_static1[1] += Factor * K2n[l][1];
                        G_static1[2] += Factor * K2n[l][2];
                    }
                    G_static1[0] /= (4 * M_PI * Area);
                    G_static1[1] /= (4 * M_PI * Area);
                    G_static1[2] /= (4 * M_PI * Area);

                    TempVec2[0] = rp[0] - p[0];
                    TempVec2[1] = rp[1] - p[1];
                    TempVec2[2] = rp[2] - p[2];

                    crossProduct(n_p, TempVec2, TempVec2);

                    for (unsigned int i = 0; i < Settings.OrderSrc; i++) {
                        rq[0] = Settings.RuleSrc.Pts[i][0] * q1n[0] + Settings.RuleSrc.Pts[i][1] * q2n[0] +
                                Settings.RuleSrc.Pts[i][2] * q3n[0];
                        rq[1] = Settings.RuleSrc.Pts[i][0] * q1n[1] + Settings.RuleSrc.Pts[i][1] * q2n[1] +
                                Settings.RuleSrc.Pts[i][2] * q3n[1];
                        rq[2] = Settings.RuleSrc.Pts[i][0] * q1n[2] + Settings.RuleSrc.Pts[i][1] * q2n[2] +
                                Settings.RuleSrc.Pts[i][2] * q3n[2];

                        TempVec[0] = rp[0] - rq[0];
                        TempVec[1] = rp[1] - rq[1];
                        TempVec[2] = rp[2] - rq[2];

                        R = norm(TempVec);

                        G = G_dynamic(k, R, Settings.NumTerms);

                        MatEl += Settings.RuleSrc.w[i] * Settings.RuleObs.w[j] * cTemp *
                                 (TempVec2[0] * (rq[0] - q[0]) + TempVec2[1] * (rq[1] - q[1]) +
                                  TempVec2[2] * (rq[2] - q[2])) *
                                 G;
                    }
                    MatEl += cTemp * Settings.RuleObs.w[j] *
                             (TempVec2[0] * G_static1[0] + TempVec2[1] * G_static1[1] + TempVec2[2] * G_static1[2]);
                }

                // Integrate all three edges of the observation triangle.
                if (LastOrder != Settings.OrderObs) {
                    LastOrder = Settings.OrderObs;
                    Order     = UpdateContourRule(Settings, x, w);
                }
                Factor = 2.0 * cTemp / (k_sq * Areas[TmPlus]);
                MatEl +=
                    Factor * L1p *
                    ContourIntegral(r2p, r3p, m1p, n_p, p, q, q1n, q2n, q3n, Normal, Area, Settings, Order, x, w);
                MatEl +=
                    Factor * L2p *
                    ContourIntegral(r3p, r1p, m2p, n_p, p, q, q1n, q2n, q3n, Normal, Area, Settings, Order, x, w);
                MatEl +=
                    Factor * L3p *
                    ContourIntegral(r1p, r2p, m3p, n_p, p, q, q1n, q2n, q3n, Normal, Area, Settings, Order, x, w);
            }

            // Consider contributions to Tm⁻ from Tn⁺
            rp[0] = Tri_rc[TmMinus][0];
            rp[1] = Tri_rc[TmMinus][1];
            rp[2] = Tri_rc[TmMinus][2];

            rq[0] = Tri_rc[TnPlus][0];
            rq[1] = Tri_rc[TnPlus][1];
            rq[2] = Tri_rc[TnPlus][2];

            TempVec[0] = rp[0] - rq[0];
            TempVec[1] = rp[1] - rq[1];
            TempVec[2] = rp[2] - rq[2];

            R = norm(TempVec);

            Index = RWGs[ObservationRWGs[m]][2];
            p[0]  = Nodes[Index][0];
            p[1]  = Nodes[Index][1];
            p[2]  = Nodes[Index][2];

            Index = RWGs[SourceRWGs[n]][0];
            q[0]  = Nodes[Index][0];
            q[1]  = Nodes[Index][1];
            q[2]  = Nodes[Index][2];

            cTemp = 0.25 * I * k * eta * lm * ln;

            Settings = GetIntegrationSettings(R, IntegrationPlan, NoOfRows);

            if (Settings.Default) {
                G           = cexp(-I * k * R) / (4.0 * M_PI * R);
                TempVec2[0] = rp[0] - p[0];
                TempVec2[1] = rp[1] - p[1];
                TempVec2[2] = rp[2] - p[2];
                crossProduct(n_m, TempVec2, TempVec);
                MatEl += cTemp *
                         (TempVec[0] * (rq[0] - q[0]) + TempVec[1] * (rq[1] - q[1]) + TempVec[2] * (rq[2] - q[2])) *
                         G;

                rp[0]       = r1cm[0];
                rp[1]       = r1cm[1];
                rp[2]       = r1cm[2];
                TempVec[0]  = rp[0] - rq[0];
                TempVec[1]  = rp[1] - rq[1];
                TempVec[2]  = rp[2] - rq[2];
                R           = norm(TempVec);
                G           = cexp(-I * k * R) / (4.0 * M_PI * R);
                TempVec2[0] = rp[0] - p[0];
                TempVec2[1] = rp[1] - p[1];
                TempVec2[2] = rp[2] - p[2];
                crossProduct(n_m, TempVec2, TempVec);
                MatEl += 2 * cTemp / (k * k * Areas[TmMinus]) * L1m *
                         (TempVec[0] * m1m[0] + TempVec[1] * m1m[1] + TempVec[2] * m1m[2]) * G;

                rp[0]       = r2cm[0];
                rp[1]       = r2cm[1];
                rp[2]       = r2cm[2];
                TempVec[0]  = rp[0] - rq[0];
                TempVec[1]  = rp[1] - rq[1];
                TempVec[2]  = rp[2] - rq[2];
                R           = norm(TempVec);
                G           = cexp(-I * k * R) / (4.0 * M_PI * R);
                TempVec2[0] = rp[0] - p[0];
                TempVec2[1] = rp[1] - p[1];
                TempVec2[2] = rp[2] - p[2];
                crossProduct(n_m, TempVec2, TempVec);
                MatEl += 2 * cTemp / (k * k * Areas[TmMinus]) * L2m *
                         (TempVec[0] * m2m[0] + TempVec[1] * m2m[1] + TempVec[2] * m2m[2]) * G;

                rp[0]       = r3cm[0];
                rp[1]       = r3cm[1];
                rp[2]       = r3cm[2];
                TempVec[0]  = rp[0] - rq[0];
                TempVec[1]  = rp[1] - rq[1];
                TempVec[2]  = rp[2] - rq[2];
                R           = norm(TempVec);
                G           = cexp(-I * k * R) / (4.0 * M_PI * R);
                TempVec2[0] = rp[0] - p[0];
                TempVec2[1] = rp[1] - p[1];
                TempVec2[2] = rp[2] - p[2];
                crossProduct(n_m, TempVec2, TempVec);
                MatEl += 2 * cTemp / (k * k * Areas[TmMinus]) * L3m *
                         (TempVec[0] * m3m[0] + TempVec[1] * m3m[1] + TempVec[2] * m3m[2]) * G;
            } else {
                double K1n[Settings.NumTerms + 1];
                double K2n[Settings.NumTerms + 1][3];
                double K4n[Settings.NumTerms + 1][3];

                Index  = Tris[TmMinus][0];
                q1m[0] = Nodes[Index][0];
                q1m[1] = Nodes[Index][1];
                q1m[2] = Nodes[Index][2];

                Index  = Tris[TmMinus][1];
                q2m[0] = Nodes[Index][0];
                q2m[1] = Nodes[Index][1];
                q2m[2] = Nodes[Index][2];

                Index  = Tris[TmMinus][2];
                q3m[0] = Nodes[Index][0];
                q3m[1] = Nodes[Index][1];
                q3m[2] = Nodes[Index][2];

                Index  = Tris[TnPlus][0];
                q1n[0] = Nodes[Index][0];
                q1n[1] = Nodes[Index][1];
                q1n[2] = Nodes[Index][2];

                Index  = Tris[TnPlus][1];
                q2n[0] = Nodes[Index][0];
                q2n[1] = Nodes[Index][1];
                q2n[2] = Nodes[Index][2];

                Index  = Tris[TnPlus][2];
                q3n[0] = Nodes[Index][0];
                q3n[1] = Nodes[Index][1];
                q3n[2] = Nodes[Index][2];

                Normal[0] = Normals[TnPlus][0];
                Normal[1] = Normals[TnPlus][1];
                Normal[2] = Normals[TnPlus][2];

                Area = Areas[TnPlus];

                for (unsigned int j = 0; j < Settings.OrderObs; j++) {
                    rp[0] = Settings.RuleObs.Pts[j][0] * q1m[0] + Settings.RuleObs.Pts[j][1] * q2m[0] +
                            Settings.RuleObs.Pts[j][2] * q3m[0];
                    rp[1] = Settings.RuleObs.Pts[j][0] * q1m[1] + Settings.RuleObs.Pts[j][1] * q2m[1] +
                            Settings.RuleObs.Pts[j][2] * q3m[1];
                    rp[2] = Settings.RuleObs.Pts[j][0] * q1m[2] + Settings.RuleObs.Pts[j][1] * q2m[2] +
                            Settings.RuleObs.Pts[j][2] * q3m[2];

                    if (Settings.NumTerms > 0) {
                        ComputeSingularTerms(q1n, q2n, q3n, Normal, rp, q, K1n, K2n, K4n, Settings.NumTerms);
                    }

                    G_static1[0] = 0.0 + 0.0 * I;
                    G_static1[1] = 0.0 + 0.0 * I;
                    G_static1[2] = 0.0 + 0.0 * I;
                    Factor       = 1.0 + 0.0 * I;
                    for (int l = 0; l < (int)(Settings.NumTerms); l++) {
                        if (l > 0) {
                            Factor *= -(k_sq / ((2 * l) * (2 * l - 1)));
                        }
                        G_static1[0] += Factor * K2n[l][0];
                        G_static1[1] += Factor * K2n[l][1];
                        G_static1[2] += Factor * K2n[l][2];
                    }
                    G_static1[0] /= (4 * M_PI * Area);
                    G_static1[1] /= (4 * M_PI * Area);
                    G_static1[2] /= (4 * M_PI * Area);

                    TempVec2[0] = rp[0] - p[0];
                    TempVec2[1] = rp[1] - p[1];
                    TempVec2[2] = rp[2] - p[2];

                    crossProduct(n_m, TempVec2, TempVec2);

                    for (unsigned int i = 0; i < Settings.OrderSrc; i++) {
                        rq[0] = Settings.RuleSrc.Pts[i][0] * q1n[0] + Settings.RuleSrc.Pts[i][1] * q2n[0] +
                                Settings.RuleSrc.Pts[i][2] * q3n[0];
                        rq[1] = Settings.RuleSrc.Pts[i][0] * q1n[1] + Settings.RuleSrc.Pts[i][1] * q2n[1] +
                                Settings.RuleSrc.Pts[i][2] * q3n[1];
                        rq[2] = Settings.RuleSrc.Pts[i][0] * q1n[2] + Settings.RuleSrc.Pts[i][1] * q2n[2] +
                                Settings.RuleSrc.Pts[i][2] * q3n[2];

                        TempVec[0] = rp[0] - rq[0];
                        TempVec[1] = rp[1] - rq[1];
                        TempVec[2] = rp[2] - rq[2];

                        R = norm(TempVec);

                        G = G_dynamic(k, R, Settings.NumTerms);

                        MatEl += Settings.RuleSrc.w[i] * Settings.RuleObs.w[j] * cTemp *
                                 (TempVec2[0] * (rq[0] - q[0]) + TempVec2[1] * (rq[1] - q[1]) +
                                  TempVec2[2] * (rq[2] - q[2])) *
                                 G;
                    }
                    MatEl += cTemp * Settings.RuleObs.w[j] *
                             (TempVec2[0] * G_static1[0] + TempVec2[1] * G_static1[1] + TempVec2[2] * G_static1[2]);
                }

                // Integrate all three edges of the observation triangle.
                if (LastOrder != Settings.OrderObs) {
                    LastOrder = Settings.OrderObs;
                    Order     = UpdateContourRule(Settings, x, w);
                }
                Factor = 2.0 * cTemp / (k_sq * Areas[TmMinus]);
                MatEl +=
                    Factor * L1m *
                    ContourIntegral(r2m, r3m, m1m, n_m, p, q, q1n, q2n, q3n, Normal, Area, Settings, Order, x, w);
                MatEl +=
                    Factor * L2m *
                    ContourIntegral(r3m, r1m, m2m, n_m, p, q, q1n, q2n, q3n, Normal, Area, Settings, Order, x, w);
                MatEl +=
                    Factor * L3m *
                    ContourIntegral(r1m, r2m, m3m, n_m, p, q, q1n, q2n, q3n, Normal, Area, Settings, Order, x, w);
            }

            // Consider contributions to Tm⁻ from Tn⁻
            rp[0] = Tri_rc[TmMinus][0];
            rp[1] = Tri_rc[TmMinus][1];
            rp[2] = Tri_rc[TmMinus][2];

            rq[0] = Tri_rc[TnMinus][0];
            rq[1] = Tri_rc[TnMinus][1];
            rq[2] = Tri_rc[TnMinus][2];

            TempVec[0] = rp[0] - rq[0];
            TempVec[1] = rp[1] - rq[1];
            TempVec[2] = rp[2] - rq[2];

            R = norm(TempVec);

            Index = RWGs[ObservationRWGs[m]][2];
            p[0]  = Nodes[Index][0];
            p[1]  = Nodes[Index][1];
            p[2]  = Nodes[Index][2];

            Index = RWGs[SourceRWGs[n]][2];
            q[0]  = Nodes[Index][0];
            q[1]  = Nodes[Index][1];
            q[2]  = Nodes[Index][2];

            cTemp = -0.25 * I * k * eta * lm * ln;

            Settings = GetIntegrationSettings(R, IntegrationPlan, NoOfRows);

            if (Settings.Default) {
                G           = cexp(-I * k * R) / (4.0 * M_PI * R);
                TempVec2[0] = rp[0] - p[0];
                TempVec2[1] = rp[1] - p[1];
                TempVec2[2] = rp[2] - p[2];
                crossProduct(n_m, TempVec2, TempVec);
                MatEl += cTemp *
                         (TempVec[0] * (rq[0] - q[0]) + TempVec[1] * (rq[1] - q[1]) + TempVec[2] * (rq[2] - q[2])) *
                         G;

                rp[0]       = r1cm[0];
                rp[1]       = r1cm[1];
                rp[2]       = r1cm[2];
                TempVec[0]  = rp[0] - rq[0];
                TempVec[1]  = rp[1] - rq[1];
                TempVec[2]  = rp[2] - rq[2];
                R           = norm(TempVec);
                G           = cexp(-I * k * R) / (4.0 * M_PI * R);
                TempVec2[0] = rp[0] - p[0];
                TempVec2[1] = rp[1] - p[1];
                TempVec2[2] = rp[2] - p[2];
                crossProduct(n_m, TempVec2, TempVec);
                MatEl += 2 * cTemp / (k * k * Areas[TmMinus]) * L1m *
                         (TempVec[0] * m1m[0] + TempVec[1] * m1m[1] + TempVec[2] * m1m[2]) * G;

                rp[0]       = r2cm[0];
                rp[1]       = r2cm[1];
                rp[2]       = r2cm[2];
                TempVec[0]  = rp[0] - rq[0];
                TempVec[1]  = rp[1] - rq[1];
                TempVec[2]  = rp[2] - rq[2];
                R           = norm(TempVec);
                G           = cexp(-I * k * R) / (4.0 * M_PI * R);
                TempVec2[0] = rp[0] - p[0];
                TempVec2[1] = rp[1] - p[1];
                TempVec2[2] = rp[2] - p[2];
                crossProduct(n_m, TempVec2, TempVec);
                MatEl += 2 * cTemp / (k * k * Areas[TmMinus]) * L2m *
                         (TempVec[0] * m2m[0] + TempVec[1] * m2m[1] + TempVec[2] * m2m[2]) * G;

                rp[0]       = r3cm[0];
                rp[1]       = r3cm[1];
                rp[2]       = r3cm[2];
                TempVec[0]  = rp[0] - rq[0];
                TempVec[1]  = rp[1] - rq[1];
                TempVec[2]  = rp[2] - rq[2];
                R           = norm(TempVec);
                G           = cexp(-I * k * R) / (4.0 * M_PI * R);
                TempVec2[0] = rp[0] - p[0];
                TempVec2[1] = rp[1] - p[1];
                TempVec2[2] = rp[2] - p[2];
                crossProduct(n_m, TempVec2, TempVec);
                MatEl += 2 * cTemp / (k * k * Areas[TmMinus]) * L3m *
                         (TempVec[0] * m3m[0] + TempVec[1] * m3m[1] + TempVec[2] * m3m[2]) * G;
            } else {
                double K1n[Settings.NumTerms + 1];
                double K2n[Settings.NumTerms + 1][3];
                double K4n[Settings.NumTerms + 1][3];

                Index  = Tris[TmMinus][0];
                q1m[0] = Nodes[Index][0];
                q1m[1] = Nodes[Index][1];
                q1m[2] = Nodes[Index][2];

                Index  = Tris[TmMinus][1];
                q2m[0] = Nodes[Index][0];
                q2m[1] = Nodes[Index][1];
                q2m[2] = Nodes[Index][2];

                Index  = Tris[TmMinus][2];
                q3m[0] = Nodes[Index][0];
                q3m[1] = Nodes[Index][1];
                q3m[2] = Nodes[Index][2];

                Index  = Tris[TnMinus][0];
                q1n[0] = Nodes[Index][0];
                q1n[1] = Nodes[Index][1];
                q1n[2] = Nodes[Index][2];

                Index  = Tris[TnMinus][1];
                q2n[0] = Nodes[Index][0];
                q2n[1] = Nodes[Index][1];
                q2n[2] = Nodes[Index][2];

                Index  = Tris[TnMinus][2];
                q3n[0] = Nodes[Index][0];
                q3n[1] = Nodes[Index][1];
                q3n[2] = Nodes[Index][2];

                Normal[0] = Normals[TnMinus][0];
                Normal[1] = Normals[TnMinus][1];
                Normal[2] = Normals[TnMinus][2];

                Area = Areas[TnMinus];

                for (unsigned int j = 0; j < Settings.OrderObs; j++) {
                    rp[0] = Settings.RuleObs.Pts[j][0] * q1m[0] + Settings.RuleObs.Pts[j][1] * q2m[0] +
                            Settings.RuleObs.Pts[j][2] * q3m[0];
                    rp[1] = Settings.RuleObs.Pts[j][0] * q1m[1] + Settings.RuleObs.Pts[j][1] * q2m[1] +
                            Settings.RuleObs.Pts[j][2] * q3m[1];
                    rp[2] = Settings.RuleObs.Pts[j][0] * q1m[2] + Settings.RuleObs.Pts[j][1] * q2m[2] +
                            Settings.RuleObs.Pts[j][2] * q3m[2];

                    if (Settings.NumTerms > 0) {
                        ComputeSingularTerms(q1n, q2n, q3n, Normal, rp, q, K1n, K2n, K4n, Settings.NumTerms);
                    }

                    G_static1[0] = 0.0 + 0.0 * I;
                    G_static1[1] = 0.0 + 0.0 * I;
                    G_static1[2] = 0.0 + 0.0 * I;
                    Factor       = 1.0 + 0.0 * I;
                    for (int l = 0; l < (int)(Settings.NumTerms); l++) {
                        if (l > 0) {
                            Factor *= -(k_sq / ((2 * l) * (2 * l - 1)));
                        }
                        G_static1[0] += Factor * K2n[l][0];
                        G_static1[1] += Factor * K2n[l][1];
                        G_static1[2] += Factor * K2n[l][2];
                    }
                    G_static1[0] /= (4 * M_PI * Area);
                    G_static1[1] /= (4 * M_PI * Area);
                    G_static1[2] /= (4 * M_PI * Area);

                    TempVec2[0] = rp[0] - p[0];
                    TempVec2[1] = rp[1] - p[1];
                    TempVec2[2] = rp[2] - p[2];

                    crossProduct(n_m, TempVec2, TempVec2);

                    for (unsigned int i = 0; i < Settings.OrderSrc; i++) {
                        rq[0] = Settings.RuleSrc.Pts[i][0] * q1n[0] + Settings.RuleSrc.Pts[i][1] * q2n[0] +
                                Settings.RuleSrc.Pts[i][2] * q3n[0];
                        rq[1] = Settings.RuleSrc.Pts[i][0] * q1n[1] + Settings.RuleSrc.Pts[i][1] * q2n[1] +
                                Settings.RuleSrc.Pts[i][2] * q3n[1];
                        rq[2] = Settings.RuleSrc.Pts[i][0] * q1n[2] + Settings.RuleSrc.Pts[i][1] * q2n[2] +
                                Settings.RuleSrc.Pts[i][2] * q3n[2];

                        TempVec[0] = rp[0] - rq[0];
                        TempVec[1] = rp[1] - rq[1];
                        TempVec[2] = rp[2] - rq[2];

                        R = norm(TempVec);

                        G = G_dynamic(k, R, Settings.NumTerms);

                        MatEl += Settings.RuleSrc.w[i] * Settings.RuleObs.w[j] * cTemp *
                                 (TempVec2[0] * (rq[0] - q[0]) + TempVec2[1] * (rq[1] - q[1]) +
                                  TempVec2[2] * (rq[2] - q[2])) *
                                 G;
                    }
                    MatEl += cTemp * Settings.RuleObs.w[j] *
                             (TempVec2[0] * G_static1[0] + TempVec2[1] * G_static1[1] + TempVec2[2] * G_static1[2]);
                }

                // Integrate all three edges of the observation triangle.
                if (LastOrder != Settings.OrderObs) {
                    LastOrder = Settings.OrderObs;
                    Order     = UpdateContourRule(Settings, x, w);
                }
                Factor = 2.0 * cTemp / (k_sq * Areas[TmMinus]);
                MatEl +=
                    Factor * L1m *
                    ContourIntegral(r2m, r3m, m1m, n_m, p, q, q1n, q2n, q3n, Normal, Area, Settings, Order, x, w);
                MatEl +=
                    Factor * L2m *
                    ContourIntegral(r3m, r1m, m2m, n_m, p, q, q1n, q2n, q3n, Normal, Area, Settings, Order, x, w);
                MatEl +=
                    Factor * L3m *
                    ContourIntegral(r1m, r2m, m3m, n_m, p, q, q1n, q2n, q3n, Normal, Area, Settings, Order, x, w);
            }
            ThreadData->real[Count] = creal(MatEl);
            ThreadData->imag[Count] = cimag(MatEl);
        }
    }
    return NULL;
}
