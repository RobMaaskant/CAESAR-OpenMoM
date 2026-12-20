// Computes the reaction <fm, E^J(fn)>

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

void *FillMatrix(void *arg) {

    ThreadStruct *ThreadData = (ThreadStruct *)arg;

    unsigned int mStart, mStop, nStart, nStop;
    mStart = ThreadData->mStart;
    mStop  = ThreadData->mStop;
    nStart = ThreadData->nStart;
    nStop  = ThreadData->nStop;

    // Create additional (local) program variables
    double rp[3];
    double rq[3];
    double Temp[3];
    double p[3];
    double q[3];
    double R;
    complex double G;
    complex double MatEl;
    complex double Gtemp1, Gtemp2;
    double q1m[3];
    double q2m[3];
    double q3m[3];
    double q1n[3];
    double q2n[3];
    double q3n[3];
    double Normal[3];
    double Area;

    IntSetting Settings;

    complex double k_sq = k * k;

    mwSize Index;

    for (unsigned int m = mStart; m < mStop; m++) {
        int TmPlus  = RWGs[ObservationRWGs[m]][4];
        int TmMinus = RWGs[ObservationRWGs[m]][5];
        double lm   = RWG_l[ObservationRWGs[m]];

        for (unsigned int n = nStart; n < nStop; n++) {
            int TnPlus  = RWGs[SourceRWGs[n]][4];
            int TnMinus = RWGs[SourceRWGs[n]][5];
            double ln   = RWG_l[SourceRWGs[n]];

            MatEl = 0.0 + I * 0.0;
            Index = n * M + m;

            // Consider contributions to Tm⁺ from Tn⁺
            rp[0] = Tri_rc[TmPlus][0];
            rp[1] = Tri_rc[TmPlus][1];
            rp[2] = Tri_rc[TmPlus][2];

            p[0] = Nodes[RWGs[ObservationRWGs[m]][0]][0];
            p[1] = Nodes[RWGs[ObservationRWGs[m]][0]][1];
            p[2] = Nodes[RWGs[ObservationRWGs[m]][0]][2];

            q[0] = Nodes[RWGs[SourceRWGs[n]][0]][0];
            q[1] = Nodes[RWGs[SourceRWGs[n]][0]][1];
            q[2] = Nodes[RWGs[SourceRWGs[n]][0]][2];

            rq[0] = Tri_rc[TnPlus][0];
            rq[1] = Tri_rc[TnPlus][1];
            rq[2] = Tri_rc[TnPlus][2];

            Temp[0] = rp[0] - rq[0];
            Temp[1] = rp[1] - rq[1];
            Temp[2] = rp[2] - rq[2];

            R = norm(Temp);

            Settings = GetIntegrationSettings(R, IntegrationPlan, NoOfRows);

            if (Settings.Default) {
                G = cexp(-I * k * R) / (4.0 * M_PI * R);
                MatEl += -0.25 * I * k * eta * lm * ln *
                         (((rp[0] - p[0]) * (rq[0] - q[0]) + (rp[1] - p[1]) * (rq[1] - q[1]) +
                           (rp[2] - p[2]) * (rq[2] - q[2])) -
                          4.0 / (k * k)) *
                         G;
            } else {
                double K1n[Settings.NumTerms + 1];
                double K2n[Settings.NumTerms + 1][3];
                double K4n[Settings.NumTerms + 1][3];

                q1m[0] = Nodes[Tris[TmPlus][0]][0];
                q1m[1] = Nodes[Tris[TmPlus][0]][1];
                q1m[2] = Nodes[Tris[TmPlus][0]][2];

                q2m[0] = Nodes[Tris[TmPlus][1]][0];
                q2m[1] = Nodes[Tris[TmPlus][1]][1];
                q2m[2] = Nodes[Tris[TmPlus][1]][2];

                q3m[0] = Nodes[Tris[TmPlus][2]][0];
                q3m[1] = Nodes[Tris[TmPlus][2]][1];
                q3m[2] = Nodes[Tris[TmPlus][2]][2];

                q1n[0] = Nodes[Tris[TnPlus][0]][0];
                q1n[1] = Nodes[Tris[TnPlus][0]][1];
                q1n[2] = Nodes[Tris[TnPlus][0]][2];

                q2n[0] = Nodes[Tris[TnPlus][1]][0];
                q2n[1] = Nodes[Tris[TnPlus][1]][1];
                q2n[2] = Nodes[Tris[TnPlus][1]][2];

                q3n[0] = Nodes[Tris[TnPlus][2]][0];
                q3n[1] = Nodes[Tris[TnPlus][2]][1];
                q3n[2] = Nodes[Tris[TnPlus][2]][2];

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

                    Gtemp2                = 0.0 + 0.0 * I;
                    complex double Factor = 1.0 + 0.0 * I;
                    for (int l = 0; l < (int)(Settings.NumTerms); l++) {
                        if (l > 0) {
                            Factor *= -(k_sq / ((2 * l) * (2 * l - 1)));
                        }
                        Gtemp2 += Factor * ((rp[0] - p[0]) * K2n[l][0] + (rp[1] - p[1]) * K2n[l][1] +
                                            (rp[2] - p[2]) * K2n[l][2] - 4.0 * K1n[l] / k_sq);
                    }

                    for (unsigned int i = 0; i < Settings.OrderSrc; i++) {
                        rq[0] = Settings.RuleSrc.Pts[i][0] * q1n[0] + Settings.RuleSrc.Pts[i][1] * q2n[0] +
                                Settings.RuleSrc.Pts[i][2] * q3n[0];
                        rq[1] = Settings.RuleSrc.Pts[i][0] * q1n[1] + Settings.RuleSrc.Pts[i][1] * q2n[1] +
                                Settings.RuleSrc.Pts[i][2] * q3n[1];
                        rq[2] = Settings.RuleSrc.Pts[i][0] * q1n[2] + Settings.RuleSrc.Pts[i][1] * q2n[2] +
                                Settings.RuleSrc.Pts[i][2] * q3n[2];

                        Temp[0] = rp[0] - rq[0];
                        Temp[1] = rp[1] - rq[1];
                        Temp[2] = rp[2] - rq[2];

                        R = norm(Temp);

                        G = G_dynamic(k, R, Settings.NumTerms);

                        Gtemp1 = (((rp[0] - p[0]) * (rq[0] - q[0]) + (rp[1] - p[1]) * (rq[1] - q[1]) +
                                   (rp[2] - p[2]) * (rq[2] - q[2])) -
                                  4.0 / k_sq) *
                                 G;

                        MatEl += -0.25 * Settings.RuleSrc.w[i] * Settings.RuleObs.w[j] * I * k * eta * lm * ln *
                                 (Gtemp1 + Gtemp2 / (4.0 * M_PI * Area));
                    }
                }
            }

            // Consider contributions to Tm⁺ from Tn-
            rp[0] = Tri_rc[TmPlus][0];
            rp[1] = Tri_rc[TmPlus][1];
            rp[2] = Tri_rc[TmPlus][2];

            p[0] = Nodes[RWGs[ObservationRWGs[m]][0]][0];
            p[1] = Nodes[RWGs[ObservationRWGs[m]][0]][1];
            p[2] = Nodes[RWGs[ObservationRWGs[m]][0]][2];

            q[0] = Nodes[RWGs[SourceRWGs[n]][2]][0];
            q[1] = Nodes[RWGs[SourceRWGs[n]][2]][1];
            q[2] = Nodes[RWGs[SourceRWGs[n]][2]][2];

            rq[0] = Tri_rc[TnMinus][0];
            rq[1] = Tri_rc[TnMinus][1];
            rq[2] = Tri_rc[TnMinus][2];

            Temp[0] = rp[0] - rq[0];
            Temp[1] = rp[1] - rq[1];
            Temp[2] = rp[2] - rq[2];

            R = norm(Temp);

            Settings = GetIntegrationSettings(R, IntegrationPlan, NoOfRows);

            if (Settings.Default) {
                G = cexp(-I * k * R) / (4.0 * M_PI * R);
                MatEl -= -0.25 * I * k * eta * lm * ln *
                         (((rp[0] - p[0]) * (rq[0] - q[0]) + (rp[1] - p[1]) * (rq[1] - q[1]) +
                           (rp[2] - p[2]) * (rq[2] - q[2])) -
                          4.0 / (k * k)) *
                         G;
            } else {
                double K1n[Settings.NumTerms + 1];
                double K2n[Settings.NumTerms + 1][3];
                double K4n[Settings.NumTerms + 1][3];

                q1m[0] = Nodes[Tris[TmPlus][0]][0];
                q1m[1] = Nodes[Tris[TmPlus][0]][1];
                q1m[2] = Nodes[Tris[TmPlus][0]][2];

                q2m[0] = Nodes[Tris[TmPlus][1]][0];
                q2m[1] = Nodes[Tris[TmPlus][1]][1];
                q2m[2] = Nodes[Tris[TmPlus][1]][2];

                q3m[0] = Nodes[Tris[TmPlus][2]][0];
                q3m[1] = Nodes[Tris[TmPlus][2]][1];
                q3m[2] = Nodes[Tris[TmPlus][2]][2];

                q1n[0] = Nodes[Tris[TnMinus][0]][0];
                q1n[1] = Nodes[Tris[TnMinus][0]][1];
                q1n[2] = Nodes[Tris[TnMinus][0]][2];

                q2n[0] = Nodes[Tris[TnMinus][1]][0];
                q2n[1] = Nodes[Tris[TnMinus][1]][1];
                q2n[2] = Nodes[Tris[TnMinus][1]][2];

                q3n[0] = Nodes[Tris[TnMinus][2]][0];
                q3n[1] = Nodes[Tris[TnMinus][2]][1];
                q3n[2] = Nodes[Tris[TnMinus][2]][2];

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

                    Gtemp2                = 0.0 + 0.0 * I;
                    complex double Factor = 1.0 + 0.0 * I;
                    for (int l = 0; l < (int)(Settings.NumTerms); l++) {
                        if (l > 0) {
                            Factor *= -(k_sq / ((2 * l) * (2 * l - 1)));
                        }
                        Gtemp2 += Factor * ((rp[0] - p[0]) * K2n[l][0] + (rp[1] - p[1]) * K2n[l][1] +
                                            (rp[2] - p[2]) * K2n[l][2] - 4.0 * K1n[l] / k_sq);
                    }

                    for (unsigned int i = 0; i < Settings.OrderSrc; i++) {
                        rq[0] = Settings.RuleSrc.Pts[i][0] * q1n[0] + Settings.RuleSrc.Pts[i][1] * q2n[0] +
                                Settings.RuleSrc.Pts[i][2] * q3n[0];
                        rq[1] = Settings.RuleSrc.Pts[i][0] * q1n[1] + Settings.RuleSrc.Pts[i][1] * q2n[1] +
                                Settings.RuleSrc.Pts[i][2] * q3n[1];
                        rq[2] = Settings.RuleSrc.Pts[i][0] * q1n[2] + Settings.RuleSrc.Pts[i][1] * q2n[2] +
                                Settings.RuleSrc.Pts[i][2] * q3n[2];

                        Temp[0] = rp[0] - rq[0];
                        Temp[1] = rp[1] - rq[1];
                        Temp[2] = rp[2] - rq[2];

                        R = norm(Temp);

                        G = G_dynamic(k, R, Settings.NumTerms);

                        Gtemp1 = (((rp[0] - p[0]) * (rq[0] - q[0]) + (rp[1] - p[1]) * (rq[1] - q[1]) +
                                   (rp[2] - p[2]) * (rq[2] - q[2])) -
                                  4.0 / k_sq) *
                                 G;

                        MatEl -= -0.25 * Settings.RuleSrc.w[i] * Settings.RuleObs.w[j] * I * k * eta * lm * ln *
                                 (Gtemp1 + Gtemp2 / (4.0 * M_PI * Area));
                    }
                }
            }

            // Consider contributions to Tm- from Tn+
            rp[0] = Tri_rc[TmMinus][0];
            rp[1] = Tri_rc[TmMinus][1];
            rp[2] = Tri_rc[TmMinus][2];

            p[0] = Nodes[RWGs[ObservationRWGs[m]][2]][0];
            p[1] = Nodes[RWGs[ObservationRWGs[m]][2]][1];
            p[2] = Nodes[RWGs[ObservationRWGs[m]][2]][2];

            q[0] = Nodes[RWGs[SourceRWGs[n]][0]][0];
            q[1] = Nodes[RWGs[SourceRWGs[n]][0]][1];
            q[2] = Nodes[RWGs[SourceRWGs[n]][0]][2];

            rq[0] = Tri_rc[TnPlus][0];
            rq[1] = Tri_rc[TnPlus][1];
            rq[2] = Tri_rc[TnPlus][2];

            Temp[0] = rp[0] - rq[0];
            Temp[1] = rp[1] - rq[1];
            Temp[2] = rp[2] - rq[2];

            R = norm(Temp);

            Settings = GetIntegrationSettings(R, IntegrationPlan, NoOfRows);

            if (Settings.Default) {
                G = cexp(-I * k * R) / (4.0 * M_PI * R);
                MatEl -= -0.25 * I * k * eta * lm * ln *
                         (((rp[0] - p[0]) * (rq[0] - q[0]) + (rp[1] - p[1]) * (rq[1] - q[1]) +
                           (rp[2] - p[2]) * (rq[2] - q[2])) -
                          4.0 / (k * k)) *
                         G;
            } else {
                double K1n[Settings.NumTerms + 1];
                double K2n[Settings.NumTerms + 1][3];
                double K4n[Settings.NumTerms + 1][3];

                q1m[0] = Nodes[Tris[TmMinus][0]][0];
                q1m[1] = Nodes[Tris[TmMinus][0]][1];
                q1m[2] = Nodes[Tris[TmMinus][0]][2];

                q2m[0] = Nodes[Tris[TmMinus][1]][0];
                q2m[1] = Nodes[Tris[TmMinus][1]][1];
                q2m[2] = Nodes[Tris[TmMinus][1]][2];

                q3m[0] = Nodes[Tris[TmMinus][2]][0];
                q3m[1] = Nodes[Tris[TmMinus][2]][1];
                q3m[2] = Nodes[Tris[TmMinus][2]][2];

                q1n[0] = Nodes[Tris[TnPlus][0]][0];
                q1n[1] = Nodes[Tris[TnPlus][0]][1];
                q1n[2] = Nodes[Tris[TnPlus][0]][2];

                q2n[0] = Nodes[Tris[TnPlus][1]][0];
                q2n[1] = Nodes[Tris[TnPlus][1]][1];
                q2n[2] = Nodes[Tris[TnPlus][1]][2];

                q3n[0] = Nodes[Tris[TnPlus][2]][0];
                q3n[1] = Nodes[Tris[TnPlus][2]][1];
                q3n[2] = Nodes[Tris[TnPlus][2]][2];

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

                    Gtemp2                = 0.0 + 0.0 * I;
                    complex double Factor = 1.0 + 0.0 * I;
                    for (int l = 0; l < (int)(Settings.NumTerms); l++) {
                        if (l > 0) {
                            Factor *= -(k_sq / ((2 * l) * (2 * l - 1)));
                        }
                        Gtemp2 += Factor * ((rp[0] - p[0]) * K2n[l][0] + (rp[1] - p[1]) * K2n[l][1] +
                                            (rp[2] - p[2]) * K2n[l][2] - 4.0 * K1n[l] / k_sq);
                    }

                    for (unsigned int i = 0; i < Settings.OrderSrc; i++) {
                        rq[0] = Settings.RuleSrc.Pts[i][0] * q1n[0] + Settings.RuleSrc.Pts[i][1] * q2n[0] +
                                Settings.RuleSrc.Pts[i][2] * q3n[0];
                        rq[1] = Settings.RuleSrc.Pts[i][0] * q1n[1] + Settings.RuleSrc.Pts[i][1] * q2n[1] +
                                Settings.RuleSrc.Pts[i][2] * q3n[1];
                        rq[2] = Settings.RuleSrc.Pts[i][0] * q1n[2] + Settings.RuleSrc.Pts[i][1] * q2n[2] +
                                Settings.RuleSrc.Pts[i][2] * q3n[2];

                        Temp[0] = rp[0] - rq[0];
                        Temp[1] = rp[1] - rq[1];
                        Temp[2] = rp[2] - rq[2];

                        R = norm(Temp);

                        G = G_dynamic(k, R, Settings.NumTerms);

                        Gtemp1 = (((rp[0] - p[0]) * (rq[0] - q[0]) + (rp[1] - p[1]) * (rq[1] - q[1]) +
                                   (rp[2] - p[2]) * (rq[2] - q[2])) -
                                  4.0 / k_sq) *
                                 G;

                        MatEl -= -0.25 * Settings.RuleSrc.w[i] * Settings.RuleObs.w[j] * I * k * eta * lm * ln *
                                 (Gtemp1 + Gtemp2 / (4.0 * M_PI * Area));
                    }
                }
            }

            // Consider contributions to Tm- from Tn-
            rp[0] = Tri_rc[TmMinus][0];
            rp[1] = Tri_rc[TmMinus][1];
            rp[2] = Tri_rc[TmMinus][2];

            p[0] = Nodes[RWGs[ObservationRWGs[m]][2]][0];
            p[1] = Nodes[RWGs[ObservationRWGs[m]][2]][1];
            p[2] = Nodes[RWGs[ObservationRWGs[m]][2]][2];

            q[0] = Nodes[RWGs[SourceRWGs[n]][2]][0];
            q[1] = Nodes[RWGs[SourceRWGs[n]][2]][1];
            q[2] = Nodes[RWGs[SourceRWGs[n]][2]][2];

            rq[0] = Tri_rc[TnMinus][0];
            rq[1] = Tri_rc[TnMinus][1];
            rq[2] = Tri_rc[TnMinus][2];

            Temp[0] = rp[0] - rq[0];
            Temp[1] = rp[1] - rq[1];
            Temp[2] = rp[2] - rq[2];

            R = norm(Temp);

            Settings = GetIntegrationSettings(R, IntegrationPlan, NoOfRows);

            if (Settings.Default) {
                G = cexp(-I * k * R) / (4.0 * M_PI * R);
                MatEl += -0.25 * I * k * eta * lm * ln *
                         (((rp[0] - p[0]) * (rq[0] - q[0]) + (rp[1] - p[1]) * (rq[1] - q[1]) +
                           (rp[2] - p[2]) * (rq[2] - q[2])) -
                          4.0 / (k * k)) *
                         G;
            } else {
                double K1n[Settings.NumTerms + 1];
                double K2n[Settings.NumTerms + 1][3];
                double K4n[Settings.NumTerms + 1][3];

                q1m[0] = Nodes[Tris[TmMinus][0]][0];
                q1m[1] = Nodes[Tris[TmMinus][0]][1];
                q1m[2] = Nodes[Tris[TmMinus][0]][2];

                q2m[0] = Nodes[Tris[TmMinus][1]][0];
                q2m[1] = Nodes[Tris[TmMinus][1]][1];
                q2m[2] = Nodes[Tris[TmMinus][1]][2];

                q3m[0] = Nodes[Tris[TmMinus][2]][0];
                q3m[1] = Nodes[Tris[TmMinus][2]][1];
                q3m[2] = Nodes[Tris[TmMinus][2]][2];

                q1n[0] = Nodes[Tris[TnMinus][0]][0];
                q1n[1] = Nodes[Tris[TnMinus][0]][1];
                q1n[2] = Nodes[Tris[TnMinus][0]][2];

                q2n[0] = Nodes[Tris[TnMinus][1]][0];
                q2n[1] = Nodes[Tris[TnMinus][1]][1];
                q2n[2] = Nodes[Tris[TnMinus][1]][2];

                q3n[0] = Nodes[Tris[TnMinus][2]][0];
                q3n[1] = Nodes[Tris[TnMinus][2]][1];
                q3n[2] = Nodes[Tris[TnMinus][2]][2];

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

                    Gtemp2                = 0.0 + 0.0 * I;
                    complex double Factor = 1.0 + 0.0 * I;
                    for (int l = 0; l < (int)(Settings.NumTerms); l++) {
                        if (l > 0) {
                            Factor *= -(k_sq / ((2 * l) * (2 * l - 1)));
                        }
                        Gtemp2 += Factor * ((rp[0] - p[0]) * K2n[l][0] + (rp[1] - p[1]) * K2n[l][1] +
                                            (rp[2] - p[2]) * K2n[l][2] - 4.0 * K1n[l] / k_sq);
                    }

                    for (unsigned int i = 0; i < Settings.OrderSrc; i++) {
                        rq[0] = Settings.RuleSrc.Pts[i][0] * q1n[0] + Settings.RuleSrc.Pts[i][1] * q2n[0] +
                                Settings.RuleSrc.Pts[i][2] * q3n[0];
                        rq[1] = Settings.RuleSrc.Pts[i][0] * q1n[1] + Settings.RuleSrc.Pts[i][1] * q2n[1] +
                                Settings.RuleSrc.Pts[i][2] * q3n[1];
                        rq[2] = Settings.RuleSrc.Pts[i][0] * q1n[2] + Settings.RuleSrc.Pts[i][1] * q2n[2] +
                                Settings.RuleSrc.Pts[i][2] * q3n[2];

                        Temp[0] = rp[0] - rq[0];
                        Temp[1] = rp[1] - rq[1];
                        Temp[2] = rp[2] - rq[2];

                        R = norm(Temp);

                        G = G_dynamic(k, R, Settings.NumTerms);

                        Gtemp1 = (((rp[0] - p[0]) * (rq[0] - q[0]) + (rp[1] - p[1]) * (rq[1] - q[1]) +
                                   (rp[2] - p[2]) * (rq[2] - q[2])) -
                                  4.0 / k_sq) *
                                 G;

                        MatEl += -0.25 * Settings.RuleSrc.w[i] * Settings.RuleObs.w[j] * I * k * eta * lm * ln *
                                 (Gtemp1 + Gtemp2 / (4.0 * M_PI * Area));
                    }
                }
            }
            ThreadData->real[Index] = creal(MatEl);
            ThreadData->imag[Index] = cimag(MatEl);
        }
    }
    return NULL;
}
