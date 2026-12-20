// Computes the reaction <nxfm, H^J(fn)>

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
double (*IntegrationPlan)[4];
unsigned int NoOfRows;

void *FillMatrix(void *);

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {

    // Check input and output arguments
    if (nrhs != 11) {
        mexErrMsgIdAndTxt("MATLAB:invalidNumInputs", "Invalid number of input arguments. Expected 11.");
    }
    if (nlhs > 1) {
        mexErrMsgIdAndTxt("MATLAB:maxlhs", "At most one output argument is allowed.");
    }

    MomValidateFieldInputs(prhs, 0);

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
    IntegrationPlan = MomReadPlan(prhs[10], &NoOfRows);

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
    double p[3];
    double q[3];
    double R;
    double Rhat[3];
    complex double MatEl;
    complex double G_dyn_grad[3];
    complex double G_static_grad[3];
    double TempVec1[3];
    double TempVec2[3];
    complex double G;
    double q1m[3];
    double q2m[3];
    double q3m[3];
    double q1n[3];
    double q2n[3];
    double q3n[3];
    double Normalm[3];
    double Normaln[3];
    double Area;

    double rp_rq[3];
    double rp_p[3];
    double rq_q[3];

    complex double k_sq = k * k;

    IntSetting Settings;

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

            // The same-triangle magnetic principal value is zero.

            rp[0] = Tri_rc[TmPlus][0];
            rp[1] = Tri_rc[TmPlus][1];
            rp[2] = Tri_rc[TmPlus][2];

            rq[0] = Tri_rc[TnPlus][0];
            rq[1] = Tri_rc[TnPlus][1];
            rq[2] = Tri_rc[TnPlus][2];

            rp_rq[0] = rp[0] - rq[0];
            rp_rq[1] = rp[1] - rq[1];
            rp_rq[2] = rp[2] - rq[2];

            p[0] = Nodes[RWGs[ObservationRWGs[m]][0]][0];
            p[1] = Nodes[RWGs[ObservationRWGs[m]][0]][1];
            p[2] = Nodes[RWGs[ObservationRWGs[m]][0]][2];

            q[0] = Nodes[RWGs[SourceRWGs[n]][0]][0];
            q[1] = Nodes[RWGs[SourceRWGs[n]][0]][1];
            q[2] = Nodes[RWGs[SourceRWGs[n]][0]][2];

            R = norm(rp_rq);

            if (TmPlus != TnPlus) {

                Settings = GetIntegrationSettings(R, IntegrationPlan, NoOfRows);

                Normalm[0] = Normals[TmPlus][0];
                Normalm[1] = Normals[TmPlus][1];
                Normalm[2] = Normals[TmPlus][2];

                if (Settings.Default) {
                    G       = cexp(-I * k * R) / (4.0 * M_PI * R);
                    rq_q[0] = rq[0] - q[0];
                    rq_q[1] = rq[1] - q[1];
                    rq_q[2] = rq[2] - q[2];
                    Rhat[0] = R > 0.0 ? rp_rq[0] / R : 0.0;
                    Rhat[1] = R > 0.0 ? rp_rq[1] / R : 0.0;
                    Rhat[2] = R > 0.0 ? rp_rq[2] / R : 0.0;
                    crossProduct(rq_q, Rhat, TempVec1);
                    rp_p[0] = rp[0] - p[0];
                    rp_p[1] = rp[1] - p[1];
                    rp_p[2] = rp[2] - p[2];
                    crossProduct(Normalm, rp_p, TempVec2);
                    MatEl = (0.25 * lm * ln) * (I * k + 1 / R) *
                            (TempVec2[0] * TempVec1[0] + TempVec2[1] * TempVec1[1] + TempVec2[2] * TempVec1[2]) * G;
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

                    Normaln[0] = Normals[TnPlus][0];
                    Normaln[1] = Normals[TnPlus][1];
                    Normaln[2] = Normals[TnPlus][2];

                    Area = Areas[TnPlus];

                    for (unsigned int j = 0; j < Settings.OrderObs; j++) {
                        rp[0] = Settings.RuleObs.Pts[j][0] * q1m[0] + Settings.RuleObs.Pts[j][1] * q2m[0] +
                                Settings.RuleObs.Pts[j][2] * q3m[0];
                        rp[1] = Settings.RuleObs.Pts[j][0] * q1m[1] + Settings.RuleObs.Pts[j][1] * q2m[1] +
                                Settings.RuleObs.Pts[j][2] * q3m[1];
                        rp[2] = Settings.RuleObs.Pts[j][0] * q1m[2] + Settings.RuleObs.Pts[j][1] * q2m[2] +
                                Settings.RuleObs.Pts[j][2] * q3m[2];

                        rp_p[0] = rp[0] - p[0];
                        rp_p[1] = rp[1] - p[1];
                        rp_p[2] = rp[2] - p[2];

                        crossProduct(Normalm, rp_p, TempVec2);

                        if (Settings.NumTerms > 0) {
                            ComputeSingularTerms(q1n, q2n, q3n, Normaln, rp, q, K1n, K2n, K4n, Settings.NumTerms);
                        }

                        G_static_grad[0]      = 0.0 + 0.0 * I;
                        G_static_grad[1]      = 0.0 + 0.0 * I;
                        G_static_grad[2]      = 0.0 + 0.0 * I;
                        complex double Factor = 1.0 + 0.0 * I;
                        for (int l = 0; l < (int)(Settings.NumTerms); l++) {
                            if (l > 0) {
                                Factor *= -(k_sq / ((2 * l) * (2 * l - 1)));
                            }
                            G_static_grad[0] += Factor * K4n[l][0];
                            G_static_grad[1] += Factor * K4n[l][1];
                            G_static_grad[2] += Factor * K4n[l][2];
                        }
                        G_static_grad[0] /= (4 * M_PI * Area);
                        G_static_grad[1] /= (4 * M_PI * Area);
                        G_static_grad[2] /= (4 * M_PI * Area);

                        for (unsigned int i = 0; i < Settings.OrderSrc; i++) {
                            rq[0] = Settings.RuleSrc.Pts[i][0] * q1n[0] + Settings.RuleSrc.Pts[i][1] * q2n[0] +
                                    Settings.RuleSrc.Pts[i][2] * q3n[0];
                            rq[1] = Settings.RuleSrc.Pts[i][0] * q1n[1] + Settings.RuleSrc.Pts[i][1] * q2n[1] +
                                    Settings.RuleSrc.Pts[i][2] * q3n[1];
                            rq[2] = Settings.RuleSrc.Pts[i][0] * q1n[2] + Settings.RuleSrc.Pts[i][1] * q2n[2] +
                                    Settings.RuleSrc.Pts[i][2] * q3n[2];

                            rp_rq[0] = rp[0] - rq[0];
                            rp_rq[1] = rp[1] - rq[1];
                            rp_rq[2] = rp[2] - rq[2];

                            R       = norm(rp_rq);
                            Rhat[0] = R > 0.0 ? rp_rq[0] / R : 0.0;
                            Rhat[1] = R > 0.0 ? rp_rq[1] / R : 0.0;
                            Rhat[2] = R > 0.0 ? rp_rq[2] / R : 0.0;

                            G_dynamic_grad(k, R, Rhat, G_dyn_grad, Settings.NumTerms);

                            rq_q[0] = rq[0] - q[0];
                            rq_q[1] = rq[1] - q[1];
                            rq_q[2] = rq[2] - q[2];

                            crossProduct_complex(G_dyn_grad, rq_q, G_dyn_grad);

                            MatEl += Settings.RuleSrc.w[i] * Settings.RuleObs.w[j] * (0.25 * lm * ln) *
                                     (TempVec2[0] * (G_dyn_grad[0] + G_static_grad[0]) +
                                      TempVec2[1] * (G_dyn_grad[1] + G_static_grad[1]) +
                                      TempVec2[2] * (G_dyn_grad[2] + G_static_grad[2]));
                        }
                    }
                }
            }

            // Consider contributions to Tm⁺ from Tn⁻
            rp[0] = Tri_rc[TmPlus][0];
            rp[1] = Tri_rc[TmPlus][1];
            rp[2] = Tri_rc[TmPlus][2];

            rq[0] = Tri_rc[TnMinus][0];
            rq[1] = Tri_rc[TnMinus][1];
            rq[2] = Tri_rc[TnMinus][2];

            rp_rq[0] = rp[0] - rq[0];
            rp_rq[1] = rp[1] - rq[1];
            rp_rq[2] = rp[2] - rq[2];

            p[0] = Nodes[RWGs[ObservationRWGs[m]][0]][0];
            p[1] = Nodes[RWGs[ObservationRWGs[m]][0]][1];
            p[2] = Nodes[RWGs[ObservationRWGs[m]][0]][2];

            q[0] = Nodes[RWGs[SourceRWGs[n]][2]][0];
            q[1] = Nodes[RWGs[SourceRWGs[n]][2]][1];
            q[2] = Nodes[RWGs[SourceRWGs[n]][2]][2];

            R = norm(rp_rq);

            if (TmPlus != TnMinus) {

                Settings = GetIntegrationSettings(R, IntegrationPlan, NoOfRows);

                Normalm[0] = Normals[TmPlus][0];
                Normalm[1] = Normals[TmPlus][1];
                Normalm[2] = Normals[TmPlus][2];

                if (Settings.Default) {
                    G       = cexp(-I * k * R) / (4.0 * M_PI * R);
                    rq_q[0] = rq[0] - q[0];
                    rq_q[1] = rq[1] - q[1];
                    rq_q[2] = rq[2] - q[2];
                    Rhat[0] = R > 0.0 ? rp_rq[0] / R : 0.0;
                    Rhat[1] = R > 0.0 ? rp_rq[1] / R : 0.0;
                    Rhat[2] = R > 0.0 ? rp_rq[2] / R : 0.0;
                    crossProduct(rq_q, Rhat, TempVec1);
                    rp_p[0] = rp[0] - p[0];
                    rp_p[1] = rp[1] - p[1];
                    rp_p[2] = rp[2] - p[2];
                    crossProduct(Normalm, rp_p, TempVec2);
                    MatEl -= (0.25 * lm * ln) * (I * k + 1 / R) *
                             (TempVec2[0] * TempVec1[0] + TempVec2[1] * TempVec1[1] + TempVec2[2] * TempVec1[2]) * G;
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

                    Normaln[0] = Normals[TnMinus][0];
                    Normaln[1] = Normals[TnMinus][1];
                    Normaln[2] = Normals[TnMinus][2];

                    Area = Areas[TnMinus];

                    for (unsigned int j = 0; j < Settings.OrderObs; j++) {
                        rp[0] = Settings.RuleObs.Pts[j][0] * q1m[0] + Settings.RuleObs.Pts[j][1] * q2m[0] +
                                Settings.RuleObs.Pts[j][2] * q3m[0];
                        rp[1] = Settings.RuleObs.Pts[j][0] * q1m[1] + Settings.RuleObs.Pts[j][1] * q2m[1] +
                                Settings.RuleObs.Pts[j][2] * q3m[1];
                        rp[2] = Settings.RuleObs.Pts[j][0] * q1m[2] + Settings.RuleObs.Pts[j][1] * q2m[2] +
                                Settings.RuleObs.Pts[j][2] * q3m[2];

                        rp_p[0] = rp[0] - p[0];
                        rp_p[1] = rp[1] - p[1];
                        rp_p[2] = rp[2] - p[2];

                        crossProduct(Normalm, rp_p, TempVec2);

                        if (Settings.NumTerms > 0) {
                            ComputeSingularTerms(q1n, q2n, q3n, Normaln, rp, q, K1n, K2n, K4n, Settings.NumTerms);
                        }

                        G_static_grad[0]      = 0.0 + 0.0 * I;
                        G_static_grad[1]      = 0.0 + 0.0 * I;
                        G_static_grad[2]      = 0.0 + 0.0 * I;
                        complex double Factor = 1.0 + 0.0 * I;
                        for (int l = 0; l < (int)(Settings.NumTerms); l++) {
                            if (l > 0) {
                                Factor *= -(k_sq / ((2 * l) * (2 * l - 1)));
                            }
                            G_static_grad[0] += Factor * K4n[l][0];
                            G_static_grad[1] += Factor * K4n[l][1];
                            G_static_grad[2] += Factor * K4n[l][2];
                        }
                        G_static_grad[0] /= (4 * M_PI * Area);
                        G_static_grad[1] /= (4 * M_PI * Area);
                        G_static_grad[2] /= (4 * M_PI * Area);

                        for (unsigned int i = 0; i < Settings.OrderSrc; i++) {
                            rq[0] = Settings.RuleSrc.Pts[i][0] * q1n[0] + Settings.RuleSrc.Pts[i][1] * q2n[0] +
                                    Settings.RuleSrc.Pts[i][2] * q3n[0];
                            rq[1] = Settings.RuleSrc.Pts[i][0] * q1n[1] + Settings.RuleSrc.Pts[i][1] * q2n[1] +
                                    Settings.RuleSrc.Pts[i][2] * q3n[1];
                            rq[2] = Settings.RuleSrc.Pts[i][0] * q1n[2] + Settings.RuleSrc.Pts[i][1] * q2n[2] +
                                    Settings.RuleSrc.Pts[i][2] * q3n[2];

                            rp_rq[0] = rp[0] - rq[0];
                            rp_rq[1] = rp[1] - rq[1];
                            rp_rq[2] = rp[2] - rq[2];

                            R       = norm(rp_rq);
                            Rhat[0] = R > 0.0 ? rp_rq[0] / R : 0.0;
                            Rhat[1] = R > 0.0 ? rp_rq[1] / R : 0.0;
                            Rhat[2] = R > 0.0 ? rp_rq[2] / R : 0.0;

                            G_dynamic_grad(k, R, Rhat, G_dyn_grad, Settings.NumTerms);

                            rq_q[0] = rq[0] - q[0];
                            rq_q[1] = rq[1] - q[1];
                            rq_q[2] = rq[2] - q[2];

                            crossProduct_complex(G_dyn_grad, rq_q, G_dyn_grad);

                            MatEl -= Settings.RuleSrc.w[i] * Settings.RuleObs.w[j] * (0.25 * lm * ln) *
                                     (TempVec2[0] * (G_dyn_grad[0] + G_static_grad[0]) +
                                      TempVec2[1] * (G_dyn_grad[1] + G_static_grad[1]) +
                                      TempVec2[2] * (G_dyn_grad[2] + G_static_grad[2]));
                        }
                    }
                }
            }

            // Consider contributions to Tm⁻ from Tn⁺
            rp[0] = Tri_rc[TmMinus][0];
            rp[1] = Tri_rc[TmMinus][1];
            rp[2] = Tri_rc[TmMinus][2];

            rq[0] = Tri_rc[TnPlus][0];
            rq[1] = Tri_rc[TnPlus][1];
            rq[2] = Tri_rc[TnPlus][2];

            rp_rq[0] = rp[0] - rq[0];
            rp_rq[1] = rp[1] - rq[1];
            rp_rq[2] = rp[2] - rq[2];

            p[0] = Nodes[RWGs[ObservationRWGs[m]][2]][0];
            p[1] = Nodes[RWGs[ObservationRWGs[m]][2]][1];
            p[2] = Nodes[RWGs[ObservationRWGs[m]][2]][2];

            q[0] = Nodes[RWGs[SourceRWGs[n]][0]][0];
            q[1] = Nodes[RWGs[SourceRWGs[n]][0]][1];
            q[2] = Nodes[RWGs[SourceRWGs[n]][0]][2];

            R = norm(rp_rq);

            if (TmMinus != TnPlus) {

                Settings = GetIntegrationSettings(R, IntegrationPlan, NoOfRows);

                Normalm[0] = Normals[TmMinus][0];
                Normalm[1] = Normals[TmMinus][1];
                Normalm[2] = Normals[TmMinus][2];

                if (Settings.Default) {
                    G       = cexp(-I * k * R) / (4.0 * M_PI * R);
                    rq_q[0] = rq[0] - q[0];
                    rq_q[1] = rq[1] - q[1];
                    rq_q[2] = rq[2] - q[2];
                    Rhat[0] = R > 0.0 ? rp_rq[0] / R : 0.0;
                    Rhat[1] = R > 0.0 ? rp_rq[1] / R : 0.0;
                    Rhat[2] = R > 0.0 ? rp_rq[2] / R : 0.0;
                    crossProduct(rq_q, Rhat, TempVec1);
                    rp_p[0] = rp[0] - p[0];
                    rp_p[1] = rp[1] - p[1];
                    rp_p[2] = rp[2] - p[2];
                    crossProduct(Normalm, rp_p, TempVec2);
                    MatEl -= (0.25 * lm * ln) * (I * k + 1 / R) *
                             (TempVec2[0] * TempVec1[0] + TempVec2[1] * TempVec1[1] + TempVec2[2] * TempVec1[2]) * G;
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

                    Normaln[0] = Normals[TnPlus][0];
                    Normaln[1] = Normals[TnPlus][1];
                    Normaln[2] = Normals[TnPlus][2];

                    Area = Areas[TnPlus];

                    for (unsigned int j = 0; j < Settings.OrderObs; j++) {
                        rp[0] = Settings.RuleObs.Pts[j][0] * q1m[0] + Settings.RuleObs.Pts[j][1] * q2m[0] +
                                Settings.RuleObs.Pts[j][2] * q3m[0];
                        rp[1] = Settings.RuleObs.Pts[j][0] * q1m[1] + Settings.RuleObs.Pts[j][1] * q2m[1] +
                                Settings.RuleObs.Pts[j][2] * q3m[1];
                        rp[2] = Settings.RuleObs.Pts[j][0] * q1m[2] + Settings.RuleObs.Pts[j][1] * q2m[2] +
                                Settings.RuleObs.Pts[j][2] * q3m[2];

                        rp_p[0] = rp[0] - p[0];
                        rp_p[1] = rp[1] - p[1];
                        rp_p[2] = rp[2] - p[2];

                        crossProduct(Normalm, rp_p, TempVec2);

                        if (Settings.NumTerms > 0) {
                            ComputeSingularTerms(q1n, q2n, q3n, Normaln, rp, q, K1n, K2n, K4n, Settings.NumTerms);
                        }

                        G_static_grad[0]      = 0.0 + 0.0 * I;
                        G_static_grad[1]      = 0.0 + 0.0 * I;
                        G_static_grad[2]      = 0.0 + 0.0 * I;
                        complex double Factor = 1.0 + 0.0 * I;
                        for (int l = 0; l < (int)(Settings.NumTerms); l++) {
                            if (l > 0) {
                                Factor *= -(k_sq / ((2 * l) * (2 * l - 1)));
                            }
                            G_static_grad[0] += Factor * K4n[l][0];
                            G_static_grad[1] += Factor * K4n[l][1];
                            G_static_grad[2] += Factor * K4n[l][2];
                        }
                        G_static_grad[0] /= (4 * M_PI * Area);
                        G_static_grad[1] /= (4 * M_PI * Area);
                        G_static_grad[2] /= (4 * M_PI * Area);

                        for (unsigned int i = 0; i < Settings.OrderSrc; i++) {
                            rq[0] = Settings.RuleSrc.Pts[i][0] * q1n[0] + Settings.RuleSrc.Pts[i][1] * q2n[0] +
                                    Settings.RuleSrc.Pts[i][2] * q3n[0];
                            rq[1] = Settings.RuleSrc.Pts[i][0] * q1n[1] + Settings.RuleSrc.Pts[i][1] * q2n[1] +
                                    Settings.RuleSrc.Pts[i][2] * q3n[1];
                            rq[2] = Settings.RuleSrc.Pts[i][0] * q1n[2] + Settings.RuleSrc.Pts[i][1] * q2n[2] +
                                    Settings.RuleSrc.Pts[i][2] * q3n[2];

                            rp_rq[0] = rp[0] - rq[0];
                            rp_rq[1] = rp[1] - rq[1];
                            rp_rq[2] = rp[2] - rq[2];

                            R       = norm(rp_rq);
                            Rhat[0] = R > 0.0 ? rp_rq[0] / R : 0.0;
                            Rhat[1] = R > 0.0 ? rp_rq[1] / R : 0.0;
                            Rhat[2] = R > 0.0 ? rp_rq[2] / R : 0.0;

                            G_dynamic_grad(k, R, Rhat, G_dyn_grad, Settings.NumTerms);

                            rq_q[0] = rq[0] - q[0];
                            rq_q[1] = rq[1] - q[1];
                            rq_q[2] = rq[2] - q[2];

                            crossProduct_complex(G_dyn_grad, rq_q, G_dyn_grad);

                            MatEl -= Settings.RuleSrc.w[i] * Settings.RuleObs.w[j] * (0.25 * lm * ln) *
                                     (TempVec2[0] * (G_dyn_grad[0] + G_static_grad[0]) +
                                      TempVec2[1] * (G_dyn_grad[1] + G_static_grad[1]) +
                                      TempVec2[2] * (G_dyn_grad[2] + G_static_grad[2]));
                        }
                    }
                }
            }

            // Consider contributions to Tm⁻ from Tn⁻
            rp[0] = Tri_rc[TmMinus][0];
            rp[1] = Tri_rc[TmMinus][1];
            rp[2] = Tri_rc[TmMinus][2];

            rq[0] = Tri_rc[TnMinus][0];
            rq[1] = Tri_rc[TnMinus][1];
            rq[2] = Tri_rc[TnMinus][2];

            rp_rq[0] = rp[0] - rq[0];
            rp_rq[1] = rp[1] - rq[1];
            rp_rq[2] = rp[2] - rq[2];

            p[0] = Nodes[RWGs[ObservationRWGs[m]][2]][0];
            p[1] = Nodes[RWGs[ObservationRWGs[m]][2]][1];
            p[2] = Nodes[RWGs[ObservationRWGs[m]][2]][2];

            q[0] = Nodes[RWGs[SourceRWGs[n]][2]][0];
            q[1] = Nodes[RWGs[SourceRWGs[n]][2]][1];
            q[2] = Nodes[RWGs[SourceRWGs[n]][2]][2];

            R = norm(rp_rq);

            if (TmMinus != TnMinus) {

                Settings = GetIntegrationSettings(R, IntegrationPlan, NoOfRows);

                Normalm[0] = Normals[TmMinus][0];
                Normalm[1] = Normals[TmMinus][1];
                Normalm[2] = Normals[TmMinus][2];

                if (Settings.Default) {
                    G       = cexp(-I * k * R) / (4.0 * M_PI * R);
                    rq_q[0] = rq[0] - q[0];
                    rq_q[1] = rq[1] - q[1];
                    rq_q[2] = rq[2] - q[2];
                    Rhat[0] = R > 0.0 ? rp_rq[0] / R : 0.0;
                    Rhat[1] = R > 0.0 ? rp_rq[1] / R : 0.0;
                    Rhat[2] = R > 0.0 ? rp_rq[2] / R : 0.0;
                    crossProduct(rq_q, Rhat, TempVec1);
                    rp_p[0] = rp[0] - p[0];
                    rp_p[1] = rp[1] - p[1];
                    rp_p[2] = rp[2] - p[2];
                    crossProduct(Normalm, rp_p, TempVec2);
                    MatEl += (0.25 * lm * ln) * (I * k + 1 / R) *
                             (TempVec2[0] * TempVec1[0] + TempVec2[1] * TempVec1[1] + TempVec2[2] * TempVec1[2]) * G;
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

                    Normaln[0] = Normals[TnMinus][0];
                    Normaln[1] = Normals[TnMinus][1];
                    Normaln[2] = Normals[TnMinus][2];

                    Area = Areas[TnMinus];

                    for (unsigned int j = 0; j < Settings.OrderObs; j++) {
                        rp[0] = Settings.RuleObs.Pts[j][0] * q1m[0] + Settings.RuleObs.Pts[j][1] * q2m[0] +
                                Settings.RuleObs.Pts[j][2] * q3m[0];
                        rp[1] = Settings.RuleObs.Pts[j][0] * q1m[1] + Settings.RuleObs.Pts[j][1] * q2m[1] +
                                Settings.RuleObs.Pts[j][2] * q3m[1];
                        rp[2] = Settings.RuleObs.Pts[j][0] * q1m[2] + Settings.RuleObs.Pts[j][1] * q2m[2] +
                                Settings.RuleObs.Pts[j][2] * q3m[2];

                        rp_p[0] = rp[0] - p[0];
                        rp_p[1] = rp[1] - p[1];
                        rp_p[2] = rp[2] - p[2];

                        crossProduct(Normalm, rp_p, TempVec2);

                        if (Settings.NumTerms > 0) {
                            ComputeSingularTerms(q1n, q2n, q3n, Normaln, rp, q, K1n, K2n, K4n, Settings.NumTerms);
                        }

                        G_static_grad[0]      = 0.0 + 0.0 * I;
                        G_static_grad[1]      = 0.0 + 0.0 * I;
                        G_static_grad[2]      = 0.0 + 0.0 * I;
                        complex double Factor = 1.0 + 0.0 * I;
                        for (int l = 0; l < (int)(Settings.NumTerms); l++) {
                            if (l > 0) {
                                Factor *= -(k_sq / ((2 * l) * (2 * l - 1)));
                            }
                            G_static_grad[0] += Factor * K4n[l][0];
                            G_static_grad[1] += Factor * K4n[l][1];
                            G_static_grad[2] += Factor * K4n[l][2];
                        }
                        G_static_grad[0] /= (4 * M_PI * Area);
                        G_static_grad[1] /= (4 * M_PI * Area);
                        G_static_grad[2] /= (4 * M_PI * Area);

                        for (unsigned int i = 0; i < Settings.OrderSrc; i++) {
                            rq[0] = Settings.RuleSrc.Pts[i][0] * q1n[0] + Settings.RuleSrc.Pts[i][1] * q2n[0] +
                                    Settings.RuleSrc.Pts[i][2] * q3n[0];
                            rq[1] = Settings.RuleSrc.Pts[i][0] * q1n[1] + Settings.RuleSrc.Pts[i][1] * q2n[1] +
                                    Settings.RuleSrc.Pts[i][2] * q3n[1];
                            rq[2] = Settings.RuleSrc.Pts[i][0] * q1n[2] + Settings.RuleSrc.Pts[i][1] * q2n[2] +
                                    Settings.RuleSrc.Pts[i][2] * q3n[2];

                            rp_rq[0] = rp[0] - rq[0];
                            rp_rq[1] = rp[1] - rq[1];
                            rp_rq[2] = rp[2] - rq[2];

                            R       = norm(rp_rq);
                            Rhat[0] = R > 0.0 ? rp_rq[0] / R : 0.0;
                            Rhat[1] = R > 0.0 ? rp_rq[1] / R : 0.0;
                            Rhat[2] = R > 0.0 ? rp_rq[2] / R : 0.0;

                            G_dynamic_grad(k, R, Rhat, G_dyn_grad, Settings.NumTerms);

                            rq_q[0] = rq[0] - q[0];
                            rq_q[1] = rq[1] - q[1];
                            rq_q[2] = rq[2] - q[2];

                            crossProduct_complex(G_dyn_grad, rq_q, G_dyn_grad);

                            MatEl += Settings.RuleSrc.w[i] * Settings.RuleObs.w[j] * (0.25 * lm * ln) *
                                     (TempVec2[0] * (G_dyn_grad[0] + G_static_grad[0]) +
                                      TempVec2[1] * (G_dyn_grad[1] + G_static_grad[1]) +
                                      TempVec2[2] * (G_dyn_grad[2] + G_static_grad[2]));
                        }
                    }
                }
            }
            ThreadData->real[Index] = creal(MatEl);
            ThreadData->imag[Index] = cimag(MatEl);
        }
    }
    return NULL;
}
