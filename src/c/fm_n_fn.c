// Computes the reaction <fm, n x fn> (source-side rotation).
// This equals minus n_fm_fn on the same oriented mesh.

#include "mex.h"
#include "common.h"
#include <pthread.h> // Only the main thread may call the MATLAB API.

typedef struct {
    unsigned int mStart;
    unsigned int mStop;
    unsigned int nStart;
    unsigned int nStop;
    double *MatOut;
} ThreadStruct;

// Global input variables
double (*Nodes)[3];
double (*Normals)[3];
double *Areas;
unsigned int (*RWGs)[6];
double *RWG_l;
unsigned int *SourceRWGs;
mwSize N;
unsigned int *ObservationRWGs;
mwSize M;

void *FillMatrix(void *);

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {

    // Check input and output arguments
    if (nrhs != 7) {
        mexErrMsgIdAndTxt("MATLAB:invalidNumInputs", "Invalid number of input arguments. Expected 7.");
    }
    if (nlhs > 1) {
        mexErrMsgIdAndTxt("MATLAB:maxlhs", "At most one output argument is allowed.");
    }

    MomValidateGeometry(prhs[0], prhs[1], prhs[2], prhs[3], prhs[4], prhs[5], prhs[6]);

    // Set pointers to the global input variables
    Nodes           = (double (*)[3])mxGetData(prhs[0]);
    Normals         = (double (*)[3])mxGetData(prhs[1]);
    Areas           = (double *)mxGetData(prhs[2]);
    RWGs            = (unsigned int (*)[6])mxGetData(prhs[3]);
    RWG_l           = (double *)mxGetData(prhs[4]);
    SourceRWGs      = (unsigned int *)mxGetData(prhs[5]);
    N               = mxGetNumberOfElements(prhs[5]);
    ObservationRWGs = (unsigned int *)mxGetData(prhs[6]);
    M               = mxGetNumberOfElements(prhs[6]);

    // Allocate memory for global output variable and point to it
    plhs[0]        = mxCreateDoubleMatrix(M, N, mxREAL);
    double *MatOut = mxGetPr(plhs[0]);

    int NoOfAvailableProcs = getNumberOfCores();
    if (NoOfAvailableProcs < 1) NoOfAvailableProcs = 1;
    mwSize workItems = M > N ? M : N;
    if (M == 0 || N == 0) {
        return;
    }
    if ((mwSize)NoOfAvailableProcs > workItems) NoOfAvailableProcs = (int)workItems;
    // Small local matrices cost less to fill directly than to start threads.
    if (M * N < 65536) NoOfAvailableProcs = 1;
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
            ThreadData[n].MatOut = MatOut;
        } else {
            ThreadData[n].mStart = 0;
            ThreadData[n].mStop  = M;
            ThreadData[n].nStart = n * N / NoOfAvailableProcs;
            ThreadData[n].nStop  = (n + 1) * N / NoOfAvailableProcs;
            ThreadData[n].MatOut = MatOut;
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
}

void *FillMatrix(void *arg) {

    ThreadStruct *ThreadData = (ThreadStruct *)arg;

    unsigned int mStart, mStop, nStart, nStop;
    mStart = ThreadData->mStart;
    mStop  = ThreadData->mStop;
    nStart = ThreadData->nStart;
    nStop  = ThreadData->nStop;

    // Create additional (local) program variables
    double r1[3];
    double r2[3];
    double r3[3];
    double ra[3];
    double rb[3];
    double rc[3];
    double p[3];
    double q[3];
    double MatOut;
    double Normal[3];
    double TempVec[3];
    double TempVeca[3];
    double TempVecb[3];
    double TempVecc[3];

    unsigned int RWGm;
    unsigned int RWGn;

    mwSize Index;

    for (unsigned int m = mStart; m < mStop; m++) {
        RWGm        = ObservationRWGs[m];
        int TmPlus  = RWGs[RWGm][4];
        int TmMinus = RWGs[RWGm][5];
        double lm   = RWG_l[RWGm];

        for (unsigned int n = nStart; n < nStop; n++) {
            RWGn        = SourceRWGs[n];
            int TnPlus  = RWGs[RWGn][4];
            int TnMinus = RWGs[RWGn][5];
            double ln   = RWG_l[RWGn];

            MatOut = 0.0;
            Index  = n * M + m;

            if (TmPlus == TnPlus) {
                r1[0] = Nodes[RWGs[RWGm][0]][0];
                r1[1] = Nodes[RWGs[RWGm][0]][1];
                r1[2] = Nodes[RWGs[RWGm][0]][2];

                r2[0] = Nodes[RWGs[RWGm][1]][0];
                r2[1] = Nodes[RWGs[RWGm][1]][1];
                r2[2] = Nodes[RWGs[RWGm][1]][2];

                r3[0] = Nodes[RWGs[RWGm][3]][0];
                r3[1] = Nodes[RWGs[RWGm][3]][1];
                r3[2] = Nodes[RWGs[RWGm][3]][2];

                ra[0] = (4 * r1[0] + r2[0] + r3[0]) / 6;
                ra[1] = (4 * r1[1] + r2[1] + r3[1]) / 6;
                ra[2] = (4 * r1[2] + r2[2] + r3[2]) / 6;

                rb[0] = (r1[0] + 4 * r2[0] + r3[0]) / 6;
                rb[1] = (r1[1] + 4 * r2[1] + r3[1]) / 6;
                rb[2] = (r1[2] + 4 * r2[2] + r3[2]) / 6;

                rc[0] = (r1[0] + r2[0] + 4 * r3[0]) / 6;
                rc[1] = (r1[1] + r2[1] + 4 * r3[1]) / 6;
                rc[2] = (r1[2] + r2[2] + 4 * r3[2]) / 6;

                p[0] = Nodes[RWGs[RWGm][0]][0];
                p[1] = Nodes[RWGs[RWGm][0]][1];
                p[2] = Nodes[RWGs[RWGm][0]][2];

                q[0] = Nodes[RWGs[RWGn][0]][0];
                q[1] = Nodes[RWGs[RWGn][0]][1];
                q[2] = Nodes[RWGs[RWGn][0]][2];

                Normal[0] = Normals[TnPlus][0];
                Normal[1] = Normals[TnPlus][1];
                Normal[2] = Normals[TnPlus][2];

                TempVeca[0] = ra[0] - q[0];
                TempVeca[1] = ra[1] - q[1];
                TempVeca[2] = ra[2] - q[2];

                TempVecb[0] = rb[0] - q[0];
                TempVecb[1] = rb[1] - q[1];
                TempVecb[2] = rb[2] - q[2];

                TempVecc[0] = rc[0] - q[0];
                TempVecc[1] = rc[1] - q[1];
                TempVecc[2] = rc[2] - q[2];

                crossProduct(Normal, TempVeca, TempVec);
                MatOut += lm * ln *
                          (TempVec[0] * (ra[0] - p[0]) + TempVec[1] * (ra[1] - p[1]) + TempVec[2] * (ra[2] - p[2])) /
                          (12 * Areas[TnPlus]);

                crossProduct(Normal, TempVecb, TempVec);
                MatOut += lm * ln *
                          (TempVec[0] * (rb[0] - p[0]) + TempVec[1] * (rb[1] - p[1]) + TempVec[2] * (rb[2] - p[2])) /
                          (12 * Areas[TnPlus]);

                crossProduct(Normal, TempVecc, TempVec);
                MatOut += lm * ln *
                          (TempVec[0] * (rc[0] - p[0]) + TempVec[1] * (rc[1] - p[1]) + TempVec[2] * (rc[2] - p[2])) /
                          (12 * Areas[TnPlus]);
            }
            if (TmPlus == TnMinus) {
                r1[0] = Nodes[RWGs[RWGm][0]][0];
                r1[1] = Nodes[RWGs[RWGm][0]][1];
                r1[2] = Nodes[RWGs[RWGm][0]][2];

                r2[0] = Nodes[RWGs[RWGm][1]][0];
                r2[1] = Nodes[RWGs[RWGm][1]][1];
                r2[2] = Nodes[RWGs[RWGm][1]][2];

                r3[0] = Nodes[RWGs[RWGm][3]][0];
                r3[1] = Nodes[RWGs[RWGm][3]][1];
                r3[2] = Nodes[RWGs[RWGm][3]][2];

                ra[0] = (4 * r1[0] + r2[0] + r3[0]) / 6;
                ra[1] = (4 * r1[1] + r2[1] + r3[1]) / 6;
                ra[2] = (4 * r1[2] + r2[2] + r3[2]) / 6;

                rb[0] = (r1[0] + 4 * r2[0] + r3[0]) / 6;
                rb[1] = (r1[1] + 4 * r2[1] + r3[1]) / 6;
                rb[2] = (r1[2] + 4 * r2[2] + r3[2]) / 6;

                rc[0] = (r1[0] + r2[0] + 4 * r3[0]) / 6;
                rc[1] = (r1[1] + r2[1] + 4 * r3[1]) / 6;
                rc[2] = (r1[2] + r2[2] + 4 * r3[2]) / 6;

                p[0] = Nodes[RWGs[RWGm][0]][0];
                p[1] = Nodes[RWGs[RWGm][0]][1];
                p[2] = Nodes[RWGs[RWGm][0]][2];

                q[0] = Nodes[RWGs[RWGn][2]][0];
                q[1] = Nodes[RWGs[RWGn][2]][1];
                q[2] = Nodes[RWGs[RWGn][2]][2];

                Normal[0] = Normals[TnMinus][0];
                Normal[1] = Normals[TnMinus][1];
                Normal[2] = Normals[TnMinus][2];

                TempVeca[0] = ra[0] - q[0];
                TempVeca[1] = ra[1] - q[1];
                TempVeca[2] = ra[2] - q[2];

                TempVecb[0] = rb[0] - q[0];
                TempVecb[1] = rb[1] - q[1];
                TempVecb[2] = rb[2] - q[2];

                TempVecc[0] = rc[0] - q[0];
                TempVecc[1] = rc[1] - q[1];
                TempVecc[2] = rc[2] - q[2];

                crossProduct(Normal, TempVeca, TempVec);
                MatOut -= lm * ln *
                          (TempVec[0] * (ra[0] - p[0]) + TempVec[1] * (ra[1] - p[1]) + TempVec[2] * (ra[2] - p[2])) /
                          (12 * Areas[TnMinus]);

                crossProduct(Normal, TempVecb, TempVec);
                MatOut -= lm * ln *
                          (TempVec[0] * (rb[0] - p[0]) + TempVec[1] * (rb[1] - p[1]) + TempVec[2] * (rb[2] - p[2])) /
                          (12 * Areas[TnMinus]);

                crossProduct(Normal, TempVecc, TempVec);
                MatOut -= lm * ln *
                          (TempVec[0] * (rc[0] - p[0]) + TempVec[1] * (rc[1] - p[1]) + TempVec[2] * (rc[2] - p[2])) /
                          (12 * Areas[TnMinus]);
            }
            if (TmMinus == TnPlus) {
                r1[0] = Nodes[RWGs[RWGm][2]][0];
                r1[1] = Nodes[RWGs[RWGm][2]][1];
                r1[2] = Nodes[RWGs[RWGm][2]][2];

                r2[0] = Nodes[RWGs[RWGm][1]][0];
                r2[1] = Nodes[RWGs[RWGm][1]][1];
                r2[2] = Nodes[RWGs[RWGm][1]][2];

                r3[0] = Nodes[RWGs[RWGm][3]][0];
                r3[1] = Nodes[RWGs[RWGm][3]][1];
                r3[2] = Nodes[RWGs[RWGm][3]][2];

                ra[0] = (4 * r1[0] + r2[0] + r3[0]) / 6;
                ra[1] = (4 * r1[1] + r2[1] + r3[1]) / 6;
                ra[2] = (4 * r1[2] + r2[2] + r3[2]) / 6;

                rb[0] = (r1[0] + 4 * r2[0] + r3[0]) / 6;
                rb[1] = (r1[1] + 4 * r2[1] + r3[1]) / 6;
                rb[2] = (r1[2] + 4 * r2[2] + r3[2]) / 6;

                rc[0] = (r1[0] + r2[0] + 4 * r3[0]) / 6;
                rc[1] = (r1[1] + r2[1] + 4 * r3[1]) / 6;
                rc[2] = (r1[2] + r2[2] + 4 * r3[2]) / 6;

                p[0] = Nodes[RWGs[RWGm][2]][0];
                p[1] = Nodes[RWGs[RWGm][2]][1];
                p[2] = Nodes[RWGs[RWGm][2]][2];

                q[0] = Nodes[RWGs[RWGn][0]][0];
                q[1] = Nodes[RWGs[RWGn][0]][1];
                q[2] = Nodes[RWGs[RWGn][0]][2];

                Normal[0] = Normals[TnPlus][0];
                Normal[1] = Normals[TnPlus][1];
                Normal[2] = Normals[TnPlus][2];

                TempVeca[0] = ra[0] - q[0];
                TempVeca[1] = ra[1] - q[1];
                TempVeca[2] = ra[2] - q[2];

                TempVecb[0] = rb[0] - q[0];
                TempVecb[1] = rb[1] - q[1];
                TempVecb[2] = rb[2] - q[2];

                TempVecc[0] = rc[0] - q[0];
                TempVecc[1] = rc[1] - q[1];
                TempVecc[2] = rc[2] - q[2];

                crossProduct(Normal, TempVeca, TempVec);
                MatOut -= lm * ln *
                          (TempVec[0] * (ra[0] - p[0]) + TempVec[1] * (ra[1] - p[1]) + TempVec[2] * (ra[2] - p[2])) /
                          (12 * Areas[TnPlus]);

                crossProduct(Normal, TempVecb, TempVec);
                MatOut -= lm * ln *
                          (TempVec[0] * (rb[0] - p[0]) + TempVec[1] * (rb[1] - p[1]) + TempVec[2] * (rb[2] - p[2])) /
                          (12 * Areas[TnPlus]);

                crossProduct(Normal, TempVecc, TempVec);
                MatOut -= lm * ln *
                          (TempVec[0] * (rc[0] - p[0]) + TempVec[1] * (rc[1] - p[1]) + TempVec[2] * (rc[2] - p[2])) /
                          (12 * Areas[TnPlus]);
            }
            if (TmMinus == TnMinus) {
                r1[0] = Nodes[RWGs[RWGm][2]][0];
                r1[1] = Nodes[RWGs[RWGm][2]][1];
                r1[2] = Nodes[RWGs[RWGm][2]][2];

                r2[0] = Nodes[RWGs[RWGm][1]][0];
                r2[1] = Nodes[RWGs[RWGm][1]][1];
                r2[2] = Nodes[RWGs[RWGm][1]][2];

                r3[0] = Nodes[RWGs[RWGm][3]][0];
                r3[1] = Nodes[RWGs[RWGm][3]][1];
                r3[2] = Nodes[RWGs[RWGm][3]][2];

                ra[0] = (4 * r1[0] + r2[0] + r3[0]) / 6;
                ra[1] = (4 * r1[1] + r2[1] + r3[1]) / 6;
                ra[2] = (4 * r1[2] + r2[2] + r3[2]) / 6;

                rb[0] = (r1[0] + 4 * r2[0] + r3[0]) / 6;
                rb[1] = (r1[1] + 4 * r2[1] + r3[1]) / 6;
                rb[2] = (r1[2] + 4 * r2[2] + r3[2]) / 6;

                rc[0] = (r1[0] + r2[0] + 4 * r3[0]) / 6;
                rc[1] = (r1[1] + r2[1] + 4 * r3[1]) / 6;
                rc[2] = (r1[2] + r2[2] + 4 * r3[2]) / 6;

                p[0] = Nodes[RWGs[RWGm][2]][0];
                p[1] = Nodes[RWGs[RWGm][2]][1];
                p[2] = Nodes[RWGs[RWGm][2]][2];

                q[0] = Nodes[RWGs[RWGn][2]][0];
                q[1] = Nodes[RWGs[RWGn][2]][1];
                q[2] = Nodes[RWGs[RWGn][2]][2];

                Normal[0] = Normals[TnMinus][0];
                Normal[1] = Normals[TnMinus][1];
                Normal[2] = Normals[TnMinus][2];

                TempVeca[0] = ra[0] - q[0];
                TempVeca[1] = ra[1] - q[1];
                TempVeca[2] = ra[2] - q[2];

                TempVecb[0] = rb[0] - q[0];
                TempVecb[1] = rb[1] - q[1];
                TempVecb[2] = rb[2] - q[2];

                TempVecc[0] = rc[0] - q[0];
                TempVecc[1] = rc[1] - q[1];
                TempVecc[2] = rc[2] - q[2];

                crossProduct(Normal, TempVeca, TempVec);
                MatOut += lm * ln *
                          (TempVec[0] * (ra[0] - p[0]) + TempVec[1] * (ra[1] - p[1]) + TempVec[2] * (ra[2] - p[2])) /
                          (12 * Areas[TnMinus]);

                crossProduct(Normal, TempVecb, TempVec);
                MatOut += lm * ln *
                          (TempVec[0] * (rb[0] - p[0]) + TempVec[1] * (rb[1] - p[1]) + TempVec[2] * (rb[2] - p[2])) /
                          (12 * Areas[TnMinus]);

                crossProduct(Normal, TempVecc, TempVec);
                MatOut += lm * ln *
                          (TempVec[0] * (rc[0] - p[0]) + TempVec[1] * (rc[1] - p[1]) + TempVec[2] * (rc[2] - p[2])) /
                          (12 * Areas[TnMinus]);
            }
            ThreadData->MatOut[Index] = MatOut;
        }
    }
    return NULL;
}
