// common.h

#ifndef COMMON_H
#define COMMON_H

#include "mex.h"
#include <math.h>
#include <complex.h>
#include <stdbool.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#define MOM_MAX_SINGULAR_TERMS 16

extern const double w7[7];
extern const double w4[4];
extern const double w3[3];
extern const double w1[1];

extern const double QuadPoints7[7][3];
extern const double QuadPoints4[4][3];
extern const double QuadPoints3[3][3];
extern const double QuadPoints1[1][3];

typedef struct {
    const double *w;
    const double (*Pts)[3];
} QuadRule;

typedef struct {
    unsigned int OrderObs;
    unsigned int OrderSrc;
    unsigned int NumTerms;
    QuadRule RuleObs;
    QuadRule RuleSrc;
    bool Default;
} IntSetting;

void crossProduct(const double v1[3], const double v2[3], double result[3]);

void crossProduct_complex(const complex double v1[3], const double v2[3], complex double result[3]);

double norm(const double v[]);

int getNumberOfCores(void);

complex double G_dynamic(const complex double k, const double R, const unsigned int L);

void G_dynamic_grad(const complex double k, const double R, const double Rhat[3], complex double G[3],
                    const unsigned int L);

IntSetting GetIntegrationSettings(const double R, double (*IntegrationPlan)[4], const int NumOfRows);

unsigned long long Factorial(int n);

void ComputeSingularTerms(const double q_1[], const double q_2[], const double q_3[], const double Normal[],
                          const double rp[], const double q[], double K1n[], double K2n[][3], double K4n[][3],
                          const unsigned int L);

// Gauss-Legendre rule on [0,1] for triangle and contour integration.
void LineRule(unsigned int n, double x[], double w[]);

// MATLAB checks run before the worker threads start.
complex double MomComplexScalar(const mxArray *a, const char *name);
void MomValidateGeometry(const mxArray *nodes, const mxArray *normals, const mxArray *areas, const mxArray *rwgs,
                         const mxArray *lengths, const mxArray *sources, const mxArray *observations);
void MomValidateFieldInputs(const mxArray *const a[], int electric);
double (*MomReadPlan(const mxArray *a, unsigned int *rows))[4];

#endif
