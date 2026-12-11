/*
cubicsolve.c      find resonances in a cubic spline model of energy levels

  [t,iTrans,iSeg] = cubicsolve(C,u,v,mwFreq,LoopFields)

  C           4 x nLevels x nSegments array of cubic polynomial coefficients
              of the energy levels in each field segment. In segment s,
              level k has energy
                E = C(1,k,s)*t^3 + C(2,k,s)*t^2 + C(3,k,s)*t + C(4,k,s)
              with t = 0 at the lower and t = 1 at the upper end of the segment.
  u, v        level indices (lower and upper) of all transitions
  mwFreq      microwave frequency, in the same units as C
  LoopFields  true if a transition can have more than one resonance; if false,
              only the roots in the first segment with roots are returned for
              each transition

  Returns all roots in [0,1] of E(v)-E(u)-mwFreq for all transitions and
  segments, ordered by transition, then by segment, then by ascending t.
  t contains the roots, iTrans and iSeg the transition and segment indices.
  All outputs are column vectors.

This is an EasySpin function.
Author: Stefan Stoll
 */

#include <math.h>
#include <string.h>
#include <mex.h>

const double PI = 3.141592653589793238462643383279502884;
const double eps = 1e-11;
const int maxNewtonSteps = 11;

int exactSolver(const double C1, const double C2, const double C3,
                const double C4, double *Roots)
/* Computes all real roots r with 0<=r<=1 of the cubic polynomial
 y = C1*t^3 + C2*t^2 + C3*t + C4 using exact formulas. It assumes
 that at least one coefficient is non-zero. */
{
  double a, b, c, Q, R, A, B, Q2, QQQ, theta;
  double s1, s2, s3;
  int N;

  N = 0;

  if (C1!=0) {
    /* Cubic equation: y = t^3 + a*t^2 + b*t + c   */
    a = C2/C1;
    b = C3/C1;
    c = C4/C1;

    Q = (a*a-3*b)/9;
    R = (2*a*a*a-9*a*b+27*c)/54;
    QQQ = Q*Q*Q;

    if (R*R<QQQ) {
      /* three real roots  */
      theta = acos(R/sqrt(QQQ));
      Q2 = -2*sqrt(Q);

      s1 = Q2*cos(theta/3) - a/3;
      s2 = Q2*cos((theta+2*PI)/3) - a/3;
      s3 = Q2*cos((theta-2*PI)/3) - a/3;

      if (s1>=0 && s1<=1) Roots[N++] = s1;
      if (s2>=0 && s2<=1) Roots[N++] = s2;
      if (s3>=0 && s3<=1) Roots[N++] = s3;
    }
    else {
      /* one real root   */
      A = -pow(fabs(R)+sqrt(R*R-QQQ),1/3.0);
      if (R<0) A = -A;
      B = A==0 ? 0 : Q/A;

      s1 = A + B - a/3;
      if (s1>=0 && s1<=1) Roots[N++] = s1;
    }
  }
  else
  if (C2!=0) {
    /* Quadratic equation: y = C2*t^2 + C3*t + C4    */
    R = C3*C3 - 4*C2*C4; /* discriminant    */
    if (R>=0) { /* negative -> 2 complex solutions   */
      Q = -(C3 + (C3<0 ? -1 : 1)*sqrt(R))/2;

      s1 = Q/C2;
      s2 = C4/Q;

      if (s1>=0 && s1<=1) Roots[N++] = s1;
      if (s2>=0 && s2<=1) Roots[N++] = s2;
    }
  }
  else
  if (C3!=0) {
    /* Linear equation: y = C3*t + C4   */
    s1 = -C4/C3;
    if (s1>=0 && s1<=1) Roots[N++] = s1;
  }
  else
  if (C4!=0) {
    /* Constant, no solution     */
  }
  else {
    /* Zero, infinitely many solutions             */
    mexErrMsgTxt("All coefficients of the cubic spline are zero!");
  }

  return N;

}

int cubicsolve(const double a, const double b, const double c,
               const double d, bool SingleRoot, double *Solution)
/* Finds the roots in [0,1] of y = a*t^3 + b*t^2 + c*t + d and returns
   them, sorted in ascending order, in Solution (at most 3 elements).
   SingleRoot = true: assume there is at most one root; this allows
   a faster Newton-Raphson search if the cubic is monotonic in [0,1].
*/
{
  bool isMonotonic = false, SameSign;
  double yex;
  int iStep;
  double delta, t;
  int i, j, nSolutions = 0;

  /* For some cases it's easy to detect monotonicity */
  /* ------------------------------------------------------- */
  if (SingleRoot && c*(3.0*a+2.0*b+c)>0) {
    if (c*a<0)
      isMonotonic = true;
  }

  /* Test for some cases with no root between 0 and 1 */
  /* -------------------------------------------------------- */
  SameSign = (a+b+c+d)*d > 0;
  if (isMonotonic) {
    if (SameSign) return 0;
  } else {
    yex = d + c*(2*a+b)/(3*a+2*b);
    if (SameSign && yex*d>0) return 0;
  }

  /* Test if root is at 0 */
  /* -------------------------------------------------------- */
  if (d==0) {
    Solution[0] = 0;
    return 1;
  }

  /* Try Newton-Raphson for a monotonic spline */
  /* --------------------------------------------------------- */
  if (isMonotonic) {
    t = -d/(a+b+c); /* starting guess: assume straight line  */

    for (iStep=0; iStep<maxNewtonSteps; iStep++) {
      delta = (((a*t+b)*t+c)*t+d)/((3*a*t+2*b)*t+c);
      t -= delta;
      if (t<0 || t>1)
        break;
      if (fabs(delta)<eps) {
        nSolutions = 1;
        Solution[0] = t;
        break;
      }
    }
  }

  /* Use full cubic solver, if Newton-Raphson failed or was not tried  */
  /*------------------------------------------------------------------*/
  if (nSolutions==0) {
    nSolutions = exactSolver(a,b,c,d,Solution);
  }

  /* Sort solutions (insertion sort)  */
  for (i=1;i<nSolutions;i++) {
    t = Solution[i];
    j = i;
    while (j>0 && Solution[j-1]>t) {
      Solution[j] = Solution[j-1];
      j--;
    }
    Solution[j] = t;
  }

  return nSolutions;

}

/*
****************************************************************
           MEX gateway function for MATLAB
****************************************************************
*/
void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
  /* input parameters */
  const mwSize *dims;
  double *C, *u, *v, mwFreq;
  bool LoopFields;
  mwSize nLevels, nSegments, nTransitions;
  /* output buffers */
  double *tBuf, *trBuf, *segBuf;
  mwSize nRoots = 0, capacity;
  /* work variables */
  double Roots[3];
  const double *Cu, *Cv;
  mwSize iTrans, s, iu, iv;
  int i, nSolutions;

  /* Check and get input arguments */
  if (nrhs!=5)
    mexErrMsgTxt("Five input arguments expected: C, u, v, mwFreq, LoopFields.");
  if (nlhs>3)
    mexErrMsgTxt("At most three output arguments.");
  if (!mxIsDouble(prhs[0]) || mxIsComplex(prhs[0]) || mxIsSparse(prhs[0]))
    mexErrMsgTxt("C must be a full real double array.");
  if (!mxIsDouble(prhs[1]) || !mxIsDouble(prhs[2]))
    mexErrMsgTxt("u and v must be double arrays.");

  dims = mxGetDimensions(prhs[0]);
  if (dims[0]!=4)
    mexErrMsgTxt("C must have 4 rows.");
  nLevels = dims[1];
  nSegments = mxGetNumberOfDimensions(prhs[0])>2 ? dims[2] : 1;
  C = mxGetPr(prhs[0]);

  nTransitions = mxGetNumberOfElements(prhs[1]);
  if (mxGetNumberOfElements(prhs[2])!=nTransitions)
    mexErrMsgTxt("u and v must have the same number of elements.");
  u = mxGetPr(prhs[1]);
  v = mxGetPr(prhs[2]);
  for (iTrans=0;iTrans<nTransitions;iTrans++) {
    if (u[iTrans]<1 || u[iTrans]>nLevels || v[iTrans]<1 || v[iTrans]>nLevels)
      mexErrMsgTxt("Level indices in u and v must be between 1 and the number of levels.");
  }

  mwFreq = mxGetScalar(prhs[3]);
  if (mxGetNumberOfElements(prhs[4])!=1)
    mexErrMsgTxt("LoopFields must be a scalar (boolean).");
  LoopFields = mxGetScalar(prhs[4])!=0;

  /* Allocate output buffers, grown as needed */
  capacity = 3*nTransitions + 16;
  tBuf = (double*)mxMalloc(capacity*sizeof(double));
  trBuf = (double*)mxMalloc(capacity*sizeof(double));
  segBuf = (double*)mxMalloc(capacity*sizeof(double));

  /* Loop over all transitions and segments */
  for (iTrans=0;iTrans<nTransitions;iTrans++) {
    iu = (mwSize)u[iTrans] - 1;
    iv = (mwSize)v[iTrans] - 1;
    for (s=0;s<nSegments;s++) {

      /* Coefficients of E(v)-E(u)-mwFreq */
      Cu = C + 4*(iu + nLevels*s);
      Cv = C + 4*(iv + nLevels*s);
      nSolutions = cubicsolve(Cv[0]-Cu[0],Cv[1]-Cu[1],Cv[2]-Cu[2],
                              (Cv[3]-Cu[3])-mwFreq,!LoopFields,Roots);
      if (nSolutions==0) continue;

      if (nRoots+nSolutions>capacity) {
        capacity *= 2;
        tBuf = (double*)mxRealloc(tBuf,capacity*sizeof(double));
        trBuf = (double*)mxRealloc(trBuf,capacity*sizeof(double));
        segBuf = (double*)mxRealloc(segBuf,capacity*sizeof(double));
      }
      for (i=0;i<nSolutions;i++) {
        tBuf[nRoots] = Roots[i];
        trBuf[nRoots] = (double)(iTrans+1);
        segBuf[nRoots] = (double)(s+1);
        nRoots++;
      }

      /* Without looping fields, use only the first segment with roots */
      if (!LoopFields) break;
    }
  }

  /* Assign outputs */
  plhs[0] = mxCreateDoubleMatrix(nRoots,1,mxREAL);
  memcpy(mxGetPr(plhs[0]),tBuf,nRoots*sizeof(double));
  if (nlhs>1) {
    plhs[1] = mxCreateDoubleMatrix(nRoots,1,mxREAL);
    memcpy(mxGetPr(plhs[1]),trBuf,nRoots*sizeof(double));
  }
  if (nlhs>2) {
    plhs[2] = mxCreateDoubleMatrix(nRoots,1,mxREAL);
    memcpy(mxGetPr(plhs[2]),segBuf,nRoots*sizeof(double));
  }

  mxFree(tBuf);
  mxFree(trBuf);
  mxFree(segBuf);

} /* void mexFunction  */
