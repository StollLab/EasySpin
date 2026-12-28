/*
sf_rfsignal  ENDOR signal from RF pulse propagators, averaged over the RF phase

  y = sf_rfsignal(G,D,U,f)

  Input:
    G    nuclear state at the start of the RF pulse, for each term of each
         unit, n x n x nTerms x nUnits
    D    detection operator, propagated back to the start of the RF pulse,
         including the free evolution during the pulse,
         n x n x nTerms x nUnits
    U    propagators of the RF pulse (RF phase 0), cell array with one
         nk x nk x nFreqs x nUnits array per factor of the nuclear space
    f    labels of the RF frame, cell array with one nk x nFreqs x nUnits
         array per factor

  Output:
    y    signal for each RF frequency, summed over units, 1 x nFreqs

  A unit is one electron spin manifold of one entry, and its terms are the
  pathways and resonance offsets (see sf_engine_subspace). The signal of a
  unit is

    sum_t <trace(D_t*U*G_t*U')>,

  where <> is the average over the random phase of the RF pulse. G, D and
  U are in the eigenbasis of the nuclear Hamiltonian of the unit, and U is
  in the interaction frame of that Hamiltonian.

  Factors: without nuclear-nuclear couplings, each nucleus is one factor of
  the nuclear space. The propagator U of the whole space is the Kronecker
  product of the propagators of the factors, and its labels are the sums of
  their labels. The states of the last factor change fastest.

  Average over the RF phase: in the RF frame, level k rotates with f(k)
  times the RF frequency, so a phase phi of the RF field is a rotation of
  the frame by phi. It turns U into d.*U.*d', with d = exp(-1i*phi*f): the
  element U(k,l) gets the factor exp(-1i*h*phi), where h = f(k)-f(l) is
  the number of RF quanta it exchanges with the RF field. In

    trace(D*U*G*U') = sum_(ijkl) D(i,k) * U(k,l) * G(l,j) * conj(U(i,j)),

  the product U(k,l)*conj(U(i,j)) gets the factor exp(-1i*(h-h')*phi),
  with h' = f(i)-f(j). So the average keeps only the products of elements
  that exchange the same number of quanta,

    signal = sum_h sum_(kl) sum_(ij) U(k,l) * K(kl,ij) * conj(U(i,j)),

  with f(k)-f(l) = f(i)-f(j) = h, and the amplitudes

    K(kl,ij) = sum_t G_t(l,j)*D_t(i,k).

  The amplitudes don't depend on the RF frequency; only which of them are
  kept depends on the labels. So the sum over the terms is done once per
  unit, and again only where the labels change.
 */

#include "mex.h"

typedef mxComplexDouble Complex;

static Complex multiply(Complex x, Complex y) {
  Complex z;
  z.real = x.real*y.real - x.imag*y.imag;
  z.imag = x.real*y.imag + x.imag*y.real;
  return z;
}

/* All elements U(k,l) that exchange the same number of RF quanta, and the
   amplitudes K between them */
typedef struct {
  int nElements;
  int *k, *l;       /* levels of each element */
  Complex *K;       /* nElements x nElements */
} QuantaGroup;

/* Labels of the product states of two sets of levels A and B: sums */
static void addLabels(int nA, const int *fA, int nB, const double *fB, int *f) {
  int a, b;
  for (a=0;a<nA;a++)
    for (b=0;b<nB;b++)
      f[b + nB*a] = fA[a] + (int)fB[b];
}

/* U = kron(A,B) */
static void kronecker(int nA, const Complex *A, int nB, const Complex *B, Complex *U) {
  int n = nA*nB, kA, lA, kB, lB;
  for (lA=0;lA<nA;lA++)
    for (lB=0;lB<nB;lB++)
      for (kA=0;kA<nA;kA++)
        for (kB=0;kB<nB;kB++)
          U[(kB+nB*kA) + (lB+nB*lA)*n] = multiply(A[kA+lA*nA],B[kB+lB*nB]);
}

/* Sorts the elements U(k,l) into groups by the number of RF quanta
   h = f(k)-f(l), from -hMax to hMax */
static void groupElements(int n, const int *f, int hMax, QuantaGroup *groups) {
  int g, k, l;
  for (g=0;g<=2*hMax;g++) groups[g].nElements = 0;
  for (l=0;l<n;l++)
    for (k=0;k<n;k++) {
      QuantaGroup *group = &groups[f[k]-f[l]+hMax];
      group->k[group->nElements] = k;
      group->l[group->nElements] = l;
      group->nElements++;
    }
}

/* Amplitudes K(kl,ij) = sum_t G_t(l,j)*D_t(i,k) of a group */
static void sumTerms(int n, int nTerms, const Complex *G, const Complex *D, QuantaGroup *group) {
  int nEl = group->nElements, kl, ij, t;
  for (ij=0;ij<nEl;ij++) {
    int i = group->k[ij], j = group->l[ij];
    Complex *K = group->K + (size_t)ij*nEl;
    for (kl=0;kl<nEl;kl++) K[kl].real = K[kl].imag = 0;
    for (t=0;t<nTerms;t++) {
      const Complex *Gt = G + (size_t)t*n*n, *Dt = D + (size_t)t*n*n;
      for (kl=0;kl<nEl;kl++) {
        int k = group->k[kl], l = group->l[kl];
        Complex GD = multiply(Gt[l+j*n],Dt[i+k*n]);
        K[kl].real += GD.real;
        K[kl].imag += GD.imag;
      }
    }
  }
}

/* Contribution of a group to the signal,
   sum_(ij) (sum_(kl) U(k,l)*K(kl,ij)) * conj(U(i,j)).
   u is a work array for the elements of U in the group */
static Complex groupSignal(int n, const Complex *U, const QuantaGroup *group, Complex *u) {
  int nEl = group->nElements, kl, ij;
  Complex signal = {0.0, 0.0};
  for (kl=0;kl<nEl;kl++) u[kl] = U[group->k[kl] + group->l[kl]*n];
  for (ij=0;ij<nEl;ij++) {
    const Complex *K = group->K + (size_t)ij*nEl;
    Complex UK = {0.0, 0.0};
    for (kl=0;kl<nEl;kl++) {
      UK.real += u[kl].real*K[kl].real - u[kl].imag*K[kl].imag;
      UK.imag += u[kl].real*K[kl].imag + u[kl].imag*K[kl].real;
    }
    signal.real += UK.real*u[ij].real + UK.imag*u[ij].imag;
    signal.imag += UK.imag*u[ij].real - UK.real*u[ij].imag;
  }
  return signal;
}

/* Complex array with nElements elements from an input argument; real input
   is copied with zero imaginary parts (mxCalloc, freed when the MEX
   function returns) */
static const Complex *getComplex(const mxArray *A, size_t nElements, const char *name) {
  size_t i;
  const double *re;
  Complex *X;
  if (A==NULL || !mxIsDouble(A) || mxGetNumberOfElements(A)!=nElements)
    mexErrMsgIdAndTxt("EasySpin:sf_rfsignal","%s must be a double array of matching size.",name);
  if (mxIsComplex(A)) return mxGetComplexDoubles(A);
  re = mxGetDoubles(A);
  X = mxCalloc(nElements,sizeof(Complex));
  for (i=0;i<nElements;i++) X[i].real = re[i];
  return X;
}

/*===================================================================*/
void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
  int n, nTerms, nFactors, nFreqs, nUnits;  /* array sizes, see header */
  int *nk;                  /* number of levels of each factor */
  const Complex *G, *D, **Uk;
  const double **fk;
  Complex *U, *Uprev, *u, *K = NULL, *y;
  int *f, *fprev, *fK;      /* labels; fK: those of the current amplitudes */
  QuantaGroup *groups;
  int hMax, iFactor, iUnit, iF, g, k, nProduct;
  const mwSize *sizeG;

  /* Check input arguments, get array sizes */
  if (nrhs!=4) mexErrMsgTxt("4 input arguments are required.");
  if (!mxIsCell(prhs[2]) || !mxIsCell(prhs[3]))
    mexErrMsgTxt("U and f (inputs 3 and 4) must be cell arrays.");
  nFactors = (int)mxGetNumberOfElements(prhs[2]);
  if (nFactors<1 || (int)mxGetNumberOfElements(prhs[3])!=nFactors)
    mexErrMsgTxt("U and f must have one cell per factor.");
  sizeG = mxGetDimensions(prhs[0]);
  n = (int)sizeG[0];
  nTerms = (mxGetNumberOfDimensions(prhs[0])>2) ? (int)sizeG[2] : 1;
  nUnits = (mxGetNumberOfDimensions(prhs[0])>3) ? (int)sizeG[3] : 1;
  if (n<1 || nTerms<1 || nUnits<1) mexErrMsgTxt("G must not be empty.");
  G = getComplex(prhs[0],(size_t)n*n*nTerms*nUnits,"G");
  D = getComplex(prhs[1],(size_t)n*n*nTerms*nUnits,"D");

  /* Factors of the nuclear space. The labels of a factor with nk levels are
     between -(nk-1) and nk-1, so the number of RF quanta h of its elements
     is at most 2*(nk-1) */
  nk = mxMalloc(nFactors*sizeof(int));
  Uk = mxMalloc(nFactors*sizeof(Complex*));
  fk = mxMalloc(nFactors*sizeof(double*));
  nFreqs = 0;
  hMax = 0;
  nProduct = 1;  /* product of the numbers of levels of the factors */
  for (iFactor=0;iFactor<nFactors;iFactor++) {
    const mxArray *f_ = mxGetCell(prhs[3],iFactor);
    size_t nLabels, i;
    if (f_==NULL || !mxIsDouble(f_) || mxIsComplex(f_))
      mexErrMsgTxt("The labels f must be real double arrays.");
    nk[iFactor] = (int)mxGetM(f_);
    if (nk[iFactor]<1) mexErrMsgTxt("The labels f must not be empty.");
    nLabels = mxGetNumberOfElements(f_);
    if (iFactor==0) nFreqs = (int)(nLabels/((size_t)nk[0]*nUnits));
    if (nLabels!=(size_t)nk[iFactor]*nFreqs*nUnits)
      mexErrMsgTxt("The labels f must be nk x nFreqs x nUnits arrays.");
    fk[iFactor] = mxGetDoubles(f_);
    for (i=0;i<nLabels;i++) {
      double label = fk[iFactor][i];
      if (!(label>=-(nk[iFactor]-1) && label<=nk[iFactor]-1) || label!=(int)label)
        mexErrMsgTxt("The labels f of each factor must be integers between -(nk-1) and nk-1.");
    }
    Uk[iFactor] = getComplex(mxGetCell(prhs[2],iFactor),nLabels*nk[iFactor],"U");
    hMax += 2*(nk[iFactor]-1);
    nProduct *= nk[iFactor];
  }
  if (nProduct!=n) mexErrMsgTxt("n must be the product of the numbers of levels of the factors.");

  plhs[0] = mxCreateDoubleMatrix(1,nFreqs,mxCOMPLEX);
  y = mxGetComplexDoubles(plhs[0]);

  /* Work arrays (freed when the MEX function returns) */
  U = mxMalloc((size_t)n*n*sizeof(Complex));
  Uprev = mxMalloc((size_t)n*n*sizeof(Complex));
  u = mxMalloc((size_t)n*n*sizeof(Complex));
  f = mxMalloc(n*sizeof(int));
  fprev = mxMalloc(n*sizeof(int));
  fK = mxMalloc(n*sizeof(int));
  groups = mxCalloc(2*hMax+1,sizeof(QuantaGroup));
  for (g=0;g<=2*hMax;g++) {
    groups[g].k = mxMalloc((size_t)n*n*sizeof(int));
    groups[g].l = mxMalloc((size_t)n*n*sizeof(int));
  }

  for (iUnit=0;iUnit<nUnits;iUnit++) {
    const Complex *Gunit = G + (size_t)iUnit*n*n*nTerms;
    const Complex *Dunit = D + (size_t)iUnit*n*n*nTerms;
    int newLabels = 1;

    for (iF=0;iF<nFreqs;iF++) {
      int nStates = 1;

      /* Propagator and labels of the whole nuclear space */
      U[0].real = 1;
      U[0].imag = 0;
      f[0] = 0;
      for (iFactor=0;iFactor<nFactors;iFactor++) {
        int m = nk[iFactor];
        size_t page = (size_t)iUnit*nFreqs + iF;
        Complex *swapU = Uprev;
        int *swapf = fprev;
        Uprev = U; U = swapU;
        fprev = f; f = swapf;
        kronecker(nStates,Uprev,m,Uk[iFactor] + page*m*m,U);
        addLabels(nStates,fprev,m,fk[iFactor] + page*m,f);
        nStates *= m;
      }

      /* Amplitudes, for new labels only */
      for (k=0;k<n && !newLabels;k++)
        if (f[k]!=fK[k]) newLabels = 1;
      if (newLabels) {
        size_t nK = 0;
        groupElements(n,f,hMax,groups);
        for (g=0;g<=2*hMax;g++) nK += (size_t)groups[g].nElements*groups[g].nElements;
        if (K!=NULL) mxFree(K);
        K = mxMalloc(nK*sizeof(Complex));  /* storage for all groups */
        nK = 0;
        for (g=0;g<=2*hMax;g++) {
          groups[g].K = K + nK;
          nK += (size_t)groups[g].nElements*groups[g].nElements;
          sumTerms(n,nTerms,Gunit,Dunit,&groups[g]);
        }
        for (k=0;k<n;k++) fK[k] = f[k];
        newLabels = 0;
      }

      /* Signal: sum over the numbers of exchanged RF quanta */
      for (g=0;g<=2*hMax;g++) {
        Complex signal = groupSignal(n,U,&groups[g],u);
        y[iF].real += signal.real;
        y[iF].imag += signal.imag;
      }
    }
  }
}
