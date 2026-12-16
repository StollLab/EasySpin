/*=========================================================================*/
/* Wigner 3j symbol via the three-term recursion in j1 of
     K. Schulten, R. G. Gordon, J. Math. Phys. 16, 1961-1970 (1975)
     https://doi.org/10.1063/1.522426
   (same algorithm as the recursion in wigner3j.m)
   All 3j symbols with j1 = j1min..j1max are computed, with forward recursion
   from j1min and backward recursion from j1max, joined in the classically
   allowed region. Normalization and sign are fixed via
     sum_j1 (2*j1+1)*(3j symbol)^2 = 1
     sign of 3j symbol for j1max = (-1)^(j2-j3-m1)
   Requires j1>=j2>=j3 (shortest recursion), the triangle condition, |m|<=j,
   and m1+m2+m3==0. */
/*=========================================================================*/
#define JJJ_NBUF 64

double jjj_A(double j, double d2, double s2, double mm)
{
  /* A(j) = sqrt((j^2-(j2-j3)^2)*((j2+j3+1)^2-j^2)*(j^2-m1^2)) */
  double jj = j*j;
  double v = (jj-d2)*(s2-jj)*(jj-mm);
  return (v>0) ? sqrt(v) : 0;
}

double jjj_recursion(int j1, int j2, int j3, int m1, int m2, int m3)
{
  int parity(int);

  /* Recursion: cUp(j)*f(j+1) + cMid(j)*f(j) + cDown(j)*f(j-1) = 0, with
     cUp(j) = j*A(j+1), cDown(j) = (j+1)*A(j), cMid(j) = -(2j+1)*(c1-j(j+1)*dm) */
  const double d2 = (double)(j2-j3)*(j2-j3);
  const double s2 = (double)(j2+j3+1)*(j2+j3+1);
  const double mm = (double)m1*m1;
  const double c1 = ((double)j2*(j2+1)-(double)j3*(j3+1))*m1;
  const double dm = m3 - m2;
  const double bigValue = 1e100; /* rescaling threshold to avoid overflow */

  const int jmin = (j2-j3>abs(m1)) ? j2-j3 : abs(m1);
  const int jmax = j2 + j3;
  const int N = jmax - jmin + 1;
  const int iTarget = j1 - jmin;
  const int signMax = parity(j2-j3-m1);

  double fbuf[JJJ_NBUF], bbuf[JJJ_NBUF];
  double *f = fbuf, *b = bbuf;
  double j, Aj, Ajp, nrm, nrmB, num, den, scale, value;
  int i, k, n;

  if (N==1)
    return signMax/sqrt(2.0*j1+1);

  if (N>JJJ_NBUF) {
    f = (double*)mxMalloc(N*sizeof(double));
    b = (double*)mxMalloc(N*sizeof(double));
  }

  /* Forward recursion from jmin, until the values stop increasing (i.e.
     until past the classically forbidden region at small j1) */
  f[0] = 1;
  j = jmin;
  Ajp = jjj_A(j+1,d2,s2,mm);
  if (jmin==0)
    /* j2==j3 and m1==0: first recursion equation is trivial, use explicit
       values for j1 = 0 and 1 instead */
    f[1] = m2/sqrt((double)j2*(j2+1));
  else
    f[1] = (2*j+1)*(c1-j*(j+1)*dm)/(j*Ajp);
  k = N-1;
  for (i=1; i<N-1; i++) {
    j = jmin + i;
    Aj = Ajp;
    Ajp = jjj_A(j+1,d2,s2,mm);
    f[i+1] = ((2*j+1)*(c1-j*(j+1)*dm)*f[i] - (j+1)*Aj*f[i-1])/(j*Ajp);
    if (fabs(f[i+1])>bigValue)
      for (n=0; n<=i+1; n++) f[n] /= bigValue;
    if (fabs(f[i+1])<fabs(f[i])) {
      k = i;
      break;
    }
  }

  if (k==N-1) {
    /* Forward recursion reached jmax: normalize and fix sign */
    nrm = 0;
    for (i=0; i<N; i++)
      nrm += (2*(jmin+i)+1)*f[i]*f[i];
    value = f[iTarget]/sqrt(nrm);
    if ((f[N-1]>0) != (signMax>0))
      value = -value;
  }
  else {
    /* Backward recursion from jmax down to k-1 */
    b[N-1] = 1;
    j = jmax;
    Aj = jjj_A(j,d2,s2,mm);
    b[N-2] = (2*j+1)*(c1-j*(j+1)*dm)/((j+1)*Aj);
    for (i=N-2; i>=k && i>=1; i--) {
      j = jmin + i;
      Ajp = Aj;
      Aj = jjj_A(j,d2,s2,mm);
      b[i-1] = ((2*j+1)*(c1-j*(j+1)*dm)*b[i] - j*Ajp*b[i+1])/((j+1)*Aj);
      if (fabs(b[i-1])>bigValue)
        for (n=i-1; n<N; n++) b[n] /= bigValue;
    }

    /* Join: scale backward values onto forward values via least-squares fit
       over the overlap k-1..k+1 */
    num = 0;
    den = 0;
    for (i=(k>1 ? k-1 : 0); i<=k+1; i++) {
      num += f[i]*b[i];
      den += b[i]*b[i];
    }
    scale = num/den;

    /* Normalize (values 0..k from forward, k+1..N-1 from scaled backward
       recursion) */
    nrm = 0;
    for (i=0; i<=k; i++)
      nrm += (2*(jmin+i)+1)*f[i]*f[i];
    nrmB = 0;
    for (i=k+1; i<N; i++)
      nrmB += (2*(jmin+i)+1)*b[i]*b[i];
    nrm += scale*scale*nrmB;

    value = (iTarget<=k) ? f[iTarget] : scale*b[iTarget];
    value /= sqrt(nrm);
    /* sign of the 3j symbol for jmax is (-1)^(j2-j3-m1); b[N-1] = 1 */
    if ((scale>0) != (signMax>0))
      value = -value;
  }

  if (N>JJJ_NBUF) {
    mxFree(f);
    mxFree(b);
  }

  return value;
}

/*=========================================================================*/
/* mex implementation of wigner 3j symbols */
/* (used by chili_lm0, chili_lm1, and chili_lm2) */
/*=========================================================================*/
double jjj(int j1, int j2, int j3, int m1, int m2, int m3)
{

double w3j = 0;


int k;
int parity(int);
const int prty = parity(j1+j2+j3);
int phase = 1;

/* Guarantee j1>=j2>=j3 */
if (j1<j3) {
  k = j1; j1 = j3; j3 = k;
  k = m1; m1 = m3; m3 = k;
  phase *= prty;
}
if (j1<j2) {
  k = j1; j1 = j2; j2 = k;
  k = m1; m1 = m2; m2 = k;
  phase *= prty;
}
if (j2<j3) {
  k = j2; j2 = j3; j3 = k;
  k = m2; m2 = m3; m3 = k;
  phase *= prty;
}

/* Guarantee m3>=0 */
if (m3<0) {
  m1 = -m1; m2 = -m2; m3 = -m3;
  phase *= prty;
}


/* Check triangle condition */
if (j1-j2>j3) {
  w3j = 0;
  return w3j;
}

if (j3<=2) {
  /* j3<=2 (covers almost all cases) */
  /* Explicit formulae from Edmonds' book (Table 2, p.125-127) */
  
  double tmp;
    
  int jd = j1 - j2;
  int J = j2;
  int M = m1;

  double x = 2*J - 1 + jd;
  double y = J - M;
  double z = J + M;
  
  /* Prefactor (-1)^(J-M) */
  phase *= parity(J-M);

  switch (j3) {
  case 0:
  
    w3j = 1/sqrt(2.0*J+1);
    break;
  
  case 1:
  
    if (jd==0) {
      if (m3==0) 
        w3j = M/sqrt(J*(J+1)*(2.0*J+1));
      else
        w3j = sqrt(2.0*y*(z+1)/((x+3)*(x+2)*(x+1)));
    }
    else {
      tmp = (x+1)*(x+2)*(x+3);
      if (m3==0)
        w3j = -sqrt(2*(y+1)*(z+1)/tmp);
      else
        w3j = -sqrt(y*(y+1)/tmp);
    }
    break;
  
  case 2:
  
    tmp = x*(x+1)*(x+2)*(x+3)*(x+4);
    switch (m3) {
    case 0:
      switch (jd) {
      case 0:
        w3j = 2*(3*M*M-J*(J+1))/sqrt(tmp);
        break;
      case 1:
        w3j = -2*M*sqrt(6*(z+1)*(y+1)/tmp); break;
      default:
        w3j = sqrt(6*(z+2)*(z+1)*(y+2)*(y+1)/tmp); break;
      }
      break;
    case 1:
      switch (jd) {
      case 0:
        w3j = (2*M+1)*sqrt(6*(z+1)*y/tmp); break;
      case 1:
        w3j = -(2*J+4*M+4)*sqrt(y*(y+1)/tmp); break;
      default:
        w3j = 2*sqrt((z+2)*y*(y+1)*(y+2)/tmp); break;
      }
      break;
    case 2:
      switch (jd) {
      case 0:
        w3j = sqrt(6*(y-1)*y*(z+1)*(z+2)/tmp); break;
      case 1:
        w3j = -2*sqrt((y-1)*y*(y+1)*(z+2)/tmp); break;
      default:
        w3j = sqrt((y-1)*y*(y+1)*(y+2)/tmp); break;
      }
      break;
    }
    break;
  }
}
else {
  /* General algorithm: recursion */
  if (m1+m2+m3!=0 || abs(m1)>j1 || abs(m2)>j2 || m3>j3)
    w3j = 0;
  else
    w3j = jjj_recursion(j1,j2,j3,m1,m2,m3);
}

return phase*w3j;

}
