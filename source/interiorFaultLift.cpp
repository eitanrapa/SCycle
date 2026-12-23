#include "interiorFaultLift.hpp"
#include <map>
#include <vector>

#define FILENAME "interiorFaultLift.cpp"

using namespace std;


InteriorFaultLift::InteriorFaultLift(Domain& D, const PetscInt iRow, const bool kinkLift)
: _D(&D), _iRow(iRow), _yFault(0.), _kinkLift(kinkLift),
  _step(NULL), _band(NULL), _Ut(NULL), _U(NULL), _c(NULL), _cFault(NULL), _Aq(NULL), _halfDy2(NULL), _dy(NULL),
  _slip(NULL), _aS(NULL), _aC(NULL), _gS(NULL), _gC(NULL), _Zd(NULL), _work(NULL), _work2(NULL),
  _W(NULL), _Wg(NULL), _fluxNorm(NULL),
  _tauPlus(NULL), _cPlus(NULL), _muPlus(NULL), _dyPlus(0.),
  _fault2body(NULL), _rowMinus(NULL), _rowPlus(NULL)
{
  PetscErrorCode ierr = 0;

  // y of every grid row on every rank (y along the top boundary is D._z0): the fault position
  {
    VecScatter toAll; Vec yAll;
    VecScatterCreateToAll(D._z0,&toAll,&yAll);
    VecScatterBegin(toAll,D._z0,yAll,INSERT_VALUES,SCATTER_FORWARD);
    VecScatterEnd(toAll,D._z0,yAll,INSERT_VALUES,SCATTER_FORWARD);
    const PetscScalar *y;
    VecGetArrayRead(yAll,&y);
    _yFault = 0.5*(y[iRow] + y[iRow+1]);
    _dyPlus = y[iRow+1] - _yFault;
    VecRestoreArrayRead(yAll,&y);
    VecScatterDestroy(&toAll);
    VecDestroy(&yAll);
  }

  // body fields: the step (1 on rows past the fault), the band of rows whose D_y stencil crosses
  // the fault (interior stencils reach 2 rows for 4th order, 1 for 2nd), and with B+ the distance
  // from the fault
  VecDuplicate(D._y,&_step);
  VecDuplicate(D._y,&_band);
  VecDuplicate(D._y,&_Ut); VecSet(_Ut,0.);
  VecDuplicate(D._y,&_U);  VecSet(_U,0.);
  VecDuplicate(D._y,&_slip); VecSet(_slip,0.);
  VecDuplicate(D._y,&_work);
  VecDuplicate(D._y,&_work2);
  PetscInt Istart, Iend;
  VecGetOwnershipRange(_step,&Istart,&Iend);
  PetscScalar *s;
  VecGetArray(_step,&s);
  for (PetscInt Ii = Istart; Ii < Iend; Ii++) { s[Ii-Istart] = (Ii/D._Nz > iRow) ? 1.0 : 0.0; }
  VecRestoreArray(_step,&s);
  VecGetArray(_band,&s);
  for (PetscInt Ii = Istart; Ii < Iend; Ii++) {
    const PetscInt iy = Ii/D._Nz;
    s[Ii-Istart] = (iy >= iRow - 2 && iy <= iRow + 3) ? 1.0 : 0.0;
  }
  VecRestoreArray(_band,&s);
  if (_kinkLift) {
    VecDuplicate(D._y,&_c); VecSet(_c,0.);
    VecDuplicate(D._y,&_dy);
    VecCopy(D._y,_dy);
    VecShift(_dy,-_yFault);                     // y - yf
    VecDuplicate(D._y,&_halfDy2);
    VecPointwiseMult(_halfDy2,_dy,_dy);
    VecScale(_halfDy2,0.5);                     // (y - yf)^2 / 2
  }

  // scatter copying a fault vector into every row: body entry Ii takes fault entry Ii % Nz
  {
    const PetscInt n = Iend - Istart;
    PetscInt *from;
    PetscMalloc1(n,&from);
    for (PetscInt i = 0; i < n; i++) { from[i] = (Istart + i) % D._Nz; }
    IS isFrom, isTo;
    ISCreateGeneral(PETSC_COMM_WORLD,n,from,PETSC_OWN_POINTER,&isFrom);
    ISCreateStride(PETSC_COMM_WORLD,n,Istart,1,&isTo);
    VecScatterCreate(D._y0,isFrom,_Ut,isTo,&_fault2body);
    ISDestroy(&isFrom);
    ISDestroy(&isTo);
  }

  // the rows on either side of the fault
  ierr = D.makeRowScatter(iRow,_rowMinus); assert(ierr == 0);
  ierr = D.makeRowScatter(iRow+1,_rowPlus); assert(ierr == 0);
  VecDuplicate(D._y0,&_tauPlus);
  VecDuplicate(D._y0,&_cPlus); VecSet(_cPlus,0.);
  VecDuplicate(D._y0,&_muPlus);
}


InteriorFaultLift::~InteriorFaultLift()
{
  VecDestroy(&_step);
  VecDestroy(&_band);
  VecDestroy(&_Ut);
  VecDestroy(&_U);
  VecDestroy(&_c);
  VecDestroy(&_cFault);
  VecDestroy(&_Aq);
  VecDestroy(&_halfDy2);
  VecDestroy(&_dy);
  VecDestroy(&_slip);
  VecDestroy(&_aS); VecDestroy(&_aC); VecDestroy(&_gS); VecDestroy(&_gC);
  MatDestroy(&_Zd);
  VecDestroy(&_work);
  VecDestroy(&_work2);
  VecDestroy(&_W);
  VecDestroy(&_Wg);
  VecDestroy(&_fluxNorm);
  VecDestroy(&_tauPlus);
  VecDestroy(&_cPlus);
  VecDestroy(&_muPlus);
  VecScatterDestroy(&_fault2body);
}


// row iRow with y between rows iRow and iRow + 1, and the midpoint of those rows
PetscErrorCode InteriorFaultLift::locate(Domain& D, const PetscScalar yWanted, PetscInt& iRow, PetscScalar& yMid)
{
  PetscErrorCode ierr = 0;

  // y of every grid row, on every rank (y along the top boundary is D._z0)
  VecScatter toAll; Vec yAll;
  ierr = VecScatterCreateToAll(D._z0,&toAll,&yAll); CHKERRQ(ierr);
  ierr = VecScatterBegin(toAll,D._z0,yAll,INSERT_VALUES,SCATTER_FORWARD); CHKERRQ(ierr);
  ierr = VecScatterEnd(toAll,D._z0,yAll,INSERT_VALUES,SCATTER_FORWARD); CHKERRQ(ierr);
  const PetscScalar *y;
  ierr = VecGetArrayRead(yAll,&y); CHKERRQ(ierr);

  iRow = -1;
  for (PetscInt i = 0; i < D._Ny - 1; i++) {
    if (y[i] <= yWanted && yWanted < y[i+1]) { iRow = i; break; }
  }
  if (iRow >= 0) { yMid = 0.5*(y[iRow] + y[iRow+1]); }
  const PetscScalar yFirst = y[0], yLast = y[D._Ny-1];

  ierr = VecRestoreArrayRead(yAll,&y); CHKERRQ(ierr);
  ierr = VecScatterDestroy(&toAll); CHKERRQ(ierr);
  ierr = VecDestroy(&yAll); CHKERRQ(ierr);

  if (iRow < 0) {
    PetscPrintf(PETSC_COMM_WORLD,"Error: interior fault position y = %g km is outside the grid [%g, %g] km\n",yWanted,yFirst,yLast);
    SETERRQ(PETSC_COMM_WORLD,PETSC_ERR_ARG_OUTOFRANGE,"interior fault outside the grid");
  }
  if (iRow < 6 || iRow + 1 > D._Ny - 7) {
    PetscPrintf(PETSC_COMM_WORLD,"Error: an interior fault must lie at least 6 grid rows from the left and right boundaries;\n"
      "       y = %g km falls between rows %i and %i of %i\n",yWanted,iRow,iRow+1,D._Ny);
    SETERRQ(PETSC_COMM_WORLD,PETSC_ERR_ARG_OUTOFRANGE,"interior fault too close to a boundary");
  }
  return ierr;
}


// The crossing part of an operator M in y (see the header), from M on the step and on its complement, each also times
// (y - yf)^2 / 2: the sums run over the entries on the other side of the fault only, so far rows get an exact 0.
PetscErrorCode InteriorFaultLift::crossingCoefs(const Mat& M, Vec& aS, Vec& aC)
{
  PetscErrorCode ierr = 0;
  Vec x, y;
  ierr = VecDuplicate(_work,&x); CHKERRQ(ierr);
  ierr = VecDuplicate(_work,&y); CHKERRQ(ierr);
  aC = NULL;
  for (int k = 0; k < (_kinkLift ? 2 : 1); k++) {
    Vec a;
    ierr = VecDuplicate(_work,&a); CHKERRQ(ierr);
    ierr = VecCopy(_step,x); CHKERRQ(ierr);                              // rows past the fault
    if (k == 1) { ierr = VecPointwiseMult(x,x,_halfDy2); CHKERRQ(ierr); }
    ierr = MatMult(M,x,y); CHKERRQ(ierr);
    ierr = VecPointwiseMult(x,_step,y); CHKERRQ(ierr);
    ierr = VecWAXPY(a,-1.0,x,y); CHKERRQ(ierr);                          // (1 - step) .* M (step .* f)
    ierr = VecSet(x,1.0); CHKERRQ(ierr);
    ierr = VecAXPY(x,-1.0,_step); CHKERRQ(ierr);                         // rows up to the fault
    if (k == 1) { ierr = VecPointwiseMult(x,x,_halfDy2); CHKERRQ(ierr); }
    ierr = MatMult(M,x,y); CHKERRQ(ierr);
    ierr = VecPointwiseMult(y,_step,y); CHKERRQ(ierr);
    ierr = VecAXPY(a,-1.0,y); CHKERRQ(ierr);                             // - step .* M ((1 - step) .* f)
    if (k == 0) { aS = a; } else { aC = a; }
  }
  ierr = VecDestroy(&x); CHKERRQ(ierr);
  ierr = VecDestroy(&y); CHKERRQ(ierr);
  return ierr;
}


// out += f (aS .* slip + aC .* c), on the rows a stencil can reach across the fault
PetscErrorCode InteriorFaultLift::addCrossing(const Vec& aS, const Vec& aC, const PetscScalar f, Vec& out) const
{
  PetscErrorCode ierr = 0;
  const PetscInt Nz = _D->_Nz;
  PetscInt lo, hi;
  ierr = VecGetOwnershipRange(out,&lo,&hi); CHKERRQ(ierr);
  const PetscInt first = max(lo,(_iRow - 7)*Nz), last = min(hi,(_iRow + 9)*Nz);
  if (first >= last) { return ierr; }
  const PetscScalar *a, *s, *b = NULL, *c = NULL;
  PetscScalar *o;
  ierr = VecGetArrayRead(aS,&a); CHKERRQ(ierr);
  ierr = VecGetArrayRead(_slip,&s); CHKERRQ(ierr);
  if (aC != NULL) { ierr = VecGetArrayRead(aC,&b); CHKERRQ(ierr); ierr = VecGetArrayRead(_c,&c); CHKERRQ(ierr); }
  ierr = VecGetArray(out,&o); CHKERRQ(ierr);
  for (PetscInt i = first - lo; i < last - lo; i++) { o[i] += f*(a[i]*s[i] + (b != NULL ? b[i]*c[i] : 0.0)); }
  ierr = VecRestoreArray(out,&o); CHKERRQ(ierr);
  ierr = VecRestoreArrayRead(aS,&a); CHKERRQ(ierr);
  ierr = VecRestoreArrayRead(_slip,&s); CHKERRQ(ierr);
  if (aC != NULL) { ierr = VecRestoreArrayRead(aC,&b); CHKERRQ(ierr); ierr = VecRestoreArrayRead(_c,&c); CHKERRQ(ierr); }
  return ierr;
}


// Ut = slip (+ Kt with B+) on every row, U = Ut on rows past the fault
PetscErrorCode InteriorFaultLift::setSlip(const Vec& slip, const Mat& A, const Vec* source)
{
  PetscErrorCode ierr = 0;
  ierr = VecScatterBegin(_fault2body,slip,_slip,INSERT_VALUES,SCATTER_FORWARD); CHKERRQ(ierr);
  ierr = VecScatterEnd(_fault2body,slip,_slip,INSERT_VALUES,SCATTER_FORWARD); CHKERRQ(ierr);
  ierr = VecCopy(_slip,_Ut); CHKERRQ(ierr);
  if (_kinkLift) {
    if (_Aq == NULL) { // A q on row _iRow: the y-part of A on the quadratic, mu times the row weights
      ierr = VecDuplicate(_tauPlus,&_Aq); CHKERRQ(ierr);
      ierr = VecDuplicate(_tauPlus,&_cFault); CHKERRQ(ierr);
      ierr = MatMult(A,_halfDy2,_work); CHKERRQ(ierr);
      ierr = VecScatterBegin(*_rowMinus,_work,_Aq,INSERT_VALUES,SCATTER_FORWARD); CHKERRQ(ierr);
      ierr = VecScatterEnd(*_rowMinus,_work,_Aq,INSERT_VALUES,SCATTER_FORWARD); CHKERRQ(ierr);
      ierr = depthPart(A); CHKERRQ(ierr);
    }
    // c = -(A delta - [S])/(A q) on row _iRow, the jump of w_yy across the fault, copied to every row
    ierr = MatMult(_Zd,slip,_work); CHKERRQ(ierr);
    ierr = VecScatterBegin(*_rowMinus,_work,_cFault,INSERT_VALUES,SCATTER_FORWARD); CHKERRQ(ierr);
    ierr = VecScatterEnd(*_rowMinus,_work,_cFault,INSERT_VALUES,SCATTER_FORWARD); CHKERRQ(ierr);
    if (source != NULL) { // [S] = S(_iRow + 1) - S(_iRow)
      ierr = VecScatterBegin(*_rowPlus,*source,_tauPlus,INSERT_VALUES,SCATTER_FORWARD); CHKERRQ(ierr);
      ierr = VecScatterEnd(*_rowPlus,*source,_tauPlus,INSERT_VALUES,SCATTER_FORWARD); CHKERRQ(ierr);
      ierr = VecScatterBegin(*_rowMinus,*source,_cPlus,INSERT_VALUES,SCATTER_FORWARD); CHKERRQ(ierr);
      ierr = VecScatterEnd(*_rowMinus,*source,_cPlus,INSERT_VALUES,SCATTER_FORWARD); CHKERRQ(ierr);
      ierr = VecAXPY(_tauPlus,-1.0,_cPlus); CHKERRQ(ierr);
      ierr = VecAXPY(_cFault,-1.0,_tauPlus); CHKERRQ(ierr);
    }
    ierr = VecPointwiseDivide(_cFault,_cFault,_Aq); CHKERRQ(ierr);
    ierr = VecScale(_cFault,-1.0); CHKERRQ(ierr);
    ierr = VecScatterBegin(_fault2body,_cFault,_c,INSERT_VALUES,SCATTER_FORWARD); CHKERRQ(ierr);
    ierr = VecScatterEnd(_fault2body,_cFault,_c,INSERT_VALUES,SCATTER_FORWARD); CHKERRQ(ierr);
    // Kt = c (y - yf)^2 / 2, added to the slip
    ierr = VecPointwiseMult(_work,_c,_halfDy2); CHKERRQ(ierr);
    ierr = VecAXPY(_Ut,1.0,_work); CHKERRQ(ierr);
  }
  ierr = VecPointwiseMult(_U,_step,_Ut); CHKERRQ(ierr);
  return ierr;
}


// _Zd: row _iRow of A acting on a fault vector copied to every row. The entries of A at one depth add up, so the
// y-part of A drops out and its z-part with the top and bottom boundary terms remains.
PetscErrorCode InteriorFaultLift::depthPart(const Mat& A)
{
  PetscErrorCode ierr = 0;
  const PetscInt Nz = _D->_Nz;
  PetscInt lo, hi, zlo, zhi;
  ierr = VecGetOwnershipRange(_work,&lo,&hi); CHKERRQ(ierr);
  ierr = VecGetOwnershipRange(_tauPlus,&zlo,&zhi); CHKERRQ(ierr);
  const PetscInt first = max(lo,_iRow*Nz), last = min(hi,(_iRow + 1)*Nz);
  vector<PetscInt> dnnz(hi-lo,0), onnz(hi-lo,0);
  vector<map<PetscInt,PetscScalar> > rows(first < last ? last - first : 0);
  for (PetscInt Ii = first; Ii < last; Ii++) {
    PetscInt n; const PetscInt *cols; const PetscScalar *vals;
    ierr = MatGetRow(A,Ii,&n,&cols,&vals); CHKERRQ(ierr);
    for (PetscInt k = 0; k < n; k++) { rows[Ii-first][cols[k] % Nz] += vals[k]; }
    ierr = MatRestoreRow(A,Ii,&n,&cols,&vals); CHKERRQ(ierr);
    for (map<PetscInt,PetscScalar>::iterator it = rows[Ii-first].begin(); it != rows[Ii-first].end(); it++) {
      if (it->first >= zlo && it->first < zhi) { dnnz[Ii-lo]++; } else { onnz[Ii-lo]++; }
    }
  }
  ierr = MatCreateAIJ(PETSC_COMM_WORLD,hi-lo,zhi-zlo,PETSC_DETERMINE,PETSC_DETERMINE,0,dnnz.data(),0,onnz.data(),&_Zd); CHKERRQ(ierr);
  for (PetscInt Ii = first; Ii < last; Ii++) {
    for (map<PetscInt,PetscScalar>::iterator it = rows[Ii-first].begin(); it != rows[Ii-first].end(); it++) {
      ierr = MatSetValue(_Zd,Ii,it->first,it->second,INSERT_VALUES); CHKERRQ(ierr);
    }
  }
  ierr = MatAssemblyBegin(_Zd,MAT_FINAL_ASSEMBLY); CHKERRQ(ierr);
  ierr = MatAssemblyEnd(_Zd,MAT_FINAL_ASSEMBLY); CHKERRQ(ierr);
  return ierr;
}


// rhs += A U - step .* (A Ut): the right-hand side for the displacement u with this fault's jump
PetscErrorCode InteriorFaultLift::addToRhs(const Mat& A, Vec& rhs)
{
  PetscErrorCode ierr = 0;
  if (_aS == NULL) { ierr = crossingCoefs(A,_aS,_aC); CHKERRQ(ierr); }
  ierr = addCrossing(_aS,_aC,1.0,rhs); CHKERRQ(ierr);
  return ierr;
}


// D_y U on the band rows, less c (y - yf) past the fault, as _gS .* slip + _gC .* c
PetscErrorCode InteriorFaultLift::strainCoefs(SbpOps* sbp)
{
  PetscErrorCode ierr = 0;
  ierr = VecDuplicate(_work,&_gS); CHKERRQ(ierr);
  ierr = sbp->Dy(_step,_gS); CHKERRQ(ierr);
  ierr = VecPointwiseMult(_gS,_gS,_band); CHKERRQ(ierr);
  if (_kinkLift) {
    ierr = VecDuplicate(_work,&_gC); CHKERRQ(ierr);
    ierr = VecPointwiseMult(_work,_step,_halfDy2); CHKERRQ(ierr);
    ierr = sbp->Dy(_work,_gC); CHKERRQ(ierr);
    ierr = VecPointwiseMult(_work,_step,_dy); CHKERRQ(ierr);
    ierr = VecAXPY(_gC,-1.0,_work); CHKERRQ(ierr);
    ierr = VecPointwiseMult(_gC,_gC,_band); CHKERRQ(ierr);
  }
  return ierr;
}


// On the band rows, sxy = mu D_y u becomes mu D_y (u - U) + mu c (y - yf) step: the y-derivative
// of the continuous part, plus the exact dK/dy of the B+ lift. Off the band D_y U = 0 (U is constant
// in y there), and mu D_y u is kept: it is more accurate than D_y applied to the large quadratic K.
PetscErrorCode InteriorFaultLift::correctStress(Vec& sxy, SbpOps* sbp, const Vec& mu)
{
  PetscErrorCode ierr = 0;
  if (_gS == NULL) { ierr = strainCoefs(sbp); CHKERRQ(ierr); }
  ierr = VecSet(_work,0.0); CHKERRQ(ierr);
  ierr = addCrossing(_gS,_gC,1.0,_work); CHKERRQ(ierr);
  ierr = VecPointwiseMult(_work,_work,mu); CHKERRQ(ierr);
  ierr = VecAXPY(sxy,-1.0,_work); CHKERRQ(ierr);
  return ierr;
}


// The strain version of correctStress: gxy = D_y u becomes D_y (u - U) + c (y - yf) step on the band.
PetscErrorCode InteriorFaultLift::correctStrain(Vec& gxy, SbpOps* sbp)
{
  PetscErrorCode ierr = 0;
  if (_gS == NULL) { ierr = strainCoefs(sbp); CHKERRQ(ierr); }
  ierr = addCrossing(_gS,_gC,-1.0,gxy); CHKERRQ(ierr);
  return ierr;
}


// Fault traction: the average of sxy (after correctStress) on the two rows, less this lift's own
// dK/dy there (mu c (y - yf) on row iRow + 1 only, so half of it in the average); what remains is
// the average of mu D_y w, which includes the stress of every other fault.
PetscErrorCode InteriorFaultLift::traction(const Vec& sxy, const Vec& mu, Vec& tau)
{
  PetscErrorCode ierr = 0;
  ierr = VecScatterBegin(*_rowMinus,sxy,tau,INSERT_VALUES,SCATTER_FORWARD); CHKERRQ(ierr);
  ierr = VecScatterEnd(*_rowMinus,sxy,tau,INSERT_VALUES,SCATTER_FORWARD); CHKERRQ(ierr);
  ierr = VecScatterBegin(*_rowPlus,sxy,_tauPlus,INSERT_VALUES,SCATTER_FORWARD); CHKERRQ(ierr);
  ierr = VecScatterEnd(*_rowPlus,sxy,_tauPlus,INSERT_VALUES,SCATTER_FORWARD); CHKERRQ(ierr);
  ierr = VecAXPY(tau,1.0,_tauPlus); CHKERRQ(ierr);
  ierr = VecScale(tau,0.5); CHKERRQ(ierr);
  if (_kinkLift) {
    ierr = VecScatterBegin(*_rowPlus,_c,_cPlus,INSERT_VALUES,SCATTER_FORWARD); CHKERRQ(ierr);
    ierr = VecScatterEnd(*_rowPlus,_c,_cPlus,INSERT_VALUES,SCATTER_FORWARD); CHKERRQ(ierr);
    ierr = VecScatterBegin(*_rowPlus,mu,_muPlus,INSERT_VALUES,SCATTER_FORWARD); CHKERRQ(ierr);
    ierr = VecScatterEnd(*_rowPlus,mu,_muPlus,INSERT_VALUES,SCATTER_FORWARD); CHKERRQ(ierr);
    ierr = VecPointwiseMult(_cPlus,_cPlus,_muPlus); CHKERRQ(ierr);
    ierr = VecAXPY(tau,-0.5*_dyPlus,_cPlus); CHKERRQ(ierr);
  }
  return ierr;
}


// Fault traction where the rock also creeps: the flux of the discrete momentum balance through the fault
// plane (see the header). B^T P sums over y to mu (H_z z_r), the flux of a unit strain, which gives the
// norm without the operators' internals.
PetscErrorCode InteriorFaultLift::fluxTraction(const Vec& u, const Vec& gVxy, const Mat& A, const Mat& B, const Vec& mu, Vec& tau)
{
  PetscErrorCode ierr = 0;
  if (_W == NULL) {
    ierr = VecDuplicate(_work,&_W); CHKERRQ(ierr);
    ierr = VecDuplicate(_work,&_Wg); CHKERRQ(ierr);
    ierr = VecDuplicate(_tauPlus,&_fluxNorm); CHKERRQ(ierr);
    ierr = VecSet(_work,1.0); CHKERRQ(ierr);
    ierr = VecAXPY(_work,-1.0,_step); CHKERRQ(ierr);                     // P
    ierr = MatMult(A,_work,_W); CHKERRQ(ierr);
    ierr = MatMultTranspose(B,_work,_Wg); CHKERRQ(ierr);
    // only the flux in y belongs to the fault: where the base or the surface is held (a Dirichlet condition in z), A
    // of a constant is its penalty, the same in A P on the rows of P, and is taken out
    ierr = VecSet(_work2,1.0); CHKERRQ(ierr);
    Vec A1;
    ierr = VecDuplicate(_work,&A1); CHKERRQ(ierr);
    ierr = MatMult(A,_work2,A1); CHKERRQ(ierr);
    ierr = VecPointwiseMult(A1,A1,_work); CHKERRQ(ierr);
    ierr = VecAXPY(_W,-1.0,A1); CHKERRQ(ierr);
    ierr = VecDestroy(&A1); CHKERRQ(ierr);
    // keep the rows near the fault: what is left at the y-boundaries is the flux through them
    PetscInt Istart, Iend;
    ierr = VecGetOwnershipRange(_W,&Istart,&Iend); CHKERRQ(ierr);
    PetscScalar *w, *g;
    ierr = VecGetArray(_W,&w); CHKERRQ(ierr);
    ierr = VecGetArray(_Wg,&g); CHKERRQ(ierr);
    for (PetscInt Ii = Istart; Ii < Iend; Ii++) {
      const PetscInt iy = Ii/_D->_Nz;
      if (iy < _iRow - 4 || iy > _iRow + 5) { w[Ii-Istart] = 0.0; g[Ii-Istart] = 0.0; }
    }
    ierr = VecRestoreArray(_W,&w); CHKERRQ(ierr);
    ierr = VecRestoreArray(_Wg,&g); CHKERRQ(ierr);
    // sum over y of B^T P = mu (H_z z_r), with mu on the fault the mean of the two rows
    ierr = VecSet(_fluxNorm,0.0); CHKERRQ(ierr);
    ierr = VecScatterBegin(_fault2body,_Wg,_fluxNorm,ADD_VALUES,SCATTER_REVERSE); CHKERRQ(ierr);
    ierr = VecScatterEnd(_fault2body,_Wg,_fluxNorm,ADD_VALUES,SCATTER_REVERSE); CHKERRQ(ierr);
    ierr = VecScatterBegin(*_rowMinus,mu,_muPlus,INSERT_VALUES,SCATTER_FORWARD); CHKERRQ(ierr);
    ierr = VecScatterEnd(*_rowMinus,mu,_muPlus,INSERT_VALUES,SCATTER_FORWARD); CHKERRQ(ierr);
    ierr = VecScatterBegin(*_rowPlus,mu,_tauPlus,INSERT_VALUES,SCATTER_FORWARD); CHKERRQ(ierr);
    ierr = VecScatterEnd(*_rowPlus,mu,_tauPlus,INSERT_VALUES,SCATTER_FORWARD); CHKERRQ(ierr);
    ierr = VecAXPY(_muPlus,1.0,_tauPlus); CHKERRQ(ierr);
    ierr = VecScale(_muPlus,0.5); CHKERRQ(ierr);
    ierr = VecPointwiseDivide(_fluxNorm,_fluxNorm,_muPlus); CHKERRQ(ierr);
  }
  ierr = VecWAXPY(_work,-1.0,_U,u); CHKERRQ(ierr);                       // u - U
  ierr = VecPointwiseMult(_work,_W,_work); CHKERRQ(ierr);
  ierr = VecPointwiseMult(_work2,_Wg,gVxy); CHKERRQ(ierr);
  ierr = VecAXPY(_work,-1.0,_work2); CHKERRQ(ierr);
  ierr = VecSet(tau,0.0); CHKERRQ(ierr);
  ierr = VecScatterBegin(_fault2body,_work,tau,ADD_VALUES,SCATTER_REVERSE); CHKERRQ(ierr);
  ierr = VecScatterEnd(_fault2body,_work,tau,ADD_VALUES,SCATTER_REVERSE); CHKERRQ(ierr);
  ierr = VecPointwiseDivide(tau,tau,_fluxNorm); CHKERRQ(ierr);
  return ierr;
}
