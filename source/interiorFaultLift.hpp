#ifndef INTERIORFAULTLIFT_HPP_INCLUDED
#define INTERIORFAULTLIFT_HPP_INCLUDED

#include <petscksp.h>
#include "domain.hpp"
#include "sbpOps.hpp"

/*
 * Interior fault in the elastic momentum balance by a jump-corrected right-hand side.
 *
 * The fault lies midway between grid rows iRow and iRow + 1, and its slip delta(z) is the jump of
 * the displacement u across it. With the step field U = delta(z) on rows > iRow (0 elsewhere) and
 * its smooth extension Ut = delta(z) on every row, the displacement solves
 *
 *     A u = rhs_BC + J,    J = A U - step .* (A Ut),
 *
 * with the unchanged operator A. J is nonzero only on rows whose y-stencil crosses the fault: the
 * y-derivatives annihilate Ut, and the z-derivatives and the boundary terms act within a row or see
 * the same field in U and Ut. u is the physical displacement, jump included. w = u - U is
 * continuous across the fault, so the y-strain on rows whose D_y stencil crosses the fault is taken
 * from w (correctStress); elsewhere, and for z-strains, u is used as it is. The fault traction, the
 * average of mu D_y w on rows iRow and iRow + 1, is first order in the grid spacing when the slip
 * varies with depth, because w_yy then jumps by c = -(mu delta')'/mu across the fault.
 *
 * "B+" (kinkLift, the default): the lift also carries K = c(z) (y - yf)^2 / 2 on rows past the
 * fault (Kt on every row), which removes that jump: w = u - U - K is C2 and the traction becomes
 * second order. Near the fault the stress is mu D_y w + mu c (y - yf) on rows past it, and the fault
 * traction is taken from mu D_y w alone (dK/dy vanishes at the fault). Far from it, mu D_y u is
 * used: D_y of the quadratic K is not exact on stretched grids or at the boundary closures, and K
 * grows with the distance from the fault. c is computed each time the slip changes from the
 * operator itself, so that A Ut vanishes on the fault rows: c = -(A delta)/(A q) on row iRow, with
 * delta and q = (y - yf)^2 / 2 extended to every row. A acts on delta through its z-part (with the
 * top and bottom boundary terms) and on q through its y-part, so the ratio is the discrete
 * -(mu delta')'/mu, consistent with A up to the free surface.
 *
 * With a body source S in the momentum balance, A u = rhs + S + J (the viscous strains of the power
 * law, S = d/dy(mu gVxy) + d/dz(mu gVxz)), S itself can jump across the fault: gVxz does wherever
 * the fault slips. w is then C2 only if A Ut matches that jump, [S] = S(iRow + 1) - S(iRow), so
 * c = -(A delta - [S])/(A q). In fully relaxed viscous regions [S] cancels most of A delta.
 *
 * traction() extrapolates sxy to the fault with the kink mu c, which is right in an elastic body only.
 * Creeping rock relaxes the stress that the slip's curvature would leave, while mu c keeps growing with
 * the slip: over thousands of years the friction law would get tens to hundreds of MPa too little above
 * a locked tip. fluxTraction(), for the power law, is the force per area that the discrete momentum
 * balance itself passes across the plane between rows iRow and iRow + 1. Summed over the rows up to iRow
 * the balance A (u - U) = B gVxy + ... telescopes in y to the flux through that plane, so with P = 1 on
 * those rows and 0 beyond (A is symmetric)
 *     tau = sum over y of [ (A P - P (A 1)) (u - U) - (B^T P) gVxy ] / (H_z z_r),
 * of which only the rows near the fault count (A 1 is the penalty of a base or surface that is held). Both blocks feel exactly this traction, so the force in the
 * crust is the friction's; it is second order in the row spacing, with or without viscous strain.
 *
 * What the lift adds to the right-hand side, the strain, ... is nonzero only on the few rows whose y-stencil crosses the
 * fault, and those operators do not couple depths. For an operator M in y the crossing part of the lift,
 *     (1 - step) .* M U - step .* M (Ut - U),
 * is therefore aS .* slip + aC .* c with two fields computed once (crossingCoefs), instead of products with whole-grid
 * matrices at every evaluation. A enters like this in J (its part in z acts within a row and crosses nothing).
 *
 * Requires mu continuous across the fault and the fault at least 6 rows from the y-boundaries
 * (the boundary closures of the y-operators span 6 rows).
 */
class InteriorFaultLift
{
private:
  // disable default copy constructor and assignment operator
  InteriorFaultLift(const InteriorFaultLift& that);
  InteriorFaultLift& operator=(const InteriorFaultLift& rhs);

  PetscErrorCode depthPart(const Mat& A);    // builds _Zd
  PetscErrorCode strainCoefs(SbpOps* sbp);   // builds _gS and _gC

public:
  Domain      *_D;
  PetscInt     _iRow;        // the fault lies between grid rows _iRow and _iRow + 1
  PetscScalar  _yFault;      // its position (km), the midpoint of the two rows
  bool         _kinkLift;    // B+: also lift the jump in w_yy (second-order traction)
  Vec          _step;        // body field: 1 on rows > _iRow, 0 elsewhere
  Vec          _band;        // body field: 1 on rows _iRow - 2 .. _iRow + 3 (D_y stencils that cross the fault), 0 elsewhere
  Vec          _Ut, _U;      // lift on every row (slip + Kt) and on rows > _iRow only (body fields)
  Vec          _c;           // B+: c(z) = -(mu delta')'/mu on every row (body field)
  Vec          _cFault, _Aq; // B+: c on the fault nodes, and (A q) on row _iRow (computed once)
  Vec          _halfDy2, _dy; // B+: (y - yf)^2 / 2 and y - yf (body fields)
  Vec          _slip;        // the slip copied to every row (body field)
  Vec          _aS, _aC;     // crossing coefficients of A, for addToRhs (body fields, computed once)
  Vec          _gS, _gC;     // of D_y on the band, with - c (y - yf) past the fault, for correctStrain and correctStress
  Mat          _Zd;          // row _iRow of A on a fault vector copied to every row: the z-part of A (body x fault)
  Vec          _work, _work2; // body work vectors
  Vec          _W, _Wg;      // fluxTraction: A P and B^T P on the rows near the fault, 0 elsewhere (body fields)
  Vec          _fluxNorm;    // fluxTraction: H_z z_r on the fault nodes
  Vec          _tauPlus, _cPlus, _muPlus; // fault-size work vectors (row _iRow + 1)
  PetscScalar  _dyPlus;      // y of row _iRow + 1 minus yf
  VecScatter   _fault2body;  // copies a fault vector (size Nz) into every row of a body field
  VecScatter  *_rowMinus, *_rowPlus; // body field -> rows _iRow and _iRow + 1 (owned by the Domain)

  InteriorFaultLift(Domain& D, const PetscInt iRow, const bool kinkLift = true);
  ~InteriorFaultLift();

  // set U and Ut from the slip (size Nz); with B+ also c, from the momentum-balance operator A and,
  // if given, the body source S on the right-hand side (body field)
  PetscErrorCode setSlip(const Vec& slip, const Mat& A, const Vec* source = NULL);
  PetscErrorCode addToRhs(const Mat& A, Vec& rhs);   // rhs += A U - step .* (A Ut)
  // sxy = mu D_y u on entry; on the band rows it becomes mu D_y (u - U) (+ mu c (y - yf) past the fault)
  PetscErrorCode correctStress(Vec& sxy, SbpOps* sbp, const Vec& mu);
  // the same for a strain: gxy = D_y u on entry; on the band rows it becomes D_y (u - U) (+ c (y - yf) past the fault)
  PetscErrorCode correctStrain(Vec& gxy, SbpOps* sbp);
  // fault traction from the physical sxy: average of the two rows, less this lift's own dK/dy term
  PetscErrorCode traction(const Vec& sxy, const Vec& mu, Vec& tau);
  // the traction the momentum balance A u = B gVxy + C gVxz + ... passes across the fault (rock that also
  // creeps); u and gVxy are body fields, and A and B are needed at the first call only
  PetscErrorCode fluxTraction(const Vec& u, const Vec& gVxy, const Mat& A, const Mat& B, const Vec& mu, Vec& tau);

  // the fields aS and aC of the crossing part of an operator M in y (created here; the caller destroys them), and
  // out += f (aS .* slip + aC .* c) for the slip of the last setSlip
  PetscErrorCode crossingCoefs(const Mat& M, Vec& aS, Vec& aC);
  PetscErrorCode addCrossing(const Vec& aS, const Vec& aC, const PetscScalar f, Vec& out) const;

  // the row iRow such that y lies between rows iRow and iRow + 1, and the midpoint of those rows;
  // stops with a message if the fault would be closer than 6 rows to the left or right boundary
  static PetscErrorCode locate(Domain& D, const PetscScalar y, PetscInt& iRow, PetscScalar& yMid);
};

#endif
