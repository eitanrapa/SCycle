#ifndef POWERLAW_H_INCLUDED
#define POWERLAW_H_INCLUDED

#include <petscksp.h>
#include <string>
#include <cmath>
#include <vector>
#include <map>
#include <petscviewerhdf5.h>
#include "genFuncs.hpp"
#include "domain.hpp"
#include "interiorFaultLift.hpp"
#include "heatEquation.hpp"
#include "sbpOps.hpp"
#include "sbpOps_m_constGrid.hpp"
#include "sbpOps_m_varGrid.hpp"
#include "dislocationCreep.hpp"
#include "diffusionCreep.hpp"
#include "dissolutionPrecipitationCreep.hpp"
#include "pseudoplasticity.hpp"

using namespace std;


class PowerLaw
{
  private:
    // disable default copy constructor and assignment operator
    PowerLaw(const PowerLaw &that);
    PowerLaw& operator=(const PowerLaw &rhs);

  public:

    Domain              *_D;
    const char          *_file;
    std::string          _delim; // format is: var delim value (without the white space)
    std::string          _inputDir; // directory to load fields from
    std::string          _outputDir;  // directory to output data into

    const PetscInt       _order,_Ny,_Nz;
    PetscScalar          _Ly,_Lz;
    Vec                 *_y,*_z; // to handle variable grid spacing
    const bool           _isMMS; // true if running mms test
    std::string          _wPlasticity,_wDissPrecCreep,_wDislCreep,_wDiffCreep,_wLinearMaxwell;
    std::string          _wDislCreep2; // if supporting wet and dry dislocation creep


    // deformation mechanisms
    Pseudoplasticity                  *_plastic;
    DissolutionPrecipitationCreep     *_dp;
    DislocationCreep                  *_disl;
    DislocationCreep                  *_disl2; // if supporting wet and dry dislocation creep
    DiffusionCreep                    *_diff;

    // material properties
    std::vector<double>   _muVals,_muDepths,_rhoVals,_rhoDepths,_TVals,_TDepths,_grainSizeVals,_grainSizeDepths;
    Vec                   _mu, _rho, _cs,_effVisc;
    Vec                   _T,_grainSize;
    Vec                   _wetDist; // range 0-1, determines if enough water is present to activate DP or otherwise wet rheologies
    std::vector<double>   _effViscVals_lm,_effViscDepths_lm; // linear Maxwell effective viscosity values
    PetscScalar           _effViscCap; // imposed upper limit on effective viscosity

    // displacement, strains, and strain rates
    Vec                   _u,_surfDisp;
    Vec                   _sxy,_sxz,_sdev; // sigma_xz (MPa), deviatoric stress (MPa)
    Vec                   _gTxy,_gVxy,_dgVxy; // total strain, viscous strain, and viscous strain rate
    std::vector<InteriorFaultLift*> _lifts; // interior faults: gTxy is corrected near each (not owned)
    Vec                   _hardH; // strain hardening H(S) (HardeningState), NULL when off
    std::string           _wDislWetDry; // yes: disl_ is the dry, disl2_ the wet end-member, mixed by the wetness
    std::string           _wetMix;      // log (default) or arithmetic
    Vec                   _wetChi;      // the wetness of the mix (WaterState), NULL: wetDist
    std::map<std::string,Vec> _strengthFactors; // stress factors on every creep mechanism (fabric, cement), by name
    // directional fabric (fabric_anisotropic = 1, with fabric_type on; read here for the checkpoint):
    // stress factors F on fault-parallel shear (sxy) only, by name, in Hill's form: a mechanism of stress
    // exponent n creeps at the equivalent stress s_e = sqrt(q sxy^2 + sxz^2), q = F^(-2n/(n+1)), with sxy's
    // strain rate q times sxz's (associated flow; pure fault-parallel shear F^-n times faster, pure sxz
    // unchanged). sxy sees the viscosity effViscXY, sxz effVisc. dgVwork, dgVwork_disl = (sxy dgVxy +
    // sxz dgVxz)/sdev, the strain rates whose product with sdev is the dissipation
    bool                  _xyAnisotropic;
    std::map<std::string,Vec> _xyStrengthFactors;
    Vec                   _effViscXY,_dgVwork,_dgVwork_disl,_sEq; // NULL unless _xyAnisotropic; _sEq: work
    std::vector<PetscScalar> _qDisl,_qDisl2,_qDP,_qDiff; // Hill's q per node of each mechanism
    // phase segregation (seg_type on, read here for the checkpoint): rate factors on pressure solution, by
    // name, and its own strain rate (1e-3/s; NULL unless seg_type is on with wDissPrecCreep = yes)
    bool                  _dpRateNeeded;
    std::map<std::string,Vec> _dpRateFactors;
    Vec                   _dgVdev_dp;
    // pseudotachylite products (PseudotachyliteState): their volume fraction and grain size, NULL when off
    Vec                   _ptPhi,_ptD;
    Vec                   _gTxz,_gVxz,_dgVxz; // total strain, viscous strain, and viscous strain rate
    Vec                   _dgVdev,_dgVdev_disl; // deviatoric strain rate

    // linear system data
    std::string           _linSolverSS,_linSolverTrans;
    std::string           _bcRType,_bcTType,_bcLType,_bcBType; // BC options: Neumann, Dirichlet
    Vec                   _rhs,_bcR,_bcT,_bcL,_bcB,_bcRShift,_bcTShift;
    Vec                   _penaltyY = NULL; // of the Dirichlet condition at y = 0, on the boundary (boundaryTraction)
    KSP                   _ksp;
    PC                    _pc;
    PetscScalar           _kspTol;
    SbpOps               *_sbp;
    Mat                   _B,_C; // composite matrices to make momentum balance simpler
    PetscErrorCode        initializeMomBalMats(); // computes B and C

    // The narrow stencils of A are D'mu D plus a remainder R on third and fourth differences of u, a stiffness that
    // a stress mu (D u - gV) does not see. Creep then never relaxes it: where the accumulated strain varies over a
    // few cells it grows with the strain into a back-stress of tens to hundreds of MPa. With _relaxRemainder = 1
    // R acts on the elastic strain, u's differences less those of gV: its force on u goes into B and C, and its
    // conjugate stress into sxy and sxz, so creep dissipates all of the elastic energy.
    // This needs friction to read the traction that does work on the slip in this energy (fluxTraction for an interior
    // fault, boundaryTraction for a boundary fault), so that the energy only falls between loading and dissipation: with
    // mu (D_y u - gVxy) at y = 0 instead, the slip rate alternated from node to node after 5000 yr of creep.
    // The default (relaxRemainder = -1) is 1 with interior faults and 0 with a boundary fault, whose models then keep
    // the operators of the original code.
    int                   _relaxRemainder;
    bool                  _oldTraction = false; // the checkpoint was written before friction read the momentum balance's traction
    Mat                   _RgYT,_QY,_RgZT,_QZ; // sbp_remainderStrain along y and z: Rg transposed, and Q
    std::vector<Vec>      _rS,_rC;           // per interior fault: its crossing part in _RgYT (InteriorFaultLift::crossingCoefs)
    Vec                   _invHJ;            // 1/(H times the Jacobian)
    Vec                   _sxyD;             // mu (D_y u - gVxy) alone, the stress at a boundary fault
    PetscErrorCode        addRemainderStress();

    // for steady-state computations
    SbpOps               *_sbp_eta;
    KSP                   _ksp_eta;
    PC                    _pc_eta;
    PetscErrorCode        initializeSSMatrices(); // compute Bss and Css

    // runtime data
    double       _integrateTime,_writeTime,_linSolveTime,_factorTime,_startTime,_miscTime;
    PetscInt     _linSolveCount;


    PowerLaw(Domain& D,std::string bcRType,std::string bcTType,std::string bcLType,std::string bcBType);
    ~PowerLaw();

    // initialize and set data
    PetscErrorCode loadSettings(const char *file); // load settings from input file
    PetscErrorCode checkInput(); // check input from file
    PetscErrorCode allocateFields(); // allocate space for member fields
    PetscErrorCode setMaterialParameters();
    PetscErrorCode loadFieldsFromFiles(); // load non-effective-viscosity parameters
    PetscErrorCode setUpSBPContext(Domain& D);
    PetscErrorCode setupKSP(KSP& ksp,PC& pc,Mat& A,std::string& linSolver);
    //~ PetscErrorCode setupKSP_SSIts(KSP& ksp,PC& pc,Mat& A);

    // IO
    PetscErrorCode writeDomain(const std::string outputDir);
    PetscErrorCode writeContext(const std::string outputDir, PetscViewer& viewer);
    PetscErrorCode writeStep1D(PetscViewer& viewer);
    PetscErrorCode writeStep2D(PetscViewer& viewer);
    PetscErrorCode writeCheckpoint(PetscViewer& viewer);
    PetscErrorCode loadCheckpoint();
    PetscErrorCode loadCheckpointSS();
    PetscErrorCode view(const double totRunTime);


    // for steady state computations
    PetscErrorCode updateSSa(map<string,Vec>& varSS);
    PetscErrorCode updateSSb(map<string,Vec>& varSS,const PetscScalar time);
    PetscErrorCode guessSteadyStateEffVisc(const PetscScalar ess_t); // inititialize effective viscosity
    PetscErrorCode setSSRHS(map<string,Vec>& varSS,std::string bcRType,std::string bcTType,std::string bcLType,std::string bcBType);
    PetscErrorCode initializeSSMatrices(std::string bcRType,std::string bcTType,std::string bcLType,std::string bcBType);


    // methods for explicit time stepping
    PetscErrorCode initiateIntegrand(const PetscScalar time,map<string,Vec>& varEx);
    PetscErrorCode updateFields(const PetscScalar time,const map<string,Vec>& varEx);
    PetscErrorCode updateTemperature(const Vec& T);
    PetscErrorCode updateGrainSize(const Vec& grainSize);
    PetscErrorCode computeMaxTimeStep(PetscScalar& maxTimeStep); // limited by Maxwell time
    PetscErrorCode computeViscStrainSourceTerms(Vec& source);
    PetscErrorCode computeViscStrainRates(const PetscScalar time);
    PetscErrorCode computeViscousStrainRateSAT(Vec &u, Vec &gL, Vec &gR, Vec &out);
    PetscErrorCode computeTotalStrains();
    PetscErrorCode setInteriorFaults(const std::vector<InteriorFaultLift*>& lifts); // NULL entries are skipped
    // The traction (MPa) that the momentum balance puts on a boundary fault at y = 0, with fields and _bcL up to date:
    // mu (D_y u - gVxy) there plus the penalty with which the condition u = _bcL holds the boundary. It is the traction
    // that does work on the slip in the discrete elastic energy. Without the penalty the two sides of the fault
    // feel different forces, which creeping rock never evens out: where slip ends within a few cells the slip rate
    // comes to alternate from node to node.
    PetscErrorCode boundaryTraction(const VecScatter& body2L, Vec& tau);
    PetscErrorCode updateHardening(const Vec& H); // strain hardening: dislocation creep at a given stress / H^n
    PetscErrorCode applyHardening(Vec& invEffVisc, const Vec& n, const bool atGivenStress);
    PetscErrorCode updateWetDist(const Vec& chi, const PetscScalar chiC, const std::string& mix); // WaterState
    PetscErrorCode mixWetDry(); // disl_ (dry) and disl2_ (wet) into disl_, by the wetness
    // a stress factor F on every creep mechanism, kept under its name (FabricState, CementState): at a
    // given stress the strain rate of a mechanism with exponent n is divided by F^n, at a given strain
    // rate its stress is multiplied by F; the factors of several names multiply
    PetscErrorCode setStrengthFactor(const std::string& name, const Vec& F);
    PetscErrorCode applyStrengthFactors(Vec& invEffVisc, const Vec* n, const bool atGivenStress);
    // the directional form (fabric_anisotropic = 1): F acts on fault-parallel shear (sxy) only, whose strain
    // rate at a given stress is divided by F^n for each creep mechanism; sxz is unchanged
    PetscErrorCode setXYStrengthFactor(const std::string& name, const Vec& F);
    PetscErrorCode hillStress(std::vector<PetscScalar>& q, const Vec* n); // q of exponent n (1 if NULL), _sEq from it
    PetscErrorCode addQScaled(Vec& out, const Vec& invEffVisc, const std::vector<PetscScalar>& q); // out += q invEffVisc
    PetscErrorCode computeEffViscXY(); // after the sum of computeViscosity
    // phase segregation: a factor f on pressure solution's strain rate at a given stress, kept under its name
    PetscErrorCode setDPRateFactor(const std::string& name, const Vec& f);
    PetscErrorCode applyDPRateFactors(); // _dp->_invEffVisc times the stored factors
    // pseudotachylite products: grain-size-sensitive creep (exponent m) at a given stress times the mixture
    // factor (1 - phi) + phi (d/dMelt)^m, d the grain size
    PetscErrorCode setMeltProducts(const Vec& phi, const Vec& dMelt);
    PetscErrorCode applyMeltProducts(Vec& invEffVisc, const Vec& m);
    PetscErrorCode computeStresses();
    PetscErrorCode computeSDev();
    PetscErrorCode computeDevViscStrainRates(); // deviatoric strains and strain rates
    PetscErrorCode computeViscosity(const PetscScalar viscCap);
    PetscErrorCode computeU();
    PetscErrorCode setRHS();
    PetscErrorCode changeBCTypes(std::string bcRTtype,std::string bcTTtype,std::string bcLTtype,std::string bcBTtype);
    PetscErrorCode setSurfDisp();
    PetscErrorCode getStresses(Vec& sxy, Vec& sxz, Vec& sdev);





    // MMS functions
    PetscErrorCode setMMSInitialConditions(const double time);
    PetscErrorCode setMMSBoundaryConditions(const double time);
    PetscErrorCode measureMMSError(const PetscScalar time);
    PetscErrorCode forceMMSSolutions_u(const PetscScalar time);
    PetscErrorCode forceMMSSolutions_viscStrainRates(const PetscScalar time,Vec& gVxy_t,Vec& gVxz_t);
    PetscErrorCode addRHS_MMSSource(const PetscScalar time,Vec& rhs);
    PetscErrorCode addViscStrainRates_MMSSource(const PetscScalar time,Vec& gVxy_t,Vec& gVxz_t);

    static double zzmms_f(const double y,const double z);
    static double zzmms_f_y(const double y,const double z);
    static double zzmms_f_yy(const double y,const double z);
    static double zzmms_f_z(const double y,const double z);
    static double zzmms_f_zz(const double y,const double z);
    static double zzmms_g(const double t);
    static double zzmms_g_t(const double t);

    static double zzmms_mu(const double y,const double z);
    static double zzmms_mu_y(const double y,const double z);
    static double zzmms_mu_z(const double y,const double z);

    static double zzmms_uA(const double y,const double z,const double t);
    static double zzmms_uA_y(const double y,const double z,const double t);
    static double zzmms_uA_yy(const double y,const double z,const double t);
    static double zzmms_uA_z(const double y,const double z,const double t);
    static double zzmms_uA_zz(const double y,const double z,const double t);
    static double zzmms_uA_t(const double y,const double z,const double t);
    static double zzmms_sigmaxy(const double y,const double z,const double t);
    static double zzmms_sigmaxz(const double y,const double z,const double t);
    static double zzmms_uSource(const double y,const double z,const double t);


    static double zzmms_visc(const double y,const double z);
    static double zzmms_invVisc(const double y,const double z);
    static double zzmms_invVisc_y(const double y,const double z);
    static double zzmms_invVisc_z(const double y,const double z);

    static double zzmms_gxy(const double y,const double z,const double t);
    static double zzmms_gxy_y(const double y,const double z,const double t);
    static double zzmms_gxy_t(const double y,const double z,const double t);

    static double zzmms_gxz(const double y,const double z,const double t);
    static double zzmms_gxz_z(const double y,const double z,const double t);
    static double zzmms_gxz_t(const double y,const double z,const double t);
    static double zzmms_max_gxy_t_source(const double y,const double z,const double t);
    static double zzmms_max_gxz_t_source(const double y,const double z,const double t);
    static double zzmms_gSource(const double y,const double z,const double t);

    static double zzmms_A(const double y,const double z);
    static double zzmms_B(const double y,const double z);
    static double zzmms_T(const double y,const double z);
    static double zzmms_n(const double y,const double z);
    static double zzmms_pl_sigmaxy(const double y,const double z,const double t);
    static double zzmms_pl_sigmaxz(const double y,const double z,const double t);
    static double zzmms_sdev(const double y,const double z,const double t);

    static double zzmms_pl_gSource(const double y,const double z,const double t);
    static double zzmms_pl_gxy_t_source(const double y,const double z,const double t);
    static double zzmms_pl_gxz_t_source(const double y,const double z,const double t);


    // 1D
    static double zzmms_f1D(const double y);// helper function for uA
    static double zzmms_f_y1D(const double y);
    static double zzmms_f_yy1D(const double y);

    static double zzmms_uA1D(const double y,const double t);
    static double zzmms_uA_y1D(const double y,const double t);
    static double zzmms_uA_yy1D(const double y,const double t);
    static double zzmms_uA_z1D(const double y,const double t);
    static double zzmms_uA_zz1D(const double y,const double t);
    static double zzmms_uA_t1D(const double y,const double t);

    static double zzmms_mu1D(const double y);
    static double zzmms_mu_y1D(const double y);
    static double zzmms_mu_z1D(const double z);

    static double zzmms_sigmaxy1D(const double y,const double t);
    static double zzmms_uSource1D(const double y,const double t);

    static double zzmms_visc1D(const double y);
    static double zzmms_invVisc1D(const double y);
    static double zzmms_invVisc_y1D(const double y);
    static double zzmms_invVisc_z1D(const double y);

    static double zzmms_gxy1D(const double y,const double t);
    static double zzmms_gxy_y1D(const double y,const double t);
    static double zzmms_gxy_t1D(const double y,const double t);
    static double zzmms_gSource1D(const double y,const double t);

    static double zzmms_A1D(const double y);
    static double zzmms_B1D(const double y);
    static double zzmms_T1D(const double y);
    static double zzmms_n1D(const double y);
    static double zzmms_pl_sigmaxy1D(const double y,const double t);
    static double zzmms_pl_sigmaxz1D(const double y,const double t);
    static double zzmms_sdev1D(const double y,const double t);

    static double zzmms_pl_gSource1D(const double y,const double t);
    static double zzmms_pl_gxy_t_source1D(const double y,const double t);
    static double zzmms_pl_gxz_t_source1D(const double y,const double t);

};

#endif
