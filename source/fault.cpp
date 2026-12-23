#include "fault.hpp"

#define FILENAME "fault.cpp"

using namespace std;


Fault::Fault(Domain &D, VecScatter& scatter2fault, const int& faultTypeScale, const string& name)
  : _D(&D),_inputFile(D._file),_delim(D._delim),
    _inputDir(D._inputDir),_outputDir(D._outputDir),
    _stateLaw("agingLaw"),_faultTypeScale(faultTypeScale),_limitSlipVel(0),
    _name(name),_prefix(name == "fault" ? "" : name + "_"),
    _slipKey(_prefix + "slip"),_psiKey(_prefix + "psi"),
    _vCreep(D._vL),_etaScale(1.0/faultTypeScale),
    _N(D._Nz),_L(D._Lz),
    _prestressScalar(0.),
    _f0(0.6),_v0(1e-6),
    _sigmaN_cap(1e14),_sigmaN_floor(0.),
    _fw(0.64),_tau_c(3),_D_fh(5),
    _rootTol(1e-12),_rootIts(0),_maxNumIts(1e4),
    _viewer_hdf5(NULL),
    _computeVelTime(0),_stateLawTime(0), _scatterTime(0),
    _body2fault(&scatter2fault)
{
  #if VERBOSE > 1
    std::string funcName = "Fault::Fault";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  _cohesionKey = _prefix + "cohesion";
  _cohesionMaxKey = _prefix + "cohesionMax";

  loadSettings(_inputFile);
  checkInput();
  setFields(D);

  #if VERBOSE > 1
    PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif
}


// read input file and load fields
PetscErrorCode Fault::loadSettings(const char *file)
{
  PetscErrorCode ierr = 0;
  #if VERBOSE > 1
    ierr = PetscPrintf(PETSC_COMM_WORLD,"Starting loadData in fault.cpp, loading from file: %s.\n", file);CHKERRQ(ierr);
  #endif

  // read every "var = value" line once
  vector<string> vars, rhss, rhsFulls;
  ifstream infile( file );
  string line, var, rhs, rhsFull;
  size_t pos = 0;
  while (getline(infile, line)) {
    pos = line.find(_delim); // find position of the delimiter
    var = line.substr(0,pos);
    rhs = "";
    if (line.length() > (pos + _delim.length())) {
      rhs = line.substr(pos+_delim.length(),line.npos);
    }
    rhsFull = rhs; // everything after _delim

    // interpret everything after the appearance of a space on the line as a comment
    pos = rhs.find(" ");
    rhs = rhs.substr(0,pos);

    vars.push_back(var); rhss.push_back(rhs); rhsFulls.push_back(rhsFull);
  }

  // unprefixed keys apply to every fault
  for (size_t i = 0; i < vars.size(); i++) { parseSetting(vars[i],rhss[i],rhsFulls[i]); }

  // a named fault then reads its own keys, <name>_<key>, which override the shared ones
  if (!_prefix.empty()) {
    for (size_t i = 0; i < vars.size(); i++) {
      if (vars[i].compare(0,_prefix.size(),_prefix) == 0) {
        parseSetting(vars[i].substr(_prefix.size()),rhss[i],rhsFulls[i]);
      }
    }
  }

  #if VERBOSE > 1
    ierr = PetscPrintf(PETSC_COMM_WORLD,"Ending loadData in fault.cpp.\n");CHKERRQ(ierr);
  #endif

  return ierr;
}


// set one fault setting from the input file; false if var is not a fault key
bool Fault::parseSetting(const string& var, const string& rhs, const string& rhsFull)
{
  // a list replaces any list read earlier (a named fault's own key overrides the shared one)
  auto loadList = [](const string& str, vector<double>& vec) { vec.clear(); loadVectorFromInputFile(str,vec); };

  if (var.compare("DcVals")==0) { loadList(rhsFull,_DcVals); }
  else if (var.compare("DcDepths")==0) { loadList(rhsFull,_DcDepths); }
  else if (var.compare("sNVals")==0) { loadList(rhsFull,_sigmaNVals); }
  else if (var.compare("sNDepths")==0) { loadList(rhsFull,_sigmaNDepths); }
  else if (var.compare("sN_cap")==0) { _sigmaN_cap = atof( rhs.c_str() ); }
  else if (var.compare("sN_floor")==0) { _sigmaN_floor = atof( rhs.c_str() ); }
  else if (var.compare("aVals")==0) { loadList(rhsFull,_aVals); }
  else if (var.compare("aDepths")==0) { loadList(rhsFull,_aDepths); }
  else if (var.compare("bVals")==0) { loadList(rhsFull,_bVals); }
  else if (var.compare("bDepths")==0) { loadList(rhsFull,_bDepths); }
  else if (var.compare("cohesionVals")==0) { loadList(rhsFull,_cohesionVals); }
  else if (var.compare("cohesionDepths")==0) { loadList(rhsFull,_cohesionDepths); }
  else if (var.compare("cohesionEvolution")==0) { _cohesionEvolution = rhs.c_str(); }
  else if (var.compare("cohesionMaxVals")==0) { loadList(rhsFull,_cohesionMaxVals); }
  else if (var.compare("cohesionMaxDepths")==0) { loadList(rhsFull,_cohesionMaxDepths); }
  else if (var.compare("cohesionTauHeal")==0) { _cohesionTauHeal = atof( rhs.c_str() ); }
  else if (var.compare("cohesionDheal")==0) { _cohesionDheal = atof( rhs.c_str() ); }
  else if (var.compare("cohesionStepFrac")==0) { _cohesionStepFrac = atof( rhs.c_str() ); }
  else if (var.compare("cohesionReseal")==0) { _cohesionReseal = atoi( rhs.c_str() ); }
  else if (var.compare("cohesionDrh")==0) { _cohesionDrh = atof( rhs.c_str() ); }
  else if (var.compare("cohesionLim")==0) { _cohesionLim = atof( rhs.c_str() ); }
  else if (var.compare("cohesionMin")==0) { _cohesionMin = atof( rhs.c_str() ); }
  else if (var.compare("cohesionTauLong")==0) { _cohesionTauLong = atof( rhs.c_str() ); }
  else if (var.compare("muVals")==0) { loadList(rhsFull,_muVals); }
  else if (var.compare("muDepths")==0) { loadList(rhsFull,_muDepths); }
  else if (var.compare("rhoVals")==0) { loadList(rhsFull,_rhoVals); }
  else if (var.compare("rhoDepths")==0) { loadList(rhsFull,_rhoDepths); }
  else if (var.compare("stateVals")==0) { loadList(rhsFull,_stateVals); }
  else if (var.compare("stateDepths")==0) { loadList(rhsFull,_stateDepths); }
  else if (var.compare("stateLaw")==0) { _stateLaw = rhs.c_str(); }

  // tolerance for nonlinear solve
  else if (var.compare("rootTol")==0) { _rootTol = atof( rhs.c_str() ); }
  else if (var.compare("prestressScalar")==0) { _prestressScalar = atof( rhs.c_str() ); }

  // friction parameters
  else if (var.compare("f0")==0) { _f0 = atof( rhs.c_str() ); }
  else if (var.compare("v0")==0) { _v0 = atof( rhs.c_str() ); }

  // flash heating parameters
  else if (var.compare("fw")==0) { _fw = atof( rhs.c_str() ); }
  else if (var.compare("VwType")==0) { _VwType = rhs.c_str(); }
  else if (var.compare("VwVals")==0) { loadList(rhsFull,_VwVals); }
  else if (var.compare("VwDepths")==0) { loadList(rhsFull,_VwDepths); }
  else if (var.compare("TwVals")==0) { loadList(rhsFull,_TwVals); }
  else if (var.compare("TwDepths")==0) { loadList(rhsFull,_TwDepths); }
  else if (var.compare("D")==0) { _D_fh = atof( rhs.c_str() ); }
  else if (var.compare("tau_c")==0) { _tau_c = atof( rhs.c_str() ); }

  // for locking part of the fault
  else if (var.compare("lockedVals")==0) { loadList(rhsFull,_lockedVals); }
  else if (var.compare("lockedDepths")==0) { loadList(rhsFull,_lockedDepths); }

  else if (var.compare("limitSlipVel")==0) { _limitSlipVel = atoi( rhs.c_str() ); }

  // slip velocity of creeping nodes (lockedVals < -0.5)
  else if (var.compare("vCreep")==0) { _vCreep = atof( rhs.c_str() ); }

  else { return false; }
  return true;
}


// load vector fields from directory
PetscErrorCode Fault::loadFieldsFromFiles()
{
  PetscErrorCode ierr = 0;

  #if VERBOSE > 1
    ierr = PetscPrintf(PETSC_COMM_WORLD,"Starting Fault::loadFieldsFromFiles in fault.cpp.\n");CHKERRQ(ierr);
  #endif

  // files are named for the fault: psi, slip, ... for the default fault, <name>_psi, ... otherwise
  ierr = loadVecFromInputFile(_sNEff,_D->_inputDir,_prefix + "sNEff"); CHKERRQ(ierr);
  ierr = loadVecFromInputFile(_psi,_D->_inputDir,_prefix + "psi"); CHKERRQ(ierr);
  ierr = loadVecFromInputFile(_slip,_D->_inputDir,_prefix + "slip"); CHKERRQ(ierr);

  // load shear stress: pre-stress, quasistatic, and full
  ierr = loadVecFromInputFile(_prestress,_D->_inputDir,_prefix + "prestress"); CHKERRQ(ierr);
  ierr = loadVecFromInputFile(_tauQSP,_D->_inputDir,_prefix + "tauQS"); CHKERRQ(ierr);
  //~ VecAXPY(_tauQSP,1.0,_prestress);

  bool loadedTauP = 0;
  ierr = loadVecFromInputFile(_tauP,_D->_inputDir,_prefix + "tau",loadedTauP); CHKERRQ(ierr);
  if (!loadedTauP) { VecCopy(_tauQSP,_tauP); }
  VecCopy(_tauP,_strength);

  // rate and state parameters
  ierr = loadVecFromInputFile(_a,_D->_inputDir,_name + "_a"); CHKERRQ(ierr);
  ierr = loadVecFromInputFile(_b,_D->_inputDir,_name + "_b"); CHKERRQ(ierr);
  ierr = loadVecFromInputFile(_Dc,_D->_inputDir,_name + "_Dc"); CHKERRQ(ierr);
  if (_stateLaw.compare("flashHeating") == 0) {
    ierr = loadVecFromInputFile(_Vw,_D->_inputDir,_name + "_Vw"); CHKERRQ(ierr);
    ierr = loadVecFromInputFile(_Tw,_D->_inputDir,_name + "_Tw"); CHKERRQ(ierr);
  }

  #if VERBOSE > 1
    ierr = PetscPrintf(PETSC_COMM_WORLD,"Ending Fault::loadFieldsFromFiles in fault.cpp.\n");CHKERRQ(ierr);
  #endif

  return ierr;
}

// load a checkpoint
PetscErrorCode Fault::loadCheckpoint()
{
  PetscErrorCode ierr = 0;

  #if VERBOSE > 1
    ierr = PetscPrintf(PETSC_COMM_WORLD,"Starting Fault::loadCheckpoint in fault.cpp.\n");CHKERRQ(ierr);
  #endif

  string fileName = _outputDir + "checkpoint.h5";

  // load saved checkpoint data
  PetscViewer viewer;

  ierr = PetscViewerHDF5Open(PETSC_COMM_WORLD, fileName.c_str(), FILE_MODE_READ, &viewer);CHKERRQ(ierr);


  ierr = PetscViewerHDF5PushGroup(viewer, group().c_str());                    CHKERRQ(ierr);

  ierr = VecLoad(_z, viewer);                                           CHKERRQ(ierr);
  ierr = VecLoad(_a, viewer);                                           CHKERRQ(ierr);
  ierr = VecLoad(_b, viewer);                                           CHKERRQ(ierr);
  ierr = VecLoad(_Dc, viewer);                                          CHKERRQ(ierr);
  ierr = VecLoad(_cohesion, viewer);                                    CHKERRQ(ierr);
  ierr = VecLoad(_locked, viewer);                                      CHKERRQ(ierr);
  ierr = VecLoad(_prestress, viewer);                                   CHKERRQ(ierr);
  ierr = VecLoad(_slip0, viewer);                                       CHKERRQ(ierr);
  ierr = VecLoad(_sNEff, viewer);                                       CHKERRQ(ierr);
  ierr = VecLoad(_sN, viewer);                                          CHKERRQ(ierr);

  if (_stateLaw == "flashHeating") {
    ierr = VecLoad(_k, viewer);                                         CHKERRQ(ierr);
    ierr = VecLoad(_c, viewer);                                         CHKERRQ(ierr);
    ierr = VecLoad(_T, viewer);                                         CHKERRQ(ierr);
    ierr = VecLoad(_Tw, viewer);                                        CHKERRQ(ierr);
    ierr = VecLoad(_Vw, viewer);                                        CHKERRQ(ierr);
  }
  ierr = VecLoad(_slip, viewer);                                        CHKERRQ(ierr);
  ierr = VecLoad(_slipVel, viewer);                                     CHKERRQ(ierr);
  ierr = VecLoad(_tauP, viewer);                                        CHKERRQ(ierr);
  ierr = VecLoad(_tauQSP, viewer);                                      CHKERRQ(ierr);
  ierr = VecLoad(_strength, viewer);                                    CHKERRQ(ierr);
  ierr = VecLoad(_psi, viewer);                                         CHKERRQ(ierr);

  ierr = PetscViewerHDF5PopGroup(viewer);                               CHKERRQ(ierr);

  ierr = PetscViewerDestroy(&viewer);                                   CHKERRQ(ierr);

  #if VERBOSE > 1
    ierr = PetscPrintf(PETSC_COMM_WORLD,"Ending Fault::loadFieldsFromFiles in fault.cpp.\n");CHKERRQ(ierr);
  #endif

  return ierr;
}


// Check that required fields have been set by the input file
PetscErrorCode Fault::checkInput()
{
  PetscErrorCode ierr = 0;

  #if VERBOSE > 1
    string funcName = "Fault::checkInput";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  assert(_DcVals.size() == _DcDepths.size() );
  assert(_aVals.size() == _aDepths.size() );
  assert(_bVals.size() == _bDepths.size() );
  assert(_sigmaNVals.size() == _sigmaNDepths.size() );
  assert(_cohesionVals.size() == _cohesionDepths.size() );
  assert(_rhoVals.size() == _rhoDepths.size() );
  assert(_muVals.size() == _muDepths.size() );
  assert(_stateVals.size() == _stateDepths.size() );
  assert(_DcVals.size() != 0 );
  assert(_aVals.size() != 0 );
  assert(_bVals.size() != 0 );
  assert(_sigmaNVals.size() != 0 );
  assert(_rhoVals.size() != 0 );
  assert(_muVals.size() != 0 );
  assert(_rootTol >= 1e-14);

  assert(_stateLaw.compare("agingLaw")==0
    || _stateLaw.compare("slipLaw")==0
    || _stateLaw.compare("flashHeating")==0
    || _stateLaw.compare("constantState")==0 );

  assert(_v0 > 0);
  assert(_f0 > 0);

  // evolving cohesion
  if (_cohesionEvolution != "no" && _cohesionEvolution != "explicit" && _cohesionEvolution != "implicit") {
    PetscPrintf(PETSC_COMM_WORLD,"Error: %scohesionEvolution must be no, explicit or implicit.\n",_prefix.c_str());
    assert(0);
  }
  if (cohesionEvolves()) {
    if (_D->_momentumBalanceType != "quasidynamic") {
      PetscPrintf(PETSC_COMM_WORLD,"Error: evolving cohesion (%scohesionEvolution) is implemented for momentumBalanceType = quasidynamic only.\n",_prefix.c_str());
      assert(0);
    }
    if (_cohesionMaxVals.empty() || _cohesionMaxVals.size() != _cohesionMaxDepths.size() || !(_cohesionTauHeal > 0) || !(_cohesionDheal > 0)) {
      PetscPrintf(PETSC_COMM_WORLD,"Error: evolving cohesion needs %scohesionMaxVals/Depths (MPa), cohesionTauHeal > 0 (s) and cohesionDheal > 0 (m).\n",_prefix.c_str());
      assert(0);
    }
    if (!(_cohesionStepFrac > 0)) {
      PetscPrintf(PETSC_COMM_WORLD,"Error: %scohesionStepFrac must be > 0.\n",_prefix.c_str());
      assert(0);
    }
    if (_cohesionEvolution == "explicit" && _cohesionDheal < 0.1) {
      PetscPrintf(PETSC_COMM_WORLD,"Note: %scohesionDheal = %g m with cohesionEvolution = explicit: slip destroys cohesion on a time\n"
        "      scale Dheal/V, stiff during events; cohesionEvolution = implicit (with RK32_WBE or RK43_WBE) is exact.\n",_prefix.c_str(),_cohesionDheal);
    }
  }
  if (_cohesionReseal) {
    if (!cohesionEvolves() || !(_cohesionDrh > 0) || !(_cohesionTauLong > 0) || !(_cohesionMin >= 0) || !(_cohesionLim >= _cohesionMin)) {
      PetscPrintf(PETSC_COMM_WORLD,"Error: %scohesionReseal needs evolving cohesion, cohesionDrh > 0 (m), cohesionTauLong > 0 (s) and\n"
        "       0 <= cohesionMin <= cohesionLim (MPa).\n",_prefix.c_str());
      assert(0);
    }
  }

  if (_stateLaw.compare("flashHeating") == 0) {
    assert(_TwVals.size() == _TwDepths.size() );
    assert(_TwVals.size() != 0 );
    assert(_VwType.compare("constant")==0 || _VwType.compare("function_of_Tw")==0 );
    if (_VwType.compare("constant")==0 && (_VwVals.size() == 0 || _VwVals.size() != _VwDepths.size())) {
      PetscPrintf(PETSC_COMM_WORLD,"Error: VwType = constant requires VwVals and VwDepths of equal length\n");
      assert(0);
    }
  }

  #if VERBOSE > 1
    PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  return ierr;
}


// allocate memory for fields, and set some vectors
PetscErrorCode Fault::setFields(Domain& D)
{
  PetscErrorCode ierr = 0;
  #if VERBOSE > 1
    string funcName = "Fault::setFields";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  VecDuplicate(D._y0,&_z);
  double scatterStart = MPI_Wtime();
  VecScatterBegin(*_body2fault, D._z, _z, INSERT_VALUES, SCATTER_FORWARD);
  VecScatterEnd(*_body2fault, D._z, _z, INSERT_VALUES, SCATTER_FORWARD);
  _scatterTime += MPI_Wtime() - scatterStart;
  PetscObjectSetName((PetscObject) _z, "z");

  VecDuplicate(_z,&_tauP);         VecSet(_tauP,0.0);      PetscObjectSetName((PetscObject) _tauP, "tau");
  VecDuplicate(_tauP,&_tauQSP);    VecSet(_tauQSP,0.0);    PetscObjectSetName((PetscObject) _tauQSP, "tauQS");
  VecDuplicate(_tauP,&_strength);  VecSet(_strength,0.0);  PetscObjectSetName((PetscObject) _strength, "strength");
  VecDuplicate(_tauP,&_prestress); VecSet(_prestress, _prestressScalar); PetscObjectSetName((PetscObject) _prestress, "prestress");

  VecDuplicate(_tauP,&_psi);      VecSet(_psi,0.0);      PetscObjectSetName((PetscObject) _psi, "psi");
  VecDuplicate(_tauP,&_slip);     VecSet(_slip,0.0);     PetscObjectSetName((PetscObject) _slip, "slip");
  VecDuplicate(_tauP,&_slipVel);  VecSet(_slipVel,0.0);  PetscObjectSetName((PetscObject) _slipVel, "slipVel");

  VecDuplicate(_tauP,&_Dc);       VecSet(_Dc,0.0);       PetscObjectSetName((PetscObject) _Dc, "Dc");
  VecDuplicate(_tauP,&_a);        VecSet(_a,0.0);        PetscObjectSetName((PetscObject) _a, "a");
  VecDuplicate(_tauP,&_b);        VecSet(_b,0.0);        PetscObjectSetName((PetscObject) _b, "b");
  VecDuplicate(_tauP,&_cohesion); VecSet(_cohesion,0.0); PetscObjectSetName((PetscObject) _cohesion, "cohesion");
  if (cohesionEvolves()) { VecDuplicate(_tauP,&_cohesionMax); VecSet(_cohesionMax,0.0); PetscObjectSetName((PetscObject) _cohesionMax, "cohesionMax"); }
  if (_cohesionEvolution == "implicit") {
    VecDuplicate(_tauP,&_cohesionSlip0);  VecSet(_cohesionSlip0,0.0);
    VecDuplicate(_tauP,&_cohesionGrowth); VecSet(_cohesionGrowth,-1.0);
    VecDuplicate(_tauP,&_cohesionJumped); VecSet(_cohesionJumped,0.0);
  }
  VecDuplicate(_tauP,&_sN);       VecSet(_sN,0.0);       PetscObjectSetName((PetscObject) _sN, "sN");
  VecDuplicate(_tauP,&_sNEff);    VecSet(_sNEff,0.0);    PetscObjectSetName((PetscObject) _sNEff, "sNEff");
  VecDuplicate(_tauP,&_rho);      VecSet(_rho,0.0);      PetscObjectSetName((PetscObject) _rho, "rho");
  VecDuplicate(_tauP,&_mu);       VecSet(_mu,0.0);       PetscObjectSetName((PetscObject) _mu, "mu");
  VecDuplicate(_tauP,&_locked);   VecSet(_locked,0.0);   PetscObjectSetName((PetscObject) _locked, "locked");
  VecDuplicate(_tauP,&_slip0);    VecSet(_slip0, 0.0);   PetscObjectSetName((PetscObject) _slip0, "slip0");


  if (_stateLaw.compare("flashHeating") == 0) {
    VecDuplicate(_tauP,&_T);      VecSet(_T,0.0);       PetscObjectSetName((PetscObject) _T, "T");
    VecDuplicate(_tauP,&_k);      VecSet(_k,0.0);       PetscObjectSetName((PetscObject) _k, "k");
    VecDuplicate(_tauP,&_c);      VecSet(_c,0.0);       PetscObjectSetName((PetscObject) _c, "c");
    VecDuplicate(_tauP,&_Tw);
    ierr = setVec(_Tw,_z,_TwVals,_TwDepths); CHKERRQ(ierr);
    PetscObjectSetName((PetscObject) _Tw, "Tw");
    VecDuplicate(_tauP,&_Vw); VecSet(_Vw,0.);
    if (_VwVals.size() > 0) { ierr = setVec(_Vw,_z,_VwVals,_VwDepths); CHKERRQ(ierr); } // only needed for VwType = constant
    PetscObjectSetName((PetscObject) _Vw, "Vw");
  }
  else { _T = NULL; _k = NULL; _c = NULL; _Tw = NULL; _Vw = NULL; }

  // set fields
  ierr = setVec(_a,_z,_aVals,_aDepths); CHKERRQ(ierr);
  ierr = setVec(_b,_z,_bVals,_bDepths); CHKERRQ(ierr);
  ierr = setVec(_sN,_z,_sigmaNVals,_sigmaNDepths); CHKERRQ(ierr);
  ierr = setVec(_Dc,_z,_DcVals,_DcDepths); CHKERRQ(ierr);
  if (_lockedVals.size() > 0 ) { ierr = setVec(_locked,_z,_lockedVals,_lockedDepths); CHKERRQ(ierr); }
  else { VecSet(_locked,0.); }
  if (_cohesionVals.size() > 0 ) { ierr = setVec(_cohesion,_z,_cohesionVals,_cohesionDepths); CHKERRQ(ierr); }
  if (_cohesionMax != NULL) { ierr = setVec(_cohesionMax,_z,_cohesionMaxVals,_cohesionMaxDepths); CHKERRQ(ierr); }

  scatterStart = MPI_Wtime();
  Vec temp1;
  VecDuplicate(_D->_y,&temp1);
  ierr = setVec(temp1,_D->_z,_rhoVals,_rhoDepths); CHKERRQ(ierr);
  VecScatterBegin(*_body2fault, temp1, _rho, INSERT_VALUES, SCATTER_FORWARD);
  VecScatterEnd(*_body2fault, temp1, _rho, INSERT_VALUES, SCATTER_FORWARD);

  ierr = setVec(temp1,_D->_z,_muVals,_muDepths); CHKERRQ(ierr);
  VecScatterBegin(*_body2fault, temp1, _mu, INSERT_VALUES, SCATTER_FORWARD);
  VecScatterEnd(*_body2fault, temp1, _mu, INSERT_VALUES, SCATTER_FORWARD);
  VecDestroy(&temp1);

  _scatterTime += MPI_Wtime() - scatterStart;

  if (_stateVals.size() > 0) { ierr = setVec(_psi,_z,_stateVals,_stateDepths); CHKERRQ(ierr); }
  else { ierr = VecSet(_psi,_f0);CHKERRQ(ierr); }

  VecCopy(_sN,_sNEff);
  { // impose floor and ceiling on effective normal stress (sN is the total stress: setSNEff takes the pore pressure from it)
    Vec temp; VecDuplicate(_sN,&temp);
    VecSet(temp,_sigmaN_cap); VecPointwiseMin(_sNEff,_sNEff,temp);
    VecSet(temp,_sigmaN_floor); VecPointwiseMax(_sNEff,_sNEff,temp);
    VecDestroy(&temp);
  }


  #if VERBOSE > 1
    PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  return ierr;
}


// set fields needed for flash heating from body fields owned by heat equation
PetscErrorCode Fault::setThermalFields(const Vec& T, const Vec& k, const Vec& c)
{
  PetscErrorCode ierr = 0;

  #if VERBOSE > 1
    string funcName = "Fault::setThermalFields";
    ierr = PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME); CHKERRQ(ierr);
  #endif

  double scatterStart = MPI_Wtime();

  // scatters values from body fields to the fault
  VecScatterBegin(*_body2fault, T, _T, INSERT_VALUES, SCATTER_FORWARD);
  VecScatterEnd(*_body2fault, T, _T, INSERT_VALUES, SCATTER_FORWARD);

  VecScatterBegin(*_body2fault, k, _k, INSERT_VALUES, SCATTER_FORWARD);
  VecScatterEnd(*_body2fault, k, _k, INSERT_VALUES, SCATTER_FORWARD);

  VecScatterBegin(*_body2fault, c, _c, INSERT_VALUES, SCATTER_FORWARD);
  VecScatterEnd(*_body2fault, c, _c, INSERT_VALUES, SCATTER_FORWARD);

  _scatterTime += MPI_Wtime() - scatterStart;
  ierr = updateVw(); CHKERRQ(ierr);

   #if VERBOSE > 1
    PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  return ierr;
}


// flash heating with VwType = function_of_Tw: the weakening velocity at the fault's present temperature
PetscErrorCode Fault::updateVw()
{
  PetscErrorCode ierr = 0;
  if (_stateLaw != "flashHeating" || _VwType != "function_of_Tw") { return ierr; }
  PetscInt lo, hi;
  PetscScalar *Vw;
  const PetscScalar *T,*rho,*c,*k,*Tw;
  ierr = VecGetOwnershipRange(_Vw,&lo,&hi); CHKERRQ(ierr);
  ierr = VecGetArray(_Vw,&Vw); CHKERRQ(ierr);
  ierr = VecGetArrayRead(_T,&T); CHKERRQ(ierr);
  ierr = VecGetArrayRead(_rho,&rho); CHKERRQ(ierr);
  ierr = VecGetArrayRead(_c,&c); CHKERRQ(ierr);
  ierr = VecGetArrayRead(_k,&k); CHKERRQ(ierr);
  ierr = VecGetArrayRead(_Tw,&Tw); CHKERRQ(ierr);
  for (PetscInt Jj = 0; Jj < hi - lo; Jj++) { Vw[Jj] = flashHeating_Vw(T[Jj],rho[Jj],c[Jj],k[Jj],_D_fh,Tw[Jj],_tau_c); }
  ierr = VecRestoreArray(_Vw,&Vw); CHKERRQ(ierr);
  ierr = VecRestoreArrayRead(_T,&T); CHKERRQ(ierr);
  ierr = VecRestoreArrayRead(_rho,&rho); CHKERRQ(ierr);
  ierr = VecRestoreArrayRead(_c,&c); CHKERRQ(ierr);
  ierr = VecRestoreArrayRead(_k,&k); CHKERRQ(ierr);
  ierr = VecRestoreArrayRead(_Tw,&Tw); CHKERRQ(ierr);
  return ierr;
}


// update temperature on the fault based on the temperature body field
PetscErrorCode Fault::updateTemperature(const Vec& T)
{
  PetscErrorCode ierr = 0;

  #if VERBOSE > 1
    string funcName = "Fault::updateTemperature";
    ierr = PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME); CHKERRQ(ierr);
  #endif

  if (_stateLaw.compare("flashHeating") == 0) {
    double scatterStart = MPI_Wtime();
    VecScatterBegin(*_body2fault, T, _T, INSERT_VALUES, SCATTER_FORWARD);
    VecScatterEnd(*_body2fault, T, _T, INSERT_VALUES, SCATTER_FORWARD);
    _scatterTime += MPI_Wtime() - scatterStart;
    ierr = updateVw(); CHKERRQ(ierr);
  }

   #if VERBOSE > 1
    PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  return ierr;
}


// use pore pressure to compute total normal stress
// sNEff = sN - rho*g*z - dp
// sNEff sigma Normal Effective
PetscErrorCode Fault::setSN(const Vec& p)
{
  PetscErrorCode ierr = 0;

  #if VERBOSE > 1
    string funcName = "Fault::setSN";
    ierr = PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME); CHKERRQ(ierr);
  #endif

  ierr = VecWAXPY(_sN,1.,p,_sNEff); CHKERRQ(ierr);

  // impose floor and ceiling on effective normal stress
  Vec temp;
  VecDuplicate(_sN,&temp);
  VecSet(temp,_sigmaN_cap);
  VecPointwiseMin(_sN,_sN,temp);
  VecSet(temp,_sigmaN_floor);
  VecPointwiseMax(_sN,_sN,temp);
  // free memory
  VecDestroy(&temp);

  #if VERBOSE > 1
    ierr = PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME); CHKERRQ(ierr);
  #endif

  return ierr;
}


// compute effective normal stress from total and pore pressure:
// sNEff = sN - rho*g*z - dp
PetscErrorCode Fault::setSNEff(const Vec& p)
{
  PetscErrorCode ierr = 0;

  #if VERBOSE > 1
    string funcName = "Fault::setSNEff";
    ierr = PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME); CHKERRQ(ierr);

  #endif

  ierr = VecWAXPY(_sNEff,-1.,p,_sN); CHKERRQ(ierr);
  // impose floor and ceiling on effective normal stress
  Vec temp;
  VecDuplicate(_sNEff,&temp);
  VecSet(temp,_sigmaN_cap);
  VecPointwiseMin(_sNEff,_sNEff,temp);
  VecSet(temp,_sigmaN_floor);
  VecPointwiseMax(_sNEff,_sNEff,temp);
  VecDestroy(&temp);

  #if VERBOSE > 1
    ierr = PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME); CHKERRQ(ierr);
  #endif

  return ierr;
}



PetscErrorCode Fault::imposeSlipVelCeiling()
{
  PetscErrorCode ierr = 0;
  #if VERBOSE > 1
    string funcName = "Fault::imposeSlipVelCeiling";
    ierr = PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
    CHKERRQ(ierr);
  #endif

  PetscScalar *slipVel;
  PetscInt Ii,Istart,Iend;
  VecGetOwnershipRange(_slipVel,&Istart,&Iend);
  VecGetArray(_slipVel,&slipVel);
  PetscInt Jj = 0;
  for (Ii=Istart;Ii<Iend;Ii++) {
    slipVel[Jj] = min(slipVel[Jj],_D->_vL);
    Jj++;
  }
  VecRestoreArray(_slipVel,&slipVel);

  #if VERBOSE > 1
    ierr = PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
    CHKERRQ(ierr);
  #endif
  return ierr;
}


// print runtime summary
PetscErrorCode Fault::view(const double totRunTime)
{
  PetscErrorCode ierr = 0;

  ierr = PetscPrintf(PETSC_COMM_WORLD,"\n-------------------------------\n\n");CHKERRQ(ierr);
  if (_prefix.empty()) { ierr = PetscPrintf(PETSC_COMM_WORLD,"Fault Runtime Summary:\n");CHKERRQ(ierr); }
  else { ierr = PetscPrintf(PETSC_COMM_WORLD,"Fault Runtime Summary (%s):\n",_name.c_str());CHKERRQ(ierr); }
  ierr = PetscPrintf(PETSC_COMM_WORLD,"   compute slip vel time (s): %g\n",_computeVelTime);CHKERRQ(ierr);
  ierr = PetscPrintf(PETSC_COMM_WORLD,"   state law time (s): %g\n",_stateLawTime);CHKERRQ(ierr);
  ierr = PetscPrintf(PETSC_COMM_WORLD,"   scatter time (s): %g\n",_scatterTime);CHKERRQ(ierr);
  ierr = PetscPrintf(PETSC_COMM_WORLD,"   root-finder iterations (slip velocity and state solves): %" PetscInt64_FMT "\n",_rootIts);CHKERRQ(ierr);
  ierr = PetscPrintf(PETSC_COMM_WORLD,"   %% integration time spent finding slip vel law: %g\n",(_computeVelTime/totRunTime)*100.);CHKERRQ(ierr);
  ierr = PetscPrintf(PETSC_COMM_WORLD,"   %% integration time spent in state law: %g\n",(_stateLawTime/totRunTime)*100.);CHKERRQ(ierr);
  ierr = PetscPrintf(PETSC_COMM_WORLD,"   %% integration time spent in scatters: %g\n",(_scatterTime/totRunTime)*100.);CHKERRQ(ierr);

  ierr = PetscPrintf(PETSC_COMM_WORLD,"\n");CHKERRQ(ierr);
  return ierr;
}


// write out parameter settings into "fault_context.txt" file in output directory
// also output vector fields into their respective files in output directory
PetscErrorCode Fault::writeContext(const string outputDir, PetscViewer& viewer)
{
  PetscErrorCode ierr = 0;

  #if VERBOSE > 1
    string funcName = "Fault::writeContext";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  PetscViewer    viewer_ascii;
  // write out scalar info
  string str = outputDir + _name + ".txt";
  PetscViewerCreate(PETSC_COMM_WORLD, &viewer_ascii);
  PetscViewerSetType(viewer_ascii, PETSCVIEWERASCII);
  PetscViewerFileSetMode(viewer_ascii, FILE_MODE_WRITE);
  PetscViewerFileSetName(viewer_ascii, str.c_str());

  ierr = PetscViewerASCIIPrintf(viewer_ascii,"rootTol = %.15e\n",_rootTol);CHKERRQ(ierr);
  ierr = PetscViewerASCIIPrintf(viewer_ascii,"f0 = %.15e\n",_f0);CHKERRQ(ierr);
  ierr = PetscViewerASCIIPrintf(viewer_ascii,"v0 = %.15e\n",_v0);CHKERRQ(ierr);
  ierr = PetscViewerASCIIPrintf(viewer_ascii,"stateEvolutionLaw = %s\n",_stateLaw.c_str());CHKERRQ(ierr);
  ierr = PetscViewerASCIIPrintf(viewer_ascii,"vCreep = %.15e # (m/s) slip velocity where lockedVals < -0.5\n",_vCreep);CHKERRQ(ierr);
  if (cohesionEvolves()) {
    ierr = PetscViewerASCIIPrintf(viewer_ascii,"cohesionEvolution = %s\n",_cohesionEvolution.c_str());CHKERRQ(ierr);
    ierr = PetscViewerASCIIPrintf(viewer_ascii,"cohesionTauHeal = %.15e # (s)\ncohesionDheal = %.15e # (m)\n",_cohesionTauHeal,_cohesionDheal);CHKERRQ(ierr);
    if (_cohesionReseal) {
      ierr = PetscViewerASCIIPrintf(viewer_ascii,"cohesionReseal = 1\ncohesionDrh = %.15e # (m)\ncohesionLim = %.15e # (MPa)\ncohesionMin = %.15e # (MPa)\ncohesionTauLong = %.15e # (s)\n",
        _cohesionDrh,_cohesionLim,_cohesionMin,_cohesionTauLong);CHKERRQ(ierr);
    }
  }

  // write flash heating parameters if this is enabled
  if (!_stateLaw.compare("flashHeating")) {
    ierr = PetscViewerASCIIPrintf(viewer_ascii,"fw = %.15e\n",_fw);CHKERRQ(ierr);
    ierr = PetscViewerASCIIPrintf(viewer_ascii,"tau_c = %.15e # (GPa)\n",_tau_c);CHKERRQ(ierr);
    ierr = PetscViewerASCIIPrintf(viewer_ascii,"D = %.15e # (um)\n",_D_fh);CHKERRQ(ierr);
    ierr = PetscViewerASCIIPrintf(viewer_ascii,"VwType = %s\n",_VwType.c_str());CHKERRQ(ierr);
  }
  ierr = PetscViewerDestroy(&viewer_ascii);CHKERRQ(ierr);


  // write Vec context fields
  ierr = PetscViewerHDF5PushGroup(viewer, group().c_str());                    CHKERRQ(ierr);
  ierr = VecView(_z, viewer);                                           CHKERRQ(ierr);
  ierr = VecView(_a, viewer);                                           CHKERRQ(ierr);
  ierr = VecView(_b, viewer);                                           CHKERRQ(ierr);
  ierr = VecView(_Dc, viewer);                                          CHKERRQ(ierr);
  ierr = VecView(_cohesion, viewer);                                    CHKERRQ(ierr);
  if (_cohesionMax != NULL) { ierr = VecView(_cohesionMax, viewer);        CHKERRQ(ierr); } // the ceiling (initial value with reseal)
  ierr = VecView(_locked, viewer);                                      CHKERRQ(ierr);
  ierr = VecView(_prestress, viewer);                                   CHKERRQ(ierr);
  ierr = VecView(_slip0, viewer);                                       CHKERRQ(ierr);
  ierr = VecView(_sNEff, viewer);                                       CHKERRQ(ierr);
  ierr = VecView(_sN, viewer);                                       CHKERRQ(ierr);

  if (!_stateLaw.compare("flashHeating")) {
    ierr = VecView(_k, viewer);                                         CHKERRQ(ierr);
    ierr = VecView(_c, viewer);                                         CHKERRQ(ierr);
    ierr = VecView(_T, viewer);                                         CHKERRQ(ierr);
    ierr = VecView(_Tw, viewer);                                        CHKERRQ(ierr);
    ierr = VecView(_Vw, viewer);                                        CHKERRQ(ierr);
  }
  ierr = PetscViewerHDF5PopGroup(viewer);                               CHKERRQ(ierr);

  #if VERBOSE > 1
     PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  return ierr;
}

// writes out vector fields at each time step (specified by user using stepCount)
PetscErrorCode Fault::writeStep(PetscViewer& viewer)
{
  PetscErrorCode ierr = 0;

  #if VERBOSE > 1
    string funcName = "Fault::writeStep";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

    ierr = PetscViewerHDF5PushGroup(viewer, group().c_str());                  CHKERRQ(ierr);
    ierr = PetscViewerHDF5PushTimestepping(viewer);                     CHKERRQ(ierr);

    ierr = VecView(_slip, viewer);                                      CHKERRQ(ierr);
    ierr = VecView(_slipVel, viewer);                                   CHKERRQ(ierr);
    ierr = VecView(_tauP, viewer);                                      CHKERRQ(ierr);
    ierr = VecView(_tauQSP, viewer);                                    CHKERRQ(ierr);
    ierr = VecView(_strength, viewer);                                  CHKERRQ(ierr);
    ierr = VecView(_psi, viewer);                                       CHKERRQ(ierr);
    ierr = VecView(_sNEff, viewer);                                       CHKERRQ(ierr);
    ierr = VecView(_sN, viewer);                                       CHKERRQ(ierr);
    if (cohesionEvolves()) { ierr = VecView(_cohesion, viewer);                 CHKERRQ(ierr); }
    if (_cohesionReseal) { ierr = VecView(_cohesionMax, viewer);                CHKERRQ(ierr); }

    if (_stateLaw.compare("flashHeating") == 0) {
      ierr = VecView(_T, viewer);                                       CHKERRQ(ierr);
      ierr = VecView(_Vw, viewer);                                      CHKERRQ(ierr);
    }

    ierr = PetscViewerHDF5PopTimestepping(viewer);                      CHKERRQ(ierr);
    ierr = PetscViewerHDF5PopGroup(viewer);                             CHKERRQ(ierr);


  #if VERBOSE > 1
     PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  return ierr;
}


// writes out vector fields at each time step (specified by user using stepCount)
PetscErrorCode Fault::writeCheckpoint(PetscViewer& viewer)
{
  PetscErrorCode ierr = 0;

  #if VERBOSE > 1
    string funcName = "Fault::writeCheckpoint";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  ierr = PetscViewerHDF5PushGroup(viewer, group().c_str());                     CHKERRQ(ierr);

  ierr = VecView(_z, viewer);                                           CHKERRQ(ierr);
  ierr = VecView(_a, viewer);                                           CHKERRQ(ierr);
  ierr = VecView(_b, viewer);                                           CHKERRQ(ierr);
  ierr = VecView(_Dc, viewer);                                          CHKERRQ(ierr);
  ierr = VecView(_cohesion, viewer);                                    CHKERRQ(ierr);
  ierr = VecView(_locked, viewer);                                      CHKERRQ(ierr);
  ierr = VecView(_prestress, viewer);                                   CHKERRQ(ierr);
  ierr = VecView(_slip0, viewer);                                       CHKERRQ(ierr);
  ierr = VecView(_sNEff, viewer);                                       CHKERRQ(ierr);
  ierr = VecView(_sN, viewer);                                          CHKERRQ(ierr);

  if (_stateLaw.compare("flashHeating") == 0) {
    ierr = VecView(_k, viewer);                                        CHKERRQ(ierr);
    ierr = VecView(_c, viewer);                                        CHKERRQ(ierr);
    ierr = VecView(_Tw, viewer);                                        CHKERRQ(ierr);
    ierr = VecView(_T, viewer);                                        CHKERRQ(ierr);
    ierr = VecView(_Vw, viewer);                                        CHKERRQ(ierr);
  }
  ierr = VecView(_slip, viewer);                                        CHKERRQ(ierr);
  ierr = VecView(_slipVel, viewer);                                     CHKERRQ(ierr);
  ierr = VecView(_tauP, viewer);                                        CHKERRQ(ierr);
  ierr = VecView(_tauQSP, viewer);                                      CHKERRQ(ierr);
  ierr = VecView(_strength, viewer);                                    CHKERRQ(ierr);
  ierr = VecView(_psi, viewer);                                         CHKERRQ(ierr);

  ierr = PetscViewerHDF5PopGroup(viewer);                               CHKERRQ(ierr);

  #if VERBOSE > 1
     PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  return ierr;
}


// destructor, frees memory
Fault::~Fault()
{
  #if VERBOSE > 1
    string funcName = "Fault::~Fault";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  VecDestroy(&_z);
  VecDestroy(&_tauQSP);
  VecDestroy(&_tauP);
  VecDestroy(&_strength);
  VecDestroy(&_prestress);

  VecDestroy(&_psi);
  VecDestroy(&_slip);
  VecDestroy(&_slip0);
  VecDestroy(&_slipVel);

  VecDestroy(&_locked);
  VecDestroy(&_Dc);
  VecDestroy(&_a);
  VecDestroy(&_b);
  VecDestroy(&_sNEff);
  VecDestroy(&_sN);
  VecDestroy(&_cohesion);
  VecDestroy(&_cohesionMax);
  VecDestroy(&_cohesionSlip0);
  VecDestroy(&_cohesionGrowth);
  VecDestroy(&_cohesionJumped);
  VecDestroy(&_mu);
  VecDestroy(&_rho);
  VecDestroy(&_Tw);
  VecDestroy(&_Vw);
  VecDestroy(&_k);
  VecDestroy(&_c);
  VecDestroy(&_T);

  //~ for (map<string,pair<PetscViewer,string>>::iterator it = _viewers.begin(); it != _viewers.end(); it++) {
    //~ PetscViewerDestroy(&_viewers[it->first].first);
  //~ }
  PetscViewerDestroy(&_viewer_hdf5);

  #if VERBOSE > 1
    PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif
}


// estimate steady-state based on velocity vL
PetscErrorCode Fault::guessSS(const PetscScalar vL)
{
  PetscErrorCode ierr = 0;

  #if VERBOSE > 2
    string funcName = "Fault::guessSS";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  // set slip velocity
  VecSet(_slipVel,vL);

  // set state variable
  if (_stateVals.size() == 0) {
    computePsiSS(vL);
  }

  // evolving cohesion: its steady state at vL, part of the stress of steady sliding
  if (cohesionEvolves()) { ierr = cohesionSteadyState(vL); CHKERRQ(ierr); }

  // shear stress
  PetscInt       Istart,Iend;
  PetscScalar   *tauRSV;
  PetscScalar const *sN,*a,*psi,*Co;
  VecGetOwnershipRange(_tauP,&Istart,&Iend);
  VecGetArray(_tauP,&tauRSV);
  VecGetArrayRead(_sNEff,&sN);
  VecGetArrayRead(_psi,&psi);
  VecGetArrayRead(_a,&a);
  VecGetArrayRead(_cohesion,&Co);

  PetscInt Jj = 0;
  for (PetscInt Ii = Istart; Ii < Iend; Ii++) {
    // stress for steady sliding at vL: cohesion plus frictional strength
    tauRSV[Jj] = sN[Jj]*a[Jj]*asinh( (double) 0.5*vL*exp(psi[Jj]/a[Jj])/_v0 ) + Co[Jj];
    Jj++;
  }

  VecRestoreArray(_tauP,&tauRSV);
  VecRestoreArrayRead(_sNEff,&sN);
  VecRestoreArrayRead(_psi,&psi);
  VecRestoreArrayRead(_a,&a);
  VecRestoreArrayRead(_cohesion,&Co);

  #if VERBOSE > 3
    PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  return ierr;
}


// compute the state vector psi for steady state solution
PetscErrorCode Fault::computePsiSS(const PetscScalar vL)
{
  PetscErrorCode ierr = 0;

  #if VERBOSE > 2
    string funcName = "Fault::computePsiSS";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  PetscInt           Istart,Iend;
  PetscScalar       *psi;
  const PetscScalar *b;
  VecGetOwnershipRange(_psi,&Istart,&Iend);
  VecGetArray(_psi,&psi);
  VecGetArrayRead(_b,&b);

  PetscInt Jj = 0;
  for (PetscInt Ii = Istart; Ii < Iend; Ii++) {
    psi[Jj] = _f0 - b[Jj]*log(abs(vL)/_v0);
    Jj++;
  }
  VecRestoreArray(_psi,&psi);
  VecRestoreArrayRead(_b,&b);

  #if VERBOSE > 3
    PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  return ierr;
}


//================================================================================
//================= Functions assuming only + side exists ========================
//================================================================================

// constructor of derived class Fault_qd, initializes the same object as Fault
Fault_qd::Fault_qd(Domain &D, VecScatter& scatter2fault, const int& faultTypeScale, const string& name)
: Fault(D,scatter2fault,faultTypeScale,name),_eta_rad(NULL)
{
  #if VERBOSE > 1
    string funcName = "Fault_qd::Fault_qd";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  // radiation damping parameter: etaScale * sqrt(mu*rho), 0.5*sqrt(mu*rho) for a symmetric fault
  VecDuplicate(_tauP,&_eta_rad);
  PetscObjectSetName((PetscObject) _eta_rad, "eta_rad");
  setEtaScale(_etaScale);

  if (_D->_restartFromChkpt) {
    PetscErrorCode ierrChkpt = loadCheckpoint(); CHKERRABORT(PETSC_COMM_WORLD,ierrChkpt);
  }
  else if (_D->_restartFromChkptSS) {
    PetscErrorCode ierrChkpt = loadCheckpointSS(); CHKERRABORT(PETSC_COMM_WORLD,ierrChkpt);
  }
  else {
    loadFieldsFromFiles();
  }

  #if VERBOSE > 1
    PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif
}


// radiation damping eta = etaScale*sqrt(mu*rho) with mu and rho on the fault. The default scale,
// 1/faultTypeScale, gives sqrt(mu*rho)/2 for a symmetric boundary fault; a fault between two
// identical elastic half-spaces also has sqrt(mu*rho)/2 (each side radiates at sqrt(mu*rho)).
PetscErrorCode Fault_qd::setEtaScale(const PetscScalar etaScale)
{
  PetscErrorCode ierr = 0;
  _etaScale = etaScale;
  ierr = VecPointwiseMult(_eta_rad,_mu,_rho); CHKERRQ(ierr);
  ierr = VecSqrtAbs(_eta_rad); CHKERRQ(ierr);
  ierr = VecScale(_eta_rad,_etaScale); CHKERRQ(ierr);
  return ierr;
}


// destructor, frees memory
Fault_qd::~Fault_qd()
{
  #if VERBOSE > 1
    string funcName = "Fault_qd::~Fault_qd";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  VecDestroy(&_eta_rad);

  #if VERBOSE > 1
    PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif
}


// initialize variables to be integrated, put them into varEx
// Evolving cohesion: dC/dt = (Cmax - C)/tauHeal - C |V|/Dheal on frictional nodes, 0 on locked
// (lockedVals > 0.5) and creeping (< -0.5) nodes, which never consult the cohesion
PetscErrorCode Fault::cohesionRate(const Vec& C, const Vec& V, Vec& dC) const
{
  PetscErrorCode ierr = 0;
  PetscInt Istart, Iend;
  ierr = VecGetOwnershipRange(C,&Istart,&Iend); CHKERRQ(ierr);
  const PetscScalar *c, *v, *cm, *lk;
  PetscScalar *dc;
  VecGetArrayRead(C,&c); VecGetArrayRead(V,&v); VecGetArrayRead(_cohesionMax,&cm); VecGetArrayRead(_locked,&lk);
  VecGetArray(dC,&dc);
  for (PetscInt Jj = 0; Jj < Iend - Istart; Jj++) {
    dc[Jj] = (fabs(lk[Jj]) > 0.5) ? 0.0 : (cm[Jj] - c[Jj])/_cohesionTauHeal - c[Jj]*fabs(v[Jj])/_cohesionDheal;
  }
  VecRestoreArrayRead(C,&c); VecRestoreArrayRead(V,&v); VecRestoreArrayRead(_cohesionMax,&cm); VecRestoreArrayRead(_locked,&lk);
  VecRestoreArray(dC,&dc);
  return ierr;
}


// reseal hardening of the ceiling: dCmax/dt = (|V|/Drh)(Clim - Cmax) - (Cmax - Cmin)/tauLong
PetscErrorCode Fault::cohesionMaxRate(const Vec& V, Vec& dCmax) const
{
  PetscErrorCode ierr = 0;
  PetscInt Istart, Iend;
  ierr = VecGetOwnershipRange(V,&Istart,&Iend); CHKERRQ(ierr);
  const PetscScalar *v, *cm, *lk;
  PetscScalar *d;
  VecGetArrayRead(V,&v); VecGetArrayRead(_cohesionMax,&cm); VecGetArrayRead(_locked,&lk);
  VecGetArray(dCmax,&d);
  for (PetscInt Jj = 0; Jj < Iend - Istart; Jj++) {
    d[Jj] = (fabs(lk[Jj]) > 0.5) ? 0.0 : fabs(v[Jj])/_cohesionDrh*(_cohesionLim - cm[Jj]) - (cm[Jj] - _cohesionMin)/_cohesionTauLong;
  }
  VecRestoreArrayRead(V,&v); VecRestoreArrayRead(_cohesionMax,&cm); VecRestoreArrayRead(_locked,&lk);
  VecRestoreArray(dCmax,&d);
  return ierr;
}


// cohesion (and its ceiling, with reseal) of steady sliding at V on frictional nodes:
// C = (Cmax/tauHeal)/(1/tauHeal + V/Dheal), Cmax = (V Clim/Drh + Cmin/tauLong)/(V/Drh + 1/tauLong)
PetscErrorCode Fault::cohesionSteadyState(const PetscScalar V)
{
  PetscErrorCode ierr = 0;
  PetscInt Istart, Iend;
  ierr = VecGetOwnershipRange(_cohesion,&Istart,&Iend); CHKERRQ(ierr);
  const PetscScalar *lk;
  PetscScalar *c, *cm;
  VecGetArrayRead(_locked,&lk); VecGetArray(_cohesion,&c); VecGetArray(_cohesionMax,&cm);
  const PetscScalar v = fabs(V);
  for (PetscInt Jj = 0; Jj < Iend - Istart; Jj++) {
    if (fabs(lk[Jj]) > 0.5) { continue; }
    if (_cohesionReseal) { cm[Jj] = (v*_cohesionLim/_cohesionDrh + _cohesionMin/_cohesionTauLong)/(v/_cohesionDrh + 1.0/_cohesionTauLong); }
    c[Jj] = (cm[Jj]/_cohesionTauHeal)/(1.0/_cohesionTauHeal + v/_cohesionDheal);
  }
  VecRestoreArrayRead(_locked,&lk); VecRestoreArray(_cohesion,&c); VecRestoreArray(_cohesionMax,&cm);
  return ierr;
}


// implicit cohesion: the largest next step that resolves its destruction by slip, from the current
// slip rate V and what the last update recorded. Where the cohesion is significant, above 0.1 a sNEff
// (removing less changes V by less than exp(0.1)), now or at the start of the last step, the slip over
// the next step, with V growing at twice the rate g seen over the last step, stays below f Dheal
// (f = cohesionStepFrac): dt = log(1 + f Dheal 2g/V)/(2g), or f Dheal/V.
// Where the last update changed the cohesion by more than 0.1 a sNEff, so that V jumped, the next
// step also resolves the state evolution at the new V: dt <= 0.1 Dc/V. PETSC_MAX_REAL if no bound.
// The exact update holds V within a step, so without these one step at the onset of slip can remove
// all the cohesion while the slip rate rises by orders of magnitude.
PetscErrorCode Fault_qd::cohesionMaxTimeStep(PetscScalar& maxDeltaT) const
{
  PetscErrorCode ierr = 0;
  PetscScalar dt = PETSC_MAX_REAL;
  if (_cohesionEvolution == "implicit") {
    PetscInt Istart, Iend;
    ierr = VecGetOwnershipRange(_cohesion,&Istart,&Iend); CHKERRQ(ierr);
    const PetscScalar *c, *v, *lk, *gr, *jp, *dc, *a, *sn;
    VecGetArrayRead(_cohesion,&c); VecGetArrayRead(_slipVel,&v); VecGetArrayRead(_locked,&lk);
    VecGetArrayRead(_cohesionGrowth,&gr); VecGetArrayRead(_cohesionJumped,&jp); VecGetArrayRead(_Dc,&dc);
    VecGetArrayRead(_a,&a); VecGetArrayRead(_sNEff,&sn);
    for (PetscInt Jj = 0; Jj < Iend - Istart; Jj++) {
      const PetscScalar V = fabs(v[Jj]);
      if (fabs(lk[Jj]) > 0.5 || !(V > 0)) { continue; }
      if (c[Jj] > 0.1*a[Jj]*sn[Jj] || gr[Jj] >= 0) {
        const PetscScalar g = 2.0*PetscMax(gr[Jj],0.0);
        const PetscScalar ds = _cohesionStepFrac*_cohesionDheal; // the slip allowed over the next step
        dt = PetscMin(dt, (g > 0) ? log1p(ds*g/V)/g : ds/V);
      }
      if (jp[Jj] > 0.5) { dt = PetscMin(dt, 0.1*dc[Jj]/V); }
    }
    VecRestoreArrayRead(_cohesion,&c); VecRestoreArrayRead(_slipVel,&v); VecRestoreArrayRead(_locked,&lk);
    VecRestoreArrayRead(_cohesionGrowth,&gr); VecRestoreArrayRead(_cohesionJumped,&jp); VecRestoreArrayRead(_Dc,&dc);
    VecRestoreArrayRead(_a,&a); VecRestoreArrayRead(_sNEff,&sn);
  }
  ierr = MPIU_Allreduce(&dt,&maxDeltaT,1,MPIU_SCALAR,MPIU_MIN,PETSC_COMM_WORLD); CHKERRQ(ierr);
  return ierr;
}


// implicit cohesion: the value the slip-rate solve uses
PetscErrorCode Fault_qd::setCohesion(const Vec& C)
{
  return VecCopy(C,_cohesion);
}


// implicit cohesion, exact over a step of length dt for the slip ds that occurred over it, if the
// slip rate was constant within the step (the destruction, exp(-ds/Dheal), is exact in any case):
//   A = dt/tauHeal + ds/Dheal,  Cinf = (Cmax/tauHeal) dt/A,  Cnew = Cinf + (Cold - Cinf) exp(-A);
// unchanged on locked and creeping nodes. Cnew also becomes the cohesion the slip-rate solve uses.
// It records, for the bound on the next step, the growth rate of the slip rate where cohesion was
// present (from V at the end of the step against its mean ds/dt) and whether the cohesion jumped.
PetscErrorCode Fault_qd::relaxCohesion(const Vec& Cold, const PetscScalar dt, Vec& Cnew)
{
  PetscErrorCode ierr = 0;
  PetscInt Istart, Iend;
  ierr = VecGetOwnershipRange(Cold,&Istart,&Iend); CHKERRQ(ierr);
  const PetscScalar *co, *v, *cm, *lk, *sl, *a, *sn;
  PetscScalar *cn, *s0, *gr, *jp;
  VecGetArrayRead(Cold,&co); VecGetArrayRead(_slipVel,&v); VecGetArrayRead(_cohesionMax,&cm); VecGetArrayRead(_locked,&lk);
  VecGetArrayRead(_slip,&sl); VecGetArrayRead(_a,&a); VecGetArrayRead(_sNEff,&sn);
  VecGetArray(Cnew,&cn); VecGetArray(_cohesionSlip0,&s0); VecGetArray(_cohesionGrowth,&gr); VecGetArray(_cohesionJumped,&jp);
  for (PetscInt Jj = 0; Jj < Iend - Istart; Jj++) {
    const PetscScalar ds = fabs(sl[Jj] - s0[Jj]);
    s0[Jj] = sl[Jj];
    gr[Jj] = -1.0; jp[Jj] = 0.0;
    if (fabs(lk[Jj]) > 0.5) { cn[Jj] = co[Jj]; continue; }
    const PetscScalar A = dt/_cohesionTauHeal + ds/_cohesionDheal;
    const PetscScalar cinf = (cm[Jj]/_cohesionTauHeal)*dt/A;
    cn[Jj] = cinf + (co[Jj] - cinf)*exp(-A);
    if (co[Jj] > 0.1*a[Jj]*sn[Jj]) { // significant cohesion: growth of the slip rate over the step, V(end)/mean - 1 ~ g dt/2 for slow growth
      const PetscScalar r = (ds > 0) ? fabs(v[Jj])*dt/ds : 1.0;
      gr[Jj] = (r > 1.0) ? 2.0*(r - 1.0)/dt : 0.0;
    }
    if (fabs(cn[Jj] - co[Jj]) > 0.1*a[Jj]*sn[Jj]) { jp[Jj] = 1.0; }
  }
  VecRestoreArrayRead(Cold,&co); VecRestoreArrayRead(_slipVel,&v); VecRestoreArrayRead(_cohesionMax,&cm); VecRestoreArrayRead(_locked,&lk);
  VecRestoreArrayRead(_slip,&sl); VecRestoreArrayRead(_a,&a); VecRestoreArrayRead(_sNEff,&sn);
  VecRestoreArray(Cnew,&cn); VecRestoreArray(_cohesionSlip0,&s0); VecRestoreArray(_cohesionGrowth,&gr); VecRestoreArray(_cohesionJumped,&jp);
  ierr = VecCopy(Cnew,_cohesion); CHKERRQ(ierr);
  return ierr;
}



PetscErrorCode Fault_qd::initiateIntegrand(const PetscScalar time, map<string,Vec>& varEx, map<string,Vec>* varIm)
{
  PetscErrorCode ierr = 0;
  #if VERBOSE > 1
    string funcName = "Fault_qd::initiateIntegrand";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  // put variables to be integrated explicitly into varEx
  if (varEx.find(_psiKey) != varEx.end() ) {
    VecCopy(_psi,varEx[_psiKey]);
  }
  else {
    Vec varPsi;
    VecDuplicate(_psi,&varPsi);
    VecCopy(_psi,varPsi);
    varEx[_psiKey] = varPsi;
  }

  // evolving cohesion: explicit in varEx, implicit in varIm; the reseal ceiling explicit
  if (_cohesionEvolution != "no") {
    map<string,Vec>* var = &varEx;
    if (_cohesionEvolution == "implicit") {
      if (varIm == NULL) { SETERRQ(PETSC_COMM_WORLD,PETSC_ERR_ARG_NULL,"implicit cohesion needs the implicit integrand"); }
      var = varIm;
    }
    if (var->find(_cohesionKey) == var->end()) { Vec c; VecDuplicate(_cohesion,&c); (*var)[_cohesionKey] = c; }
    VecCopy(_cohesion,(*var)[_cohesionKey]);
    if (_cohesionEvolution == "implicit") { // the slip from which the first step's increment is measured
      VecCopy(varEx.find(_slipKey) != varEx.end() ? varEx[_slipKey] : _slip,_cohesionSlip0);
    }
  }
  if (_cohesionReseal) {
    if (varEx.find(_cohesionMaxKey) == varEx.end()) { Vec c; VecDuplicate(_cohesionMax,&c); varEx[_cohesionMaxKey] = c; }
    VecCopy(_cohesionMax,varEx[_cohesionMaxKey]);
  }

  // slip is initialized in the strikeSlip class's initiateIntegrand function

  #if VERBOSE > 1
    PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif
  return ierr;
}


// update variables in varEx (i.e. state variable psi, as well as slip), copy them into _psi and _slip
PetscErrorCode Fault_qd::updateFields(const PetscScalar time,const map<string,Vec>& varEx)
{
  PetscErrorCode ierr = 0;
  #if VERBOSE > 1
    string funcName = "Fault_qd::updateFields()";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  VecCopy(varEx.find(_psiKey)->second,_psi);
  VecCopy(varEx.find(_slipKey)->second,_slip);
  if (_cohesionEvolution == "explicit") { VecCopy(varEx.find(_cohesionKey)->second,_cohesion); }
  if (_cohesionReseal) { VecCopy(varEx.find(_cohesionMaxKey)->second,_cohesionMax); }

  #if VERBOSE > 1
    PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  return ierr;
}


// solve for slip velocity
// assumes right-lateral fault
PetscErrorCode Fault_qd::computeVel()
{
  PetscErrorCode ierr = 0;

  #if VERBOSE > 1
    string funcName = "Fault_qd::computeVel";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  // initialize struct to solve for the slip velocity
  PetscScalar *slipVelA;
  const PetscScalar *etaA, *tauQSA, *sNA, *psiA, *aA,*bA,*lockedA,*Co;
  ierr = VecGetArray(_slipVel,&slipVelA); CHKERRQ(ierr);
  ierr = VecGetArrayRead(_eta_rad,&etaA); CHKERRQ(ierr);
  ierr = VecGetArrayRead(_tauQSP,&tauQSA); CHKERRQ(ierr);
  ierr = VecGetArrayRead(_sNEff,&sNA); CHKERRQ(ierr);
  ierr = VecGetArrayRead(_psi,&psiA); CHKERRQ(ierr);
  ierr = VecGetArrayRead(_a,&aA); CHKERRQ(ierr);
  ierr = VecGetArrayRead(_b,&bA); CHKERRQ(ierr);
  ierr = VecGetArrayRead(_locked,&lockedA); CHKERRQ(ierr);
  ierr = VecGetArrayRead(_cohesion,&Co); CHKERRQ(ierr);

  PetscInt Istart, Iend;
  ierr = VecGetOwnershipRange(_slipVel,&Istart,&Iend);CHKERRQ(ierr);
  PetscInt N = Iend - Istart;

  // create ComputeVel_qd struct
  ComputeVel_qd temp(N,etaA,tauQSA,sNA,psiA,aA,bA,_v0,_vCreep,lockedA,Co);
  ierr = temp.computeVel(slipVelA, _rootTol, _rootIts, _maxNumIts); CHKERRQ(ierr);

  ierr = VecRestoreArray(_slipVel,&slipVelA); CHKERRQ(ierr);
  ierr = VecRestoreArrayRead(_eta_rad,&etaA); CHKERRQ(ierr);
  ierr = VecRestoreArrayRead(_tauQSP,&tauQSA); CHKERRQ(ierr);
  ierr = VecRestoreArrayRead(_sNEff,&sNA); CHKERRQ(ierr);
  ierr = VecRestoreArrayRead(_psi,&psiA); CHKERRQ(ierr);
  ierr = VecRestoreArrayRead(_a,&aA); CHKERRQ(ierr);
  ierr = VecRestoreArrayRead(_b,&bA); CHKERRQ(ierr);
  ierr = VecRestoreArrayRead(_locked,&lockedA); CHKERRQ(ierr);
  ierr = VecRestoreArrayRead(_cohesion,&Co); CHKERRQ(ierr);

  // now limit slipVel to <= vL if desired (after restoring the array taken above)
  if (_limitSlipVel) { ierr = imposeSlipVelCeiling(); CHKERRQ(ierr); }

  #if VERBOSE > 1
     PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  return ierr;
}


// time stepping
PetscErrorCode Fault_qd::d_dt(const PetscScalar time, const map<string,Vec>& varEx, map<string,Vec>& dvarEx)
{
  PetscErrorCode ierr = 0;
  #if VERBOSE > 1
    string funcName = "Fault_qd::d_dt";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  // add pre-stress to quasi-static shear stress
  VecAXPY(_tauQSP,1.0,_prestress);

  // compute slip velocity
  double startTime = MPI_Wtime();
  ierr = computeVel();CHKERRQ(ierr);
  VecCopy(_slipVel,dvarEx[_slipKey]);
  _computeVelTime += MPI_Wtime() - startTime;


  // compute rate of state variable
  Vec dstate = dvarEx.find(_psiKey)->second;
  startTime = MPI_Wtime();
  if (_stateLaw.compare("agingLaw") == 0) {
    //~ ierr = agingLaw_theta_Vec(dstate, _theta, _slipVel, _Dc) CHKERRQ(ierr);
    ierr = agingLaw_psi_Vec(dstate,_psi,_slipVel,_a,_b,_f0,_v0,_Dc); CHKERRQ(ierr);
  }
  else if (_stateLaw.compare("slipLaw") == 0) {
    //~ ierr = slipLaw_theta_Vec(dstate, _theta, _slipVel, _Dc); CHKERRQ(ierr);
    ierr =  slipLaw_psi_Vec(dstate,_psi,_slipVel,_a,_b,_f0,_v0,_Dc); CHKERRQ(ierr);
  }
  else if (_stateLaw.compare("flashHeating") == 0) {
    ierr = flashHeating_psi_Vec(dstate,_psi,_slipVel,_T,_rho,_c,_k,_Vw,_D_fh,_Tw,_tau_c,_fw,_Dc,_a,_b,_f0,_v0,_VwType);
    CHKERRQ(ierr);
  }
  else if (_stateLaw.compare("constantState") == 0) {
    VecSet(dstate,0.);
  }
  else {
    PetscPrintf(PETSC_COMM_WORLD,"_stateLaw not understood!\n");
    assert(0);
  }
  _stateLawTime += MPI_Wtime() - startTime;

  // evolving cohesion: the explicit rate, and that of the reseal ceiling (implicit cohesion is
  // updated by the mediator after this, with relaxCohesion)
  if (_cohesionEvolution == "explicit") { ierr = cohesionRate(_cohesion,_slipVel,dvarEx[_cohesionKey]); CHKERRQ(ierr); }
  if (_cohesionReseal) { ierr = cohesionMaxRate(_slipVel,dvarEx[_cohesionMaxKey]); CHKERRQ(ierr); }


  // set tauP = tauQS - eta_rad *slipVel
  VecCopy(_slipVel,_tauP); // V -> tau
  VecPointwiseMult(_tauP,_eta_rad,_tauP); // tau = V * eta_rad
  VecAYPX(_tauP,-1.0,_tauQSP); // tau = tauQS - V*eta_rad

  // compute frictional strength of fault based on slip velocity, plus the cohesion
  ierr = updateStrength(); CHKERRQ(ierr);

  #if VERBOSE > 1
     PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  return ierr;
}

// update tauP based on current tauQSP and slipVel
// set tauP = tauQS - eta_rad *slipVel
PetscErrorCode Fault_qd::updateTauP()
{
  PetscErrorCode ierr = 0;
  #if VERBOSE > 1
    string funcName = "Fault_qd::updateTauP";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  ierr = VecCopy(_slipVel,_tauP);CHKERRQ(ierr); // V -> tau
  ierr = VecPointwiseMult(_tauP,_eta_rad,_tauP);CHKERRQ(ierr); // tau = V * eta_rad
  ierr = VecAYPX(_tauP,-1.0,_tauQSP);CHKERRQ(ierr); // tau = tauQS - V*eta_rad

  #if VERBOSE > 1
     PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif
  return ierr;
}

// update strength based on current state (slipVel and psi), with the cohesion that resists slip in the direction of the stress
PetscErrorCode Fault_qd::updateStrength()
{
  PetscErrorCode ierr = 0;
  #if VERBOSE > 1
    string funcName = "Fault_qd::updateStrength";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  ierr = strength_psi_Vec(_strength, _psi, _slipVel, _a, _sNEff, _v0);CHKERRQ(ierr);
  PetscScalar *strengthA;
  const PetscScalar *CoA,*tauQSA;
  PetscInt Istart,Iend;
  VecGetOwnershipRange(_strength,&Istart,&Iend);
  VecGetArray(_strength,&strengthA);
  VecGetArrayRead(_cohesion,&CoA);
  VecGetArrayRead(_tauQSP,&tauQSA);
  for (PetscInt Jj = 0; Jj < Iend-Istart; Jj++) { strengthA[Jj] += copysign(CoA[Jj],tauQSA[Jj]); }
  VecRestoreArray(_strength,&strengthA);
  VecRestoreArrayRead(_cohesion,&CoA);
  VecRestoreArrayRead(_tauQSP,&tauQSA);

  #if VERBOSE > 1
     PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif
  return ierr;
}


// output vector fields into file, and calls writeContext function in Fault
PetscErrorCode Fault_qd::writeContext(const string outputDir, PetscViewer& viewer)
{
  PetscErrorCode ierr = 0;
  #if VERBOSE > 1
    string funcName = "Fault_qd::writeContext";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  Fault::writeContext(outputDir, viewer);

  ierr = PetscViewerHDF5PushGroup(viewer, group("_qd").c_str());                 CHKERRQ(ierr);
  ierr = VecView(_eta_rad, viewer);                                     CHKERRQ(ierr);
  ierr = VecView(_mu, viewer);                                          CHKERRQ(ierr);
  ierr = VecView(_rho, viewer);                                         CHKERRQ(ierr);

  ierr = PetscViewerHDF5PopGroup(viewer);                               CHKERRQ(ierr);

  #if VERBOSE > 1
     PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif
  return ierr;
}



PetscErrorCode Fault_qd::loadCheckpoint()
{
  PetscErrorCode ierr = 0;
  #if VERBOSE > 1
    string funcName = "Fault_qd::loadCheckpoint";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  string fileName = _outputDir + "checkpoint.h5";

  // load saved checkpoint data
  PetscViewer viewer;
  ierr = PetscViewerHDF5Open(PETSC_COMM_WORLD, fileName.c_str(), FILE_MODE_READ, &viewer);CHKERRQ(ierr);

  ierr = PetscViewerHDF5PushGroup(viewer, group("_qd").c_str());                 CHKERRQ(ierr);

  ierr = VecLoad(_z, viewer);                                           CHKERRQ(ierr);
  ierr = loadKept(_a, viewer, _prefix + "aVals", _D->_inputDir + _name + "_a"); CHKERRQ(ierr);
  ierr = loadKept(_b, viewer, _prefix + "bVals", _D->_inputDir + _name + "_b"); CHKERRQ(ierr);
  ierr = loadKept(_Dc, viewer, _prefix + "DcVals", _D->_inputDir + _name + "_Dc"); CHKERRQ(ierr);
  if (cohesionEvolves()) { ierr = VecLoad(_cohesion, viewer); CHKERRQ(ierr); }
  else { ierr = loadKept(_cohesion, viewer, _prefix + "cohesionVals", ""); CHKERRQ(ierr); }
  if (_cohesionReseal) { ierr = VecLoad(_cohesionMax, viewer);            CHKERRQ(ierr); }
  ierr = loadKept(_locked, viewer, _prefix + "lockedVals", ""); CHKERRQ(ierr);
  ierr = VecLoad(_prestress, viewer);                                   CHKERRQ(ierr);
  ierr = VecLoad(_slip0, viewer);                                       CHKERRQ(ierr);
  ierr = VecLoad(_sNEff, viewer);                                       CHKERRQ(ierr);
  ierr = loadKept(_sN, viewer, _prefix + "sNVals", _D->_inputDir + _prefix + "sNEff"); CHKERRQ(ierr);

  if (_stateLaw == "flashHeating") {
    ierr = VecLoad(_k, viewer);                                        CHKERRQ(ierr);
    ierr = VecLoad(_c, viewer);                                        CHKERRQ(ierr);
    ierr = VecLoad(_T, viewer);                                        CHKERRQ(ierr);
    ierr = VecLoad(_Tw, viewer);                                        CHKERRQ(ierr);
    ierr = VecLoad(_Vw, viewer);                                        CHKERRQ(ierr);
  }
  ierr = VecLoad(_slip, viewer);                                        CHKERRQ(ierr);
  ierr = VecLoad(_slipVel, viewer);                                     CHKERRQ(ierr);
  ierr = VecLoad(_tauP, viewer);                                        CHKERRQ(ierr);
  ierr = VecLoad(_tauQSP, viewer);                                      CHKERRQ(ierr);
  ierr = VecLoad(_strength, viewer);                                    CHKERRQ(ierr);
  ierr = VecLoad(_psi, viewer);                                         CHKERRQ(ierr);

  ierr = VecLoad(_eta_rad, viewer);                                     CHKERRQ(ierr);
  ierr = VecLoad(_mu, viewer);                                          CHKERRQ(ierr);
  ierr = VecLoad(_rho, viewer);                                         CHKERRQ(ierr);

  PetscViewerDestroy(&viewer);

  #if VERBOSE > 1
     PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif
  return ierr;
}

PetscErrorCode Fault_qd::loadCheckpointSS()
{
  PetscErrorCode ierr = 0;
  #if VERBOSE > 1
    string funcName = "Fault_qd::loadCheckpointSS";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  PetscViewer viewer;

  string fileName = _outputDir + "data_context.h5";
  ierr = PetscViewerHDF5Open(PETSC_COMM_WORLD, fileName.c_str(), FILE_MODE_READ, &viewer);CHKERRQ(ierr);
  ierr = PetscViewerHDF5PushGroup(viewer, group().c_str());                    CHKERRQ(ierr);
  ierr = VecLoad(_z, viewer);                                           CHKERRQ(ierr);
  ierr = VecLoad(_a, viewer);                                           CHKERRQ(ierr);
  ierr = VecLoad(_b, viewer);                                           CHKERRQ(ierr);
  ierr = VecLoad(_Dc, viewer);                                          CHKERRQ(ierr);
  ierr = VecLoad(_cohesion, viewer);                                    CHKERRQ(ierr);
  ierr = VecLoad(_locked, viewer);                                      CHKERRQ(ierr);
  ierr = VecLoad(_prestress, viewer);                                   CHKERRQ(ierr);
  ierr = VecLoad(_slip0, viewer);                                       CHKERRQ(ierr);
  ierr = VecLoad(_sNEff, viewer);                                       CHKERRQ(ierr);
  ierr = VecLoad(_sN, viewer);                                          CHKERRQ(ierr);
  if (_stateLaw == "flashHeating") {
    ierr = VecLoad(_k, viewer);                                         CHKERRQ(ierr);
    ierr = VecLoad(_c, viewer);                                         CHKERRQ(ierr);
  }

  ierr = PetscViewerHDF5PushGroup(viewer, group("_qd").c_str());                 CHKERRQ(ierr);
  ierr = VecLoad(_eta_rad, viewer);                                     CHKERRQ(ierr);
  ierr = VecLoad(_mu, viewer);                                          CHKERRQ(ierr);
  ierr = VecLoad(_rho, viewer);                                         CHKERRQ(ierr);

  PetscViewerDestroy(&viewer);

  ierr = openLastSteadyState(_outputDir,viewer); CHKERRQ(ierr);
  ierr = PetscViewerHDF5PushGroup(viewer, group().c_str());                    CHKERRQ(ierr);
  ierr = VecLoad(_slip, viewer);                                        CHKERRQ(ierr);
  ierr = VecLoad(_slipVel, viewer);                                     CHKERRQ(ierr);
  ierr = VecLoad(_tauP, viewer);                                        CHKERRQ(ierr);
  ierr = VecLoad(_tauQSP, viewer);                                      CHKERRQ(ierr);
  ierr = VecLoad(_strength, viewer);                                    CHKERRQ(ierr);
  ierr = VecLoad(_psi, viewer);                                         CHKERRQ(ierr);

  if (_stateLaw.compare("flashHeating") == 0) {
    ierr = VecLoad(_T, viewer);                                         CHKERRQ(ierr);
    ierr = VecLoad(_Vw, viewer);                                        CHKERRQ(ierr);
  }

  PetscViewerDestroy(&viewer);

  #if VERBOSE > 1
     PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif
  return ierr;
}

PetscErrorCode Fault_qd::writeCheckpoint(PetscViewer& viewer)
{
  PetscErrorCode ierr = 0;
  #if VERBOSE > 1
    string funcName = "Fault_qd::writeCheckpoint";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  ierr = PetscViewerHDF5PushGroup(viewer, group("_qd").c_str());                 CHKERRQ(ierr);

  ierr = VecView(_z, viewer);                                           CHKERRQ(ierr);
  ierr = VecView(_a, viewer);                                           CHKERRQ(ierr);
  ierr = VecView(_b, viewer);                                           CHKERRQ(ierr);
  ierr = VecView(_Dc, viewer);                                          CHKERRQ(ierr);
  ierr = VecView(_cohesion, viewer);                                    CHKERRQ(ierr);
  if (_cohesionReseal) { ierr = VecView(_cohesionMax, viewer);            CHKERRQ(ierr); }
  ierr = VecView(_locked, viewer);                                      CHKERRQ(ierr);
  ierr = VecView(_prestress, viewer);                                   CHKERRQ(ierr);
  ierr = VecView(_slip0, viewer);                                       CHKERRQ(ierr);
  ierr = VecView(_sNEff, viewer);                                       CHKERRQ(ierr);
  ierr = VecView(_sN, viewer);                                          CHKERRQ(ierr);

  if (_stateLaw == "flashHeating") {
    ierr = VecView(_k, viewer);                                         CHKERRQ(ierr);
    ierr = VecView(_c, viewer);                                         CHKERRQ(ierr);
    ierr = VecView(_T, viewer);                                         CHKERRQ(ierr);
    ierr = VecView(_Tw, viewer);                                        CHKERRQ(ierr);
    ierr = VecView(_Vw, viewer);                                        CHKERRQ(ierr);
  }
  ierr = VecView(_slip, viewer);                                        CHKERRQ(ierr);
  ierr = VecView(_slipVel, viewer);                                     CHKERRQ(ierr);
  ierr = VecView(_tauP, viewer);                                        CHKERRQ(ierr);
  ierr = VecView(_tauQSP, viewer);                                      CHKERRQ(ierr);
  ierr = VecView(_strength, viewer);                                    CHKERRQ(ierr);
  ierr = VecView(_psi, viewer);                                         CHKERRQ(ierr);

  ierr = VecView(_eta_rad, viewer);                                     CHKERRQ(ierr);
  ierr = VecView(_mu, viewer);                                          CHKERRQ(ierr);
  ierr = VecView(_rho, viewer);                                         CHKERRQ(ierr);

  ierr = PetscViewerHDF5PopGroup(viewer);                               CHKERRQ(ierr);

  #if VERBOSE > 1
     PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif
  return ierr;
}



//======================================================================
// functions for struct ComputeVel_qd
//======================================================================

// constructor for ComputeVel_qd
ComputeVel_qd::ComputeVel_qd(const PetscInt N, const PetscScalar* eta,const PetscScalar* tauQS,const PetscScalar* sN,const PetscScalar* psi,const PetscScalar* a,const PetscScalar* b,const PetscScalar& v0,const PetscScalar& vL,const PetscScalar* locked,const PetscScalar* Co)
: _a(a),_b(b),_sN(sN),_tauQS(tauQS),_eta(eta),_psi(psi),_locked(locked),_Co(Co),_N(N),_v0(v0),_vL(vL)
{ }


// compute slip velocity for quasidynamic setting
PetscErrorCode ComputeVel_qd::computeVel(PetscScalar *slipVelA, const PetscScalar rootTol, PetscInt64 &rootIts, const PetscInt maxNumIts)
{
  PetscErrorCode ierr = 0;

  #if VERBOSE > 1
    string funcName = "ComputeVel_qd::computeVel";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  PetscScalar left, right, out;
  PetscInt Jj;
  for (Jj = 0; Jj < _N; Jj++) {
    // hold slip velocity at 0
    if (_locked[Jj] > 0.5) {
      slipVelA[Jj] = 0.;
    }
    // force fault to creep at loading velocity
    else if (_locked[Jj] < -0.5) {
      slipVelA[Jj] = _vL;
    }
    // shear stress does not exceed the cohesion: the fault does not slip
    else if (fabs(_tauQS[Jj]) <= _Co[Jj]) {
      slipVelA[Jj] = 0.;
    }
    else {
      left = 0.;
      right = _tauQS[Jj] / _eta[Jj];

      // check bounds
      if (PetscIsNanReal(left)) {
        PetscPrintf(PETSC_COMM_WORLD,"\n\nError in ComputeVel_qd::computeVel: left bound evaluated to NaN.\n");
        PetscPrintf(PETSC_COMM_WORLD,"tauQS = %g, eta = %g, left = %g\n",_tauQS[Jj],_eta[Jj],left);
        assert(0);
      }
      if (PetscIsNanReal(right)) {
        PetscPrintf(PETSC_COMM_WORLD,"\n\nError in ComputeVel_qd::computeVel: right bound evaluated to NaN.\n");
        PetscPrintf(PETSC_COMM_WORLD,"tauQS = %g, eta = %g, right = %g\n",_tauQS[Jj],_eta[Jj],right);
        assert(0);
      }

      out = slipVelA[Jj];

      if (abs(left-right)<1e-14) {
        out = left;
      }
      else {
        //Bisect rootFinder(maxNumIts,rootTol);
              //ierr = rootFinder.setBounds(left,right); CHKERRQ(ierr);
        //ierr = rootFinder.findRoot(this,Jj,&out); assert(ierr == 0); CHKERRQ(ierr);
        //rootIts += rootFinder.getNumIts();
        PetscScalar x0 = slipVelA[Jj];
        BracketedNewton rootFinder(maxNumIts,rootTol);
        ierr = rootFinder.setBounds(left,right);CHKERRQ(ierr);
        ierr = rootFinder.findRoot(this,Jj,x0,&out); CHKERRQ(ierr);
        rootIts += rootFinder.getNumIts();
      }
      slipVelA[Jj] = out;
    }
  }

  #if VERBOSE > 1
     PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  return ierr;
}


// Compute residual for equation to find slip velocity.
// This form is for root finding algorithms that don't require a Jacobian such as the bisection method.
PetscErrorCode ComputeVel_qd::getResid(const PetscInt Jj,const PetscScalar vel,PetscScalar* out)
{
  PetscErrorCode ierr = 0;
  // frictional strength, plus the cohesion resisting slip in the direction of the shear stress
  PetscScalar strength = strength_psi(_sN[Jj], _psi[Jj], vel, _a[Jj], _v0) + copysign(_Co[Jj], _tauQS[Jj]);
  // stress on fault
  PetscScalar stress =_tauQS[Jj] - _eta[Jj]*vel;

  *out = strength - stress;
  assert(!PetscIsNanReal(*out));
  assert(!PetscIsInfReal(*out));

  return ierr;
}


// compute residual for equation to find slip velocity
// This form is for root finding algorithms that require the Jacobian, such as the bracketed Newton method.
PetscErrorCode ComputeVel_qd::getResid(const PetscInt Jj,const PetscScalar vel,PetscScalar *out,PetscScalar *J)
{
  PetscErrorCode ierr = 0;
  // frictional strength, plus the cohesion resisting slip in the direction of the shear stress
  PetscScalar strength = strength_psi(_sN[Jj], _psi[Jj], vel, _a[Jj], _v0) + copysign(_Co[Jj], _tauQS[Jj]);
  PetscScalar stress = _tauQS[Jj] - _eta[Jj]*vel; // stress on fault

  *out = strength - stress;
  PetscScalar A = _a[Jj]*_sN[Jj];
  PetscScalar B = expPsiA(_psi[Jj],_a[Jj]) / (2.*_v0);

  // derivative with respect to slipVel: d/dV [A asinh(B V)] + eta
  // (hypot avoids overflow of B*B when psi/a is large)
  *J = A*B/hypot(1., B*vel) + _eta[Jj];

  if (PetscIsInfReal(*out)) {
    PetscPrintf(PETSC_COMM_WORLD,"Jj = %i\n",Jj);
    PetscPrintf(PETSC_COMM_WORLD,"strength = %.9e\n",strength);
    PetscPrintf(PETSC_COMM_WORLD,"stress = %.9e\n",stress);
    PetscPrintf(PETSC_COMM_WORLD,"A = %.9e\n",A);
    PetscPrintf(PETSC_COMM_WORLD,"B = %.9e\n",B);
    PetscPrintf(PETSC_COMM_WORLD,"psi = %.9e, a = %.9e, exp(_psi[Jj]/_a[Jj]) = %.9e\n",_psi[Jj],_a[Jj],exp(_psi[Jj]/_a[Jj]));
  }

  assert(!PetscIsNanReal(*out));
  assert(!PetscIsInfReal(*out));
  assert(!PetscIsNanReal(*J));
  assert(!PetscIsInfReal(*J));

  return ierr;
}


//=========================Back to classes===============================

// constructor for Fault_fd class
Fault_fd::Fault_fd(Domain &D, VecScatter& scatter2fault, const int& faultTypeScale, const string& name)
: Fault(D, scatter2fault,faultTypeScale,name),
  _Phi(NULL), _an(NULL), _fricPen(NULL),
  _u(NULL), _uPrev(NULL), _d2u(NULL),_deltaT(0),_alphay(NULL),
  _tCenterTau(0),_tStdTau(1),_zCenterTau(0),_zStdTau(1),_ampTau(0),
  _timeMode("None")
{
  #if VERBOSE > 1
    string funcName = "Fault_fd::Fault_fd";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  // load settings and fields specific to fully-dynamics case
  loadSettings(_inputFile);
  setFields();
  if (_D->_restartFromChkpt) {
    PetscErrorCode ierrChkpt = loadCheckpoint(); CHKERRABORT(PETSC_COMM_WORLD,ierrChkpt);
  }
  else if (_D->_restartFromChkptSS) {
    PetscErrorCode ierrChkpt = loadCheckpointSS(); CHKERRABORT(PETSC_COMM_WORLD,ierrChkpt);
  }
  else {
    loadFieldsFromFiles();
    VecCopy(_prestress,_tau0); // of the keys or the file: the stress the dynamic fault starts from
  }


  #if VERBOSE > 1
    PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif
}


// destructor, frees memory
Fault_fd::~Fault_fd()
{
  #if VERBOSE > 1
    string funcName = "Fault_fd::~Fault_fd";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  VecDestroy(&_tau0);
  VecDestroy(&_Phi);
  VecDestroy(&_an);
  VecDestroy(&_fricPen);
  VecDestroy(&_u);
  VecDestroy(&_uPrev);
  VecDestroy(&_d2u);
  VecDestroy(&_alphay);

  #if VERBOSE > 1
    PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif
}


// load settings from input file
PetscErrorCode Fault_fd::loadSettings(const char *file)
{
  PetscErrorCode ierr = 0;

  #if VERBOSE > 1
    string funcName = "Fault_fd::~loadSettings";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  PetscMPIInt rank,size;
  MPI_Comm_size(PETSC_COMM_WORLD,&size);
  MPI_Comm_rank(PETSC_COMM_WORLD,&rank);


  ifstream infile( file );
  string line, var, rhs, rhsFull;
  size_t pos = 0;

  while (getline(infile, line)) {
    istringstream iss(line);
    pos = line.find(_delim); // find position of the delimiter
    var = line.substr(0,pos);
    rhs = "";
    if (line.length() > (pos + _delim.length())) {
      rhs = line.substr(pos+_delim.length(),line.npos);
    }
    rhsFull = rhs; // everything after _delim

    // interpret everything after the appearance of a space on the line as a comment
    pos = rhs.find(" ");
    rhs = rhs.substr(0,pos);

    // Tau dynamic parameters
    if (var.compare("tCenterTau")==0) { _tCenterTau = atof( rhs.c_str() ); }
    else if (var.compare("zCenterTau")==0) { _zCenterTau = atof( rhs.c_str() ); }
    else if (var.compare("tStdTau")==0) { _tStdTau = atof( rhs.c_str() ); }
    else if (var.compare("zStdTau")==0) { _zStdTau = atof( rhs.c_str() ); }
    else if (var.compare("ampTau")==0) { _ampTau = atof( rhs.c_str() ); }
    else if (var.compare("timeMode")==0) { _timeMode = rhs; }
  }

  #if VERBOSE > 1
    PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  return ierr;
}


// allocate memory for fields
PetscErrorCode Fault_fd::setFields() {
  PetscErrorCode ierr = 0;

  #if VERBOSE > 1
    string funcName = "Fault_fd::setFields";
    PetscPrintf(PETSC_COMM_WORLD, "Starting %s in %s\n", funcName.c_str(), FILENAME);
  #endif

  // allocate memory for Vec members
  VecDuplicate(_tauP,&_tau0);     VecSet(_tau0, 0.0);                   PetscObjectSetName((PetscObject) _tau0, "tau0");
  VecDuplicate(_tauP,&_Phi);      VecSet(_Phi, 0.0);                    PetscObjectSetName((PetscObject) _Phi, "Phi");
  VecDuplicate(_tauP,&_an);       VecSet(_an, 0.0);                     PetscObjectSetName((PetscObject) _an, "an");
  VecDuplicate(_tauP,&_fricPen);  VecSet(_fricPen, 0.0);                PetscObjectSetName((PetscObject) _fricPen, "fricPen");
  VecDuplicate(_tauP,&_u);        VecSet(_u,0.0);                       PetscObjectSetName((PetscObject) _u, "u");
  VecDuplicate(_tauP,&_uPrev);    VecSet(_uPrev,0.0);                   PetscObjectSetName((PetscObject) _uPrev, "uPrev");
  VecDuplicate(_tauP,&_d2u);      VecSet(_d2u,0.0);                     PetscObjectSetName((PetscObject) _d2u, "d2u");
  VecDuplicate(_tauP,&_alphay);   VecSet(_alphay, 17.0/48.0 / (_N-1));  PetscObjectSetName((PetscObject) _alphay, "alphay");

  #if VERBOSE > 1
    PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  return ierr;
}


// set up integration, put variables to be integrated into varEx
PetscErrorCode Fault_fd::initiateIntegrand(const PetscScalar time,map<string,Vec>& varEx)
{
  PetscErrorCode ierr = 0;

  #if VERBOSE > 1
    string funcName = "Fault_fd::initiateIntegrand";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  // put variables to be integrated explicitly into varEx
  if (varEx.find(_psiKey) != varEx.end() ) { VecCopy(_psi,varEx[_psiKey]); }
  else { Vec varPsi; VecDuplicate(_psi,&varPsi); VecCopy(_psi,varPsi); varEx[_psiKey] = varPsi; }

  if (varEx.find(_slipKey) != varEx.end() ) { VecCopy(_slip,varEx[_slipKey]); }
  else { Vec varSlip; VecDuplicate(_slip,&varSlip); VecCopy(_slip,varSlip); varEx[_slipKey] = varSlip; }

  #if VERBOSE > 1
    PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  return ierr;
}


// update variables in varEx (i.e. state variable psi, as well as slip)
PetscErrorCode Fault_fd::updateFields(const PetscScalar time,const map<string,Vec>& varEx)
{
  PetscErrorCode ierr = 0;

  #if VERBOSE > 1
    string funcName = "Fault_fd::updateFields()";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  VecCopy(varEx.find(_psiKey)->second,_psi);
  VecCopy(varEx.find(_slipKey)->second,_slip);

  #if VERBOSE > 1
    PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  return ierr;
}


// compute slip velocity
// assumes right-lateral fault
PetscErrorCode Fault_fd::computeVel()
{
  PetscErrorCode ierr = 0;
  #if VERBOSE > 1
    string funcName = "Fault_fd::computeVel";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  double startTime = MPI_Wtime();

  // initialize struct to solve for the slip velocity
  PetscScalar *Phi, *an, *psi, *fricPen, *a,*sneff, *slipVel, *locked;
  VecGetArray(_Phi,&Phi);
  VecGetArray(_an,&an);
  VecGetArray(_psi,&psi);
  VecGetArray(_fricPen,&fricPen);
  VecGetArray(_a,&a);
  VecGetArray(_sNEff,&sneff);
  VecGetArray(_slipVel,&slipVel);
  VecGetArray(_locked, &locked);

  PetscInt Istart, Iend;
  ierr = VecGetOwnershipRange(_slipVel,&Istart,&Iend);CHKERRQ(ierr);
  PetscInt N = Iend - Istart;

  const PetscScalar *Co;
  VecGetArrayRead(_cohesion,&Co);
  ComputeVel_fd temp(locked, N,Phi,an,psi,fricPen,a,sneff, _v0, _vCreep, Co);
  ierr = temp.computeVel(slipVel, _rootTol, _rootIts, _maxNumIts); CHKERRQ(ierr);
  VecRestoreArrayRead(_cohesion,&Co);

  VecRestoreArray(_Phi,&Phi);
  VecRestoreArray(_an,&an);
  VecRestoreArray(_psi,&psi);
  VecRestoreArray(_fricPen,&fricPen);
  VecRestoreArray(_a,&a);
  VecRestoreArray(_sNEff,&sneff);
  VecRestoreArray(_slipVel,&slipVel);
  VecRestoreArray(_locked, &locked);

  _computeVelTime += MPI_Wtime() - startTime;

  #if VERBOSE > 1
     PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  return ierr;
}


// compute evolution of state variable psi
PetscErrorCode Fault_fd::computeStateEvolution(Vec& psiNext, const Vec& psi, const Vec& psiPrev)
{
  PetscErrorCode ierr = 0;

  #if VERBOSE > 1
    string funcName = "Fault_fd::computeVel";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  double startStateLawTime = MPI_Wtime();

  // initialize struct to solve for the slip velocity
  PetscScalar *Dc, *b, *psiNextA, *psiA, *psiPrevA, *slipVel;
  VecGetArray(_Dc,&Dc);
  VecGetArray(_b,&b);
  VecGetArray(psiNext,&psiNextA);
  VecGetArray(psi,&psiA);
  VecGetArray(psiPrev,&psiPrevA);
  VecGetArray(_slipVel,&slipVel);

  PetscInt Istart, Iend;
  ierr = VecGetOwnershipRange(_slipVel,&Istart,&Iend);CHKERRQ(ierr);
  PetscInt N = Iend - Istart;

  // compute state evolution for the specified aging law
  if (_stateLaw.compare("agingLaw") == 0){
    ComputeAging_fd temp(N,Dc,b,psiNextA,psiA,psiPrevA, slipVel, _v0, _deltaT, _f0);
    ierr = temp.computeLaw(_rootTol, _rootIts, _maxNumIts); CHKERRQ(ierr);
  }

  else if (_stateLaw.compare("slipLaw") == 0){
    PetscScalar *a;
    VecGetArray(_a, &a);
    ComputeSlipLaw_fd temp(N,Dc,a, b,psiNextA,psiA,psiPrevA, slipVel, _v0, _deltaT, _f0);
    ierr = temp.computeLaw(_rootTol, _rootIts, _maxNumIts); CHKERRQ(ierr);
    VecRestoreArray(_a, &a);
  }

  else if (_stateLaw.compare("flashHeating") == 0){
    PetscScalar *a, * Vw;
    VecGetArray(_a, &a);
    VecGetArray(_Vw, &Vw);
    ComputeFlashHeating_fd temp(N,Dc,a,b,psiNextA,psiA,psiPrevA, slipVel, Vw, _v0, _deltaT, _f0, _fw);
    ierr = temp.computeLaw(_rootTol, _rootIts, _maxNumIts); CHKERRQ(ierr);
    VecRestoreArray(_a, &a);
    VecRestoreArray(_Vw, &Vw);
  }

  else{
    assert(0);
  }

  VecRestoreArray(_Dc,&Dc);
  VecRestoreArray(_b,&b);
  VecRestoreArray(psiNext,&psiNextA);
  VecRestoreArray(psi,&psiA);
  VecRestoreArray(psiPrev,&psiPrevA);
  VecRestoreArray(_slipVel,&slipVel);

  _stateLawTime += MPI_Wtime() - startStateLawTime;

  #if VERBOSE > 1
     PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  return ierr;
}


// update prestress vector tau0 based on time offset
PetscErrorCode Fault_fd::updatePrestress(const PetscScalar currT)
{
  PetscErrorCode ierr = 0;

  #if VERBOSE > 1
    string funcName = "Fault_fd::updatePrestress";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  PetscScalar *zz, *tau0;
  PetscInt Ii, IBegin, IEnd;
  PetscInt Jj = 0;
  VecGetArray(_z, &zz);
  VecGetArray(_prestress, &tau0);
  VecGetOwnershipRange(_z, &IBegin, &IEnd);

  PetscScalar timeOffset = 1.0;
  PetscScalar exists = 1.0;

  // set timeOffset based on specified time mode
  if(_timeMode.compare("Gaussian") == 0){ timeOffset = exp(-pow((currT - _tCenterTau), 2) / pow(_tStdTau, 2)); }
  else if (_timeMode.compare("Dirac") == 0 && currT > 0){ timeOffset = 0.0; }
  else if (_timeMode.compare("Heaviside") == 0){ timeOffset = 1.0; }
  else if (_timeMode.compare("None") == 0){ exists = 0.0; }

  // update tau0 prestress vector
  for (Ii = IBegin; Ii < IEnd; Ii++){
    tau0[Jj] = exists * (30.0 + _ampTau * exp(-pow((zz[Jj] - _zCenterTau), 2) / (2.0 * pow(_zStdTau, 2))) * timeOffset);
    Jj++;
  }

  VecRestoreArray(_z, &zz);
  VecRestoreArray(_prestress, &tau0);

  #if VERBOSE > 1
    PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  return ierr;
}


// calculate slip velocity by calling computeVel(), and performs explicit time stepping, updating fields with the new time step
PetscErrorCode Fault_fd::d_dt(const PetscScalar time,const PetscScalar deltaT, map<string,Vec>& varNext,const map<string,Vec>& var,const map<string,Vec>& varPrev)
{
  PetscErrorCode ierr = 0;

  #if VERBOSE > 1
    string funcName = "Fault_fd::d_dt";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  // update fields with new time step
  _deltaT = deltaT;
  VecCopy(var.find(_psiKey)->second,_psi);
  VecCopy(var.find(_slipKey)->second,_slip);

  // uPrev = (slip - slip0)/faultTypeScale
  VecWAXPY(_uPrev,-1.0,_slip0,varPrev.find(_slipKey)->second);
  VecScale(_uPrev,1.0/_faultTypeScale);

  // u = (slip - slip0)/faultTypeScale
  VecWAXPY(_u,-1.0,_slip0,var.find(_slipKey)->second);
  VecScale(_u,1.0/_faultTypeScale);

  // compute slip velocity
  ierr = setPhi(deltaT);

  // computes abs(slipVel)
  ierr = computeVel(); CHKERRQ(ierr);

  PetscInt       Ii,Istart,Iend;
  PetscScalar   *u, *uPrev, *slip, *slipVel; // changed in this loop
  const PetscScalar  *rho, *sNEff, *a, *an, *Phi, *psi, *alphay; // constant in this loop
  ierr = VecGetOwnershipRange(_u,&Istart,&Iend); CHKERRQ(ierr);
  ierr = VecGetArray(_u, &u);
  ierr = VecGetArray(_uPrev, &uPrev);
  ierr = VecGetArray(_slip, &slip);
  ierr = VecGetArray(_slipVel, &slipVel);
  ierr = VecGetArrayRead(_an, &an);
  ierr = VecGetArrayRead(_rho, &rho);
  ierr = VecGetArrayRead(_psi, &psi);
  ierr = VecGetArrayRead(_sNEff, &sNEff);
  ierr = VecGetArrayRead(_a, &a);
  ierr = VecGetArrayRead(_Phi, &Phi);
  ierr = VecGetArrayRead(_alphay, &alphay);
  const PetscScalar *locked, *Co;
  ierr = VecGetArrayRead(_locked, &locked);
  ierr = VecGetArrayRead(_cohesion, &Co);

  PetscInt Jj = 0;
  for (Ii = Istart; Ii < Iend; Ii++) {
    if (locked[Jj] > 0.5) {
      // held locked: no slip, u unchanged
      slipVel[Jj] = 0.;
    }
    else if (locked[Jj] < -0.5) {
      // forced to creep at the loading velocity (as in the quasi-dynamic solve)
      slipVel[Jj] = _vCreep;
      u[Jj] = u[Jj] + deltaT * _vCreep / _faultTypeScale;
    }
    else if (slipVel[Jj] < 1e-14){
      // slipVel[Jj] = 0;
    }
    else {
      PetscScalar fric = Co[Jj] + strength_psi(sNEff[Jj], psi[Jj], slipVel[Jj], a[Jj], _v0); // cohesion plus friction
      PetscScalar alpha = 0.5*_faultTypeScale / (rho[Jj] * alphay[Jj]) * fric / slipVel[Jj];
      PetscScalar A = 1.0 + alpha * deltaT;
      slipVel[Jj] = Phi[Jj] / (1. + _deltaT * alpha);
      u[Jj] = (2.*u[Jj]  +  (an[Jj] * deltaT*deltaT / rho[Jj])  +  (_deltaT*alpha-1.)*uPrev[Jj]) / A;
    }
    Jj++;
  }

  ierr = VecRestoreArray(_u, &u);
  ierr = VecRestoreArray(_uPrev, &uPrev);
  ierr = VecRestoreArray(_slip, &slip);
  ierr = VecRestoreArray(_slipVel, &slipVel);
  ierr = VecRestoreArrayRead(_an, &an);
  ierr = VecRestoreArrayRead(_rho, &rho);
  ierr = VecRestoreArrayRead(_psi, &psi);
  ierr = VecRestoreArrayRead(_sNEff, &sNEff);
  ierr = VecRestoreArrayRead(_a, &a);
  ierr = VecRestoreArrayRead(_Phi, &Phi);
  ierr = VecRestoreArrayRead(_alphay, &alphay);
  ierr = VecRestoreArrayRead(_locked, &locked);
  ierr = VecRestoreArrayRead(_cohesion, &Co);

  // update state variable
  computeStateEvolution(varNext[_psiKey], var.find(_psiKey)->second, varPrev.find(_psiKey)->second);
  VecCopy(varNext[_psiKey],_psi);

  // assemble slip from u
  VecWAXPY(_slip,_faultTypeScale,_u,_slip0); // slip = 2*u + slip0
  VecCopy(_slip,varNext[_slipKey]);

  // compute frictional strength of fault
  strength_psi_Vec(_strength, _psi, _slipVel, _a, _sNEff, _v0);
  VecAXPY(_strength,1.0,_cohesion); // plus the cohesion (magnitudes, as in the dynamic solve)

  #if VERBOSE > 1
    PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  return ierr;
}


// sets value for array Phi
PetscErrorCode Fault_fd::setPhi(const PetscScalar deltaT)
{
  PetscErrorCode ierr = 0;

  #if VERBOSE > 1
    string funcName = "Fault_fd::setPhi";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  PetscInt       Ii,Istart, Iend;
  ierr = VecGetOwnershipRange(_d2u,&Istart,&Iend);CHKERRQ(ierr);

  PetscScalar  *an, *Phi, *fricPen;
  const PetscScalar *u, *uPrev, *d2u, *rho, *tau0, *alphay;

  ierr = VecGetArray(_an, &an);
  ierr = VecGetArray(_Phi, &Phi);
  ierr = VecGetArray(_fricPen, &fricPen);
  ierr = VecGetArrayRead(_u, &u);
  ierr = VecGetArrayRead(_uPrev, &uPrev);
  ierr = VecGetArrayRead(_d2u, &d2u);
  ierr = VecGetArrayRead(_rho, &rho);
  ierr = VecGetArrayRead(_tau0, &tau0);
  ierr = VecGetArrayRead(_alphay, &alphay);

  PetscInt Jj = 0;
  for (Ii = Istart; Ii < Iend; Ii++){
    an[Jj] = d2u[Jj] + tau0[Jj] / alphay[Jj];
    // slip rate = faultTypeScale du/dt: 2 du/dt where the other side mirrors this one, du/dt beside a rigid wall
    Phi[Jj] = _faultTypeScale / deltaT * (u[Jj] - uPrev[Jj]) + 0.5*_faultTypeScale*deltaT * an[Jj] / rho[Jj];
    fricPen[Jj] = 0.5*_faultTypeScale*deltaT / alphay[Jj] / rho[Jj];
    Jj++;
  }

  ierr = VecRestoreArray(_an, &an);
  ierr = VecRestoreArray(_Phi, &Phi);
  ierr = VecRestoreArray(_fricPen, &fricPen);
  ierr = VecRestoreArrayRead(_u, &u);
  ierr = VecRestoreArrayRead(_uPrev, &uPrev);
  ierr = VecRestoreArrayRead(_d2u, &d2u);
  ierr = VecRestoreArrayRead(_rho, &rho);
  ierr = VecRestoreArrayRead(_tau0, &tau0);
  ierr = VecRestoreArrayRead(_alphay, &alphay);

  #if VERBOSE > 1
    PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  return ierr;
}

PetscErrorCode Fault_fd::loadCheckpoint()
{
  PetscErrorCode ierr = 0;
  #if VERBOSE > 1
    string funcName = "Fault_fd::loadCheckpoint";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  string fileName = _outputDir + "checkpoint.h5";

  // load saved checkpoint data
  PetscViewer viewer;
  ierr = PetscViewerHDF5Open(PETSC_COMM_WORLD, fileName.c_str(), FILE_MODE_READ, &viewer);CHKERRQ(ierr);

  ierr = PetscViewerHDF5PushGroup(viewer, group("_fd").c_str());           CHKERRQ(ierr);

  ierr = VecLoad(_z, viewer);                                           CHKERRQ(ierr);
  ierr = VecLoad(_a, viewer);                                           CHKERRQ(ierr);
  ierr = VecLoad(_b, viewer);                                           CHKERRQ(ierr);
  ierr = VecLoad(_Dc, viewer);                                          CHKERRQ(ierr);
  ierr = VecLoad(_cohesion, viewer);                                    CHKERRQ(ierr);
  ierr = VecLoad(_locked, viewer);                                      CHKERRQ(ierr);
  ierr = VecLoad(_prestress, viewer);                                   CHKERRQ(ierr);
  ierr = VecLoad(_slip0, viewer);                                       CHKERRQ(ierr);
  ierr = VecLoad(_sNEff, viewer);                                       CHKERRQ(ierr);
  ierr = VecLoad(_sN, viewer);                                          CHKERRQ(ierr);

  if (_stateLaw.compare("flashHeating") == 0) {
    ierr = VecLoad(_k, viewer);                                        CHKERRQ(ierr);
    ierr = VecLoad(_c, viewer);                                        CHKERRQ(ierr);
    ierr = VecLoad(_Tw, viewer);                                        CHKERRQ(ierr);
    ierr = VecLoad(_T, viewer);                                        CHKERRQ(ierr);
    ierr = VecLoad(_Vw, viewer);                                        CHKERRQ(ierr);
  }
  ierr = VecLoad(_slip, viewer);                                        CHKERRQ(ierr);
  ierr = VecLoad(_slipVel, viewer);                                     CHKERRQ(ierr);
  ierr = VecLoad(_tauP, viewer);                                        CHKERRQ(ierr);
  ierr = VecLoad(_tauQSP, viewer);                                      CHKERRQ(ierr);
  ierr = VecLoad(_strength, viewer);                                    CHKERRQ(ierr);
  ierr = VecLoad(_psi, viewer);                                         CHKERRQ(ierr);

  ierr = VecLoad(_tau0, viewer);                                        CHKERRQ(ierr);
  ierr = VecLoad(_Phi, viewer);                                         CHKERRQ(ierr);
  ierr = VecLoad(_an, viewer);                                          CHKERRQ(ierr);
  ierr = VecLoad(_fricPen, viewer);                                     CHKERRQ(ierr);
  ierr = VecLoad(_u, viewer);                                           CHKERRQ(ierr);
  ierr = VecLoad(_uPrev, viewer);                                       CHKERRQ(ierr);
  ierr = VecLoad(_d2u, viewer);                                         CHKERRQ(ierr);
  ierr = VecLoad(_alphay, viewer);                                      CHKERRQ(ierr);

  PetscViewerDestroy(&viewer);

  #if VERBOSE > 1
     PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif
  return ierr;
}

PetscErrorCode Fault_fd::loadCheckpointSS()
{
  PetscErrorCode ierr = 0;
  #if VERBOSE > 1
    string funcName = "Fault_fd::loadCheckpointSS";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  PetscViewer viewer;

  string fileName = _outputDir + "data_context.h5";
  ierr = PetscViewerHDF5Open(PETSC_COMM_WORLD, fileName.c_str(), FILE_MODE_READ, &viewer);CHKERRQ(ierr);
  ierr = PetscViewerHDF5PushGroup(viewer, group().c_str());                    CHKERRQ(ierr);
  ierr = VecLoad(_z, viewer);                                           CHKERRQ(ierr);
  ierr = VecLoad(_a, viewer);                                           CHKERRQ(ierr);
  ierr = VecLoad(_b, viewer);                                           CHKERRQ(ierr);
  ierr = VecLoad(_Dc, viewer);                                          CHKERRQ(ierr);
  ierr = VecLoad(_cohesion, viewer);                                    CHKERRQ(ierr);
  ierr = VecLoad(_locked, viewer);                                      CHKERRQ(ierr);
  ierr = VecLoad(_prestress, viewer);                                   CHKERRQ(ierr);
  ierr = VecLoad(_slip0, viewer);                                       CHKERRQ(ierr);
  ierr = VecLoad(_sNEff, viewer);                                       CHKERRQ(ierr);
  ierr = VecLoad(_sN, viewer);                                          CHKERRQ(ierr);
  if (_stateLaw == "flashHeating") {
    ierr = VecLoad(_k, viewer);                                         CHKERRQ(ierr);
    ierr = VecLoad(_c, viewer);                                         CHKERRQ(ierr);
  }

  ierr = PetscViewerHDF5PushGroup(viewer, group("_qd").c_str());                 CHKERRQ(ierr);
  ierr = VecLoad(_mu, viewer);                                          CHKERRQ(ierr);
  ierr = VecLoad(_rho, viewer);                                         CHKERRQ(ierr);

  PetscViewerDestroy(&viewer);

  ierr = openLastSteadyState(_outputDir,viewer); CHKERRQ(ierr);
  ierr = PetscViewerHDF5PushGroup(viewer, group().c_str());                 CHKERRQ(ierr);
  ierr = VecLoad(_slip, viewer);                                      CHKERRQ(ierr);
  ierr = VecLoad(_slipVel, viewer);                                   CHKERRQ(ierr);
  ierr = VecLoad(_tauP, viewer);                                      CHKERRQ(ierr);
  ierr = VecLoad(_tauQSP, viewer);                                    CHKERRQ(ierr);
  ierr = VecLoad(_strength, viewer);                                  CHKERRQ(ierr);
  ierr = VecLoad(_psi, viewer);                                       CHKERRQ(ierr);

  if (_stateLaw.compare("flashHeating") == 0) {
    ierr = VecLoad(_T, viewer);                                       CHKERRQ(ierr);
    ierr = VecLoad(_Vw, viewer);                                      CHKERRQ(ierr);
  }

  PetscViewerDestroy(&viewer);

  #if VERBOSE > 1
     PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif
  return ierr;
}

PetscErrorCode Fault_fd::writeCheckpoint(PetscViewer& viewer)
{
  PetscErrorCode ierr = 0;
  #if VERBOSE > 1
    string funcName = "Fault_fd::writeCheckpoint";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  ierr = PetscViewerHDF5PushGroup(viewer, group("_fd").c_str());                 CHKERRQ(ierr);

  ierr = VecView(_z, viewer);                                           CHKERRQ(ierr);
  ierr = VecView(_a, viewer);                                           CHKERRQ(ierr);
  ierr = VecView(_b, viewer);                                           CHKERRQ(ierr);
  ierr = VecView(_Dc, viewer);                                          CHKERRQ(ierr);
  ierr = VecView(_cohesion, viewer);                                    CHKERRQ(ierr);
  ierr = VecView(_locked, viewer);                                      CHKERRQ(ierr);
  ierr = VecView(_prestress, viewer);                                   CHKERRQ(ierr);
  ierr = VecView(_slip0, viewer);                                       CHKERRQ(ierr);
  ierr = VecView(_sNEff, viewer);                                       CHKERRQ(ierr);
  ierr = VecView(_sN, viewer);                                          CHKERRQ(ierr);

  if (_stateLaw == "flashHeating") {
    ierr = VecView(_k, viewer);                                         CHKERRQ(ierr);
    ierr = VecView(_c, viewer);                                         CHKERRQ(ierr);
    ierr = VecView(_T, viewer);                                         CHKERRQ(ierr);
    ierr = VecView(_Tw, viewer);                                        CHKERRQ(ierr);
    ierr = VecView(_Vw, viewer);                                        CHKERRQ(ierr);
  }
  ierr = VecView(_slip, viewer);                                        CHKERRQ(ierr);
  ierr = VecView(_slipVel, viewer);                                     CHKERRQ(ierr);
  ierr = VecView(_tauP, viewer);                                        CHKERRQ(ierr);
  ierr = VecView(_tauQSP, viewer);                                      CHKERRQ(ierr);
  ierr = VecView(_strength, viewer);                                    CHKERRQ(ierr);
  ierr = VecView(_psi, viewer);                                         CHKERRQ(ierr);

  ierr = VecView(_tau0, viewer);                                        CHKERRQ(ierr);
  ierr = VecView(_Phi, viewer);                                         CHKERRQ(ierr);
  ierr = VecView(_an, viewer);                                          CHKERRQ(ierr);
  ierr = VecView(_fricPen, viewer);                                     CHKERRQ(ierr);
  ierr = VecView(_u, viewer);                                           CHKERRQ(ierr);
  ierr = VecView(_uPrev, viewer);                                       CHKERRQ(ierr);
  ierr = VecView(_d2u, viewer);                                         CHKERRQ(ierr);
  ierr = VecView(_alphay, viewer);                                      CHKERRQ(ierr);

  ierr = PetscViewerHDF5PopGroup(viewer);                               CHKERRQ(ierr);

  #if VERBOSE > 1
     PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif
  return ierr;
}


// =================== functions for struct ComputeVel_fd ====================
// to handle the computation of the implicit solvers
// ===========================================================================

// constructor
ComputeVel_fd::ComputeVel_fd(const PetscScalar* locked, const PetscInt N,const PetscScalar* Phi, const PetscScalar* an, const PetscScalar* psi, const PetscScalar* fricPen,const PetscScalar* a,const PetscScalar* sneff, const PetscScalar v0, const PetscScalar vL, const PetscScalar* Co)
: _locked(locked), _Phi(Phi),_an(an),_psi(psi),_fricPen(fricPen),_a(a),_sNEff(sneff),_Co(Co),_N(N), _v0(v0), _vL(vL)
{ }

// compute absolute value of slip velocity for fully dynamic case
PetscErrorCode ComputeVel_fd::computeVel(PetscScalar* slipVelA, const PetscScalar rootTol, PetscInt64& rootIts, const PetscInt maxNumIts)
{
  PetscErrorCode ierr = 0;
  #if VERBOSE > 1
    string funcName = "ComputeVel_qd::computeVel";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  BracketedNewton rootFinder(maxNumIts,rootTol);
  //~ Bisect rootFinder(maxNumIts,rootTol);
  PetscScalar left, right, out, temp;

  for (PetscInt Jj = 0; Jj<_N; Jj++) {
    if (_locked[Jj] > 0.5) { // if fault is locked, hold slip velocity at 0
      slipVelA[Jj] = 0.;
    }
    else if (_locked[Jj] < -0.5) { // if fault is locked, hold slip velocity at 0
      slipVelA[Jj] = _vL;
    }
    else {
      // V solves |Phi| - V = fricPen*(Co + rate-and-state strength(V)); the node stays stuck while
      // the drive |Phi| cannot overcome the cohesion (with Co = 0 this is the original problem)
      const PetscScalar PhiEff = abs(_Phi[Jj]) - _fricPen[Jj]*_Co[Jj];
      if (_Co[Jj] > 0 && PhiEff <= 0) { slipVelA[Jj] = 0.; continue; }
      left = 0.;
      right = PhiEff;
      // check bounds
      if (PetscIsNanReal(left)) {
        PetscPrintf(PETSC_COMM_WORLD,"\n\nError in ComputeVel_fd::computeVel: left bound evaluated to NaN.\n");
        assert(0);
      }
      if (PetscIsNanReal(right)) {
        PetscPrintf(PETSC_COMM_WORLD,"\n\nError in ComputeVel_fd::computeVel: right bound evaluated to NaN.\n");
        assert(0);
      }
      // correct for left-lateral fault motion
      if (left > right) {
        temp = right;
        right = left;
        left = temp;
      }

      if (abs(left-right)<1e-14) { out = left; }
      else {
        ierr = rootFinder.setBounds(left,right);CHKERRQ(ierr);
        //~ ierr = rootFinder.findRoot(this,Jj,&out);CHKERRQ(ierr);
        ierr = rootFinder.findRoot(this,Jj,abs(slipVelA[Jj]), &out);CHKERRQ(ierr);
        rootIts += rootFinder.getNumIts();
      }
      slipVelA[Jj] = out;
      // PetscPrintf(PETSC_COMM_WORLD,"%i: left = %g, right = %g, slipVel = %g\n",Jj,left,right,out);
    }
  }

  #if VERBOSE > 1
     PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  return ierr;
}


// Compute residual for equation to find slip velocity.
// This form is for root finding algorithms that don't require a Jacobian such as the bisection method.
PetscErrorCode ComputeVel_fd::getResid(const PetscInt Jj,const PetscScalar vel,PetscScalar* out)
{
  PetscErrorCode ierr = 0;
  PetscScalar strength = strength_psi(_sNEff[Jj], _psi[Jj], vel, _a[Jj] , _v0); // frictional strength
  PetscScalar stress = abs(_Phi[Jj]) - _fricPen[Jj]*_Co[Jj] - vel; // stress on fault, less the cohesion

  *out = _fricPen[Jj] * strength - stress;
  assert(!PetscIsNanReal(*out));
  assert(!PetscIsInfReal(*out));
  return ierr;
}


// compute residual for equation to find slip velocity
// for methods that require a Jacobian, such as bracketed Newton
PetscErrorCode ComputeVel_fd::getResid(const PetscInt Jj,const PetscScalar vel,PetscScalar* out, PetscScalar *J)
{
  PetscErrorCode ierr = 0;
  PetscScalar constraints = strength_psi(_sNEff[Jj], _psi[Jj], vel, _a[Jj] , _v0); // frictional strength

  constraints = _fricPen[Jj] * constraints;
  PetscScalar Phi_temp = _Phi[Jj];
  if (Phi_temp < 0){
    Phi_temp = -Phi_temp;
  }

  PetscScalar stress = Phi_temp - _fricPen[Jj]*_Co[Jj] - vel; // stress on fault, less the cohesion

  *out = constraints - stress;
  PetscScalar A = _a[Jj] * _sNEff[Jj];
  PetscScalar B = expPsiA(_psi[Jj],_a[Jj]) / (2. * _v0);

  *J = 1 + _fricPen[Jj] * A * B / sqrt(1. + B * B * vel * vel);

  assert(!PetscIsNanReal(*out));
  assert(!PetscIsInfReal(*out));
  return ierr;
}

// ================================================

// struct for aging law for fully dynamic case
ComputeAging_fd::ComputeAging_fd(const PetscInt N,const PetscScalar* Dc, const PetscScalar* b, PetscScalar* psiNext, const PetscScalar* psi, const PetscScalar* psiPrev, const PetscScalar* slipVel, const PetscScalar v0, const PetscScalar deltaT, const PetscScalar f0)
: _Dc(Dc),_b(b),_slipVel(slipVel),_psi(psi),_psiPrev(psiPrev),_psiNext(psiNext),
 _N(N), _v0(v0), _deltaT(deltaT), _f0(f0)
{ }


// perform root finding once contextal variables have been set
PetscErrorCode ComputeAging_fd::computeLaw(const PetscScalar rootTol, PetscInt64& rootIts, const PetscInt maxNumIts)
{
  PetscErrorCode ierr = 0;
  #if VERBOSE > 1
    string funcName = "ComputeVel_qd::computeVel";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  // RegulaFalsi rootFinder(maxNumIts,rootTol);
  BracketedNewton rootFinder(maxNumIts,rootTol);
  //~ Bisect rootFinder(maxNumIts,rootTol);

  PetscScalar left, right, temp;
  for (PetscInt Jj = 0; Jj<_N; Jj++) {
    left = -2.;
    right = 2.;
    //~ left = 0.;
    //~ right = 2*_psi[Jj];

    // check bounds
    if (PetscIsNanReal(left)) {
      PetscPrintf(PETSC_COMM_WORLD,"\n\nError in ComputeVel_qd::computeVel: left bound evaluated to NaN.\n");
      assert(0);
    }
    if (PetscIsNanReal(right)) {
      PetscPrintf(PETSC_COMM_WORLD,"\n\nError in ComputeVel_qd::computeVel: right bound evaluated to NaN.\n");
      assert(0);
    }
    // correct for left-lateral fault motion
    if (left > right) {
      temp = right;
      right = left;
      left = temp;
    }

    if (abs(left-right)<1e-14) {
      _psiNext[Jj] = left;
    }
    else {
      ierr = rootFinder.setBounds(left,right);CHKERRQ(ierr);
      ierr = rootFinder.findRoot(this,Jj,_psi[Jj],&_psiNext[Jj]);CHKERRQ(ierr);
      //~ ierr = rootFinder.findRoot(this,Jj,&_psiNext[Jj]);CHKERRQ(ierr);
      rootIts += rootFinder.getNumIts();
    }
  }

  #if VERBOSE > 1
     PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  return ierr;
}


// Compute residual for equation to find slip velocity.
// This form is for root finding algorithms that don't require a Jacobian such as the bisection method.
PetscErrorCode ComputeAging_fd::getResid(const PetscInt Jj,const PetscScalar state,PetscScalar* out)
{
  PetscErrorCode ierr = 0;

  PetscScalar G = agingLaw_psi((_psiPrev[Jj] + state)/2.0, _slipVel[Jj], _b[Jj], _f0, _v0, _Dc[Jj]);
  PetscScalar temp = state - _psiPrev[Jj];
  *out = -2 * _deltaT * G + temp;
  assert(!PetscIsNanReal(*out));
  assert(!PetscIsInfReal(*out));
  return ierr;
}


// this form if for algorithms that require a Jacobian, such as bracketed Newton
PetscErrorCode ComputeAging_fd::getResid(const PetscInt Jj,const PetscScalar state,PetscScalar* out, PetscScalar *J)
{
  PetscErrorCode ierr = 0;

  PetscScalar G = agingLaw_psi((_psiPrev[Jj] + state)/2.0, _slipVel[Jj], _b[Jj], _f0, _v0, _Dc[Jj]);
  PetscScalar temp = state - _psiPrev[Jj];
  *out = -2 * _deltaT * G + temp;

  *J = 1 + _deltaT * _v0 / _Dc[Jj] * exp((_f0 - (_psiPrev[Jj] + state)/2.)/_b[Jj]);

  assert(!PetscIsNanReal(*out));
  assert(!PetscIsInfReal(*out));

  return ierr;
}

// ================================================
// computes slip law for fully dynamic problem

// constructor
ComputeSlipLaw_fd::ComputeSlipLaw_fd(const PetscInt N,const PetscScalar* Dc, const PetscScalar* a,const PetscScalar* b, PetscScalar* psiNext, const PetscScalar* psi, const PetscScalar* psiPrev,const PetscScalar* slipVel, const PetscScalar v0, const PetscScalar deltaT, const PetscScalar f0)
: _Dc(Dc),_a(a),_b(b),_slipVel(slipVel),_psi(psi),_psiPrev(psiPrev),_psiNext(psiNext), _N(N), _v0(v0), _deltaT(deltaT), _f0(f0)
{ }


// perform root-finding
PetscErrorCode ComputeSlipLaw_fd::computeLaw(const PetscScalar rootTol, PetscInt64& rootIts, const PetscInt maxNumIts)
{
  PetscErrorCode ierr = 0;

  #if VERBOSE > 1
    string funcName = "ComputeVel_qd::computeVel";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  // RegulaFalsi rootFinder(maxNumIts,rootTol);
  BracketedNewton rootFinder(maxNumIts,rootTol);
  // Bisect rootFinder(maxNumIts,rootTol);
  PetscScalar left, right, temp;
  for (PetscInt Jj = 0; Jj<_N; Jj++) {
    left = -2.;
    right = 2.;
    //~ left = 0.;
    //~ right = 2*_psi[Jj];

    // check bounds
    if (PetscIsNanReal(left)) {
      PetscPrintf(PETSC_COMM_WORLD,"\n\nError in ComputeVel_qd::computeVel: left bound evaluated to NaN.\n");
      assert(0);
    }
    if (PetscIsNanReal(right)) {
      PetscPrintf(PETSC_COMM_WORLD,"\n\nError in ComputeVel_qd::computeVel: right bound evaluated to NaN.\n");
      assert(0);
    }
    // correct for left-lateral fault motion
    if (left > right) {
      temp = right;
      right = left;
      left = temp;
    }

    if (abs(left-right)<1e-14) {
      _psiNext[Jj] = left;
    }
    else {
      ierr = rootFinder.setBounds(left,right);CHKERRQ(ierr);
      ierr = rootFinder.findRoot(this,Jj,_psi[Jj],&_psiNext[Jj]);CHKERRQ(ierr);
      // ierr = rootFinder.findRoot(this,Jj,&out);CHKERRQ(ierr);
      rootIts += rootFinder.getNumIts();
    }
  }

  #if VERBOSE > 1
     PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  return ierr;
}


// Compute residual for equation to find slip velocity.
// This form is for root finding algorithms that don't require a Jacobian such as the bisection method.
PetscErrorCode ComputeSlipLaw_fd::getResid(const PetscInt Jj,const PetscScalar state,PetscScalar* out)
{
  PetscErrorCode ierr = 0;

  PetscScalar G = slipLaw_psi((_psiPrev[Jj] + state)/2.0, _slipVel[Jj], _a[Jj], _b[Jj], _f0, _v0, _Dc[Jj]);
  PetscScalar temp = state - _psiPrev[Jj];
  *out = -2 * _deltaT * G + temp;

  assert(!PetscIsNanReal(*out));
  assert(!PetscIsInfReal(*out));
  return ierr;
}


// this is for algorithms that require a Jacobian, such as bracketed Newton
PetscErrorCode ComputeSlipLaw_fd::getResid(const PetscInt Jj,const PetscScalar state,PetscScalar* out, PetscScalar *J)
{
  PetscErrorCode ierr = 0;

  PetscScalar G = slipLaw_psi((_psiPrev[Jj] + state)/2.0, _slipVel[Jj], _a[Jj], _b[Jj], _f0, _v0, _Dc[Jj]);
  PetscScalar temp = state - _psiPrev[Jj];
  *out = -2 * _deltaT * G + temp;

  PetscScalar A = abs(_slipVel[Jj]) / 2. / _v0 * exp((_psiPrev[Jj] + state) / 2.0 / _a[Jj]);
  *J = 1 + _deltaT * abs(_slipVel[Jj]) / _Dc[Jj] * A / sqrt(1 + A * A);

  assert(!PetscIsNanReal(*out));
  assert(!PetscIsInfReal(*out));

  return ierr;
}

// ================================================
// struct to compute flash heating

// constructor
ComputeFlashHeating_fd::ComputeFlashHeating_fd(const PetscInt N,const PetscScalar* Dc, const PetscScalar* a, const PetscScalar* b, PetscScalar* psiNext, const PetscScalar* psi, const PetscScalar* psiPrev, const PetscScalar* slipVel, const PetscScalar* Vw,const PetscScalar v0, const PetscScalar deltaT,const PetscScalar f0, const PetscScalar fw)
: _Dc(Dc),_a(a),_b(b),_slipVel(slipVel),
  _Vw(Vw),_psi(psi),_psiPrev(psiPrev),_psiNext(psiNext),
  _N(N), _v0(v0), _deltaT(deltaT), _f0(f0), _fw(fw)
{ }


// find roots
PetscErrorCode ComputeFlashHeating_fd::computeLaw(const PetscScalar rootTol, PetscInt64& rootIts, const PetscInt maxNumIts)
{
  PetscErrorCode ierr = 0;
  #if VERBOSE > 1
    string funcName = "ComputeVel_qd::computeVel";
    PetscPrintf(PETSC_COMM_WORLD,"Starting %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  // RegulaFalsi rootFinder(maxNumIts,rootTol);
  BracketedNewton rootFinder(maxNumIts,rootTol);
  // Bisect rootFinder(maxNumIts,rootTol);
  PetscScalar left, right, temp;
  for (PetscInt Jj = 0; Jj<_N; Jj++) {
    left = -2.;
    right = 2.;
    //~ left = 0.;
    //~ right = 2*_psi[Jj];

    // check bounds
    if (PetscIsNanReal(left)) {
      PetscPrintf(PETSC_COMM_WORLD,"\n\nError in ComputeVel_qd::computeVel: left bound evaluated to NaN.\n");
      assert(0);
    }
    if (PetscIsNanReal(right)) {
      PetscPrintf(PETSC_COMM_WORLD,"\n\nError in ComputeVel_qd::computeVel: right bound evaluated to NaN.\n");
      assert(0);
    }
    // correct for left-lateral fault motion
    if (left > right) {
      temp = right;
      right = left;
      left = temp;
    }

    if (abs(left-right)<1e-14) {
      _psiNext[Jj] = left;
    }
    else {
      ierr = rootFinder.setBounds(left,right);CHKERRQ(ierr);
      ierr = rootFinder.findRoot(this,Jj,_psi[Jj],&_psiNext[Jj]);CHKERRQ(ierr);
      // ierr = rootFinder.findRoot(this,Jj,&out);CHKERRQ(ierr);
      rootIts += rootFinder.getNumIts();
    }
  }

  #if VERBOSE > 1
     PetscPrintf(PETSC_COMM_WORLD,"Ending %s in %s\n",funcName.c_str(),FILENAME);
  #endif

  return ierr;
}


// Compute residual for equation to find slip velocity.
// This form is for root finding algorithms that don't require a Jacobian such as the bisection method.
PetscErrorCode ComputeFlashHeating_fd::getResid(const PetscInt Jj, const PetscScalar state, PetscScalar* out)
{
  PetscErrorCode ierr = 0;

  PetscScalar G = flashHeating_psi((_psiPrev[Jj] + state)/2.0, _slipVel[Jj], _Vw[Jj], _fw, _Dc[Jj], _a[Jj], _b[Jj], _f0, _v0);
  PetscScalar temp = state - _psiPrev[Jj];
  *out = -2 * _deltaT * G + temp;

  assert(!PetscIsNanReal(*out));
  assert(!PetscIsInfReal(*out));
  return ierr;
}


// for methods that require a Jacobian, such as bracketed Newton.
PetscErrorCode ComputeFlashHeating_fd::getResid(const PetscInt Jj,const PetscScalar state,PetscScalar* out, PetscScalar *J)
{
  PetscErrorCode ierr = 0;

  PetscScalar G = flashHeating_psi((_psiPrev[Jj] + state)/2.0, _slipVel[Jj], _Vw[Jj], _fw, _Dc[Jj], _a[Jj], _b[Jj], _f0, _v0);
  PetscScalar temp = state - _psiPrev[Jj];
  *out = -2 * _deltaT * G + temp;

  PetscScalar A = abs(_slipVel[Jj]) / 2. / _v0 * exp((_psiPrev[Jj] + state) / 2.0 / _a[Jj]);
  *J = 1 + _deltaT * abs(_slipVel[Jj]) / _Dc[Jj] * A / sqrt(1 + A * A);

  assert(!PetscIsNanReal(*out));
  assert(!PetscIsInfReal(*out));

  return ierr;
}


// common rate-and-state functions

// state evolution law: aging law, state variable: psi
PetscScalar agingLaw_psi(const PetscScalar& psi, const PetscScalar& slipVel, const PetscScalar& b, const PetscScalar& f0, const PetscScalar& v0, const PetscScalar& Dc)
{
  PetscScalar A = exp( (double) (f0-psi)/b );
  PetscScalar dstate = 0.;
  if ( !PetscIsInfReal(A) && b>1e-3 ) {
    dstate = (PetscScalar) (b*v0/Dc)*( A - fabs(slipVel)/v0 ); // slip in either direction wears the contacts
  }
  assert(!PetscIsNanReal(dstate));
  assert(!PetscIsInfReal(dstate));
  return dstate;
}


// applies the aging law to a Vec
PetscErrorCode agingLaw_psi_Vec(Vec& dstate, const Vec& psi, const Vec& slipVel, const Vec& a, const Vec& b, const PetscScalar& f0, const PetscScalar& v0, const Vec& Dc)
{
  PetscErrorCode ierr = 0;

  PetscScalar *dstateA;
  const PetscScalar *psiA,*slipVelA,*aA,*bA,*DcA;
  VecGetArray(dstate,&dstateA);
  VecGetArrayRead(psi,&psiA);
  VecGetArrayRead(slipVel,&slipVelA);
  VecGetArrayRead(a,&aA);
  VecGetArrayRead(b,&bA);
  VecGetArrayRead(Dc,&DcA);
  PetscInt Jj = 0; // local array index
  PetscInt Istart, Iend;
  ierr = VecGetOwnershipRange(psi,&Istart,&Iend); // local portion of global Vec index
  for (PetscInt Ii=Istart;Ii<Iend;Ii++) {
    dstateA[Jj] = agingLaw_psi(psiA[Jj], slipVelA[Jj], bA[Jj], f0, v0, DcA[Jj]);
    if ( PetscIsNanReal(dstateA[Jj]) || PetscIsInfReal(dstateA[Jj]) ) {
      PetscPrintf(PETSC_COMM_WORLD,"[%i]: dpsi = %g, psi = %g, slipVel = %g, a = %g, b = %g, f0 = %g, v0 = %g, Dc = %g\n",
      Jj,dstateA[Jj], psiA[Jj], slipVelA[Jj], aA[Jj], bA[Jj], f0, v0, DcA[Jj]);
      assert(!PetscIsNanReal(dstateA[Jj]));
      assert(!PetscIsInfReal(dstateA[Jj]));
    }
    Jj++;
  }
  VecRestoreArray(dstate,&dstateA);
  VecRestoreArrayRead(psi,&psiA);
  VecRestoreArrayRead(slipVel,&slipVelA);
  VecRestoreArrayRead(a,&aA);
  VecRestoreArrayRead(b,&bA);
  VecRestoreArrayRead(Dc,&DcA);

  return ierr;
}


// state evolution law: aging law, state variable: theta
PetscScalar agingLaw_theta(const PetscScalar& theta, const PetscScalar& slipVel, const PetscScalar& Dc)
{
  PetscScalar dstate = 1. - theta*abs(slipVel)/Dc;

  assert(!PetscIsNanReal(dstate));
  assert(!PetscIsInfReal(dstate));
  return dstate;
}


// applies the aging law to a Vec
PetscErrorCode agingLaw_theta_Vec(Vec& dstate, const Vec& theta, const Vec& slipVel, const Vec& Dc)
{
  PetscErrorCode ierr = 0;

  PetscScalar *dstateA;
  const PetscScalar *thetaA,*slipVelA,*DcA;
  VecGetArray(dstate,&dstateA);
  VecGetArrayRead(theta,&thetaA);
  VecGetArrayRead(slipVel,&slipVelA);
  VecGetArrayRead(Dc,&DcA);
  PetscInt Jj = 0; // local array index
  PetscInt Istart, Iend;
  ierr = VecGetOwnershipRange(theta,&Istart,&Iend); // local portion of global Vec index
  for (PetscInt Ii=Istart;Ii<Iend;Ii++) {
    dstateA[Jj] = agingLaw_theta(thetaA[Jj], slipVelA[Jj], DcA[Jj]);
    Jj++;
  }
  VecRestoreArray(dstate,&dstateA);
  VecRestoreArrayRead(theta,&thetaA);
  VecRestoreArrayRead(slipVel,&slipVelA);
  VecRestoreArrayRead(Dc,&DcA);

  return ierr;
}

// Friction of steady sliding at V > 0, regularized like the friction law itself: psi_ss = f0 - b ln(V/v0) put into it. The
// logarithmic form f0 + (a-b) ln(V/v0), its limit for all but tiny values, turns negative where a - b is large and V small
// (below 31 km with ex2's profile): friction never is, so the state fell for ever and the fault lost its strength.
static PetscScalar steadyFriction(const PetscScalar absV, const PetscScalar a, const PetscScalar b, const PetscScalar f0, const PetscScalar v0)
{
  return a*asinh( (absV/2./v0)*expPsiA(f0 - b*log(absV/v0),a) );
}


// state evolution law: slip law, state variable: psi
PetscScalar slipLaw_psi(const PetscScalar& psi, const PetscScalar& slipVel, const PetscScalar& a, const PetscScalar& b, const PetscScalar& f0, const PetscScalar& v0, const PetscScalar& Dc)
{
  if (slipVel == 0) { return 0.0; }

  PetscScalar absV = abs(slipVel);
  PetscScalar fss = steadyFriction(absV,a,b,f0,v0);
  //~ PetscScalar fss =(a-b)*asinh( (double) absV/v0/2.0 * exp(f0/(a-b)));  // regularized

  //~ PetscScalar f = psi + a*log(absV/v0); // not regularized
  PetscScalar f = a*asinh( (double) (absV/2./v0)*exp(psi/a) ); // regularized

  PetscScalar dstate = -absV/Dc * (f - fss);

  assert(!PetscIsNanReal(dstate));
  assert(!PetscIsInfReal(dstate));
  return dstate;
}


// applies the state law to a Vec
PetscErrorCode slipLaw_psi_Vec(Vec& dstate, const Vec& psi, const Vec& slipVel,const Vec& a, const Vec& b, const PetscScalar& f0, const PetscScalar& v0, const Vec& Dc)
{
  PetscErrorCode ierr = 0;

  PetscScalar *dstateA;
  const PetscScalar *psiA,*slipVelA,*aA,*bA,*DcA;
  VecGetArray(dstate,&dstateA);
  VecGetArrayRead(psi,&psiA);
  VecGetArrayRead(slipVel,&slipVelA);
  VecGetArrayRead(a,&aA);
  VecGetArrayRead(b,&bA);
  VecGetArrayRead(Dc,&DcA);
  PetscInt Jj = 0; // local array index
  PetscInt Istart, Iend;
  ierr = VecGetOwnershipRange(psi,&Istart,&Iend); // local portion of global Vec index
  for (PetscInt Ii=Istart;Ii<Iend;Ii++) {
    dstateA[Jj] = slipLaw_psi(psiA[Jj], slipVelA[Jj], aA[Jj], bA[Jj], f0, v0, DcA[Jj]);
    Jj++;
  }
  VecRestoreArray(dstate,&dstateA);
  VecRestoreArrayRead(psi,&psiA);
  VecRestoreArrayRead(slipVel,&slipVelA);
  VecRestoreArrayRead(a,&aA);
  VecRestoreArrayRead(b,&bA);
  VecRestoreArrayRead(Dc,&DcA);

  return ierr;
}


// state evolution law: slip law, state variable: theta
PetscScalar slipLaw_theta(const PetscScalar& state, const PetscScalar& slipVel, const PetscScalar& Dc)
{
  PetscScalar A = state*slipVel/Dc;
  PetscScalar dstate = 0.;
  if (A != 0.) { dstate = -A*log(A); }

  assert(!PetscIsNanReal(dstate));
  assert(!PetscIsInfReal(dstate));
  return dstate;
}

// applies the slip law to a Vec
PetscErrorCode slipLaw_theta_Vec(Vec& dstate, const Vec& theta, const Vec& slipVel, const Vec& Dc)
{
  PetscErrorCode ierr = 0;

  PetscScalar *dstateA;
  const PetscScalar *thetaA,*slipVelA,*DcA;
  VecGetArray(dstate,&dstateA);
  VecGetArrayRead(theta,&thetaA);
  VecGetArrayRead(slipVel,&slipVelA);
  VecGetArrayRead(Dc,&DcA);
  PetscInt Jj = 0; // local array index
  PetscInt Istart, Iend;
  ierr = VecGetOwnershipRange(theta,&Istart,&Iend); // local portion of global Vec index
  for (PetscInt Ii=Istart;Ii<Iend;Ii++) {
    dstateA[Jj] = slipLaw_theta(thetaA[Jj], slipVelA[Jj], DcA[Jj]);
    Jj++;
  }
  VecRestoreArray(dstate,&dstateA);
  VecRestoreArrayRead(theta,&thetaA);
  VecRestoreArrayRead(slipVel,&slipVelA);
  VecRestoreArrayRead(Dc,&DcA);

  return ierr;
}


// flash heating: compute Vw
PetscScalar flashHeating_Vw(const PetscScalar& T, const PetscScalar& rho, const PetscScalar& c, const PetscScalar& k, const PetscScalar& D, const PetscScalar& Tw, const PetscScalar& tau_c)
{
  PetscScalar rc = rho * c;
  PetscScalar ath = k/rc;
  PetscScalar Vw = (M_PI*ath/D) * pow(rc*(Tw-T)/tau_c,2.);
  return Vw;
}

// flash heating state evolution law
PetscScalar flashHeating_psi(const PetscScalar& psi, const PetscScalar& slipVel, const PetscScalar& Vw, const PetscScalar& fw, const PetscScalar& Dc,const PetscScalar& a,const PetscScalar& b, const PetscScalar& f0, const PetscScalar& v0)
{
  // the rate -|V|/Dc*(f - fss) tends to 0 as V -> 0, but log(|V|/v0) below is -inf at V = 0
  // (locked fault nodes have V = 0 exactly)
  if (slipVel == 0) { return 0.0; }

  PetscScalar absV = abs(slipVel);

  // compute fss
  PetscScalar fLV = steadyFriction(absV,a,b,f0,v0);
  //~ PetscScalar fLV =(a-b)*asinh( (double) absV/v0/2.0 * exp(f0/(a-b)));  // regularized
  PetscScalar fss = fLV;

  // compute f
  if (absV > Vw) {
    fss = fw + (fLV - fw)*(Vw/absV);
  }

  //~ PetscScalar f = psi + a*log(absV/v0); // not regularized
  PetscScalar f = a*asinh( (double) (absV/2./v0)*exp(psi/a) ); // regularized

  PetscScalar dpsi = -absV/Dc *(f - fss);

  assert(!PetscIsNanReal(dpsi));
  assert(!PetscIsInfReal(dpsi));
  return dpsi;
}


// applies the flash heating state law to a Vec
PetscErrorCode flashHeating_psi_Vec(Vec &dpsi,const Vec& psi, const Vec& slipVel, const Vec& T, const Vec& rho, const Vec& c, const Vec& k, Vec& Vw, const PetscScalar& D, const Vec& Tw, const PetscScalar& tau_c, const PetscScalar& fw, const Vec& Dc,const Vec& a,const Vec& b, const PetscScalar& f0, const PetscScalar& v0, const string _VwType)
{
  PetscErrorCode ierr = 0;

  PetscScalar *dpsiA,*VwA;
  const PetscScalar *psiA,*slipVelA,*DcA,*TA,*TwA,*rhoA,*cA,*kA,*aA,*bA;
  VecGetArray(dpsi,&dpsiA);
  VecGetArray(Vw,&VwA);
  VecGetArrayRead(psi,&psiA);
  VecGetArrayRead(slipVel,&slipVelA);
  VecGetArrayRead(T,&TA);
  VecGetArrayRead(rho,&rhoA);
  VecGetArrayRead(c,&cA);
  VecGetArrayRead(k,&kA);
  VecGetArrayRead(Tw,&TwA);
  VecGetArrayRead(Dc,&DcA);
  VecGetArrayRead(a,&aA);
  VecGetArrayRead(b,&bA);

  PetscInt Jj = 0; // local array index
  PetscInt Istart, Iend;
  ierr = VecGetOwnershipRange(psi,&Istart,&Iend); // local portion of global Vec index

  if (_VwType.compare("constant") == 0) {
    for (PetscInt Ii = Istart; Ii < Iend; Ii++) {
      dpsiA[Jj] = flashHeating_psi(psiA[Jj],slipVelA[Jj],VwA[Jj],fw,DcA[Jj],aA[Jj],bA[Jj],f0,v0);
      Jj++;
    }
  }
  else if (_VwType.compare("function_of_Tw") == 0) {
    for (PetscInt Ii = Istart; Ii < Iend; Ii++) {
      VwA[Jj] = flashHeating_Vw(TA[Jj], rhoA[Jj],cA[Jj],kA[Jj],D, TwA[Jj], tau_c);
      dpsiA[Jj] = flashHeating_psi(psiA[Jj],slipVelA[Jj],VwA[Jj],fw,DcA[Jj],aA[Jj],bA[Jj],f0,v0);
      Jj++;
    }
  }
  else {
    PetscPrintf(PETSC_COMM_WORLD,"_VwType not understood!\n");
    assert(0);
  }

  VecRestoreArray(dpsi,&dpsiA);
  VecRestoreArray(Vw,&VwA);
  VecRestoreArrayRead(psi,&psiA);
  VecRestoreArrayRead(slipVel,&slipVelA);
  VecRestoreArrayRead(T,&TA);
  VecRestoreArrayRead(rho,&rhoA);
  VecRestoreArrayRead(c,&cA);
  VecRestoreArrayRead(k,&kA);
  VecRestoreArrayRead(Tw,&TwA);
  VecRestoreArrayRead(Dc,&DcA);
  VecRestoreArrayRead(a,&aA);
  VecRestoreArrayRead(b,&bA);

  return ierr;
}


// exp(psi/a), bounded: a trial stage of the time integrator may ask for the friction of a state far outside
// any physical range (psi/a > 709 overflows). Bounded, it gives a finite, very strong fault, so the stage has a large
// error and the step is repeated with a smaller one, instead of an infinite strength that stops the run.
PetscScalar expPsiA(const PetscScalar& psi, const PetscScalar& a) { return exp(PetscMin(psi/a,600.0)); }


// frictional strength, regularized form, for state variable psi
PetscScalar strength_psi(const PetscScalar& sN, const PetscScalar& psi, const PetscScalar& slipVel, const PetscScalar& a, const PetscScalar& v0)
{
  PetscScalar strength = (PetscScalar) a*sN*asinh( (double) (0.5*slipVel/v0)*expPsiA(psi,a) );
  return strength;
}


// computes frictional strength by appying strength_psi to a vector
PetscErrorCode strength_psi_Vec(Vec& strength, const Vec& psi, const Vec& slipVel, const Vec& a,  const Vec& sN, const PetscScalar& v0)
{
  PetscErrorCode ierr = 0;

  PetscScalar *strengthA;
  const PetscScalar *psiA,*slipVelA,*aA,*sNA;
  VecGetArray(strength,&strengthA);
  VecGetArrayRead(psi,&psiA);
  VecGetArrayRead(slipVel,&slipVelA);
  VecGetArrayRead(a,&aA);
  VecGetArrayRead(sN,&sNA);

  PetscInt Jj = 0; // local array index
  PetscInt Istart, Iend;
  ierr = VecGetOwnershipRange(strength,&Istart,&Iend); // local portion of global Vec index

  for (PetscInt Ii = Istart; Ii < Iend; Ii++) {
    strengthA[Jj] = strength_psi( sNA[Jj], psiA[Jj], slipVelA[Jj], aA[Jj], v0);
    Jj++;
  }

  VecRestoreArray(strength,&strengthA);
  VecRestoreArrayRead(psi,&psiA);
  VecRestoreArrayRead(slipVel,&slipVelA);
  VecRestoreArrayRead(a,&aA);
  VecRestoreArrayRead(sN,&sNA);

  return ierr;
}
