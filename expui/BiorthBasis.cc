#include <algorithm>

#include "quickdigest5.hpp"	// for md5 hashing of Python modules
#include "YamlCheck.H"		// for YAML configuration checking
#include "EXPException.H"
#include "BiorthBasis.H"
#include "DiskModels.H"
#include "exputils.H"
#include "gaussQ.H"

#ifdef HAVE_FE_ENABLE
#include <cfenv>
#endif

// Suppress HDF5 diagonostic messages from base layer when using
// HighFive.  This should be enabled unless one is debugging.
// #define HDF5_QUIET

namespace BasisClasses
{
  const std::set<std::string>
  Spherical::valid_keys = {
    "rmapping",
    "cmap",
    "Lmax",
    "dof",
    "npca",
    "npca0",
    "pcavar",
    "pcadiag",
    "pcavtk",
    "pcaeof",
    "subsamp",
    "snr",
    "samplesz",
    "vtkfreq",
    "tksmooth",
    "tkcum",
    "tk_type",
    "nmax",
    "scale",
    "rmin",
    "rmax",
    "numr",
    "nums",
    "N1",
    "N2",
    "NO_L0",
    "NO_L1",
    "EVEN_L",
    "EVEN_M",
    "M0_ONLY",
    "NOISE",
    "noiseN",
    "noise_model_file",
    "seedN",
    "ssfrac",
    "playback",
    "coefCompute",
    "coefMaster",
    "diverge",
    "dfac",
    "dtime",
    "logr",
    "plummer",
    "self_consistent",
    "cachename",
    "modelname",
    "pyname",
    "rnum",
    "nint",
    "totalCovar",
    "fullCovar"
  };

  std::vector<std::string> BiorthBasis::getFieldLabels(const Coord ctype)
  {
    // Field labels (force field labels added below)
    //
    std::vector<std::string> labels =
      {"dens m=0", "dens m>0", "dens",
       "potl m=0", "potl m>0", "potl"};

    if (ctype == Coord::Cylindrical) {
      labels.push_back("rad force");
      labels.push_back("ver force");
      labels.push_back("azi force");
      if (midplane) labels.push_back("midplane");
    } else if (ctype == Coord::Cartesian) {
      labels.push_back("x force");
      labels.push_back("y force");
      labels.push_back("z force");
    } else if (ctype == Coord::None) {
      // No forces
    } else {
      labels.push_back("rad force");
      labels.push_back("mer force");
      labels.push_back("azi force");
    }

    return labels;
  }

  std::shared_ptr<BiorthBasis> BiorthBasis::factory_string(const std::string& conf)
  {
    YAML::Node node;
    
    try {
      // Read the YAML from a string
      //
      node = YAML::Load(conf);
    }
    catch (const std::runtime_error& error) {
      std::cout << "BiorthBasis::factory constructor: found a problem in the YAML config"
		<< std::endl;
      throw;
    }

    // Complete the initialization
    //
    return factory_initialize(node);
  }

  std::shared_ptr<BiorthBasis> BiorthBasis::factory(const YAML::Node& conf)
  {
    return factory_initialize(conf);
  }

  std::shared_ptr<BiorthBasis> BiorthBasis::factory_initialize(const YAML::Node& conf)
  {
    std::shared_ptr<BiorthBasis> basis;
    std::string name;
    
    // Load parameters from YAML configuration node
    try {
      name = conf["id"].as<std::string>();
    } 
    catch (YAML::Exception & error) {
      if (myid==0) std::cout << "Error parsing force id in BiorthBasis::factory"
			     << std::string(60, '-') << std::endl
			     << conf                 << std::endl
			     << std::string(60, '-') << std::endl;
      
      throw std::runtime_error("BiorthBasis::factory: error parsing YAML");
    }
    
    try {
      if ( !name.compare("sphereSL") ) {
	basis = std::make_shared<SphericalSL>(conf);
      }
      else if ( !name.compare("bessel") ) {
	basis = std::make_shared<Bessel>(conf);
      }
      else if ( !name.compare("cylinder") ) {
	basis = std::make_shared<Cylindrical>(conf);
      }
      else if ( !name.compare("flatdisk") ) {
	basis = std::make_shared<FlatDisk>(conf);
      }
      else if ( !name.compare("CBDisk") ) {
	basis = std::make_shared<CBDisk>(conf);
      }
      else if ( !name.compare("slabSL") ) {
	basis = std::make_shared<Slab>(conf);
      }
      else if ( !name.compare("cube") ) {
	basis = std::make_shared<Cube>(conf);
      }
      else {
	std::string msg("I don't know about the basis named: ");
	msg += name;
	msg += ". Known types are currently 'sphereSL', 'bessel', 'cylinder', 'flatdisk', 'CBDisk', 'slabSL', and 'cube'";
	throw std::runtime_error(msg);
      }
    }
    catch (std::exception& e) {
      std::cout << "Error in BiorthBasis::factory constructor: " << e.what() << std::endl;
      throw;			// Rethrow the exception?
    }
    
    return basis;
  }


  Spherical::Spherical(const YAML::Node& CONF, const std::string& forceID) :
    BiorthBasis(CONF, forceID)
  {
    initialize();
  }

  Spherical::Spherical(const std::string& confstr, const std::string& forceID) :
    BiorthBasis(confstr, forceID)
  {
    initialize();
  }

  SphericalSL::SphericalSL(const YAML::Node& CONF) : Spherical(CONF, "sphereSL")
  {
    initialize();
  }

  SphericalSL::SphericalSL(const std::string& confstr) : Spherical(confstr, "sphereSL")
  {
    initialize();
  }

  Bessel::Bessel(const YAML::Node& CONF) :  Spherical(CONF, "Bessel")
  {
    initialize();
  }

  Bessel::Bessel(const std::string& confstr) : Spherical(confstr, "Bessel")
  {
    initialize();
  }

  void Spherical::initialize()
  {
    // Identifier
    //
    BasisID = "Spherical";

    // Assign some defaults
    //
    cmap       = 1;
    lmax       = 6;
    nmax       = 18;
    
    // Check for unmatched keys
    //
    auto unmatched = YamlCheck(conf, valid_keys);
    if (unmatched.size())
      throw YamlConfigError("Basis::Basis::Spherical", "parameter", unmatched, __FILE__, __LINE__);
    
    try {
      if (conf["cmap"])      cmap       = conf["cmap"].as<int>();
      if (conf["Lmax"])      lmax       = conf["Lmax"].as<int>();
      if (conf["nmax"])      nmax       = conf["nmax"].as<int>();
      
      if (conf["rmapping"]) 
	rmap = conf["rmapping"].as<double>();
      else
	rmap = 1.0;
      
      if (conf["scale"]) 
	scale = conf["scale"].as<double>();
      else
	scale = 1.0;
      
      if (conf["rmin"]) 
	rmin = conf["rmin"].as<double>();
      else
	rmin = 0.0;
      
      if (conf["rmax"]) 
	rmax = conf["rmax"].as<double>();
      else
	rmax = std::numeric_limits<double>::max();
      
      if (conf["numr"])
	numr = conf["numr"].as<int>();
      else
	numr = 800;
      
      N1 = 0;
      N2 = std::numeric_limits<int>::max();
      NO_L0 = NO_L1 = EVEN_L = EVEN_M = M0_only = false;
      
      if (conf["N1"]   )     N1        = conf["N1"].as<bool>();
      if (conf["N2"]   )     N2        = conf["N2"].as<bool>();
      if (conf["NO_L0"])     NO_L0     = conf["NO_L0"].as<bool>();
      if (conf["NO_L1"])     NO_L1     = conf["NO_L1"].as<bool>();
      if (conf["EVEN_L"])    EVEN_L    = conf["EVEN_L"].as<bool>();
      if (conf["EVEN_M"])    EVEN_M    = conf["EVEN_M"].as<bool>();
      if (conf["M0_ONLY"])   M0_only   = conf["M0_ONLY"].as<bool>();
      if (conf["pcavar"])    pcavar    = conf["pcavar"].as<bool>();
      if (conf["subsamp"])   sampT     = conf["subsamp"].as<int>();
      if (conf["samplesz"])  sampT     = conf["samplesz"].as<int>();

      sampT = std::max(1, sampT); // Sanity

      // Deprecation warning
      if (conf["subsamp"]) {
	if (myid==0)
	  std::cout << "---- Spherical: parameter 'subsamp' is deprecated. "
		    << "It works, but will be removed in version >= 7.11. "
		    << "Please use 'samplesz' instead."
		    << std::endl;
      }
    }
    catch (YAML::Exception & error) {
      if (myid==0) std::cout << "Error parsing parameter stanza for <"
			     << name << ">: "
			     << error.what() << std::endl
			     << std::string(60, '-') << std::endl
			     << conf                 << std::endl
			     << std::string(60, '-') << std::endl;
      
      throw std::runtime_error("Spherical: error parsing YAML");
    }

    // Number of possible threads
    int nthrds = omp_get_max_threads();
    
    potd.resize(nthrds);
    dpot.resize(nthrds);
    dpt2.resize(nthrds);
    dend.resize(nthrds);
    
    legs  .resize(nthrds);
    dlegs .resize(nthrds);
    d2legs.resize(nthrds);

    for (auto & v : potd) v.resize(lmax+1, nmax);
    for (auto & v : dpot) v.resize(lmax+1, nmax);
    for (auto & v : dpt2) v.resize(lmax+1, nmax);
    for (auto & v : dend) v.resize(lmax+1, nmax);

    // Wasteful but simple factorial table.  Could be done with a
    // triangular indexing scheme...
    //
    for (auto & v : legs  ) v.resize(lmax+1, lmax+1);
    for (auto & v : dlegs ) v.resize(lmax+1, lmax+1);
    for (auto & v : d2legs) v.resize(lmax+1, lmax+1);

    // Allocate coefficient storage; stores real and imaginary parts as reals
    //
    expcoef.resize((lmax+1)*(lmax+1), nmax);
    expcoef.setZero();
      
    work.resize(nmax);
      
    // Wasteful but simple factorial table.  Could be done with a
    // triangular indexing scheme...
    //
    factorial.resize(lmax+1, lmax+1);
      
    for (int l=0; l<=lmax; l++) {
      for (int m=0; m<=l; m++) {
	factorial(l, m) = sqrt( (0.5*l+0.25)/M_PI * 
				exp(lgamma(1.0+l-m) - lgamma(1.0+l+m)) );
	if (m != 0) factorial(l, m) *= M_SQRT2;
      }
    }

    used = 0;

    // Initialize covariance
    //
    if (pcavar) enableCoefCovariance(true, sampT);

    // Set spherical coordinates
    //
    coordinates = Coord::Spherical;
  }
  
  void Spherical::init_covariance()
  {
    if (pcavar) {
      // Triangular for l,m>=0
      int Ltot = (lmax+1)*(lmax+2)/2;
	
      meanV.resize(sampT);
      for (auto& v : meanV) {
	v.resize(Ltot);
	for (auto& vec : v) vec.resize(nmax);
      }

      covrV.resize(sampT);
      for (auto& v : covrV) {
	v.resize(Ltot);
	for (auto& mat : v) mat.resize(nmax, nmax);
      }

      sampleCounts.resize(sampT);
      sampleMasses.resize(sampT);
      
      zero_covariance();
    }
  }

  void Spherical::zero_covariance()
  {
    for (int T=0; T<sampT; T++) {
      for (auto& v : meanV[T]) v.setZero();
      for (auto& v : covrV[T]) v.setZero();
    }

    sampleCounts.setZero();
    sampleMasses.setZero();
  }

  void SphericalSL::initialize()
  {
    // Identifier
    //
    BasisID = "SphereSL";

    // Assign some defaults
    //
    model_file = "SLGridSph.model";
    
    // Default cachename, empty by default
    //
    std::string cachename;

    try {
      if (conf["modelname"]) model_file = conf["modelname"].as<std::string>();
      if (conf["cachename"]) cachename  = conf["cachename"].as<std::string>();
    } 
    catch (YAML::Exception & error) {
      if (myid==0) std::cout << "Error parsing parameter stanza for <"
			     << name << ">: "
			     << error.what() << std::endl
			     << std::string(60, '-') << std::endl
			     << conf                 << std::endl
			     << std::string(60, '-') << std::endl;
      
      throw std::runtime_error("SphericalSL: error parsing YAML");
    }
    
    // Check for non-null cache file name.  This must be specified
    // to prevent recomputation and unexpected behavior.
    //
    if (cachename.size() == 0) {
      throw std::runtime_error
	("SphericalSL requires a specified cachename in your YAML config\n"
	 "for consistency with previous invocations and existing coefficient\n"
	 "sets.  Please add explicitly add 'cachename: name' to your config\n"
	 "with new 'name' for creating a basis or an existing 'name' for\n"
	 "reading a previously generated basis cache\n");
    }

    // Set MPI flag in SLGridSph from MPI_Initialized
    SLGridSph::mpi = use_mpi ? 1 : 0;
    
    // Instantiate to get min/max radius from the model
    mod = std::make_shared<SphericalModelTable>(model_file);
    
    // Set rmin to a sane value if not specified
    if (not conf["rmin"] or rmin < mod->get_min_radius()) 
      rmin = mod->get_min_radius();

    // Set rmax to a sane value if not specified
    if (not conf["rmax"] or rmax > mod->get_max_radius()) 
      rmax = mod->get_max_radius()*0.99;
    
    // Finally, make the Sturm-Lioville basis...
    sl = std::make_shared<SLGridSph>
      (model_file, lmax, nmax, numr, rmin, rmax, true, cmap, rmap,
       0, 1, cachename);
    
    // Test basis for consistency
    if (myid==0) orthoTest(200);
  }
  
  void Bessel::initialize()
  {
    // Identifier
    //
    BasisID = "Bessel";

    try {
      if (conf["rnum"])
	rnum = conf["rnum"].as<int>();
      else
	rnum = 2000;
    } 
    catch (YAML::Exception & error) {
      if (myid==0) std::cout << "Error parsing parameter stanza for <"
			     << name << ">: "
			     << error.what() << std::endl
			     << std::string(60, '-') << std::endl
			     << conf                 << std::endl
			     << std::string(60, '-') << std::endl;
      
      throw std::runtime_error("SphericalSL: error parsing YAML");
    }
    
    // Finally, make the Sturm-Lioville basis...
    bess = std::make_shared<BiorthBess>(rmax, lmax, nmax, rnum);

    // Test basis for consistency
    if (myid==0) orthoTest(200);
  }
  
  void Spherical::reset_coefs(void)
  {
    if (expcoef.rows()>0 && expcoef.cols()>0) expcoef.setZero();
    totalMass = 0.0;
    used = 0;
    G = 1.0;
    if (pcavar) zero_covariance();
  }
  
  
  void Spherical::load_coefs(CoefClasses::CoefStrPtr coef, double time)
  {
    CoefClasses::SphStruct* cf = dynamic_cast<CoefClasses::SphStruct*>(coef.get());

    cf->lmax   = lmax;
    cf->nmax   = nmax;
    cf->scale  = scale;
    cf->time   = time;
    cf->normed = true;

    G = cf->getGravConstant();

    // Angular storage dimension; triangular number
    int ldim = (lmax+1)*(lmax+2)/2;

    // Allocate the coefficient storage
    cf->store.resize(ldim*nmax);

    // Make the coefficient map
    cf->initCoefMap(ldim, nmax);

    for (int l=0, L0=0, L1=0; l<=lmax; l++) {
      for (int m=0; m<=l; m++) {
	for (int n=0; n<nmax; n++) {
	  if (m==0)
	    cf->getCoefs()(L0, n) = {expcoef(L1, n), 0.0};
	  else
	    cf->getCoefs()(L0, n) = {expcoef(L1, n), expcoef(L1+1, n)};
	}
	L0 += 1;
	if (m==0) L1 += 1;
	else      L1 += 2;
      }
    }
  }

  void Spherical::set_coefs(CoefClasses::CoefStrPtr coef)
  {
    // Sanity check on derived class type
    //
    if (not dynamic_cast<CoefClasses::SphStruct*>(coef.get()))
      throw std::runtime_error("Spherical::set_coefs: you must pass a CoefClasses::SphStruct");

    // Sanity check on dimensionality
    //
    {
      auto & cf = *dynamic_cast<CoefClasses::SphStruct*>(coef.get());

      int rows = cf.getCoefs().rows();
      int cols = cf.getCoefs().cols();
      int rexp = (lmax+1)*(lmax+2)/2;
      if (rows != rexp or cols != nmax) {
	std::ostringstream sout;
	sout << "Spherical::set_coefs: the basis has (lmax, nmax)=("
	     << lmax << ", " << nmax
	     << ") and the dimensions must be (rows, cols)=("
	     << rexp << ", " << nmax
	     << "). The coef structure has (rows, cols)=("
	     << rows << ", " << cols << ")";
	  
	throw std::runtime_error(sout.str());
      }
    }
    
    CoefClasses::SphStruct* cf = dynamic_cast<CoefClasses::SphStruct*>(coef.get());

    // Set gravitational constant
    //
    G = cf->getGravConstant();

    // Cache the current coefficient structure
    //
    coefret = coef;

    // Assign internal coefficient table (doubles) from the complex struct
    //
    for (int l=0, L0=0, L1=0; l<=lmax; l++) {
      for (int m=0; m<=l; m++) {
	for (int n=0; n<nmax; n++) {
	  if (m==0)
	    expcoef(L1,   n) = cf->getCoefs()(L0, n).real();
	  else {
	    expcoef(L1,   n) = cf->getCoefs()(L0, n).real();
	    expcoef(L1+1, n) = cf->getCoefs()(L0, n).imag();
	  }
	}
	L0 += 1;
	if (m==0) L1 += 1;
	else      L1 += 2;
      }
    }

    // Assign center if need be
    //
    if (cf->ctr.size())
      coefctr = cf->ctr;
    else
      coefctr = {0.0, 0.0, 0.0};
  }

  void Spherical::accumulate(double x, double y, double z, double mass,
			     unsigned long indx)
  {
    double fac, fac1, fac2, fac4;
    double norm = -4.0*M_PI;
    const double dsmall = 1.0e-20;
    
    // Get thread id
    int tid = omp_get_thread_num();

    //======================
    // Compute coefficients 
    //======================
    
    double r2 = (x*x + y*y + z*z);
    double r = sqrt(r2) + dsmall;
    double costh = z/r;
    double phi = atan2(y,x);
    double rs = r/scale;
    
    if (r < rmin or r > rmax) return;
    
    // Update counters
    used++;
    totalMass += mass;
    
    get_pot(potd[tid], rs);
    
    legendre_R(lmax, costh, legs[tid]);
    
    // Sample index for pcavar
    int T = 0;
    if (pcavar) {
      T = used % sampT;
      sampleCounts(T) += 1;
      sampleMasses(T) += mass;
    }
    
    // L loop
    for (int l=0, loffset=0, L=0; l<=lmax; loffset+=(2*l+1), l++) {
      
      Eigen::VectorXd workE;
      
      // M loop
      for (int m=0, moffset=0; m<=l; m++, L++) {
	
	fac = factorial(l, m) * legs[tid](l, m);

	if (m==0) {
	  for (int n=0; n<nmax; n++) {
	    fac4 = potd[tid](l, n)*fac;
	    expcoef(loffset+moffset, n) += fac4 * norm * mass;
	  }
	  
	  moffset++;
	}
	else {
	  fac1 = fac*cos(phi*m);
	  fac2 = fac*sin(phi*m);

	  for (int n=0; n<nmax; n++) {
	    fac4 = potd[tid](l, n);
	    expcoef(loffset+moffset  , n) += fac1 * fac4 * norm * mass;
	    expcoef(loffset+moffset+1, n) += fac2 * fac4 * norm * mass;
	  }
	  
	  moffset+=2;
	}

	// Covariance and subsample computation
	if (pcavar) {
	  Eigen::VectorXcd g = std::exp(std::complex<double>(0.0, m*phi)) * 
	    potd[tid].row(l).transpose() * fac * norm;
	  
	  meanV[T][L].noalias() += g * mass;
	  covrV[T][L].noalias() += g * g.adjoint() * mass;
	}

      }
      // END: m loop
    }
    // END: l loop
  }
  
  void Spherical::make_coefs()
  {
    // MPI reduction of coefficients
    if (use_mpi) {
      
      // Square of total number of angular coefficients in real form
      int Ltot = (lmax+1)*(lmax+1);

      MPI_Allreduce(MPI_IN_PLACE, &used, 1, MPI_INT,
		    MPI_SUM, MPI_COMM_WORLD);
      
      for (int l=0; l<Ltot; l++) {
	work = expcoef.row(l);
	MPI_Allreduce(MPI_IN_PLACE, work.data(), nmax, MPI_DOUBLE,
		      MPI_SUM, MPI_COMM_WORLD);
	expcoef.row(l) = work;
      }
      
      if (pcavar) {

	// Triangular number of angular coefficients in complex form
	int ltot = (lmax+1)*(lmax+2)/2;

	MPI_Allreduce(MPI_IN_PLACE, sampleCounts.data(), sampleCounts.size(),
		      MPI_INT, MPI_SUM, MPI_COMM_WORLD);
	
	MPI_Allreduce(MPI_IN_PLACE, sampleMasses.data(), sampleMasses.size(),
		      MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

	for (int T=0; T<sampT; T++) {

	  for (int l=0; l<ltot; l++) {
	    
	    MPI_Allreduce(MPI_IN_PLACE, meanV[T][l].data(), meanV[T][l].size(),
			  MPI_CXX_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD);

	    MPI_Allreduce(MPI_IN_PLACE, covrV[T][l].data(), covrV[T][l].size(),
			  MPI_CXX_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD);
	  }
	}
      }
    }
  }
  
  std::vector<double>
  Spherical::sph_eval(double r, double costh, double phi)
  {
    // Get thread id
    int tid = omp_get_thread_num();

    double fac1 = factorial(0, 0);
    
    get_dens (dend[tid], r/scale);
    get_pot  (potd[tid], r/scale);
    get_force(dpot[tid], r/scale);
    
    legendre_R(lmax, costh, legs[tid], dlegs[tid]);
    
    double den0, pot0, potr;
    double sinth = std::sqrt(std::fabs(1.0 - costh*costh));

    if (NO_L0) {
      den0 = 0.0;
      pot0 = 0.0;
      potr = 0.0;
    } else {
      den0 = fac1 * expcoef.row(0).dot(dend[tid].row(0));
      pot0 = fac1 * expcoef.row(0).dot(potd[tid].row(0));
      potr = fac1 * expcoef.row(0).dot(dpot[tid].row(0));
    }

    double den1 = 0.0;
    double pot1 = 0.0;
    double pott = 0.0;
    double potp = 0.0;
    
    // L loop
    for (int l=1, loffset=1; l<=lmax; loffset+=(2*l+1), l++) {
      
      // Check for even l
      if (EVEN_L and l%2) continue;
      
      // No l=1
      if (NO_L1 and l==1) continue;
      
      // M loop
      for (int m=0, moffset=0; m<=l; m++) {
	
	if (M0_only and m) continue;
	if (EVEN_M and m%2) { moffset += 2; continue; }
	
	fac1 = factorial(l, m);
	if (m==0) {
	  double sumR=0.0, sumP=0.0, sumD=0.0;
	  for (int n=std::max<int>(0, N1); n<=std::min<int>(nmax-1, N2); n++) {
	    sumR += expcoef(loffset+moffset, n) * dend[tid](l, n);
	    sumP += expcoef(loffset+moffset, n) * potd[tid](l, n);
	    sumD += expcoef(loffset+moffset, n) * dpot[tid](l, n);
	  }
	  
	  den1 += fac1*legs[tid] (l, m) * sumR;
	  pot1 += fac1*legs[tid] (l, m) * sumP;
	  potr += fac1*legs[tid] (l, m) * sumD;
	  pott += fac1*dlegs[tid](l, m) * sumP;
	  
	  moffset++;
	}
	else {
	  double cosm = cos(phi*m);
	  double sinm = sin(phi*m);
	  
	  double sumR0=0.0, sumP0=0.0, sumD0=0.0;
	  double sumR1=0.0, sumP1=0.0, sumD1=0.0;
	  for (int n=std::max<int>(0, N1); n<=std::min<int>(nmax-1, N2); n++) {
	    sumR0 += expcoef(loffset+moffset+0, n) * dend[tid](l, n);
	    sumP0 += expcoef(loffset+moffset+0, n) * potd[tid](l, n);
	    sumD0 += expcoef(loffset+moffset+0, n) * dpot[tid](l, n);
	    sumR1 += expcoef(loffset+moffset+1, n) * dend[tid](l, n);
	    sumP1 += expcoef(loffset+moffset+1, n) * potd[tid](l, n);
	    sumD1 += expcoef(loffset+moffset+1, n) * dpot[tid](l, n);
	  }
	  
	  den1 += fac1 * legs[tid] (l, m) *  ( sumR0*cosm + sumR1*sinm );
	  pot1 += fac1 * legs[tid] (l, m) *  ( sumP0*cosm + sumP1*sinm );
	  potr += fac1 * legs[tid] (l, m) *  ( sumD0*cosm + sumD1*sinm );
	  pott += fac1 * dlegs[tid](l, m) *  ( sumP0*cosm + sumP1*sinm );
	  potp += fac1 * legs[tid] (l, m) *  (-sumP0*sinm + sumP1*cosm ) * m;
	  
	  moffset +=2;
	}
      }
    }
    
    double densfac = 1.0/(scale*scale*scale) * 0.25/M_PI;
    double potlfac = G/scale;	// Grav constant G is 1 by default

    return
      {den0 * densfac,		     // 0
       den1 * densfac,		     // 1
       (den0 + den1) * densfac,	     // 2
       pot0 * potlfac,		     // 3
       pot1 * potlfac,		     // 4
       (pot0 + pot1) * potlfac,	     // 5
       potr * (-potlfac)/scale,	     // 6
       pott * (-potlfac)/r,	     // 7
       potp * (-potlfac)/(r*sinth)}; // 8
    //         ^
    //         |
    // Return force not potential gradient
  }

  void Spherical::computeAccel(double x, double y, double z,
			       Eigen::Ref<Eigen::Vector3d> acc)
  {
    // Shift and rotate to expansion frame
    Eigen::Vector3d pos {x, y, z};
    pos = coefrot * (pos - coefctr);
    
    x = pos(0);
    y = pos(1);
    z = pos(2);

    // Get polar coordinates
    double R2    = x*x + y*y;
    double r2    = R2  + z*z;
    double R     = sqrt(x*x + y*y) + 1.0e-18;
    double r     = sqrt(r2) + 1.0e-18;
    double costh = z/r;
    double sinth = R/r;
    double phi   = atan2(y, x);

    // Get thread id
    int tid = omp_get_thread_num();

    
    // Spherical harmonic prefactor
    double fac1 = factorial(0, 0);
    
    get_pot  (potd[tid], r/scale);
    get_force(dpot[tid], r/scale);
    
    legendre_R(lmax, costh, legs[tid], dlegs[tid]);
    
    double pot0, potr;

    if (NO_L0) {
      pot0 = 0.0;
      potr = 0.0;
    } else {
      pot0 = fac1 * expcoef.row(0).dot(potd[tid].row(0));
      potr = fac1 * expcoef.row(0).dot(dpot[tid].row(0));
    }

    double den1 = 0.0;
    double pot1 = 0.0;
    double pott = 0.0;
    double potp = 0.0;
    
    // L loop
    for (int l=1, loffset=1; l<=lmax; loffset+=(2*l+1), l++) {
      
      // Check for even l
      if (EVEN_L and l%2) continue;
      
      // No l=1
      if (NO_L1 and l==1) continue;
      
      // M loop
      for (int m=0, moffset=0; m<=l; m++) {
	
	if (M0_only and m) continue;
	if (EVEN_M and m%2) { moffset += 2; continue; }
	
	// Spherical harmonic prefactor
	fac1 = factorial(l, m);
	if (m==0) {
	  double sumR=0.0, sumP=0.0, sumD=0.0;
	  for (int n=std::max<int>(0, N1); n<=std::min<int>(nmax-1, N2); n++) {
	    sumR += expcoef(loffset+moffset, n) * dend[tid](l, n);
	    sumP += expcoef(loffset+moffset, n) * potd[tid](l, n);
	    sumD += expcoef(loffset+moffset, n) * dpot[tid](l, n);
	  }
	  
	  pot1 += fac1*legs[tid] (l, m) * sumP;
	  potr += fac1*legs[tid] (l, m) * sumD;
	  pott += fac1*dlegs[tid](l, m) * sumP;
	  
	  moffset++;
	}
	else {
	  double cosm = cos(phi*m);
	  double sinm = sin(phi*m);
	  
	  double sumR0=0.0, sumP0=0.0, sumD0=0.0;
	  double sumR1=0.0, sumP1=0.0, sumD1=0.0;
	  for (int n=std::max<int>(0, N1); n<=std::min<int>(nmax-1, N2); n++) {
	    sumP0 += expcoef(loffset+moffset+0, n) * potd[tid](l, n);
	    sumD0 += expcoef(loffset+moffset+0, n) * dpot[tid](l, n);
	    sumP1 += expcoef(loffset+moffset+1, n) * potd[tid](l, n);
	    sumD1 += expcoef(loffset+moffset+1, n) * dpot[tid](l, n);
	  }
	  
	  pot1 += fac1 * legs[tid] (l, m) *  ( sumP0*cosm + sumP1*sinm );
	  potr += fac1 * legs[tid] (l, m) *  ( sumD0*cosm + sumD1*sinm );
	  pott += fac1 * dlegs[tid](l, m) *  ( sumP0*cosm + sumP1*sinm );
	  potp += fac1 * legs[tid] (l, m) *  (-sumP0*sinm + sumP1*cosm ) * m;
	  
	  moffset +=2;
	}
      }
    }
    
    double potlfac = G/scale;	// Grav constant G is 1 by default

    potr *= (-potlfac)/scale;
    pott *= (-potlfac);
    potp *= (-potlfac);

    // Transform to Cartesian components
    //
    double tpotx = (potr - pott*costh/r)*x/r - potp*y/R2;
    double tpoty = (potr - pott*costh/r)*y/r + potp*x/R2;
    double tpotz = potr*costh + pott*sinth*sinth/r;

    // Return force not potential gradient and rotate to caller frame
    //
    acc = coefrot.transpose() * Eigen::Vector3d(tpotx, tpoty, tpotz);
  }


  std::vector<double>
  Spherical::cyl_eval(double R, double z, double phi)
  {
    double r = sqrt(R*R + z*z) + 1.0e-18;
    double costh = z/r, sinth = R/r;
    
    auto v = sph_eval(r, costh, phi);
    
    double potR = v[6]*sinth - v[7]*costh*R/r;
    double potz = v[6]*costh + v[7]*sinth*R/r;

    return {v[0], v[1], v[2], v[3], v[4], v[5], potR, potz, v[8]};
  }


  // Evaluate in cartesian coordinates
  std::vector<double>
  Spherical::crt_eval
  (double x, double y, double z)
  {
    double R = sqrt(x*x + y*y) + 1.0e-18;
    double phi = atan2(y, x);

    auto v = cyl_eval(R, z, phi);

    double tpotx = v[6]*x/R - v[8]*y/R ;
    double tpoty = v[6]*y/R + v[8]*x/R ;
    
    return {v[0], v[1], v[2], v[3], v[4], v[5], tpotx, tpoty, v[7]};
  }
  
  Spherical::BasisArray SphericalSL::getBasis
  (double logxmin, double logxmax, int numgrid)
  {
    // Assing return storage
    BasisArray ret (lmax+1);
    for (auto & v : ret) {
      v.resize(nmax);
      for (auto & u : v) {
	u["potential"].resize(numgrid); // Potential
	u["density"  ].resize(numgrid); // Density
	u["rforce"   ].resize(numgrid); // Radial force
      }
    }

    // Radial grid spacing
    double dx = (logxmax - logxmin)/(numgrid-1);

    // Basis storage
    Eigen::MatrixXd tabpot, tabden, tabfrc;

    for (int i=0; i<numgrid; i++) {
      get_pot  (tabpot, pow(10.0, logxmin + dx*i));
      get_dens (tabden, pow(10.0, logxmin + dx*i));
      get_force(tabfrc, pow(10.0, logxmin + dx*i));
      for (int l=0; l<=lmax; l++) {
	for (int n=0; n<nmax;n++){
	  ret[l][n]["potential"](i) = tabpot(l, n);
	  ret[l][n]["density"  ](i) = tabden(l, n);
	  ret[l][n]["rforce"   ](i) = tabfrc(l, n) * (-1.0);
	}
      }
    }
    
    return ret;
  }

  Spherical::BasisArray Spherical::getBasis
  (double rmin, double rmax, int numgrid)
  {
    // Assing return storage
    BasisArray ret (lmax+1);
    for (auto & v : ret) {
      v.resize(nmax);
      for (auto & u : v) {
	u["potential"].resize(numgrid); // Potential
	u["density"  ].resize(numgrid); // Density
	u["rforce"   ].resize(numgrid); // Radial force
      }
    }

    // Radial grid spacing
    double dr = (rmax - rmin)/(numgrid-1);

    // Basis storage
    Eigen::MatrixXd tabpot, tabden, tabfrc;

    for (int i=0; i<numgrid; i++) {
      get_pot  (tabpot, rmin + dr*i);
      get_dens (tabden, rmin + dr*i);
      get_force(tabfrc, rmin + dr*i);
      for (int l=0; l<=lmax; l++) {
	for (int n=0; n<nmax;n++){
	  ret[l][n]["potential"](i) = tabpot(l, n);
	  ret[l][n]["density"  ](i) = tabden(l, n);
	  ret[l][n]["rforce"   ](i) = tabfrc(l, n) * (-1.0);
	}
      }
    }
    
    return ret;
  }

#define MINEPS 1.0e-10
  
  void BiorthBasis::legendre_R(int lmax, double x, Eigen::MatrixXd& p)
  {
    double fact, somx2, pll, pl1, pl2;
    
    p(0, 0) = pll = 1.0;
    if (lmax > 0) {
      somx2 = sqrt( (1.0 - x)*(1.0 + x) );
      fact = 1.0;
      for (int m=1; m<=lmax; m++) {
	pll *= -fact*somx2;
	p(m, m) = pll;
	if (std::isnan(p(m, m))) {
	  std::ostringstream sout;
	  sout << "BiorthBasis::legendre_R NaN: p[" << m << "][" << m << "]: pll=" << pll;
	  throw std::runtime_error(sout.str());
	}
	fact += 2.0;
      }
    }
    
    for (int m=0; m<lmax; m++) {
      pl2 = p(m, m);
      p(m+1, m) = pl1 = x*(2*m+1)*pl2;
      for (int l=m+2; l<=lmax; l++) {
	p(l, m) = pll = (x*(2*l-1)*pl1-(l+m-1)*pl2)/(l-m);
	if (std::isnan(p(l, m))) {
	  std::ostringstream sout;
	  sout << "BiorthBasis::legendre_R NaN: p[" << l << "][" << m << "]: pll=" << pll;
	  throw std::runtime_error(sout.str());
	}

	pl2 = pl1;
	pl1 = pll;
      }
    }
    
      if (std::isnan(x)) {
	std::ostringstream sout;
	sout << "BiorthBasis::legendre_R NaN: x";
	throw std::runtime_error(sout.str());
      }
    for (int l=0; l<=lmax; l++)
      for (int m=0; m<=l; m++)
	if (std::isnan(p(l, m))) {
	  std::ostringstream sout;
	  sout << "BiorthBasis::legendre_R NaN: p[" << l << "][" << m << "] lmax=" << lmax;
	  throw std::runtime_error(sout.str());
	}
  }
  
  void BiorthBasis::legendre_R(int lmax, double x, Eigen::MatrixXd& p,
			      Eigen::MatrixXd &dp)
  {
    double fact, somx2, pll, pl1, pl2;
    
    p(0, 0) = pll = 1.0;
    if (lmax > 0) {
      somx2 = sqrt( (1.0 - x)*(1.0 + x) );
      fact = 1.0;
      for (int m=1; m<=lmax; m++) {
	pll *= -fact*somx2;
	p(m, m) = pll;
	fact += 2.0;
      }
    }
    
    for (int m=0; m<lmax; m++) {
      pl2 = p(m, m);
      p(m+1, m) = pl1 = x*(2*m+1)*pl2;
      for (int l=m+2; l<=lmax; l++) {
	p(l, m) = pll = (x*(2*l-1)*pl1-(l+m-1)*pl2)/(l-m);
	pl2 = pl1;
	pl1 = pll;
      }
    }
    
    if (1.0-fabs(x) < MINEPS) {
      if (x>0) x =   1.0 - MINEPS;
      else     x = -(1.0 - MINEPS);
    }
    
    somx2 = 1.0/(x*x - 1.0);
    dp(0, 0) = 0.0;
    for (int l=1; l<=lmax; l++) {
      for (int m=0; m<l; m++)
	dp(l, m) = somx2*(x*l*p(l, m) - (l+m)*p(l-1, m));
      dp(l, l) = somx2*x*l*p(l, l);
    }
  }
  
  void BiorthBasis::legendre_R(int lmax, double x, Eigen::MatrixXd &p,
			      Eigen::MatrixXd &dp, Eigen::MatrixXd& d2p)
  {
    double fact, somx2, pll, pl1, pl2;
    
    p(0, 0) = pll = 1.0;
    if (lmax > 0) {
      somx2 = sqrt( (1.0 - x)*(1.0 + x) );
      fact = 1.0;
      for (int m=1; m<=lmax; m++) {
	pll *= -fact*somx2;
	p(m, m) = pll;
	fact += 2.0;
      }
    }
    
    for (int m=0; m<lmax; m++) {
      pl2 = p(m, m);
      p(m+1, m) = pl1 = x*(2*m+1)*pl2;
      for (int l=m+2; l<=lmax; l++) {
	p(l, m) = pll = (x*(2*l-1)*pl1-(l+m-1)*pl2)/(l-m);
	pl2 = pl1;
	pl1 = pll;
      }
    }
    
    if (1.0-fabs(x) < MINEPS) {
      if (x>0) x =   1.0 - MINEPS;
      else     x = -(1.0 - MINEPS);
    }
    
    somx2 = 1.0/(x*x - 1.0);
    dp(0, 0) = 0.0;
    if (lmax) {
      for (int l=1; l<=lmax; l++) {
	for (int m=0; m<l; m++)
	  dp(l, m) = somx2*(x*l*p(l, m) - (l+m)*p(l-1, m));
	dp(l, l) = somx2*x*l*p(l, l);
      }
    }
    
    for (int l=0; l<=lmax; l++) {
      for (int m=0; m<=l; m++)
	d2p(l, m) = -somx2*(2.0*x*dp(l, m) - p(l, m)*(somx2*m*m + l*(l+1)));
    }
    
  }
  
  // Disk target types for cylindrical basis construction
  const std::map<std::string, Cylindrical::DiskType> Cylindrical::dtlookup =
    { {"constant",    DiskType::constant},
      {"gaussian",    DiskType::gaussian},
      {"mn",          DiskType::mn},
      {"exponential", DiskType::exponential},
      {"doubleexpon", DiskType::doubleexpon},
      {"diskbulge",   DiskType::diskbulge},
      {"python",      DiskType::python}
    };

  // Deprojection model for cylindrical basis construction
  const std::map<std::string, Cylindrical::DeprojType> Cylindrical::dplookup =
    { {"mn",          DeprojType::mn},
      {"exponential", DeprojType::exponential},
      {"toomre",      DeprojType::toomre},
      {"python",      DeprojType::python}
    };

  const std::set<std::string>
  Cylindrical::valid_keys = {
    "tk_type",
    "rcylmin",
    "rcylmax",
    "acyl",
    "bias",
    "hcyl",
    "sech2",
    "snr",
    "evcut",
    "nmaxfid",
    "lmaxfid",
    "mmax",
    "mlim",
    "nmax",
    "ncylnx",
    "ncylny",
    "ncylr",
    "ncylodd",
    "ncylrecomp",
    "npca",
    "npca0",
    "nvtk",
    "cachename",
    "oldcache",
    "eof_file",
    "override",
    "samplesz",
    "rnum",
    "pnum",
    "tnum",
    "ashift",
    "expcond",
    "ignore",
    "logr",
    "dmodel",
    "ppow",
    "pcavar",
    "pcaeof",
    "pcavtk",
    "pcadiag",
    "subsamp",
    "try_cache",
    "density",
    "EVEN_M",
    "cmap",
    "cmapr",
    "cmapz",
    "aratio",
    "hratio",
    "dweight",
    "Mfac",
    "HERNA",
    "rwidth",
    "rfactor",
    "rtrunc",
    "rpow",
    "mtype",
    "dtype",
    "vflag",
    "self_consistent",
    "playback",
    "coefCompute",
    "coefMaster",
    "pyname",
    "pyproj",
    "nint",
    "totalCovar",
    "fullCovar",
    "H5compress",
    "H5shuffle"
  };

  Cylindrical::Cylindrical(const YAML::Node& CONF) :
    BiorthBasis(CONF, "cylinder")
  {
    initialize();
  }

  Cylindrical::Cylindrical(const std::string& confstr) :
    BiorthBasis(confstr, "cylinder")
  {
    initialize();
  }


  double Cylindrical::DiskDens(double R, double z, double phi)
  {
    double ans = 0.0;

    switch (DTYPE) {

    case DiskType::constant:
      if (R < acyl && fabs(z) < hcyl)
	ans = 1.0/(2.0*hcyl*M_PI*acyl*acyl);
      break;
      
    case DiskType::gaussian:
      if (fabs(z) < hcyl)
	ans = 1.0/(2.0*hcyl*2.0*M_PI*acyl*acyl)*
	  exp(-R*R/(2.0*acyl*acyl));
      break;
      
    case DiskType::mn:
      {
	double Z2 = z*z + hcyl*hcyl;
	double Z  = sqrt(Z2);
	double Q2 = (acyl + Z)*(acyl + Z);
	ans = 0.25*hcyl*hcyl/M_PI*(acyl*R*R + (acyl + 3.0*Z)*Q2)/( pow(R*R + Q2, 2.5) * Z*Z2 );
      }
      break;
      
    case DiskType::doubleexpon:
      {
	double a1 = acyl;
	double a2 = acyl*aratio;
	double h1 = hcyl;
	double h2 = hcyl*hratio;
	double w1 = 1.0/(1.0+dweight);
	double w2 = dweight/(1.0+dweight);
	
	if (sech2) { h1 *= 0.5; h2 *= 0.5; }

	double f1 = cosh(z/h1);
	double f2 = cosh(z/h2);
	
	ans =
	  w1*exp(-R/a1)/(4.0*M_PI*a1*a1*h1*f1*f1) +
	  w2*exp(-R/a2)/(4.0*M_PI*a2*a2*h2*f2*f2) ;
      }
      break;

    case DiskType::diskbulge:
      {
	double h  = sech2 ? 0.5*hcyl : hcyl;
	double f  = cosh(z/h);
	double rr = pow(pow(R, 2) + pow(z,2), 0.5);
	double w1 = Mfac;
	double w2 = 1.0 - Mfac;
	double as = HERNA;
	
	ans = w1*exp(-R/acyl)/(4.0*M_PI*acyl*acyl*h*f*f) + 
	  w2*pow(as, 4)/(2.0*M_PI*rr)*pow(rr+as,-3.0) ;
      }
      break;
    case DiskType::python:
      ans = (*pyDens)(R, z, phi);
      break;
    case DiskType::exponential:
    default:
      {
	double h = sech2 ? 0.5*hcyl : hcyl;
	double f = cosh(z/h);
	ans = exp(-R/acyl)/(4.0*M_PI*acyl*acyl*h*f*f);
      }
      break;
    }
    
    if (rwidth>0.0) ans *= erf((rtrunc-R)/rwidth);
    
    return ans;
  }

  double Cylindrical::dcond(double R, double z, double phi, int M)
  {
    //
    // No shift for M==0
    //
    if (M==0) return DiskDens(R, z, phi);
    
    //
    // Fold into [-PI/M, PI/M] for M>=1
    //
    double dmult = M_PI/M, phiS;
    if (phi>M_PI)
      phiS = phi + dmult*(int)((2.0*M_PI - phi)/dmult);
    else
      phiS = phi - dmult*(int)(phi/dmult);
    
    //
    // Apply a shift along the x-axis
    //
    double x = R*cos(phiS) - ashift*acyl;
    double y = R*sin(phiS);
    
    return DiskDens(sqrt(x*x + y*y), z, atan2(y, x));
  }


  void Cylindrical::initialize()
  {
    // Basis identifier
    //
    BasisID = "Cylindrical";

    // Assign some defaults
    //
    rcylmin     = 0.001;
    rcylmax     = 20.0;
    acyl        = 0.01;
    bias        = 1.0;
    hcyl        = 0.002;
    nmax        = 18;
    mmax        = 6;
    mlim        = std::numeric_limits<int>::max();
    lmaxfid     = 72;
    nmaxfid     = 64;
    ncylnx      = 256;
    ncylny      = 128;
    ncylodd     = 9;
    ncylr       = 2000;
    cachename   = ".eof_cache_file";
    oldcache    = false;
    Ignore      = false;
    
    rnum        = 200;
    pnum        = 1;
    tnum        = 80;
    ashift      = 0.0;
    logarithmic = false;
    density     = true;
    EVEN_M      = false;
    cmapR       = 1;
    cmapZ       = 1;
    mtype       = "exponential";
    dtype       = "exponential";
    vflag       = 0;
    
    // Basis construction defaults
    //
    // The EmpCylSL deprojection from specified disk model (EXP or MN) -- change only if using MN
    dmodel      = "EXP"; 

    // Radial scale length ratio for disk basis construction with doubleexpon
    aratio      = 1.0; 

    // Vertical scale height ratio for disk basis construction with doubleexpon
    hratio      = 1.0;              

    // Ratio of second disk relative to the first disk for disk basis construction with double-exponential
    dweight     = 1.0;              

    // mass fraction for disk for diskbulge
    Mfac      = 1.0; 

    // Hernquist scale a disk basis construction with diskbulge
    HERNA      = 0.10; 

    // Width for erf truncation for EOF conditioning density (ignored if zero)
    rwidth      = 0.0;             

    // Fraction of scale length for shift in conditioning function
    ashift      = 0.0;              

    // Disk radial scaling factor for spherical deprojection model
    rfactor     = 1.0;  

    // Maximum disk radius for erf truncation of EOF conditioning density
    rtrunc      = 0.1;           

    // Power-law index for power-law disk profile
    ppow        = 4.0;

    // Check for unmatched keys
    //
    auto unmatched = YamlCheck(conf, valid_keys);
    if (unmatched.size())
      throw YamlConfigError("Basis::Basis::Cylindrical", "parameter", unmatched, __FILE__, __LINE__);
    
    // Assign values from YAML
    //
    try {
      // These first two should not be user settable . . . but need them for now
      //
      if (conf["rcylmin"   ])    rcylmin  = conf["rcylmin"   ].as<double>();
      if (conf["rcylmax"   ])    rcylmax  = conf["rcylmax"   ].as<double>();
      
      if (conf["acyl"      ])       acyl  = conf["acyl"      ].as<double>();
      if (conf["bias"      ])       bias  = conf["bias"      ].as<double>();
      if (conf["hcyl"      ])       hcyl  = conf["hcyl"      ].as<double>();
      if (conf["sech2"     ])      sech2  = conf["sech2"     ].as<bool>();
      if (conf["lmaxfid"   ])    lmaxfid  = conf["lmaxfid"   ].as<int>();
      if (conf["nmaxfid"   ])    nmaxfid  = conf["nmaxfid"   ].as<int>();
      if (conf["nmax"      ])       nmax  = conf["nmax"      ].as<int>();
      if (conf["mmax"      ])       mmax  = conf["mmax"      ].as<int>();
      if (conf["mlim"      ])       mlim  = conf["mlim"      ].as<int>();
      if (conf["ncylnx"    ])     ncylnx  = conf["ncylnx"    ].as<int>();
      if (conf["ncylny"    ])     ncylny  = conf["ncylny"    ].as<int>();
      if (conf["ncylr"     ])      ncylr  = conf["ncylr"     ].as<int>();
      if (conf["ncylodd"   ])    ncylodd  = conf["ncylodd"   ].as<int>();
      if (conf["cachename" ])  cachename  = conf["cachename" ].as<std::string>();
      if (conf["eof_file"  ])  cachename  = conf["eof_file"  ].as<std::string>();
      if (conf["oldcache"  ])   oldcache  = conf["oldcache"  ].as<bool>();
      if (conf["rnum"      ])       rnum  = conf["rnum"      ].as<int>();
      if (conf["pnum"      ])       pnum  = conf["pnum"      ].as<int>();
      if (conf["tnum"      ])       tnum  = conf["tnum"      ].as<int>();

      if (conf["ashift"    ])     ashift  = conf["ashift"    ].as<double>();
      if (conf["logr"      ]) logarithmic = conf["logr"      ].as<bool>();
      if (conf["EVEN_M"    ])     EVEN_M  = conf["EVEN_M"    ].as<bool>();
      if (conf["cmapr"     ])      cmapR  = conf["cmapr"     ].as<int>();
      if (conf["cmapz"     ])      cmapZ  = conf["cmapz"     ].as<int>();
      if (conf["ignore"    ])      Ignore = conf["ignore"    ].as<bool>();
      if (conf["dmodel"    ])      dmodel = conf["dmodel"    ].as<std::string>();

      if (conf["aratio"    ])      aratio = conf["aratio"    ].as<double>();
      if (conf["hratio"    ])      hratio = conf["hratio"    ].as<double>();
      if (conf["dweight"   ])      dweight = conf["dweight"  ].as<double>();
      if (conf["Mfac"      ])      Mfac   = conf["Mfac"      ].as<double>();
      if (conf["HERNA"     ])      HERNA  = conf["HERNA"     ].as<double>();
      if (conf["rwidth"    ])      rwidth = conf["rwidth"    ].as<double>();
      if (conf["ashift"    ])      ashift = conf["ashift"    ].as<double>();
      if (conf["rfactor"   ])     rfactor = conf["rfactor"   ].as<double>();
      if (conf["rtrunc"    ])      rtrunc = conf["rtrunc"    ].as<double>();
      if (conf["ppow"      ])        ppow = conf["ppow"      ].as<double>();
      if (conf["mtype"     ])       mtype = conf["mtype"     ].as<std::string>();
      if (conf["dtype"     ])       dtype = conf["dtype"     ].as<std::string>();
      if (conf["vflag"     ])       vflag = conf["vflag"     ].as<int>();
      if (conf["pyname"    ])      pyname = conf["pyname"    ].as<std::string>();
      if (conf["pyproj"    ])      pyproj = conf["pyproj"    ].as<std::string>();
      if (conf["pcavar"    ])      pcavar = conf["pcavar"    ].as<bool>();
      if (conf["subsamp"   ])      sampT  = conf["subsamp"   ].as<int>();
      if (conf["samplesz"  ])      sampT  = conf["samplesz"  ].as<int>();

      if (conf["H5compress"])  H5compress = conf["H5compress"].as<int>();
      if (conf["H5shuffle" ])  H5shuffle  = conf["H5shuffle" ].as<bool>();

      if (H5compress and (*H5compress < 0 or *H5compress > 9)) {
	if (myid==0)
	  std::cerr << "---- Cylindrical: WARNING, H5compress must be between 0 and 9"
		    << " (got " << *H5compress << "); using the default" << std::endl;
	H5compress.reset();
      }

      // Sanity
      sampT = std::max(1, sampT);

      // Deprecation warning
      if (conf["density"   ]) {
	if (myid==0)
	  std::cout << "Cylindrical: parameter 'density' is deprecated. "
		    << "The density field will be computed regardless."
		    << std::endl;
      }

      // Deprecation warning
      if (conf["eof_file"]) {
	if (myid==0)
	  std::cout << "Cylindrical: parameter 'eof_file' is deprecated. "
		    << "and will be removed in version >= 7.11. Please "
		    << "use 'cachename' instead."
		    << std::endl;

	conf["cachename"] = conf["eof_file"];
      }
      
      // Deprecation warning
      if (conf["subsamp"]) {
	if (myid==0)
	  std::cout << "---- Cylindrical: parameter 'subsamp' is deprecated. "
		    << "It works, but will be removed in version >= 7.11. "
		    << "Please use 'samplesz' instead."
		    << std::endl;
      }

    }
    catch (YAML::Exception & error) {
      if (myid==0) std::cout << "Error parsing 'force' for Component <"
			     << name << ">: "
			     << error.what() << std::endl
			     << std::string(60, '-') << std::endl
			     << "Config node"        << std::endl
			     << std::string(60, '-') << std::endl
			     << conf                 << std::endl
			     << std::string(60, '-') << std::endl;
      
      throw std::runtime_error("Cylindrical: error parsing YAML");
    }
    
    // Enforce sane values for EOF integration
    //
    rnum = std::max<int>(10, rnum);
    pnum = std::max<int>(1,  pnum);
    tnum = std::max<int>(10, tnum);
    
    // Validate bias parameter
    //
    if (!std::isfinite(bias)) {
      throw std::runtime_error("Cylindrical: 'bias' parameter must be finite");
    }
    if (bias <= 0.0) {
      std::ostringstream sout;
      sout << "Cylindrical: 'bias' parameter must be positive, got " << bias;
      throw std::runtime_error(sout.str());
    }
    
    EmpCylSL::RMIN        = rcylmin;
    EmpCylSL::RMAX        = rcylmax;
    EmpCylSL::NUMX        = ncylnx;
    EmpCylSL::NUMY        = ncylny;
    EmpCylSL::NUMR        = ncylr;
    EmpCylSL::CMAPR       = cmapR;
    EmpCylSL::CMAPZ       = cmapZ;
    EmpCylSL::logarithmic = logarithmic;
    EmpCylSL::VFLAG       = vflag;
    // Only override the EmpCylSL cache-compression defaults when the
    // YAML config sets them
    if (H5compress) EmpCylSL::H5compress = *H5compress;
    if (H5shuffle ) EmpCylSL::H5shuffle  = *H5shuffle;

    // Convert dmodel string to lower case (deprojection model for EOF
    // basis construction)
    //
    std::transform(dmodel.begin(), dmodel.end(), dmodel.begin(),
		   [](unsigned char c){ return std::tolower(c); });
      
    // Convert mtype string to lower case (EmpCylSL spherical function
    // for EOF basis construction)
    //
    std::transform(mtype.begin(), mtype.end(), mtype.begin(),
		   [](unsigned char c){ return std::tolower(c); });

    // Convert dtype string to lower case (disk density function for
    // EOF conditioning)
    //
    std::transform(dtype.begin(), dtype.end(), dtype.begin(),
		   [](unsigned char c){ return std::tolower(c); });

    // Set EmpCylSL mtype.  This is the spherical function used to
    // generate the EOF basis.  If "deproject" is set, this will be
    // auto-set to the same as the deprojection model.  Otherwise,
    // this can be set independently to allow for different spherical
    // functions for the EOF basis

    // Set EmpCylSL mtype.  This is the spherical function used to
    // generate the EOF basis.
    //
    try {
      auto itm = EmpCylSL::EmpModelMap.find(mtype);
      EmpCylSL::mtype = itm->second;
    }
    catch (const std::out_of_range& err) {
      if (myid==0) {
	std::cout << "Cylindrical::initialize error parsing 'mtype' parameter in YAML config" << std::endl;
	std::cout << "Valid options are: ";
	for (auto p : EmpCylSL::EmpModelLabs) std::cout << p.second << " ";
	std::cout << "(not case sensitive)" << std::endl;
      }
      throw std::runtime_error("Cylindrical::initialize: invalid 'mtype' parameter in YAML config");
    }

    // Check for non-null cache file name.  This must be specified
    // to prevent recomputation and unexpected behavior.
    //
    if (not conf["cachename"]) {
      throw std::runtime_error
	("Cylindrical requires a specified 'cachename' in your YAML config\n"
	 "for consistency with previous invocations and existing coefficient\n"
	 "sets.  Please add explicitly add 'cachename: name' to your config\n"
	 "with new 'name' for creating a basis or an existing 'name' for\n"
	 "reading a previously generated basis cache\n");
    }

    // Make the empirical orthogonal basis instance
    //
    sl = std::make_shared<EmpCylSL>
      (nmaxfid, lmaxfid, mmax, nmax, bias*acyl, hcyl, ncylodd, cachename);
    
    // Set azimuthal harmonic order restriction?
    //
    if (mlim>=0)  sl->set_mlim(mlim);
    if (EVEN_M)   sl->setEven(EVEN_M);
    if (pcavar)  {
      sl->setSampT(sampT);
      sl->init_covar();
      sl->set_covar(true);
    }
    
    // Cache override for old Eigen cache
    //
    if (oldcache) sl->AllowOldCache();
    

    // Temporary muting of HDF5 error messages for EOF cache reading
#ifdef HDF5_QUIET
    H5E_auto2_t old_func;
    void* old_client_data;
    H5Eget_auto2(H5E_DEFAULT, &old_func, &old_client_data);

    // Mute HDF5 error messages
    H5Eset_auto2(H5E_DEFAULT, NULL, NULL);

    // For unmute, use:
    // H5Eset_auto2(H5E_DEFAULT, old_func, old_client_data);
#endif

    // Attempt to read EOF cache
    //
    int cache_status = sl->read_cache();

    std::map<DiskType, std::string> disk_type = {
      {DiskType::constant,    "constant"},
      {DiskType::gaussian,    "gaussian"},
      {DiskType::mn,          "mn"},
      {DiskType::exponential, "exponential"},
      {DiskType::doubleexpon, "doubleexpon"},
      {DiskType::diskbulge,   "diskbulge"},
      {DiskType::python,      "python"}
    };

    // Check for map entry, will throw if the key is not in the map.
    DTYPE = dtlookup.at(dtype);

    // Checking for cache consistency with current DiskType and Python
    // module (if applicable)
    //
    if (cache_status == 1) {

      try {
	// Open the cache file for reading the Python metadata
	//
	HighFive::File file(cachename, HighFive::File::ReadOnly);
    
	// mtype is already cached as "model" attribute in the HDF5
	// cache file, so we do not need to write it here.  We just
	// need to write the DiskType and Python metadata (if
	// applicable).
	//

	// Check that the DiskType for the cache matches the requested
	// DiskType If the DiskType attribute is missing from the
	// cache, this indicates thet the cache was created with an
	// older versions of the code that did not include the
	// DiskType attribute in the cache.  We should trigger a cache
	// recomputation in this case to be safe, but will let this
	// pass for backward compatibility with older caches.
	//
	if (!file.hasAttribute("DiskType")) {
	  if (myid==0) {
	      std::cout << "---- Cylindrical: DiskType attribute not found in cache file <" << cachename << ">. " << std::endl
			<< "---- This indicates that the cache was created with an older version of the" << std::endl
			<< "---- code that did not include the DiskType attribute in the cache. We" << std::endl
			<< "---- suggest deleting the old cache file to prevent this warning and rebuild" << std::endl
			<< "---- the cache, but we will continue..." << std::endl;
	  } else {
	    // Open existing DiskType attribute
	    //
	    auto read_attr = file.getAttribute("DiskType");

	    std::string loaded_dtype;
	    read_attr.read(loaded_dtype); 

	    DiskType disktype = dtlookup.at(loaded_dtype);

	    if (disktype != DTYPE) {
	      if (myid==0) {
		std::cout << "---- Cylindrical: DiskType for cache file <"
			  << cachename << "> is <"
			  << loaded_dtype << ">," << std::endl
			  << "which does not match the requested DiskType <"
			  << dtype << ">" << std::endl
			  << "---- Cylindrical: forcing cache recomputation"
			  << std::endl;
	      }
	      // Force cache recomputation
	      cache_status = 0;	
	    }
	    else if (disktype == DiskType::python) {

	      // If the DiskType is python, we also need to check that
	      // the Python module used to create the cache matches the
	      // current Python module to ensure consistency.  This tag
	      // should be present in the cache if it was created with a
	      // recent version of the code, but if it is missing we
	      // will trigger cache recomputation to ensure consistency
	      // with the current Python module.
	      if (file.hasAttribute("pythonDiskType") == false) {
		if (myid==0) {
		  std::cout << "---- Cylindrical: pythonDiskType attribute not found in cache file <" << cachename << ">. " << std::endl;
		  std::cout << "---- Cylindrical: this may be a logic error, trigger recomputation." << std::endl;
		}
		cache_status = 0;
	      } else {
		// Get the pyname attribute
		auto read_attr = file.getAttribute("pythonDiskType");
		
		std::vector<std::string> pyinfo;
		read_attr.read(pyinfo);
		
		std::string current_md5;
		
		// Get the md5sum for requested Python module
		try {
		  current_md5 = QuickDigest5::fileToHash(pyname + ".py");
		} catch (const std::runtime_error& e) {
		  if (myid==0)
		    std::cerr << "BiorthBasis::Cylindrical error: "
			      << e.what() << ", error compuing pyname md5sum"
			      << std::endl;
		}
	  
		// Check that the md5sums match for the current Python
		// module and the Python module used to create the
		// cache.  If they do not match, force cache
		// recomputation to ensure consistency with the current
		// Python module.
		if (current_md5 != pyinfo[1]) {
		  if (myid==0) {
		    std::cout << "---- Cylindrical: Python module for disk density has changed since cache creation." << std::endl
			      << "---- Current module: <" << pyname << ">, md5sum: " << current_md5 << std::endl
			      << "---- Cached module:  <" << pyinfo[0] << ">, md5sum: " << pyinfo[1]  << std::endl
			      << "---- Cylindrical: forcing cache recomputation to ensure consistency" << std::endl;
		  }
		  cache_status = 0;
		}
	      }
	    }
	  }

	  // Get the deproject attribute
	  //
	  if (cache_status == 1 and
	      EmpCylSL::mtype == EmpCylSL::EmpModel::Deproject) {

	    // Get the dmodel attribute
	    //
	    auto read_attr = file.getAttribute("ProjType");
	    std::string loaded_dmodel;
	    read_attr.read(loaded_dmodel);
	    
	    if (loaded_dmodel != dmodel) {
	      if (myid==0) {
		std::cout << "---- Cylindrical: dmodel for cache file <" << cachename << "> is <"
			  << loaded_dmodel << ">, which does not match the requested dmodel <"
			  << dmodel << ">" << std::endl
			  << "---- Cylindrical: forcing cache recomputation" << std::endl;
	      }
	      // Force cache recomputation
	      cache_status = 0;
	    }
	  }
	      
	  if (cache_status == 1 and dmodel == "python") {
	    // Get the Python info
	    //
	    if (!file.hasAttribute("pythonProjType")) {
	      // We should not be able to get here since the pythonProjType
	      // attribute is required for cache creation with the Python
	      if (myid==0) {
		std::cout << "---- Cylindrical: pythonProjType attribute not found in cache file <" << cachename << ">. " << std::endl;
		std::cout << "---- Cylindrical: this may be a logic error, trigger recomputation." << std::endl;
	      }

	      cache_status = 0;
		
	    } else {
	      // Get the pyproj attribute and md5 hash from the cache
	      auto read_attr = file.getAttribute("pythonProjType");
	      std::vector<std::string> pyinfo;
	      read_attr.read(pyinfo);
	      
	      std::string current_md5;
	      
	      // Get the md5sum for requested Python projection module
	      try {
		current_md5 = QuickDigest5::fileToHash(pyproj + ".py");
	      } catch (const std::runtime_error& e) {
		if (myid==0)
		  std::cerr << "BiorthBasis::Cylindrical error: "
			    << e.what() << ", error computing pyproj md5sum"
			    << std::endl;
	      }
	      // Check that the md5sums match for the current Python projection
	      //
	      if (current_md5 != pyinfo[1]) {
		if (myid==0) {
		  std::cout << "---- Cylindrical: Python module for deprojection has changed since cache creation." << std::endl
			    << "---- Current module: <" << pyproj << ">, md5sum: " << current_md5 << std::endl
			    << "---- Cached module:  <" << pyinfo[0] << ">, md5sum: " << pyinfo[1]  << std::endl
			    << "---- Cylindrical: forcing cache recomputation to ensure consistency" << std::endl;
		}
		cache_status = 0;
	      }
	    }
	  }
	  // End: DeprojType and Python module consistency checks with cache
	}
	// End: DiskType and Python module consistency checks with cache
      }
      catch (const HighFive::Exception& err) {
	if (myid==0) {
	  std::cerr << "---- Cylindrical: " << err.what() << std::endl;
	  std::cerr << "---- Cylindrical: forcing cache recomputation" << std::endl;
	}
	cache_status = 0;	// Fallback...
      }
    }

    if (cache_status == 0) {

      // Remake cylindrical basis
      //
      if (Ignore and myid==0) {
	std::cout << "---- BasisFactory: We have deprecated the 'ignore' parameter for the" << std::endl
		  << "----               Cylindrical class. If the cache file exists but does" << std::endl
		  << "----               not match the requested parameters, the old cache file" << std::endl
		  << "----               will be moved to a .bak file, a new basis will be re-" << std::endl
		  << "----               computed, and a new cache saved in its place.  Please" << std::endl
		  << "----               remove 'ignore' from your YAML configuration." << std::endl;
      }

      // Set DiskType.  This is the functional form for the disk used to
      // condition the basis.
      //
      try {
	if (myid==0) {		// Report DiskType
	  std::cout << "---- DiskType is <" << dtype << ">" << std::endl;

	  if (not sech2) {
	    switch (DTYPE) {
	    case DiskType::doubleexpon:
	    case DiskType::exponential:
	    case DiskType::diskbulge:
	      std::cout << "---- pyEXP assumes sech^2(z/(2h)) by default in v7.9.0 and later" << std::endl
			            << "---- Use the 'sech2: true' in your YAML config to use sech^2(z/(2h))" << std::endl
                  << "---- This warning will be removed in v7.10.0." << std::endl;
        break;
      default:
        break;
	    }
	  }
	}
      }
      catch (const std::out_of_range& err) {
	if (myid==0) {
	  std::cout << "DiskType error in configuraton file" << std::endl;
	  std::cout << "Valid options are: ";
	  for (auto v : dtlookup) std::cout << v.first << " ";
	  std::cout << std::endl;
	}
	throw std::runtime_error("Cylindrical::initialize: invalid DiskType");
      }

      // Check for and initialize the Python density type
      //
      if (DTYPE == DiskType::python) {
	pyDens = std::make_shared<DiskDensityFunc>(pyname);
      }

      // Use these user models to deproject for the EOF spherical basis
      //
      if (EmpCylSL::mtype == EmpCylSL::EmpModel::Deproject) {
	// The scale in EmpCylSL is assumed to be 1 so we compute the
	// height relative to the length
	//
	double H = sech2 ? 0.5*hcyl/acyl : hcyl/acyl;

	// The model instance (you can add others in DiskModels.H).
	// It's MN or Exponential if not MN.
	//
	EmpCylSL::AxiDiskPtr model;
	
	// Map legacy/short model names to canonical keys expected by dplookup
	//
	if (dmodel == "exp") {
	  dmodel = "exponential";
	}

	// Check for map entry
	//
	try {
	  PTYPE = dplookup.at(dmodel);
	
	  // Report DeprojType
	  if (myid==0) {
	    std::cout << "---- Deprojection type is <" << dmodel
		      << ">" << std::endl;
	  }
	}
	catch (const std::out_of_range& err) {
	  if (myid==0) {
	    std::cout << "DeprojType error in configuration file" << std::endl;
	    std::cout << "Valid options are: ";
	    for (auto v : dplookup) std::cout << v.first << " ";
	    std::cout << std::endl;
	  }
	  throw std::runtime_error("Cylindrical::initialize: invalid DiskModel");
	}

	if (PTYPE == DeprojType::mn) // Miyamoto-Nagai
	  model = std::make_shared<MNdisk>(1.0, H);
	else if (PTYPE == DeprojType::toomre) {
	  model = std::make_shared<Toomre>(1.0, H, 5.0);
	} else if (PTYPE == DeprojType::python) {
	  if (pyproj.empty()) {
	    if (myid==0) {
	      std::cout << "DeprojType is set to 'python' but no Python "
			<< "projection module name (pyname/pyproj) was provided."
			<< std::endl;
	    }
	    throw std::runtime_error(
	      "Cylindrical::initialize: DeprojType 'python' requires a "
	      "non-empty Python module name (pyname/pyproj).");
	  }
	  model = std::make_shared<AxiSymPyModel>(pyproj, 1.0);
	  if (myid==0)
	    std::cout << "---- Using AxiSymPyModel for deprojection from "
		      << "Python module <" << pyproj << ">" << std::endl;
	} else {		// Default to exponential
	  model = std::make_shared<Exponential>(1.0, H);
	}
	
	if (rwidth>0.0) {
	  model = std::make_shared<Truncated>(rtrunc/acyl,
					      rwidth/acyl,
					      model);
	  if (myid==0)
	    std::cout << "Made truncated model with R=" << rtrunc/acyl
		      << " and W=" << rwidth/acyl << std::endl;
	}
     
	sl->create_deprojection(H, rfactor, rnum, ncylr, model);
      }
    
      // Regenerate EOF from analytic density
      //
      std::function<double(double, double, double, int)> 
	f = [this](double R, double z, double phi, int M) -> double
	{
	  return this->dcond(R, z, phi, M);
	};

      sl->generate_eof(rnum, pnum, tnum, f);

      if (myid==0) {
	try {
	  // Open the cache file for writing the Python metadata
	  //
	  HighFive::File file(cachename, HighFive::File::ReadWrite);

	  // mtype is already cached as "model" attribute in the HDF5
	  // cache file, so we do not need to write it here.  We just
	  // need to write the DiskType and Python metadata (if
	  // applicable).
	  //
	  file.createAttribute("DiskType", dtype);

	  std::cout << "---- Cylindrical: writing DiskType <" << dtype
		    << "> to cache file <" << cachename << ">" << std::endl;
	  
	  // Write the md5sum for the Python module
	  if (DTYPE == DiskType::python) {
	    try {
	      std::vector<std::string> pyinfo =
		{pyname, QuickDigest5::fileToHash(pyname + ".py")};

	      file.createAttribute("pythonDiskType", pyinfo);

	      std::cout << "---- Cylindrical: writing pythonDiskType <" << pyname + ".py"
			<< "> to cache file <" << cachename << ">" << std::endl;
	  

	    } catch (const std::runtime_error& e) {
	      if (myid==0) {
		std::cerr << "BiorthBasis::Cylindrical error: "
			  << e.what()
			  << ", can not write the pyname and md5 hash to HDF5"
			  << std::endl;
	      }
	    }
	  }
	  
	  if (EmpCylSL::mtype == EmpCylSL::EmpModel::Deproject) {

	    file.createAttribute("ProjType", dmodel);
	    
	    if (PTYPE == DeprojType::python) {
	      try {
		std::vector<std::string> pyinfo =
		  {pyproj, QuickDigest5::fileToHash(pyproj + ".py")};

		file.createAttribute("pythonProjType", pyinfo);

		std::cout << "---- Cylindrical: writing pythonProjType <" << pyproj + ".py"
			  << "> to cache file <" << cachename << ">" << std::endl;
	      } catch (const std::runtime_error& e) {
		if (myid==0) {
		  std::cerr << "BiorthBasis::Cylindrical error: "
			    << e.what()
			    << ", can not write the pyinfo and md5 hash to HDF5"
			    << std::endl;
		}
	      }
	    }
	  }
	} catch (const HighFive::Exception& err) {
	  if (myid==0) {
	    std::cerr << err.what() << std::endl;
	    std::cerr << "Error writing metadata to cache file <" << cachename
		      << std::endl;
	  }
	}
	// Errors will prevent metadata from being written to the cache
      }
      // Only the root process should be updating the cache
    }

#ifdef HDF5_QUIET
    // Unmute HDF5 error messages
    H5Eset_auto2(H5E_DEFAULT, old_func, old_client_data);
#endif
    // Orthogonality sanity check
    //
    if (myid==0) orthoTest();

    // Set cylindrical coordindates
    //
    coordinates = Coord::Cylindrical;
  }

  
  // Evaluate in spherical coordinates
  std::vector<double> Cylindrical::sph_eval(double r, double cth, double phi)
  {
    double sth = sqrt(1.0 - cth*cth);
    double R   = r*sth;
    double z   = r*cth;
    
    double tdens0, tdens, tpotl0, tpotl, tpotR, tpotz, tpotp;
    
    sl->accumulated_eval(R, z, phi, tpotl0, tpotl, tpotR, tpotz, tpotp);

    tpotl0 *= G;		// Apply gravitational constant to
    tpotl  *= G;		// potential and forces
    tpotR  *= G;
    tpotz  *= G;
    tpotp  *= G;
    
    tdens = sl->accumulated_dens_eval(R, z, phi, tdens0);

    double tpotr = tpotR*R/r + tpotz*z/R ;
    double tpott = tpotR*z/r - tpotz*R/r ;

    return
      {tdens0, tdens-tdens0, tdens,
       tpotl0, tpotl-tpotl0, tpotl, tpotr, tpott, tpotp};
  }
  
  // Evaluate in cartesian coordinates
  std::vector<double> Cylindrical::crt_eval(double x, double y, double z)
  {
    double R = sqrt(x*x + y*y);
    double phi = atan2(y, x);

    double tdens0, tdens, tpotl0, tpotl, tpotR, tpotz, tpotp;

    sl->accumulated_eval(R, z, phi, tpotl0, tpotl, tpotR, tpotz, tpotp);

    tpotl0 *= G;		// Apply G to potential and forces
    tpotl  *= G;
    tpotR  *= G;
    tpotz  *= G;
    tpotp  *= G;
    
    tdens = sl->accumulated_dens_eval(R, z, phi, tdens0);

    double tpotx = 0.0;
    double tpoty = 0.0;
    if (R > 0.0) {
      tpotx = tpotR*x/R - tpotp*y/R;
      tpoty = tpotR*y/R + tpotp*x/R;
    }

    return
      {tdens0, tdens - tdens0, tdens,
       tpotl0, tpotl - tpotl0, tpotl, tpotx, tpoty, tpotz};
  }
  
  // Evaluate in cartesian coordinates
  void Cylindrical::computeAccel(double x, double y, double z,
				 Eigen::Ref<Eigen::Vector3d> acc)
  {
    // Shift and rotate to expansion frame
    Eigen::Vector3d pos {x, y, z};
    pos = coefrot * (pos - coefctr);
    x = pos(0);
    y = pos(1);
    z = pos(2);

    double R = sqrt(x*x + y*y);
    double phi = atan2(y, x);

    double tdens0, tdens, tpotl0, tpotl, tpotR, tpotz, tpotp;

    sl->accumulated_eval(R, z, phi, tpotl0, tpotl, tpotR, tpotz, tpotp);
    
    tdens = sl->accumulated_dens_eval(R, z, phi, tdens0);

    double tpotx = 0.0;
    double tpoty = 0.0;
    if (R > 0.0) {
      tpotx = tpotR*x/R - tpotp*y/R;
      tpoty = tpotR*y/R + tpotp*x/R;
    }

    // Apply G and rotate forces on return
    acc = coefrot.transpose() * Eigen::Vector3d(tpotx*G, tpoty*G, tpotz*G);
  }

  // Evaluate in cylindrical coordinates
  std::vector<double> Cylindrical::cyl_eval(double R, double z, double phi)
  {
    double tdens0, tdens, tpotl0, tpotl, tpotR, tpotz, tpotp, height;

    sl->accumulated_eval(R, z, phi, tpotl0, tpotl, tpotR, tpotz, tpotp);
    tdens = sl->accumulated_dens_eval(R, z, phi, tdens0);

    tpotl0 *= G;		// Apply G to potential and forces
    tpotl  *= G;
    tpotR  *= G;
    tpotz  *= G;
    tpotp  *= G;

    if (midplane) {
      height = sl->accumulated_midplane_eval(R, -colh*hcyl, colh*hcyl, phi);
      return
	{tdens0, tdens - tdens0, tdens,
	 tpotl0, tpotl - tpotl0, tpotl,
	 tpotR, tpotz, tpotp, height};
    } else {
      return
	{tdens0, tdens - tdens0, tdens,
	 tpotl0, tpotl - tpotl0, tpotl,
	 tpotR, tpotz, tpotp};
    }
  }
  
  void Cylindrical::accumulate(double x, double y, double z, double mass,
			       unsigned long indx)
  {
    double R   = sqrt(x*x + y*y);
    double phi = atan2(y, x);
    sl->accumulate(R, z, phi, mass, indx, 0, 0, pcavar);
  }
  
  void Cylindrical::reset_coefs(void)
  {
    sl->setup_accumulation();
  }
  
  void Cylindrical::load_coefs(CoefClasses::CoefStrPtr coef, double time)
  {
    CoefClasses::CylStruct* cf = dynamic_cast<CoefClasses::CylStruct*>(coef.get());

    cf->mmax   = mmax;
    cf->nmax   = nmax;
    cf->time   = time;

    G = cf->getGravConstant();

    Eigen::VectorXd cos1(nmax), sin1(nmax);

    // Initialize the values
    cos1.setZero();
    sin1.setZero();

    // Allocate the coefficient storage
    cf->store.resize((mmax+1)*nmax);

    // Create a new instance
    cf->initCoefMap(mmax+1, nmax);

    for (int m=0; m<=mmax; m++) {
      sl->get_coefs(m, cos1, sin1);

      for (int n=0; n<nmax; n++) {
	cf->getCoefs()(m, n) = {cos1(n), sin1(n)};
      }
    }
  }

  void Cylindrical::set_coefs(CoefClasses::CoefStrPtr coef)
  {
    if (not dynamic_cast<CoefClasses::CylStruct*>(coef.get()))
      throw std::runtime_error("Cylindrical::set_coefs: you must pass a CoefClasses::CylStruct");

    CoefClasses::CylStruct* cf = dynamic_cast<CoefClasses::CylStruct*>(coef.get());

    // Set gravitational constant
    //
    G = cf->getGravConstant();

    // Cache the current coefficient structure
    //
    coefret = coef;

    for (int m=0; m<=mmax; m++) { // Set to zero on m=0 call only--------+
      sl->set_coefs(m, cf->getCoefs().row(m).real(), cf->getCoefs().row(m).imag(), m==0);
    }

    // Assign center if need be
    //
    if (cf->ctr.size())
      coefctr = cf->ctr;
    else
      coefctr = {0.0, 0.0, 0.0};
  }

  void Cylindrical::make_coefs(void)
  {
    sl->make_coefficients(pcavar);
    if (pcavar) sl->make_covar();
  }
  
  
  Cylindrical::BasisArray Cylindrical::getBasis
  (double xmin, double xmax, int numR, double zmin, double zmax, int numZ,
   bool linear)
  {
    // Allocate storage
    BasisArray ret(mmax+1);
    for (auto & v : ret) {
      v.resize(nmax);
      for (auto & u : v) {
	u["potential"].resize(numR, numZ); // Potential
	u["density"  ].resize(numR, numZ); // Density
	u["rforce"   ].resize(numR, numZ); // Radial force
	u["zforce"   ].resize(numR, numZ); // Vertical force
      }
    }
    
    // Grid spacing
    double delR = (xmax - xmin)/std::max<int>(numR-1, 1);
    double delZ = (zmax - zmin)/std::max<int>(numZ-1, 1);

    // Return values
    double p, d, fr, fz, fp;

    // Now, evaluate the grid
    for (int m=0; m<=mmax; m++) {
      for (int n=0; n<nmax; n++) {
	for (int i=0; i<numR; i++) {
	  double R = xmin + delR*i;
	  if (not linear) R = pow(10.0, R);
	  for (int j=0; j<numZ; j++) {
	    double Z = zmin + delZ*j;
	    sl->get_all(m, n, R, Z, 0.0, p, d, fr, fz, fp);
	    ret[m][n]["potential"](i,j) = p;
	    ret[m][n]["density"  ](i,j) = d;
	    ret[m][n]["rforce"   ](i,j) = fr;
	    ret[m][n]["zforce"   ](i,j) = fz;
	  }
	}
      }
    }

    return ret;
  }

  const std::set<std::string>
  FlatDisk::valid_keys = {
    "nmaxfid",
    "rcylmin",
    "rcylmax",
    "numx",
    "numy",
    "numr",
    "NQDHT",
    "knots",
    "logr",
    "model",
    "biorth",
    "scale",
    "rmin",
    "rmax",
    "self_consistent",
    "NO_M0",
    "NO_M1",
    "EVEN_M",
    "M0_BACK",
    "M0_ONLY",
    "NO_MONO",
    "diskconf",
    "background",
    "ssfrac",
    "playback",
    "coefMaster",
    "Lmax",
    "Mmax",
    "nmax",
    "mmax",
    "mlim",
    "dof",
    "subsamp",
    "samplesz",
    "vtkfreq",
    "tksmooth",
    "tkcum",
    "tk_type",
    "cachename",
    "pcavar",
    "nint",
    "totalCovar",
    "fullCovar"
  };

  FlatDisk::FlatDisk(const YAML::Node& CONF) :
    BiorthBasis(CONF, "flatdisk")
  {
    initialize();
  }

  FlatDisk::FlatDisk(const std::string& confstr) :
    BiorthBasis(confstr, "flatdisk")
  {
    initialize();
  }

  void FlatDisk::init_covariance()
  {
    if (pcavar) {
	
      meanV.resize(sampT);
      for (auto& v : meanV) {
	v.resize(mmax+1);
	for (auto& vec : v) vec.resize(nmax);
      }

      covrV.resize(sampT);
      for (auto& v : covrV) {
	v.resize(mmax+1);
	for (auto& mat : v) mat.resize(nmax, nmax);
      }

      sampleCounts.resize(sampT);
      sampleMasses.resize(sampT);
      
      zero_covariance();
    }
  }

  void FlatDisk::zero_covariance()
  {
    for (int T=0; T<sampT; T++) {
      for (auto& v : meanV[T]) v.setZero();
      for (auto& v : covrV[T]) v.setZero();
    }

    sampleCounts.setZero();
    sampleMasses.setZero();
  }

  void FlatDisk::initialize()
  {
    // Basis identifier
    //
    BasisID = "FlatDisk";

    // Assign some defaults
    //
    cmap       = 1;
    mmax       = 6;
    nmax       = 18;
    
    // Check for unmatched keys
    //
    auto unmatched = YamlCheck(conf, valid_keys);
    if (unmatched.size())
      throw YamlConfigError("Basis::Basis::FlatDisk", "parameter", unmatched, __FILE__, __LINE__);
    
    // Default cachename, empty by default
    //
    std::string cachename;

    // Assign values from YAML
    //
    try {
      if (conf["cmap"])      cmap       = conf["cmap"].as<int>();
      if (conf["Lmax"])      mmax       = conf["Lmax"].as<int>(); // Proxy
      if (conf["Mmax"])      mmax       = conf["Mmax"].as<int>(); // Proxy
      if (conf["mmax"])      mmax       = conf["mmax"].as<int>();
      if (conf["nmax"])      nmax       = conf["nmax"].as<int>();
      
      if (conf["rcylmin"]) 
	rcylmin = conf["rcylmin"].as<double>();
      else
	rcylmin = 0.0;
      
      if (conf["rcylmax"]) 
	rcylmax = conf["rcylmax"].as<double>();
      else
	rcylmax = 10.0;
      
      N1 = 0;
      N2 = std::numeric_limits<int>::max();
      NO_M0 = NO_M1 = EVEN_M = M0_only = false;
      
      if (conf["N1"]   )     N1        = conf["N1"].as<bool>();
      if (conf["N2"]   )     N2        = conf["N2"].as<bool>();
      if (conf["NO_M0"])     NO_M0     = conf["NO_M0"].as<bool>();
      if (conf["NO_M1"])     NO_M1     = conf["NO_M1"].as<bool>();
      if (conf["EVEN_M"])    EVEN_M    = conf["EVEN_M"].as<bool>();
      if (conf["M0_ONLY"])   M0_only   = conf["M0_ONLY"].as<bool>();
      if (conf["pcavar"])    pcavar    = conf["pcavar"].as<bool>();
      if (conf["subsamp"])   sampT     = conf["subsamp"].as<int>();
      if (conf["samplesz"])  sampT     = conf["samplesz"].as<int>();

      sampT = std::max(1, sampT); // Sanity

      if (conf["subsamp"]) {
	if (myid==0)
	  std::cout << "---- FlatDisk: parameter 'subsamp' is deprecated. "
		    << "It works, but will be removed in version >= 7.11. "
		    << "Please use 'samplesz' instead."
		    << std::endl;
      }

    } 
    catch (YAML::Exception & error) {
      if (myid==0) std::cout << "Error parsing parameter stanza for <"
			     << name << ">: "
			     << error.what() << std::endl
			     << std::string(60, '-') << std::endl
			     << conf                 << std::endl
			     << std::string(60, '-') << std::endl;
      
      throw std::runtime_error("FlatDisk: error parsing YAML");
    }
    
    // Set cmapR and cmapZ defaults
    //
    if (not conf["cmapR"])   conf["cmapR"] = cmap;
    if (not conf["cmapZ"])   conf["cmapZ"] = cmap;
    
    // Set characteristic radius defaults
    //
    if (not conf["scale"])   conf["scale"]   = 1.0;

    // Check for non-null cache file name.  This must be specified
    // to prevent recomputation and unexpected behavior.
    //
    if (not conf["cachename"]) {
      throw std::runtime_error
	("FlatDisk requires a specified cachename in your YAML config\n"
	 "for consistency with previous invocations and existing coefficient\n"
	 "sets.  Please add explicitly add 'cachename: name' to your config\n"
	 "with new 'name' for creating a basis or an existing 'name' for\n"
	 "reading a previously generated basis cache\n");
    }

    // Finally, make the basis
    //
    ortho = std::make_shared<BiorthCyl>(conf);
    
    // Orthogonality sanity check
    //
    if (myid==0) orthoTest();

    // Get max threads
    //
    int nthrds = omp_get_max_threads();

    // Allocate memory
    //
    potd.resize(nthrds);
    potR.resize(nthrds);
    potZ.resize(nthrds);
    dend.resize(nthrds);

    for (auto & v : potd) v.resize(mmax+1, nmax);
    for (auto & v : potR) v.resize(mmax+1, nmax);
    for (auto & v : potZ) v.resize(mmax+1, nmax);
    for (auto & v : dend) v.resize(mmax+1, nmax);

    expcoef.resize(2*mmax+1, nmax);
    expcoef.setZero();
      
    work.resize(nmax);
      
    used = 0;

    // Set cylindrical coordindates
    //
    coordinates = Coord::Cylindrical;

    // Initialize covariance
    //
    if (pcavar) enableCoefCovariance(true, sampT);

  }
  
  void FlatDisk::reset_coefs(void)
  {
    if (expcoef.rows()>0 && expcoef.cols()>0) expcoef.setZero();
    totalMass = 0.0;
    used = 0;
    G = 1.0;
    if (pcavar) zero_covariance();
  }
  
  
  void FlatDisk::load_coefs(CoefClasses::CoefStrPtr coef, double time)
  {
    CoefClasses::CylStruct* cf = dynamic_cast<CoefClasses::CylStruct*>(coef.get());

    cf->mmax   = mmax;
    cf->nmax   = nmax;
    cf->time   = time;

    G = cf->getGravConstant();

    // Allocate the coefficient storage
    cf->store.resize((mmax+1)*nmax);

    // Make the coefficient map
    cf->initCoefMap(mmax+1, nmax);

    for (int m=0, m0=0; m<=mmax; m++) {
      for (int n=0; n<nmax; n++) {
	if (m==0)
	  cf->getCoefs()(m, n) = {expcoef(m0, n), 0.0};
	else
	  cf->getCoefs()(m, n) = {expcoef(m0, n), expcoef(m0+1, n)};
      }
      if (m==0) m0 += 1;
      else      m0 += 2;
    }
  }

  void FlatDisk::set_coefs(CoefClasses::CoefStrPtr coef)
  {
    // Sanity check on derived class type
    //
    if (not dynamic_cast<CoefClasses::CylStruct*>(coef.get()))
      throw std::runtime_error("FlatDisk::set_coefs: you must pass a CoefClasses::CylStruct");

    // Sanity check on dimensionality
    //
    {
      auto cc = dynamic_cast<CoefClasses::CylStruct*>(coef.get());
      auto cf = cc->getCoefs();
      int rows = cf.rows();
      int cols = cf.cols();
      if (rows != mmax+1 or cols != nmax) {
	std::ostringstream sout;
	sout << "FlatDisk::set_coefs: the basis has (mmax+1, nmax)=("
	     << mmax+1 << ", " << nmax
	     << "). The coef structure has (rows, cols)=("
	     << rows << ", " << cols << ")";
	  
	throw std::runtime_error(sout.str());
      }
    }
    
    CoefClasses::CylStruct* cf = dynamic_cast<CoefClasses::CylStruct*>(coef.get());
    auto & cc = cf->getCoefs();

    // Set gravitational constant
    //
    G = cf->getGravConstant();

    // Cache the current coefficient structure
    //
    coefret = coef;

    // Assign internal coefficient table (doubles) from the complex struct
    //
    for (int m=0, m0=0; m<=mmax; m++) {
      for (int n=0; n<nmax; n++) {
	if (m==0)
	  expcoef(m0,   n) = cc(m, n).real();
	else {
	  expcoef(m0,   n) = cc(m, n).real();
	  expcoef(m0+1, n) = cc(m, n).imag();
	}
      }
      if (m==0) m0 += 1;
      else      m0 += 2;
    }

    // Assign center if need be
    //
    if (cf->ctr.size())
      coefctr = cf->ctr;
    else
      coefctr = {0.0, 0.0, 0.0};
  }

  void FlatDisk::accumulate(double x, double y, double z, double mass,
			    unsigned long indx)
  {
    // Normalization factors
    //
    constexpr double norm0 = 1.0;
    constexpr double norm1 = M_SQRT2;

    //======================
    // Compute coefficients 
    //======================
    
    double R2 = x*x + y*y;
    double R  = sqrt(R2);
    
    // Get thread id
    int tid = omp_get_thread_num();

    if (R < ortho->getRtable() and fabs(z) < ortho->getRtable()) {
    
      // Update counters
      used++;
      totalMass += mass;
    
      double phi = atan2(y, x);

      ortho->get_pot(potd[tid], R, 0.0);
    
      // Sample index for pcavar
      int T = 0;
      if (pcavar) {
	T = used % sampT;
	sampleCounts(T) += 1;
	sampleMasses(T) += mass;
      }

      // M loop
      for (int m=0, moffset=0; m<=mmax; m++) {
	
	double ccos = cos(phi*m);
	double ssin = sin(phi*m);

	// Coefficient accumulation
	if (m==0) {
	  for (int n=0; n<nmax; n++) {
	    expcoef(moffset, n) += potd[tid](m, n)* mass * norm0;
	  }
	  
	  moffset++;
	}
	else {
	  for (int n=0; n<nmax; n++) {
	    expcoef(moffset  , n) += ccos * potd[tid](m, n) * mass * norm1;
	    expcoef(moffset+1, n) += ssin * potd[tid](m, n) * mass * norm1;
	  }
	  moffset+=2;
	}

	// Covariance and subsample accumulation
	if (pcavar) {
	  Eigen::VectorXcd g = std::complex<double>(ccos, ssin) *
	    potd[tid].row(m).transpose() * norm0;
	  
	  meanV[T][m].noalias() += g * mass;
	  covrV[T][m].noalias() += g * g.adjoint() * mass;
	}
      }
    }
    
  }
  
  void FlatDisk::make_coefs()
  {
    if (use_mpi) {
      
      MPI_Allreduce(MPI_IN_PLACE, &used, 1, MPI_INT,
		    MPI_SUM, MPI_COMM_WORLD);
      
      for (int m=0; m<2*mmax+1; m++) {
	work = expcoef.row(m);
	MPI_Allreduce(MPI_IN_PLACE, work.data(), nmax, MPI_DOUBLE,
		      MPI_SUM, MPI_COMM_WORLD);
	expcoef.row(m) = work;
      }
    }
  }
  
  std::vector<double>FlatDisk::cyl_eval(double R, double z, double phi)
  {
    // Get thread id
    int tid = omp_get_thread_num();

    // Fixed values
    constexpr double norm0 = 1.0;
    constexpr double norm1 = M_SQRT2;

    double den0=0, den1=0, pot0=0, pot1=0, rpot=0, zpot=0, ppot=0;

    // Off grid evaluation
    if (R>ortho->getRtable() or fabs(z)>ortho->getRtable()) {
      double r2 = R*R + z*z;
      double r  = sqrt(r2);
      // Apply G to potential and forces
      pot0 = -G*totalMass/r;
      rpot = -G*totalMass*R/(r*r2 + 10.0*std::numeric_limits<double>::min());
      zpot = -G*totalMass*z/(r*r2 + 10.0*std::numeric_limits<double>::min());
      
      return {den0, den1, den0+den1, pot0, pot1, pot0+pot1, rpot, zpot, ppot};
    }

    // Get the basis fields
    //
    ortho->get_dens   (dend[tid],  R, z);
    ortho->get_pot    (potd[tid],  R, z);
    ortho->get_rforce (potR[tid],  R, z);
    ortho->get_zforce (potZ[tid],  R, z);
    
    // m loop
    //
    for (int m=0, moffset=0; m<=mmax; m++) {
      
      if (m==0 and NO_M0)        { moffset++;    continue; }
      if (m==1 and NO_M1)        { moffset += 2; continue; }
      if (EVEN_M and m/2*2 != m) { moffset += 2; continue; }
      if (m>0 and M0_only)       break;

      if (m==0) {
	for (int n=std::max<int>(0, N1); n<=std::min<int>(nmax-1, N2); n++) {
	  den0 += expcoef(0, n) * dend[tid](0, n) * norm0;
	  pot0 += expcoef(0, n) * potd[tid](0, n) * norm0;
	  rpot += expcoef(0, n) * potR[tid](0, n) * norm0;
	  zpot += expcoef(0, n) * potZ[tid](0, n) * norm0;
	}
	
	moffset++;
      } else {
	double cosm = cos(phi*m), sinm = sin(phi*m);
	double vc, vs;

	vc = vs = 0.0;
	for (int n=std::max<int>(0, N1); n<=std::min<int>(nmax-1, N2); n++) {
	  vc += expcoef(moffset+0, n) * dend[tid](m, n);
	  vs += expcoef(moffset+1, n) * dend[tid](m, n);
	}
	
	den1 += (vc*cosm + vs*sinm) * norm1;
      
	vc = vs = 0.0;
	for (int n=std::max<int>(0, N1); n<=std::min<int>(nmax-1, N2); n++) {
	  vc += expcoef(moffset+0, n) * potd[tid](m, n);
	  vs += expcoef(moffset+1, n) * potd[tid](m, n);
	}
	
	pot1 += ( vc*cosm + vs*sinm) * norm1;
	ppot += (-vc*sinm + vs*cosm) * m * norm1;

	vc = vs = 0.0;
	for (int n=std::max<int>(0, N1); n<=std::min<int>(nmax-1, N2); n++) {
	  vc += expcoef(moffset+0, n) * potR[tid](m, n);
	  vs += expcoef(moffset+1, n) * potR[tid](m, n);
	}

	rpot += (vc*cosm + vs*sinm) * norm1;
	
	vc = vs = 0.0;
	for (int n=std::max<int>(0, N1); n<=std::min<int>(nmax-1, N2); n++) {
	  vc += expcoef(moffset+0, n) * potZ[tid](m, n);
	  vs += expcoef(moffset+1, n) * potZ[tid](m, n);
	}

	zpot += (vc*cosm + vs*sinm) * norm1;

	moffset +=2;
      }
    }

    den0 *= -1.0;
    den1 *= -1.0;
    pot0 *= -G;			// Apply G to potential and forces
    pot1 *= -G;
    rpot *= -G;
    zpot *= -G;
    ppot *= -G;

    return {den0, den1, den0+den1, pot0, pot1, pot0+pot1, rpot, zpot, ppot};
  }

  void FlatDisk::computeAccel(double x, double y, double z, 
			      Eigen::Ref<Eigen::Vector3d> acc)
  {
    // Shift and rotate to expansion frame
    Eigen::Vector3d pos {x, y, z};
    pos = coefrot * (pos - coefctr);
    x = pos(0);
    y = pos(1);
    z = pos(2);

    // Get thread id
    int tid = omp_get_thread_num();

    // Fixed values
    constexpr double norm0 = 0.5*M_2_SQRTPI/M_SQRT2;
    constexpr double norm1 = 0.5*M_2_SQRTPI;

    // Compute polar coordinates
    double R   = std::sqrt(x*x + y*y);
    double phi = std::atan2(y, x);
    

    double rpot=0, zpot=0, ppot=0;

    // Off grid evaluation
    if (R>ortho->getRtable() or fabs(z)>ortho->getRtable()) {
      double r2 = R*R + z*z;
      double r  = sqrt(r2);

      // Apply G to forces
      rpot = -G*totalMass*R/(r*r2 + 10.0*std::numeric_limits<double>::min());
      zpot = -G*totalMass*z/(r*r2 + 10.0*std::numeric_limits<double>::min());
      
      acc = coefrot.transpose() * Eigen::Vector3d(rpot, ppot, zpot);
    }

    // Get the basis fields
    //
    ortho->get_pot    (potd[tid],  R, z);
    ortho->get_rforce (potR[tid],  R, z);
    ortho->get_zforce (potZ[tid],  R, z);
    
    // m loop
    //
    for (int m=0, moffset=0; m<=mmax; m++) {
      
      if (m==0 and NO_M0)        { moffset++;    continue; }
      if (m==1 and NO_M1)        { moffset += 2; continue; }
      if (EVEN_M and m/2*2 != m) { moffset += 2; continue; }
      if (m>0 and M0_only)       break;

      if (m==0) {
	for (int n=std::max<int>(0, N1); n<=std::min<int>(nmax-1, N2); n++) {
	  rpot += expcoef(0, n) * potR[tid](0, n) * norm0;
	  zpot += expcoef(0, n) * potZ[tid](0, n) * norm0;
	}
	
	moffset++;
      } else {
	double cosm = cos(phi*m), sinm = sin(phi*m);
	double vc, vs;

	vc = vs = 0.0;
	for (int n=std::max<int>(0, N1); n<=std::min<int>(nmax-1, N2); n++) {
	  vc += expcoef(moffset+0, n) * potd[tid](m, n);
	  vs += expcoef(moffset+1, n) * potd[tid](m, n);
	}
	
	ppot += (-vc*sinm + vs*cosm) * m * norm1;

	vc = vs = 0.0;
	for (int n=std::max<int>(0, N1); n<=std::min<int>(nmax-1, N2); n++) {
	  vc += expcoef(moffset+0, n) * potR[tid](m, n);
	  vs += expcoef(moffset+1, n) * potR[tid](m, n);
	}

	rpot += (vc*cosm + vs*sinm) * norm1;
	
	vc = vs = 0.0;
	for (int n=std::max<int>(0, N1); n<=std::min<int>(nmax-1, N2); n++) {
	  vc += expcoef(moffset+0, n) * potZ[tid](m, n);
	  vs += expcoef(moffset+1, n) * potZ[tid](m, n);
	}

	zpot += (vc*cosm + vs*sinm) * norm1;

	moffset +=2;
      }
    }

    rpot *= -G;			// Apply G to forces
    zpot *= -G;
    ppot *= -G;

    double potx = 0.0;
    double poty = 0.0;
    if (R > 0.0) {
      potx = rpot*x/R - ppot*y/R;
      poty = rpot*y/R + ppot*x/R;
    }

    acc = coefrot.transpose() * Eigen::Vector3d(potx, poty, zpot);
  }


  std::vector<double> FlatDisk::sph_eval(double r, double costh, double phi)
  {
    // Cylindrical coords
    //
    double sinth = sqrt(fabs(1.0 - costh*costh));
    double R = r*sinth, z = r*costh;

    auto v = cyl_eval(R, z, phi);
  
    // Spherical force element converstion
    //
    double potr = v[6]*sinth + v[7]*costh;
    double pott = v[6]*costh - v[7]*sinth;

    return {v[0], v[1], v[2], v[3], v[4], v[5], potr, pott, v[8]};
  }

  std::vector<double> FlatDisk::crt_eval(double x, double y, double z)
  {
    // Cylindrical coords from Cartesian
    //
    double R = sqrt(x*x + y*y) + 1.0e-18;
    double phi = atan2(y, x);

    auto v = cyl_eval(R, z, phi);

    double potx = v[6]*x/R - v[8]*y/R;
    double poty = v[6]*y/R + v[8]*x/R;

    return {v[0], v[1], v[2], v[3], v[4], v[5], potx, poty, v[7]};
  }

  std::vector<Eigen::MatrixXd> FlatDisk::orthoCheck(int knots)
  {
    return ortho->orthoCheck();
  }
  

  FlatDisk::BasisArray FlatDisk::getBasis
  (double logxmin, double logxmax, int numgrid)
  {
    // Assing return storage
    BasisArray ret(mmax+1);
    for (auto & v : ret) {
      v.resize(nmax);
      for (auto & u : v) {
	u["potential"].resize(numgrid); // Potential
	u["density"  ].resize(numgrid); // Density
	u["rforce"   ].resize(numgrid); // Radial force
      }
    }

    // Radial grid spacing
    double dx = (logxmax - logxmin)/(numgrid-1);

    // Basis storage
    Eigen::MatrixXd tabpot, tabden, tabrfc;

    // Evaluate on the plane
    for (int i=0; i<numgrid; i++) {
      ortho->get_pot   (tabpot, pow(10.0, logxmin + dx*i), 0.0);
      ortho->get_dens  (tabden, pow(10.0, logxmin + dx*i), 0.0);
      ortho->get_rforce(tabrfc, pow(10.0, logxmin + dx*i), 0.0);
      for (int m=0; m<=mmax; m++) {
	for (int n=0; n<nmax; n++){
	  ret[m][n]["potential"](i) = tabpot(m, n);
	  ret[m][n]["density"  ](i) = tabden(m, n);
	  ret[m][n]["rforce"   ](i) = tabrfc(m, n);
	}
      }
    }
    
    return ret;
  }

  const std::set<std::string>
  CBDisk::valid_keys = {
    "self_consistent",
    "NO_M0",
    "NO_M1",
    "EVEN_M",
    "M0_BACK",
    "M0_ONLY",
    "NO_MONO",
    "background",
    "playback",
    "coefMaster",
    "scale",
    "Lmax",
    "Mmax",
    "nmax",
    "mmax",
    "mlim",
    "dof",
    "subsamp",
    "samplesz",
    "vtkfreq",
    "tksmooth",
    "tkcum",
    "tk_type"
  };

  CBDisk::CBDisk(const YAML::Node& CONF) :
    BiorthBasis(CONF, "CBDisk")
  {
    initialize();
  }

  CBDisk::CBDisk(const std::string& confstr) :
    BiorthBasis(confstr, "CBDisk")
  {
    initialize();
  }

  void CBDisk::initialize()
  {
    // Basis identifier
    //
    BasisID = "CBDisk";

    // Assign some defaults
    //
    mmax       = 6;
    nmax       = 18;
    scale      = 1.0;
    
    // Check for unmatched keys
    //
    auto unmatched = YamlCheck(conf, valid_keys);
    if (unmatched.size())
      throw YamlConfigError("Basis::Basis::CBDisk", "parameter", unmatched, __FILE__, __LINE__);
    
    // Assign values from YAML
    //
    try {
      if (conf["Lmax"])      mmax       = conf["Lmax"].as<int>(); // Proxy
      if (conf["Mmax"])      mmax       = conf["Mmax"].as<int>(); // Proxy
      if (conf["mmax"])      mmax       = conf["mmax"].as<int>();
      if (conf["nmax"])      nmax       = conf["nmax"].as<int>();
      if (conf["scale"])     scale      = conf["scale"].as<double>();
      
      N1 = 0;
      N2 = std::numeric_limits<int>::max();
      NO_M0 = NO_M1 = EVEN_M = M0_only = false;
      
      if (conf["N1"]   )     N1        = conf["N1"].as<bool>();
      if (conf["N2"]   )     N2        = conf["N2"].as<bool>();
      if (conf["NO_M0"])     NO_M0     = conf["NO_M0"].as<bool>();
      if (conf["NO_M1"])     NO_M1     = conf["NO_M1"].as<bool>();
      if (conf["EVEN_M"])    EVEN_M    = conf["EVEN_M"].as<bool>();
      if (conf["M0_ONLY"])   M0_only   = conf["M0_ONLY"].as<bool>();
    } 
    catch (YAML::Exception & error) {
      if (myid==0) std::cout << "Error parsing parameter stanza for <"
			     << name << ">: "
			     << error.what() << std::endl
			     << std::string(60, '-') << std::endl
			     << conf                 << std::endl
			     << std::string(60, '-') << std::endl;
      
      throw std::runtime_error("CBDisk: error parsing YAML");
    }
    
    // Set characteristic radius defaults
    //
    if (not conf["scale"])   conf["scale"]   = 1.0;

    // Potential, force, and density scaling
    //
    fac1 = pow(scale, -0.5);
    fac2 = pow(scale, -1.5);

    // Orthogonality sanity check
    //
    if (myid==0) orthoTest();

    // Get max threads
    //
    int nthrds = omp_get_max_threads();

    // Allocate memory
    //
    potd.resize(nthrds);
    potR.resize(nthrds);
    dend.resize(nthrds);

    for (auto & v : potd) v.resize(mmax+1, nmax);
    for (auto & v : potR) v.resize(mmax+1, nmax);
    for (auto & v : dend) v.resize(mmax+1, nmax);

    expcoef.resize(2*mmax+1, nmax);
    expcoef.setZero();
      
    work.resize(nmax);
      
    used = 0;

    // Set cylindrical coordindates
    //
    coordinates = Coord::Cylindrical;
  }
  
  // Get potential
  void CBDisk::get_pot(Eigen::MatrixXd& tab, double r)
  {
    tab.resize(mmax+1, nmax);
    Eigen::VectorXd a(nmax);
    for (int m=0; m<=mmax; m++) {
      potl(m, r/scale, a);
      tab.row(m) = a;
    }
    tab *= fac1;
  }

  // Get density
  void CBDisk::get_dens(Eigen::MatrixXd& tab, double r)
  {
    tab.resize(mmax+1, nmax);
    Eigen::VectorXd a(nmax);
    for (int m=0; m<=mmax; m++) {
      dens(m, r/scale, a);
      tab.row(m) = a;
    }
    tab *= fac2;
  }

  // Get force
  void CBDisk::get_force(Eigen::MatrixXd& tab, double r)
  {
    tab.resize(mmax+1, nmax);
    Eigen::VectorXd a(nmax);
    for (int m=0; m<=mmax; m++) {
      dpot(m, r/scale, a);
      tab.row(m) = a;
    }
    tab *= fac1/scale;
  }

  //  Routines for computing biorthonormal pairs based on 
  //  Clutton-Brock's 2-dimensional series
  //
  double CBDisk::phif(const int n, const int m, const double r)
  {
    // By recurrance relation
    //
    double r2 = r*r;
    double fac = 1.0/(1.0 + r2);
    double cur = sqrt(fac);

    for (int mm=1; mm<=m; mm++) cur *= fac*(2*mm - 1);

    if (n==0) return cur;
  
    double curl1 = cur;
    double curl2;
  
    fac *= r2 - 1.0;
    cur *= fac*(2*m+1);

    if (n==1) return cur;

    for (int nn=2; nn<=n; nn++) {
      curl2 = curl1;
      curl1 = cur;
      cur   = (2.0 + (double)(2*m-1)/nn)*fac*curl1 - 
	(1.0 + (double)(2*m-1)/nn)*curl2;
    }
    
    return cur;
  }

  double CBDisk::potl(const int n, const int m, const double r)
  {
    return pow(r, m) * phif(n, m, r)/sqrt(norm(n, m));
  }

  double CBDisk::dpot(const int n, const int m, const double r)
  {
    double ret = dphi(n, m, r);
    if (m) ret = (phif(n, m, r)*m/r + ret) * pow(r, m);
    return ret/sqrt(norm(n, m));
  }
  
  double CBDisk::dphi(const int n, const int m, const double r)
  {
    double ret = phif(n, m+1, r);
    if (n>0) ret -= 2.0*phif(n-1, m+1, r);
    if (n>1) ret += phif(n-2, m+1, r);
    return -r*ret;
  }


  // By recurrance relation
  //
  void CBDisk::potl(const int m, const double r, Eigen::VectorXd& a)
  {
    a.resize(nmax);

    double pfac = pow(r, m);
  
    double r2  = r*r;
    double fac = 1.0/(1.0 + r2);
    double cur = sqrt(fac);
    
    for (int mm=1; mm<=m; mm++) cur *= fac*(2*mm - 1);
    
    a(0) = pfac*cur;
    
    if (nmax>0) {
      
      double curl1 = cur;
      double curl2;
      
      fac *= r2 - 1.0;
      cur *= fac*(2*m+1);
      
      a(1) = pfac*cur;
      
      for (int nn=2; nn<nmax; nn++) {
	curl2 = curl1;
	curl1 = cur;
	cur = (2.0 + (double)(2*m-1)/nn)*fac*curl1 - 
	  (1.0 + (double)(2*m-1)/nn)*curl2;
	a(nn) = pfac*cur;
      }
    }
    
    for (int n=0; n<nmax; n++) a(n) /= sqrt(norm(n, m));
    
    return;
  }

  // By recurrance relation
  //
  void CBDisk::dpot(const int m, const double r, Eigen::VectorXd& a)
  {
    a.resize(nmax);
    potl(m, r, a);
    a *= static_cast<double>(m)/r;

    Eigen::VectorXd b(nmax);
    potl(m+1, r, b);

    for (int n=0; n<nmax; n++) {
      a(n) -= b(n);
      if (n>0) a(n) += 2.0*b(n-1);
      if (n>1) a(n) -= b(n-2);
    }
  }
  
  double CBDisk::dens(int n, int m, double r)
  {
    double f = 0.5/sqrt(norm(n, m))/M_PI;
    
    if (n>=2) 
      return f*pow(r, m)*(phif(n, m+1, r) - phif(n-2, m+1, r));
    else
      return f*pow(r, m)*phif(n, m+1, r);
  }

  
  void CBDisk::dens(int mm, double r, Eigen::VectorXd& a)
  {
    a.resize(nmax);
  
    double pfac = pow(r, (double)mm+1.0e-20);
    
    int m = mm + 1;
    double r2 = r*r;
    double fac = 1.0/(1.0 + r2);
    double cur = sqrt(fac);
    
    for (int M=1; M<=m; M++) cur *= fac*(2*M - 1);

    a(0) = pfac*cur;

    if (nmax>0) {
  
      double curl1 = cur;
      double curl2;
      
      fac *= r2 - 1.0;
      cur *= fac*(2*m+1);
      
      a(1) = pfac*cur;
      
      for (int nn=2; nn<nmax; nn++) {
	curl2 = curl1;
	curl1 = cur;
	cur = (2.0 + (double)(2*m-1)/nn)*fac*curl1 - 
	  (1.0 + (double)(2*m-1)/nn)*curl2;
	a(nn) = pfac*cur;
      }
      
      for (int nn=nmax-1; nn>1; nn--)
	a(nn) -= a(nn-2);
    }
  
    for (int n=0; n<nmax; n++) a(n) *= 0.5/sqrt(norm(n, mm))/M_PI;

    return;
  }
  

  double CBDisk::norm(int n, int m)
  {
  double ans = 1.0;
  
  for (int i=n+1; i<=n+2*m; i++) ans *= i;

  return pow(0.5, 2*m+1)*ans;
  }
  
  std::vector<Eigen::MatrixXd> CBDisk::orthoCheck(int num)
  {
    const double tol = 1.0e-4;
    LegeQuad lq(num);

    std::vector<Eigen::MatrixXd> ret(mmax+1);
    for (auto & v : ret) v.resize(nmax, nmax);

    double Rmax = scale*100.0;

    for (int m=0; m<=mmax; m++) {

      ret[m].setZero();

      for (int i=0; i<num; i++) {
	double r = lq.knot(i) * Rmax, fac = lq.weight(i) * Rmax;
	Eigen::VectorXd vpot, vden;
      
	potl(m, r/scale, vpot);
	dens(m, r/scale, vden);

	for (int j=0; j<nmax; j++) {
	  for (int k=0; k<nmax; k++) {
	    ret[m](j, k) += fac * vpot(j) * vden(k) * r * 2.0*M_PI * fac1*fac2;
	  }
	}
      }
    }

    // DEBUG
    std::ofstream out("orthoCheck.dat");
    out << "scale=" << scale << " fac1=" << fac1 << " fac2=" << fac2 << std::endl;
    for (int m=0; m<=mmax; m++) {
      out << std::string(80, '-') << std::endl
	  << "---- m=" << m       << std::endl
	  << std::string(80, '-') << std::endl
	  << ret[m]               << std::endl
	  << std::string(80, '-') << std::endl << std::endl;
    }
    // END DEBUG

    return ret;
  }

  void CBDisk::reset_coefs(void)
  {
    if (expcoef.rows()>0 && expcoef.cols()>0) expcoef.setZero();
    totalMass = 0.0;
    used = 0;
    G = 1.0;
  }
  
  
  void CBDisk::load_coefs(CoefClasses::CoefStrPtr coef, double time)
  {
    CoefClasses::CylStruct* cf = dynamic_cast<CoefClasses::CylStruct*>(coef.get());

    cf->mmax   = mmax;
    cf->nmax   = nmax;
    cf->time   = time;

    G = cf->getGravConstant();

    // Allocate the coefficient storage
    cf->store.resize((mmax+1)*nmax);

    // Make the coefficient map
    cf->initCoefMap(mmax+1, nmax);

    for (int m=0, m0=0; m<=mmax; m++) {
      for (int n=0; n<nmax; n++) {
	if (m==0)
	  cf->getCoefs()(m, n) = {expcoef(m0, n), 0.0};
	else
	  cf->getCoefs()(m, n) = {expcoef(m0, n), expcoef(m0+1, n)};
      }
      if (m==0) m0 += 1;
      else      m0 += 2;
    }
  }

  void CBDisk::set_coefs(CoefClasses::CoefStrPtr coef)
  {
    // Sanity check on derived class type
    //
    if (not dynamic_cast<CoefClasses::CylStruct*>(coef.get()))
      throw std::runtime_error("CBDisk::set_coefs: you must pass a CoefClasses::CylStruct");

    // Sanity check on dimensionality
    //
    {
      auto cc = dynamic_cast<CoefClasses::CylStruct*>(coef.get());
      auto cf = cc->getCoefs();
      int rows = cf.rows();
      int cols = cf.cols();
      if (rows != mmax+1 or cols != nmax) {
	std::ostringstream sout;
	sout << "CBDisk::set_coefs: the basis has (mmax+1, nmax)=("
	     << mmax+1 << ", " << nmax
	     << "). The coef structure has (rows, cols)=("
	     << rows << ", " << cols << ")";
	  
	throw std::runtime_error(sout.str());
      }
    }
    
    CoefClasses::CylStruct* cf = dynamic_cast<CoefClasses::CylStruct*>(coef.get());
    auto & cc = cf->getCoefs();

    // Set gravitational constant
    //
    G = cf->getGravConstant();

    // Cache the current coefficient structure
    coefret = coef;

    // Assign internal coefficient table (doubles) from the complex struct
    //
    for (int m=0, m0=0; m<=mmax; m++) {
      for (int n=0; n<nmax; n++) {
	if (m==0)
	  expcoef(m0,   n) = cc(m, n).real();
	else {
	  expcoef(m0,   n) = cc(m, n).real();
	  expcoef(m0+1, n) = cc(m, n).imag();
	}
      }
      if (m==0) m0 += 1;
      else      m0 += 2;
    }

    // Assign center if need be
    //
    if (cf->ctr.size())
      coefctr = cf->ctr;
    else
      coefctr = {0.0, 0.0, 0.0};
  }

  void CBDisk::accumulate(double x, double y, double z, double mass,
			  unsigned long int idx)
  {
    // Normalization factors
    //
    constexpr double norm0 = 1.0;
    constexpr double norm1 = M_SQRT2;

    //======================
    // Compute coefficients 
    //======================
    
    double R2 = x*x + y*y;
    double R  = sqrt(R2);
    
    // Get thread id
    int tid = omp_get_thread_num();

    // Update counters
    used++;
    totalMass += mass;
    
    double phi = atan2(y, x);

    get_pot(potd[tid], R);
    
    // M loop
    for (int m=0, moffset=0; m<=mmax; m++) {
	
      if (m==0) {
	for (int n=0; n<nmax; n++) {
	  expcoef(moffset, n) += potd[tid](m, n)* mass * norm0;
	}
	
	moffset++;
      }
      else {
	double ccos = cos(phi*m);
	double ssin = sin(phi*m);
	for (int n=0; n<nmax; n++) {
	  expcoef(moffset  , n) += ccos * potd[tid](m, n) * mass * norm1;
	  expcoef(moffset+1, n) += ssin * potd[tid](m, n) * mass * norm1;
	}
	moffset+=2;
      }
    }
  }
  
  void CBDisk::make_coefs()
  {
    if (use_mpi) {
      
      MPI_Allreduce(MPI_IN_PLACE, &used, 1, MPI_INT,
		    MPI_SUM, MPI_COMM_WORLD);
      
      for (int m=0; m<2*mmax+1; m++) {
	work = expcoef.row(m);
	MPI_Allreduce(MPI_IN_PLACE, work.data(), nmax, MPI_DOUBLE,
		      MPI_SUM, MPI_COMM_WORLD);
	expcoef.row(m) = work;
      }
    }
  }
  
  std::vector<double> CBDisk::cyl_eval(double R, double z, double phi)
  {
    // Get thread id
    int tid = omp_get_thread_num();

    // Fixed values
    constexpr double norm0 = 1.0;
    constexpr double norm1 = M_SQRT2;

    double den0=0, den1=0, pot0=0, pot1=0, rpot=0, zpot=0, ppot=0;

    // Get the basis fields
    //
    get_dens  (dend[tid], R);
    get_pot   (potd[tid], R);
    get_force (potR[tid], R);
    
    // m loop
    //
    for (int m=0, moffset=0; m<=mmax; m++) {
      
      if (m==0 and NO_M0)        { moffset++;    continue; }
      if (m==1 and NO_M1)        { moffset += 2; continue; }
      if (EVEN_M and m/2*2 != m) { moffset += 2; continue; }
      if (m>0 and M0_only)       break;

      if (m==0) {
	for (int n=std::max<int>(0, N1); n<=std::min<int>(nmax-1, N2); n++) {
	  den0 += expcoef(0, n) * dend[tid](0, n) * norm0;
	  pot0 += expcoef(0, n) * potd[tid](0, n) * norm0;
	  rpot += expcoef(0, n) * potR[tid](0, n) * norm0;
	}
	
	moffset++;
      } else {
	double cosm = cos(phi*m), sinm = sin(phi*m);
	double vc, vs;

	vc = vs = 0.0;
	for (int n=std::max<int>(0, N1); n<=std::min<int>(nmax-1, N2); n++) {
	  vc += expcoef(moffset+0, n) * dend[tid](m, n);
	  vs += expcoef(moffset+1, n) * dend[tid](m, n);
	}
	
	den1 += (vc*cosm + vs*sinm) * norm1;
      
	vc = vs = 0.0;
	for (int n=std::max<int>(0, N1); n<=std::min<int>(nmax-1, N2); n++) {
	  vc += expcoef(moffset+0, n) * potd[tid](m, n);
	  vs += expcoef(moffset+1, n) * potd[tid](m, n);
	}
	
	pot1 += ( vc*cosm + vs*sinm) * norm1;
	ppot += (-vc*sinm + vs*cosm) * m * norm1;

	vc = vs = 0.0;
	for (int n=std::max<int>(0, N1); n<=std::min<int>(nmax-1, N2); n++) {
	  vc += expcoef(moffset+0, n) * potR[tid](m, n);
	  vs += expcoef(moffset+1, n) * potR[tid](m, n);
	}

	rpot += (vc*cosm + vs*sinm) * norm1;
	
	moffset +=2;
      }
    }

    den0 *= -1.0;
    den1 *= -1.0;
    pot0 *= -G;			// Apply G to potential and forces
    pot1 *= -G;
    rpot *= -G;
    ppot *= -G;

    return {den0, den1, den0+den1, pot0, pot1, pot0+pot1, rpot, zpot, ppot};
  }


  void CBDisk::computeAccel(double x, double y, double z,
			    Eigen::Ref<Eigen::Vector3d> acc)
  {
    // Shift and rotate to expansion frame
    Eigen::Vector3d pos {x, y, z};
    pos = coefrot * (pos - coefctr);
    x = pos(0);
    y = pos(1);
    z = pos(2);

    // Get thread id
    int tid = omp_get_thread_num();

    // Fixed values
    constexpr double norm0 = 1.0;
    constexpr double norm1 = M_SQRT2;

    double R   = std::sqrt(x*x + y*y);
    double phi = std::atan2(y, x);

    double rpot=0, zpot=0, ppot=0;

    // Get the basis fields
    //
    get_pot   (potd[tid], R);
    get_force (potR[tid], R);
    
    // m loop
    //
    for (int m=0, moffset=0; m<=mmax; m++) {
      
      if (m==0 and NO_M0)        { moffset++;    continue; }
      if (m==1 and NO_M1)        { moffset += 2; continue; }
      if (EVEN_M and m/2*2 != m) { moffset += 2; continue; }
      if (m>0 and M0_only)       break;

      if (m==0) {
	for (int n=std::max<int>(0, N1); n<=std::min<int>(nmax-1, N2); n++) {
	  rpot += expcoef(0, n) * potR[tid](0, n) * norm0;
	}
	
	moffset++;
      } else {
	double cosm = cos(phi*m), sinm = sin(phi*m);
	double vc, vs;

	vc = vs = 0.0;
	for (int n=std::max<int>(0, N1); n<=std::min<int>(nmax-1, N2); n++) {
	  vc += expcoef(moffset+0, n) * potd[tid](m, n);
	  vs += expcoef(moffset+1, n) * potd[tid](m, n);
	}
	
	ppot += (-vc*sinm + vs*cosm) * m * norm1;

	vc = vs = 0.0;
	for (int n=std::max<int>(0, N1); n<=std::min<int>(nmax-1, N2); n++) {
	  vc += expcoef(moffset+0, n) * potR[tid](m, n);
	  vs += expcoef(moffset+1, n) * potR[tid](m, n);
	}

	rpot += (vc*cosm + vs*sinm) * norm1;
	
	moffset +=2;
      }
    }

    // Apply G to forces
    rpot *= -G;
    ppot *= -G;

    double potx = 0.0;
    double poty = 0.0;
    if (R > 0.0) {
      potx = rpot*x/R - ppot*y/R;
      poty = rpot*y/R + ppot*x/R;
    }

    acc = coefrot.transpose() * Eigen::Vector3d(potx, poty, zpot);
  }


  std::vector<double> CBDisk::sph_eval(double r, double costh, double phi)
  {
    // Cylindrical coords
    //
    double sinth = sqrt(fabs(1.0 - costh*costh));
    double R = r*sinth, z = r*costh;

    auto v = cyl_eval(R, z, phi);
  
    // Spherical force element converstion
    //
    double potr = v[6]*sinth + v[7]*costh;
    double pott = v[6]*costh - v[7]*sinth;

    return {v[0], v[1], v[2], v[3], v[4], v[5], potr, pott, v[8]};
  }

  std::vector<double> CBDisk::crt_eval(double x, double y, double z)
  {
    // Cylindrical coords from Cartesian
    //
    double R = sqrt(x*x + y*y) + 1.0e-18;
    double phi = atan2(y, x);

    auto v = cyl_eval(R, z, phi);

    double potx = v[6]*x/R - v[8]*y/R;
    double poty = v[6]*y/R + v[8]*x/R;

    return {v[0], v[1], v[2], v[3], v[4], v[5], potx, poty, v[7]};
  }

  CBDisk::BasisArray CBDisk::getBasis
  (double logxmin, double logxmax, int numgrid)
  {
    // Assing return storage
    BasisArray ret(mmax+1);
    for (auto & v : ret) {
      v.resize(nmax);
      for (auto & u : v) {
	u["potential"].resize(numgrid); // Potential
	u["density"  ].resize(numgrid); // Density
	u["rforce"   ].resize(numgrid); // Radial force
      }
    }

    // Radial grid spacing
    double dx = (logxmax - logxmin)/(numgrid-1);

    // Basis storage
    Eigen::MatrixXd tabpot, tabden, tabrfc;

    // Evaluate on the plane
    for (int i=0; i<numgrid; i++) {
      get_pot  (tabpot, pow(10.0, logxmin + dx*i));
      get_dens (tabden, pow(10.0, logxmin + dx*i));
      get_force(tabrfc, pow(10.0, logxmin + dx*i));
      for (int m=0; m<=mmax; m++) {
	for (int n=0; n<nmax; n++){
	  ret[m][n]["potential"](i) = tabpot(m, n);
	  ret[m][n]["density"  ](i) = tabden(m, n);
	  ret[m][n]["rforce"   ](i) = tabrfc(m, n);
	}
      }
    }
    
    return ret;
  }

  const std::set<std::string>
  Slab::valid_keys = {
    "nmaxx",
    "nmaxy",
    "nmaxz",
    "nminx",
    "nminy",
    "Lx",
    "Ly",
    "hslab",
    "zmax",
    "ngrid",
    "cmap",
    "type",
    "knots",
    "verbose",
    "method",
    "no_even",
    "no_odd",
    "self_consistent",
    "pcavar",
    "samplesz",
    "orthochk",
    "cachename"
  };

  Slab::Slab(const YAML::Node& CONF) : BiorthBasis(CONF, "slab")
  {
    initialize();

    // Initialize covariance
    //
    if (pcavar) enableCoefCovariance(true, sampT);
  }

  Slab::Slab(const std::string& confstr) : BiorthBasis(confstr, "slab")
  {
    initialize();

    // Initialize covariance
    //
    if (pcavar) enableCoefCovariance(true, sampT);
  }

  void Slab::initialize()
  {
    // Basis identifier
    //
    BasisID = "Slab";

    nminx = 0;
    nminy = 0;

    nmaxx = 6;
    nmaxy = 6;
    nmaxz = 6;

    knots = 40;

    // Check orthogonality (false by default because of its long
    // runtime and very low utility)
    //
    bool check = false;

    // Check for unmatched keys
    //
    auto unmatched = YamlCheck(conf, valid_keys);
    if (unmatched.size())
      throw YamlConfigError("Basis::Basis::Slab", "parameter", unmatched, __FILE__, __LINE__);
    
    // Default cachename, empty by default
    //
    std::string cachename;

    // Assign values from YAML
    //
    try {
      if (conf["nminx"])      nminx = conf["nminx"].as<int>();
      if (conf["nminy"])      nminy = conf["nminy"].as<int>();
      
      if (conf["nmaxx"])      nmaxx = conf["nmaxx"].as<int>();
      if (conf["nmaxy"])      nmaxy = conf["nmaxy"].as<int>();
      if (conf["nmaxz"])      nmaxz = conf["nmaxz"].as<int>();
      
      if (conf["Lx"   ])      Lx    = conf["Lx"   ].as<double>();
      if (conf["Ly"   ])      Ly    = conf["Ly"   ].as<double>();

      if (conf["hslab"])      hslab = conf["hslab"].as<double>();
      if (conf["zmax" ])      zmax  = conf["zmax" ].as<double>();
      if (conf["ngrid"])      ngrid = conf["ngrid"].as<int>();
      if (conf["cmap" ])      cmap  = conf["cmap" ].as<std::string>();
      if (conf["type" ])      type  = conf["type" ].as<std::string>();

      if (conf["no_even"])  no_even = conf["no_even"].as<bool>();
      if (conf["no_odd"] )   no_odd = conf["no_odd" ].as<bool>();

      if (conf["knots"])      knots = conf["knots"].as<int>();

      if (conf["orthochk"])   check = conf["orthochk"].as<bool>();

      if (conf["pcavar"])    pcavar = conf["pcavar"].as<bool>();
      if (conf["samplesz"])   sampT = conf["samplesz"].as<int>();

      if (conf["cachename"])  cachename = conf["cachename"].as<std::string>();
    } 
    catch (YAML::Exception & error) {
      if (myid==0) std::cout << "Error parsing parameter stanza for <"
			     << name << ">: "
			     << error.what() << std::endl
			     << std::string(60, '-') << std::endl
			     << conf                 << std::endl
			     << std::string(60, '-') << std::endl;
      
      throw std::runtime_error("Slab: error parsing YAML");
    }
    
    // Check for non-null cache file name.  This must be specified
    // to prevent recomputation and unexpected behavior.
    //
    if (cachename.size() == 0) {
      throw std::runtime_error
	("SlabSL requires a specified cachename in your YAML config\n"
	 "for consistency with previous invocations and existing coefficient\n"
	 "sets.  Please add explicitly add 'cachename: name' to your config\n"
	 "with new 'name' for creating a basis or an existing 'name' for\n"
	 "reading a previously generated basis cache\n");
    }

    // Slab size sanity check
    //
    if (Lx <= 0.0 or Ly <= 0.0) {
      std::ostringstream msg;
      msg << "SlabSL: Lx=" << Lx << " and Ly=" << Ly
	  << " must be greater than zero!";
      throw std::runtime_error(msg.str());
    }

    // Finally, make the basis
    //
    SLGridSlab::mpi  = 0;
    SLGridSlab::ZBEG = 0.0;
    SLGridSlab::ZEND = 0.1;
    SLGridSlab::H    = hslab;
  
    int nnmax = (nmaxx > nmaxy) ? nmaxx : nmaxy;

    ortho = std::make_shared<SLGridSlab>(nnmax, nmaxz, ngrid, zmax, cachename,
					 cmap, type, false, Lx, Ly);

    // Orthogonality sanity check
    //
    if (check and myid==0) orthoTest();

    // Get max threads
    //
    int nthrds = omp_get_max_threads();

    imx = 2*nmaxx + 1;		// x wave numbers
    imy = 2*nmaxy + 1;		// y wave numbers
    imz = nmaxz;		// z basis count

    normXY = 1.0/sqrt(Lx*Ly);	// Horizontal normalization

    // Coefficient tensor
    //
    expcoef.resize(imx, imy, imz);
    expcoef.setZero();
      
    used = 0;

    // Set cartesian coordindates
    //
    coordinates = Coord::Cartesian;
  }
  
  void Slab::reset_coefs(void)
  {
    expcoef.setZero();
    totalMass = 0.0;
    used = 0;
    G = 1.0;
  }
  
  
  void Slab::load_coefs(CoefClasses::CoefStrPtr coef, double time)
  {
    auto cf = dynamic_cast<CoefClasses::SlabStruct*>(coef.get());

    cf->nmaxx   = nmaxx;
    cf->nmaxy   = nmaxy;
    cf->nmaxz   = nmaxz;
    cf->time    = time;

    G = cf->getGravConstant();

    cf->allocate();
    cf->setCoefs(expcoef);
  }

  void Slab::set_coefs(CoefClasses::CoefStrPtr coef)
  {
    // Sanity check on derived class type
    //
    if (not dynamic_cast<CoefClasses::SlabStruct*>(coef.get()))
      throw std::runtime_error("Slab::set_coefs: you must pass a CoefClasses::SlabStruct");

    // Sanity check on dimensionality
    //
    {
      auto cc = dynamic_cast<CoefClasses::SlabStruct*>(coef.get());
      auto d  = cc->getCoefs().dimensions();
      if (d[0] != 2*nmaxx+1 or d[1] != 2*nmaxy+1 or d[2] != nmaxz) {
	std::ostringstream sout;
	sout << "Slab::set_coefs: the basis has (2*nmaxx+1, 2*nmaxy+1, nmaxz)=("
	     << 2*nmaxx+1 << ", " 
	     << 2*nmaxy+1 << ", " 
	     << nmaxz
	     << "). The coef structure has dimension=("
	     << d[0] << ", " << d[1] << ", " << d[2] << ")";
	  
	throw std::runtime_error(sout.str());
      }
    }
    
    auto cf = dynamic_cast<CoefClasses::SlabStruct*>(coef.get());
    expcoef = cf->getCoefs();

    // Set gravitational constant
    //
    G = cf->getGravConstant();

    // Cache the current coefficient structure
    //
    coefret = coef;

    coefctr = {0.0, 0.0, 0.0};
  }

  void Slab::accumulate(double x, double y, double z, double mass,
			unsigned long int idx)
  {
    // Wrap positions into the periodic slab.
    x -= Lx*std::floor(x/Lx);
    y -= Ly*std::floor(y/Ly);

    // Update counters
    used++;

    // Storage for basis evaluation
    Eigen::VectorXd zpot(nmaxz);

    Eigen::VectorXcd g;
    if (pcavar) {
      g.resize(imx*imy*imz);
      g.setZero();
    }

    // Loop indices
    int ix, iy;

    // Leading constants for biorthogonality
    const double norm = -4.0*M_PI * normXY;

    // Recursion multipliers
    std::complex<double> stepx = exp(-kfac*x/Lx), facx;
    std::complex<double> stepy = exp(-kfac*y/Ly), facy;
   
    // Initial values
    std::complex<double> startx = exp(static_cast<double>(nmaxx)*kfac*x/Lx);
    std::complex<double> starty = exp(static_cast<double>(nmaxy)*kfac*y/Ly);
    
    for (facx=startx, ix=0; ix<imx; ix++, facx*=stepx) {
      
      // Wave number
      int ii = ix - nmaxx;
      int iix = abs(ii);
      
      for (facy=starty, iy=0; iy<imy; iy++, facy*=stepy) {
	
	// Wave number
	int jj = iy - nmaxy;
	int iiy = abs(jj);
	
	if (iix > nmaxx) {
	  std::cerr << "Out of bounds: iix=" << ii << std::endl;
	}
	if (iiy > nmaxy) {
	  std::cerr << "Out of bounds: iiy=" << jj << std::endl;
	}
	
	// Evaluate basis
	ortho->get_pot(zpot, z, iix, iiy);

	for (int iz=0; iz<imz; iz++) {
	  expcoef(ix, iy, iz) += norm*mass*facx*facy*zpot[iz];
	  if (pcavar) g[index1D(ix, iy, iz)] = norm*facx*facy*zpot[iz];
	}
      }
    }

    if (pcavar) {
      // Sample index for pcavar
      int T = 0;
      T = used % sampT;
      sampleCounts(T) += 1;
      sampleMasses(T) += mass;
      //
      meanV[T].noalias() += g * mass;
      if (covar) {
	if (diagcov) dvarV[T].noalias() += g.cwiseProduct(g.conjugate()) * mass;
	else         covrV[T].noalias() += g * g.adjoint() * mass;
      }
    }
  }
  
  void Slab::make_coefs()
  {
    if (use_mpi) {
      
      MPI_Allreduce(MPI_IN_PLACE, &used, 1, MPI_INT,
		    MPI_SUM, MPI_COMM_WORLD);
      
      MPI_Allreduce(MPI_IN_PLACE, expcoef.data(), expcoef.size(),
		    MPI_CXX_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD);
    }
  }
  
  std::tuple<double, double, double, double, double>
  Slab::eval(double x, double y, double z)
  {
    // Loop indices
    //
    int ix, iy, iz;

    // Working values
    //
    std::complex<double> facx, facy, fac, facf, facd;

    // Return values
    //
    std::complex<double> accx(0.0), accy(0.0), accz(0.0), potl(0.0), dens(0.0);
    
    // Recursion multipliers
    //
    std::complex<double> stepx = exp(kfac*x/Lx);
    std::complex<double> stepy = exp(kfac*y/Ly);

    // Initial values (note sign change)
    //
    std::complex<double> startx = exp(-static_cast<double>(nmaxx)*kfac*x/Lx);
    std::complex<double> starty = exp(-static_cast<double>(nmaxy)*kfac*y/Ly);
    
    Eigen::VectorXd vpot(nmaxz), vfrc(nmaxz), vden(nmaxz);

    for (facx=startx, ix=0; ix<imx; ix++, facx*=stepx) {
      
      // Compute wavenumber; recall that the coefficients are stored
      // as follows: -nmax,-nmax+1,...,0,...,nmax-1,nmax
      //
      int ii = ix - nmaxx;
      int iix = abs(ii);
      
      for (facy=starty, iy=0; iy<imy; iy++, facy*=stepy) {
	
	int jj = iy - nmaxy;
	int iiy = abs(jj);
	
	if (iix > nmaxx) {
	  std::cerr << "Out of bounds: ii=" << ii << std::endl;
	}
	if (iiy > nmaxy) {
	  std::cerr << "Out of bounds: jj=" << jj << std::endl;
	}
	
	ortho->get_pot  (vpot, z, iix, iiy);
	ortho->get_force(vfrc, z, iix, iiy);
	ortho->get_dens (vden, z, iix, iiy);

	
	for (int iz=0; iz<imz; iz++) {
	  
	  fac  = facx*facy*vpot[iz]*expcoef(ix, iy, iz) * normXY;
	  facf = facx*facy*vfrc[iz]*expcoef(ix, iy, iz) * normXY;
	  facd = facx*facy*vden[iz]*expcoef(ix, iy, iz) * normXY;
	  
	  // Limit to minimum wave number
	  //
	  if (abs(ii)<nminx || abs(jj)<nminy) continue;
	  
	  potl +=  fac;
	  dens +=  facd;
	  accx += -kfac/Lx*static_cast<double>(ii)*fac;
	  accy += -kfac/Ly*static_cast<double>(jj)*fac;
	  accz += -facf;
	  
	}
      }
    }

    return {potl.real(), dens.real(), accx.real(), accy.real(), accz.real()};
  }


  void Slab::computeAccel(double x, double y, double z,
			  Eigen::Ref<Eigen::Vector3d> acc)
  {
    // Shift and rotate to expansion frame
    Eigen::Vector3d pos {x, y, z};
    pos = coefrot * (pos - coefctr);
    x = pos(0);
    y = pos(1);
    z = pos(2);

    // Loop indices
    //
    int ix, iy, iz;

    // Working values
    //
    std::complex<double> facx, facy, fac, facf;

    // Return values
    //
    std::complex<double> accx(0.0), accy(0.0), accz(0.0);
    
    // Recursion multipliers
    //
    std::complex<double> stepx = exp(kfac*x/Lx);
    std::complex<double> stepy = exp(kfac*y/Ly);

    // Initial values (note sign change)
    //
    std::complex<double> startx = exp(-static_cast<double>(nmaxx)*kfac*x/Lx);
    std::complex<double> starty = exp(-static_cast<double>(nmaxy)*kfac*y/Ly);
    
    Eigen::VectorXd vpot(nmaxz), vfrc(nmaxz);

    for (facx=startx, ix=0; ix<imx; ix++, facx*=stepx) {
      
      // Compute wavenumber; recall that the coefficients are stored
      // as follows: -nmax,-nmax+1,...,0,...,nmax-1,nmax
      //
      int ii = ix - nmaxx;
      int iix = abs(ii);
      
      for (facy=starty, iy=0; iy<imy; iy++, facy*=stepy) {
	
	int jj = iy - nmaxy;
	int iiy = abs(jj);
	
	if (iix > nmaxx) {
	  std::cerr << "Out of bounds: ii=" << ii << std::endl;
	}
	if (iiy > nmaxy) {
	  std::cerr << "Out of bounds: jj=" << jj << std::endl;
	}
	
	ortho->get_pot  (vpot, z, iix, iiy);
	ortho->get_force(vfrc, z, iix, iiy);

	
	for (int iz=0; iz<imz; iz++) {
	  
	  if (ii != 0 or jj != 0) {
	    if (no_even and iz%2==0) continue;
	    if (no_odd  and iz%2==1) continue;
	  }

	  fac  = facx*facy*vpot[iz]*expcoef(ix, iy, iz) * normXY;
	  facf = facx*facy*vfrc[iz]*expcoef(ix, iy, iz) * normXY;
	  
	  // Limit to minimum wave number
	  //
	  if (abs(ii)<nminx || abs(jj)<nminy) continue;
	  
	  accx += -kfac/Lx*static_cast<double>(ii)*fac;
	  accy += -kfac/Ly*static_cast<double>(jj)*fac;
	  accz += -facf;
	  
	}
      }
    }

    // Apply G to forces on return and rotate to caller frame
    acc = coefrot.transpose() *
      Eigen::Vector3d(G*accx.real(), G*accy.real(), G*accz.real());
  }


  std::vector<double> Slab::crt_eval(double x, double y, double z)
  {
    // Get thread id
    int tid = omp_get_thread_num();

    auto [pot, den, frcx, frcy, frcz] = eval(x, y, z);

    // Apply G to potential and forces on return
    return {0, den, den, 0, pot*G, pot*G, frcx*G, frcy*G, frcz*G};
  }

  std::vector<double> Slab::cyl_eval(double R, double z, double phi)
  {
    // Get thread id
    int tid = omp_get_thread_num();

    // Cartesian from Cylindrical coordinates
    double x = R*cos(phi), y = R*sin(phi);

    auto [pot, den, frcx, frcy, frcz] = eval(x, y, z);

    double potR =  frcx*cos(phi) + frcy*sin(phi);
    double potp = -frcx*sin(phi) + frcy*cos(phi);
    double potz =  frcz;

    potR *= -G;			// Apply G to forces
    potp *= -G;
    potz *= -G;

    // Apply Go to potential on return
    return {0, den, den, 0, pot*G, pot*G, potR, potz, potp};
  }

  std::vector<double> Slab::sph_eval(double r, double costh, double phi)
  {
    // Get thread id
    int tid = omp_get_thread_num();

    // Spherical from Cylindrical coordinates
    double sinth = sqrt(fabs(1.0 - costh*costh));
    double x = r*cos(phi)*sinth, y = r*sin(phi)*sinth, z = r*costh;

    auto [pot, den, frcx, frcy, frcz] = eval(x, y, z);

    double potr =  frcx*cos(phi)*sinth + frcy*sin(phi)*sinth + frcz*costh;
    double pott =  frcx*cos(phi)*costh + frcy*sin(phi)*costh - frcz*sinth;
    double potp = -frcx*sin(phi)       + frcy*cos(phi);

    potr *= -G;			// Apply G to forces
    pott *= -G;
    potp *= -G;
    
    // Apply G to potential on return
    return {0, den, den, 0, pot*G, pot*G, potr, pott, potp};
  }


  Slab::BasisArray Slab::getBasis
  (double zmin, double zmax, int numgrid)
  {
    // Assign storage for returned basis array.  The Maximum
    // wavenumber for the SLGridSlab is the maximum of the X and Y
    // wavenumbers.
    int nnmax = std::max<int>(nmaxx, nmaxy);

    BasisArray ret (nnmax+1);	// X wavenumbers
    for (auto & v1 : ret) {
      v1.resize(nnmax+1);	// Y wavenumbers

      for (auto & v2 : v1) {
	v2.resize(nmaxz);	// Z basis

	for (auto & u : v2) {
	  u["potential"].resize(numgrid); // Potential
	  u["density"  ].resize(numgrid); // Density
	  u["zforce"   ].resize(numgrid); // Vertical force
	}
      }
    }

    // Vertical grid spacing
    double dz = (zmax - zmin)/(numgrid-1);

    // Basis evaluation storage
    Eigen::VectorXd vpot(nmaxz), vfrc(nmaxz), vden(nmaxz);

    // Construct the tensor
    for (int ix=0; ix<=nnmax; ix++) {
      
      for (int iy=0; iy<=nnmax; iy++) {
      
	for (int i=0; i<numgrid; i++) {

	  double z = zmin + dz*i;

	  ortho->get_pot  (vpot, z, ix, iy);
	  ortho->get_force(vfrc, z, ix, iy);
	  ortho->get_dens (vden, z, ix, iy);

	  for (int n=0; n<nmaxz; n++){
	    ret[ix][iy][n]["potential"](i) = vpot(n);
	    ret[ix][iy][n]["density"  ](i) = vden(n);
	    ret[ix][iy][n]["zforce"   ](i) = vfrc(n);
	  }
	}
      }
    }
    
    // Return the tensor
    return ret;
  }

  std::vector<Eigen::MatrixXd> Slab::orthoCheck(int knots)
  {
    return ortho->orthoCheck();
  }
  
  void Slab::init_covariance()
  {
    if (pcavar) {

      int jmax = imx * imy * imz;

      meanV.resize(sampT);
      for (auto& v : meanV) {
	v.resize(jmax);
      }

      if (covar) {
	if (diagcov) {
	  dvarV.resize(sampT);
	  for (auto& v : dvarV) {
	    v.resize(jmax);
	  }
	} else {
	  covrV.resize(sampT);
	  for (auto& v : covrV) {
	    v.resize(jmax, jmax);
	  }
	}
      } else {
	covrV.clear();
	dvarV.clear();
      }

      sampleCounts.resize(sampT);
      sampleMasses.resize(sampT);
      
      zero_covariance();
    }
  }


  void Slab::zero_covariance()
  {
    for (int T=0; T<sampT; T++) {
      meanV[T].setZero();
      if (covar) {
	if (diagcov) dvarV[T].setZero();
	else         covrV[T].setZero();
      }
    }

    sampleCounts.setZero();
    sampleMasses.setZero();
  }

  unsigned Slab::index1D(int kx, int ky, int kz)
  {
    if (kx < 0 or kx > 2*nmaxx) {
      std::ostringstream sout;
      sout << "Slab::index1D: x index [" << kx << "] must be in [0, "
	   << 2*nmaxx << "]";
      throw std::runtime_error(sout.str());
    }

    if (ky < 0 or ky > 2*nmaxy) {
      std::ostringstream sout;
      sout << "Slab::index1D: y index [" << ky << "] must be in [0, "
	   << 2*nmaxy << "]";
      throw std::runtime_error(sout.str());
    }

    if (kz < 0 or kz >= nmaxz) {
      std::ostringstream sout;
      sout << "Slab::index1D: z index [" << kz << "] must be in [0, "
	   << nmaxz-1 << "]";
      throw std::runtime_error(sout.str());
    }

    return
      kx*(2*nmaxy+1)*nmaxz +
      ky*nmaxz +
      kz;
  }

  std::tuple<int, int, int> Slab::index3D(unsigned indx)
  {
    // Sanity check
    //
    if (indx >= imx*imy*imz) {
      std::ostringstream sout;
      sout << "Slab::index3D: index [" << indx << "] must be in 0 <= indx < " << imx*imy*imz;
      throw std::runtime_error(sout.str());
    }

    // Compute the 3d index
    //
    int ix = indx/(imy*imz);
    int iy = (indx - ix*imy*imz)/imz;
    int iz = indx - ix*imy*imz - iy*imz;
  
    return {ix, iy, iz};
  }

  const std::set<std::string>
  Cube::valid_keys = {
    "nminx",
    "nminy",
    "nminz",
    "nmaxx",
    "nmaxy",
    "nmaxz",
    "knots",
    "verbose",
    "orthochk",
    "method",
    "pcavar",
    "subsamp",
    "samplesz",
    "nint",
    "totalCovar",
    "fullCovar"
  };

  Cube::Cube(const YAML::Node& CONF) : BiorthBasis(CONF, "cube")
  {
    initialize();

    // Initialize covariance
    //
    if (pcavar) enableCoefCovariance(true, sampT);

  }

  Cube::Cube(const std::string& confstr) : BiorthBasis(confstr, "cube")
  {
    initialize();

    // Initialize covariance
    //
    if (pcavar) enableCoefCovariance(true, sampT);
  }

  void Cube::initialize()
  {
    // Basis identifier
    //
    BasisID = "Cube";

    nminx = 0;
    nminy = 0;
    nminz = 0;

    nmaxx = 6;
    nmaxy = 6;
    nmaxz = 6;

    knots = 40;

    // Check orthogonality (false by default because of its long
    // runtime and very low utility)
    //
    bool check = false;

    // Check for unmatched keys
    //
    auto unmatched = YamlCheck(conf, valid_keys);
    if (unmatched.size())
      throw YamlConfigError("Basis::Basis::Cube", "parameter", unmatched, __FILE__, __LINE__);
    
    // Default cachename, empty by default
    //
    std::string cachename;

    // Assign values from YAML
    //
    try {
      if (conf["nminx"])      nminx  = conf["nminx"   ].as<int>();
      if (conf["nminy"])      nminy  = conf["nminy"   ].as<int>();
      if (conf["nminz"])      nminz  = conf["nminz"   ].as<int>();
      
      if (conf["nmaxx"])      nmaxx  = conf["nmaxx"   ].as<int>();
      if (conf["nmaxy"])      nmaxy  = conf["nmaxy"   ].as<int>();
      if (conf["nmaxz"])      nmaxz  = conf["nmaxz"   ].as<int>();
      
      if (conf["knots"])      knots  = conf["knots"   ].as<int>();

      if (conf["orthochk"])   check  = conf["orthochk"].as<bool>();

      if (conf["pcavar"])     pcavar = conf["pcavar"  ].as<bool>();
      if (conf["subsamp"])    sampT  = conf["subsamp" ].as<int>();
      if (conf["samplesz"])   sampT  = conf["samplesz"].as<int>();

      if (conf["subsamp"]) {
	if (myid==0)
	  std::cout << "---- Cube: parameter 'subsamp' is deprecated. "
		    << "It works, but will be removed in version >= 7.11. "
		    << "Please use 'samplesz' instead."
		    << std::endl;
      }

    } 
    catch (YAML::Exception & error) {
      if (myid==0) std::cout << "Error parsing parameter stanza for <"
			     << name << ">: "
			     << error.what() << std::endl
			     << std::string(60, '-') << std::endl
			     << conf                 << std::endl
			     << std::string(60, '-') << std::endl;
      
      throw std::runtime_error("Cube: error parsing YAML");
    }
    
    // Finally, make the basis
    //
    ortho = std::make_shared<BiorthCube>(conf);
    
    // Orthogonality sanity check
    //
    if (check and myid==0) orthoTest();

    // Get max threads
    //
    int nthrds = omp_get_max_threads();

    // Total number of wavenumbers
    //
    Itot = (2*nmaxx + 1) * (2*nmaxy + 1) * (2*nmaxz + 1);

    expcoef.resize(2*nmaxx+1, 2*nmaxy+1, 2*nmaxz+1);
    expcoef.setZero();
      
    // Counters
    //
    used = 0;
    totalMass = 0.0;

    // Set cartesian coordindates
    //
    coordinates = Coord::Cartesian;
  }
  
  void Cube::reset_coefs(void)
  {
    expcoef.setZero();
    totalMass = 0.0;
    used = 0;
    G = 1.0;
    if (pcavar) zero_covariance();
  }
  
  
  void Cube::load_coefs(CoefClasses::CoefStrPtr coef, double time)
  {
    auto cf = dynamic_cast<CoefClasses::CubeStruct*>(coef.get());

    cf->nmaxx   = nmaxx;
    cf->nmaxy   = nmaxy;
    cf->nmaxz   = nmaxz;
    cf->time    = time;

    G = cf->getGravConstant();

    cf->allocate();
    cf->setCoefs(expcoef);
  }

  void Cube::set_coefs(CoefClasses::CoefStrPtr coef)
  {
    // Sanity check on derived class type
    //
    if (not dynamic_cast<CoefClasses::CubeStruct*>(coef.get()))
      throw std::runtime_error("Cube::set_coefs: you must pass a CoefClasses::CubeStruct");

    // Sanity check on dimensionality
    //
    {
      auto cc = dynamic_cast<CoefClasses::CubeStruct*>(coef.get());
      auto d  = cc->getCoefs().dimensions();
      if (d[0] != 2*nmaxx+1 or d[1] != 2*nmaxy+1 or d[2] != 2*nmaxz+1) {
	std::ostringstream sout;
	sout << "Cube::set_coefs: the basis has (2*nmaxx+1, 2*nmaxy+1, 2*nmaxz+1)=("
	     << 2*nmaxx+1 << ", " 
	     << 2*nmaxy+1 << ", " 
	     << 2*nmaxz+1
	     << "). The coef structure has dimension=("
	     << d[0] << ", " << d[1] << ", " << d[2] << ")";
	  
	throw std::runtime_error(sout.str());
      }
    }
    
    auto cf = dynamic_cast<CoefClasses::CubeStruct*>(coef.get());
    expcoef = cf->getCoefs();

    // Set gravitational constant
    //
    G = cf->getGravConstant();

    // Cache the cuurent coefficient structure
    //
    coefret = coef;

    coefctr = {0.0, 0.0, 0.0};
  }

  void Cube::accumulate(double x, double y, double z, double mass,
			unsigned long int indx)
  {
    // Truncate to cube with sides in [0,1]
    //
    auto trunc = [](double v) {
      if (v<0.0) v += std::floor(-v) + 1.0;
      else       v -= std::floor( v);
      return v;
    };
    
    x = trunc(x);
    y = trunc(y);
    z = trunc(z);
    
    // Update counters
    //
    used++;
    totalMass += mass;
    
    // Recursion multipliers
    //
    Eigen::Vector3cd step
      {std::exp(-kfac*x),
       std::exp(-kfac*y),
       std::exp(-kfac*z)};
    
    // Initial values for recursion
    //
    Eigen::Vector3cd init
      {std::exp(kfac*(x*nmaxx)),
       std::exp(kfac*(y*nmaxy)),
       std::exp(kfac*(z*nmaxz))};
    
    Eigen::VectorXcd g;
    if (pcavar) {
      g.resize(Itot);
      g.setZero();
    }

    Eigen::Vector3cd curr(init);

    for (int ix=0; ix<=2*nmaxx; ix++, curr(0)*=step(0)) {
      curr(1) = init(1);
      for (int iy=0; iy<=2*nmaxy; iy++, curr(1)*=step(1)) {
	curr(2) = init(2);
	for (int iz=0; iz<=2*nmaxz; iz++, curr(2)*=step(2)) {
	  
	  // Compute wavenumber; recall that the coefficients are
	  // stored as: -nmax,-nmax+1,...,0,...,nmax-1,nmax
	  //
	  int ii = ix - nmaxx;
	  int jj = iy - nmaxy;
	  int kk = iz - nmaxz;

	  // Throw away constant term
	  if (ii==0 and jj==0 and kk==0) continue;

	  // Limit to minimum wave number
	  if (abs(ii)<nminx || abs(jj)<nminy || abs(kk)<nminz) continue;

	  // Normalization
	  double norm = 1.0/sqrt(M_PI*(ii*ii + jj*jj + kk*kk));

	  expcoef(ix, iy, iz) += - mass * curr(0)*curr(1)*curr(2) * norm;

	  if (pcavar)
	    g[index1D(ix, iy, iz)] = - curr(0)*curr(1)*curr(2) * norm;
	}
      }
    }

    if (pcavar) {
      // Sample index for pcavar
      int T = 0;
      T = used % sampT;
      sampleCounts(T) += 1;
      sampleMasses(T) += mass;
      //
      meanV[T].noalias() += g * mass;
      if (covar) {
	if (diagcov) dvarV[T].noalias() += g.cwiseProduct(g.conjugate()) * mass;
	else         covrV[T].noalias() += g * g.adjoint() * mass;
      }
    }
  }
  
  void Cube::make_coefs()
  {
    if (use_mpi) {
      
      MPI_Allreduce(MPI_IN_PLACE, &used, 1, MPI_INT,
		    MPI_SUM, MPI_COMM_WORLD);
      
      MPI_Allreduce(MPI_IN_PLACE, &totalMass, 1, MPI_DOUBLE,
		    MPI_SUM, MPI_COMM_WORLD);
      
      MPI_Allreduce(MPI_IN_PLACE, expcoef.data(), expcoef.size(),
		    MPI_CXX_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD);


      if (pcavar) {

	MPI_Allreduce(MPI_IN_PLACE, sampleCounts.data(), sampleCounts.size(),
		      MPI_INT, MPI_SUM, MPI_COMM_WORLD);
	
	MPI_Allreduce(MPI_IN_PLACE, sampleMasses.data(), sampleMasses.size(),
		      MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

	for (int T=0; T<sampT; T++) {

	  MPI_Allreduce(MPI_IN_PLACE, meanV[T].data(), meanV[T].size(),
			MPI_CXX_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD);
	  
	  if (covar) {
	    if (diagcov)
	      MPI_Allreduce(MPI_IN_PLACE, dvarV[T].data(), dvarV[T].size(),
			    MPI_CXX_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD);
	    else
	      MPI_Allreduce(MPI_IN_PLACE, covrV[T].data(), covrV[T].size(),
			    MPI_CXX_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD);
	  }
	}
	// END: sample loop
      }
      // END: pcavar
    }
    // END: using mpi
  }
  
  /** Return a vector of tuples of basis functions and the covariance
      matrix for subsamples of particles for Cube type */
  /*
  std::vector<std::vector<BiorthBasis::CoefCovarType>>
  Cube::getCoefCovariance()
  {
    std::vector<std::vector<BiorthBasis::CoefCovarType>> ret;
    if (pcavar) {
      ret.resize(sampT);
      for (int T=0; T<sampT; T++) {
	ret[T].resize(1);
	std::get<0>(ret[T][0]) = meanV[T];
	if (covar) {
	  if (diagcov)
	    std::get<1>(ret[T][0]) = dvarV[T].asDiagonal();
	  else
	    std::get<1>(ret[T][0]) = covrV[T];
	}
      }
    }
    
    return ret;
  }
  */


  std::vector<double> Cube::crt_eval(double x, double y, double z)
  {
    // Get thread id
    int tid = omp_get_thread_num();

    // Position vector
    Eigen::Vector3d pos {x, y, z};

    // Get the basis fields
    double den1 = ortho->get_dens(expcoef, pos).real();
    double pot1 = ortho->get_pot (expcoef, pos).real();

    auto frc = ortho->get_force(expcoef, pos);
    
    double frcx = -frc(0).real();
    double frcy = -frc(1).real();
    double frcz = -frc(2).real();

    // Apply G to potential and forces on return
    return {0, den1, den1, 0, pot1*G, pot1*G, frcx*G, frcy*G, frcz*G};
  }

  void Cube::computeAccel(double x, double y, double z,
			  Eigen::Ref<Eigen::Vector3d> acc)
  {
    // Shift and rotate to expansion frame
    Eigen::Vector3d pos {x, y, z};
    pos = coefrot * (pos - coefctr);
    x = pos(0);
    y = pos(1);
    z = pos(2);

    // Get thread id
    int tid = omp_get_thread_num();

    // Get the basis fields
    auto frc = ortho->get_force(expcoef, pos);
    
    // Apply G to forces on return and rotate to caller frame
    acc = coefrot.transpose() *
      Eigen::Vector3d(-G*frc(0).real(), -G*frc(1).real(), -G*frc(2).real());
  }

  std::vector<double> Cube::cyl_eval(double R, double z, double phi)
  {
    // Get thread id
    int tid = omp_get_thread_num();

    // Cartesian from Cylindrical coordinates
    double x = R*cos(phi), y = R*sin(phi);

    // Position vector
    Eigen::Vector3d pos {x, y, z};

    // Get the basis fields
    double den1 = ortho->get_dens(expcoef, pos).real();
    double pot1 = ortho->get_pot (expcoef, pos).real() * G;

    auto frc = ortho->get_force(expcoef, pos) * G;
    
    // Gravitational constant G applied to potenial and forces above

    double frcx = frc(0).real(), frcy = frc(1).real(), frcz = frc(2).real();

    double potR =  frcx*cos(phi) + frcy*sin(phi);
    double potp = -frcx*sin(phi) + frcy*cos(phi);
    double potz =  frcz;

    potR *= -1;
    potp *= -1;
    potz *= -1;

    return {0, den1, den1, 0, pot1, pot1, potR, potz, potp};
  }

  std::vector<double> Cube::sph_eval(double r, double costh, double phi)
  {
    // Get thread id
    int tid = omp_get_thread_num();

    // Spherical from Cylindrical coordinates
    double sinth = sqrt(fabs(1.0 - costh*costh));
    double x = r*cos(phi)*sinth, y = r*sin(phi)*sinth, z = r*costh;

    // Position vector
    Eigen::Vector3d pos {x, y, z};

    // Get the basis fields
    double den1 = ortho->get_dens(expcoef, pos).real();
    double pot1 = ortho->get_pot (expcoef, pos).real() * G;

    auto frc = ortho->get_force(expcoef, pos) * G;

    // Gravitational constant G applied to potential and forces above
    
    double frcx = frc(0).real();
    double frcy = frc(1).real();
    double frcz = frc(2).real();

    double potr =  frcx*cos(phi)*sinth + frcy*sin(phi)*sinth + frcz*costh;
    double pott =  frcx*cos(phi)*costh + frcy*sin(phi)*costh - frcz*sinth;
    double potp = -frcx*sin(phi)       + frcy*cos(phi);

    potr *= -1.0;
    pott *= -1.0;
    potp *= -1.0;
    
    return {0, den1, den1, 0, pot1, pot1, potr, pott, potp};
  }

  std::vector<Eigen::MatrixXd> Cube::orthoCheck(int knots)
  {
    std::vector<Eigen::MatrixXd> ret;
    ret.push_back(ortho->orthoCheck().array().abs());
    return ret;
  }
  
  void Cube::init_covariance()
  {
    if (pcavar) {

      meanV.resize(sampT);
      for (auto& v : meanV) {
	v.resize(Itot);
      }

      if (covar) {
	if (diagcov) {
	  dvarV.resize(sampT);
	  for (auto& v : dvarV) {
	    v.resize(Itot);
	  }
	} else {
	  covrV.resize(sampT);
	  for (auto& v : covrV) {
	    v.resize(Itot, Itot);
	  }
	}
      } else {
	covrV.clear();
	dvarV.clear();
      }

      sampleCounts.resize(sampT);
      sampleMasses.resize(sampT);
      
      zero_covariance();
    }
  }


  void Cube::zero_covariance()
  {
    for (int T=0; T<sampT; T++) {
      meanV[T].setZero();
      if (covar) {
	if (diagcov) dvarV[T].setZero();
	else         covrV[T].setZero();
      }
    }

    sampleCounts.setZero();
    sampleMasses.setZero();
  }


  unsigned Cube::index1D(int kx, int ky, int kz)
  {
    if (kx < 0 or kx > 2*nmaxx) {
      std::ostringstream sout;
      sout << "Cube::index1D: x index [" << kx << "] must be in [0, "
	   << 2*nmaxx << "]";
      throw std::runtime_error(sout.str());
    }

    if (ky < 0 or ky > 2*nmaxy) {
      std::ostringstream sout;
      sout << "Cube::index1D: y index [" << ky << "] must be in [0, "
	   << 2*nmaxy << "]";
      throw std::runtime_error(sout.str());
    }

    if (kz < 0 or kx > 2*nmaxz) {
      std::ostringstream sout;
      sout << "Cube::index1D: z index [" << kz << "] must be in [0, "
	   << 2*nmaxz << "]";
      throw std::runtime_error(sout.str());
    }

    return
      kx*(2*nmaxy+1)*(2*nmaxz+1) +
      ky*(2*nmaxz+1) +
      kz;
  }

  std::tuple<int, int, int> Cube::index3D(unsigned indx)
  {
    // Sanity check
    //
    if (indx >= Itot) {
      std::ostringstream sout;
      sout << "Cube::index3D: index [" << indx << "] must be in 0 <= indx < " << Itot;
      throw std::runtime_error(sout.str());
    }

    // Compute the 3d index
    //
    int ix = indx/((2*nmaxy+1)*(2*nmaxz+1));
    int iy = (indx - ix*(2*nmaxy+1)*(2*nmaxz+1))/(2*nmaxz+1);
    int iz = indx - ix*(2*nmaxy+1)*(2*nmaxz+1) - iy*(2*nmaxz+1);
  
    return {ix, iy, iz};
  }


  // Generate coeffients from a particle reader
  CoefClasses::CoefStrPtr BiorthBasis::createFromReader
  (PR::PRptr reader, Eigen::Vector3d ctr, RowMatrix3d rot)
  {
    CoefClasses::CoefStrPtr coef;

    if (name.compare("sphereSL") == 0)
      coef = std::make_shared<CoefClasses::SphStruct>();
    else if (name.compare("cylinder") == 0)
      coef = std::make_shared<CoefClasses::CylStruct>();
    else if (name.compare("flatdisk") == 0)
      coef = std::make_shared<CoefClasses::CylStruct>();
    else if (name.compare("slab") == 0)
      coef = std::make_shared<CoefClasses::SlabStruct>();
    else if (name.compare("cube") == 0)
      coef = std::make_shared<CoefClasses::CubeStruct>();
    else {
      std::ostringstream sout;
      sout << "Basis::createCoefficients: basis <" << name << "> not recognized"
	   << std::endl;
      throw std::runtime_error(sout.str());
    }
      
    // Add the expansion center metadata and register for this instance
    //
    coefctr   = ctr;
    coef->ctr = ctr;

    // Add the rotation matrix metadata and register for this instance
    //
    coefrot   = rot;
    coef->rot = rot;

    std::vector<double> p1(3), v1(3);
    
    // Map the vector rather than copy
    //
    Eigen::Map<Eigen::Vector3d> pp(p1.data(), 3), vv(v1.data(), 3);
    vv.setZero();

    reset_coefs();
    for (auto p=reader->firstParticle(); p!=0; p=reader->nextParticle()) {

      bool use = false;
      
      // Translate and rotate the position vector
      //
      for (int k=0; k<3; k++) p1[k] = p->pos[k];
      pp = coefrot * (pp - coefctr);

      if (ftor) {
	// Rotate the velocity vector
	//
	for (int k=0; k<3; k++) v1[k] = p->vel[k];
	vv = coefrot * vv;
	
	use = ftor(p->mass, p1, v1, p->indx);
      } else {
	use = true;
      }

      if (use) {
	accumulate(pp(0), pp(1), pp(2), p->mass, p->indx);
      }
    }
    make_coefs();
    load_coefs(coef, reader->CurrentTime());
    return coef;
  }

  // Generate coefficients from a phase-space table
  void BiorthBasis::initFromArray(Eigen::Vector3d ctr, RowMatrix3d rot)
  {
    if (name.compare("sphereSL") == 0)
      coefret = std::make_shared<CoefClasses::SphStruct>();
    else if (name.compare("cylinder") == 0)
      coefret = std::make_shared<CoefClasses::CylStruct>();
    else if (name.compare("flatdisk") == 0)
      coefret = std::make_shared<CoefClasses::CylStruct>();
    else if (name.compare("slab") == 0)
      coefret = std::make_shared<CoefClasses::SlabStruct>();
    else if (name.compare("cube") == 0)
      coefret = std::make_shared<CoefClasses::CubeStruct>();
    else {
      std::ostringstream sout;
      sout << "Basis::createCoefficients: basis <" << name << "> not recognized"
	   << std::endl;
      throw std::runtime_error(sout.str());
    }
      
    // Add the expansion center metadata and register
    //
    coefctr = ctr;
    coefret->ctr = ctr;

    // Add the rotation metadata and register
    coefrot = rot;
    coefret->rot = rot;

    // Clean up for accumulation
    //
    reset_coefs();
    coefindx = 0;
  }

  // Accumulate coefficient contributions from arrays
  void BiorthBasis::addFromArray(Eigen::VectorXd& m, RowMatrixXd& p,
				 bool RoundRobin, bool PosVelRows)
  {
    // Sanity check: is coefficient instance created?  This is not
    // foolproof.  It is really up the user to make sure that a call
    // to initFromArray() comes first.
    //
    if (not coefret) {
      std::string msg =
	"Basis::addFromArray: you must initialize coefficient accumulation "
	"with a call to Basis::initFromArray()";
      throw std::runtime_error(msg);
    }

    // Assume position arrays in rows by default
    //
    int rows = p.rows();
    int cols = p.cols(); 

    bool ambiguous = false;
    bool haveVel   = false;

    if (cols==3 or cols==6) {
      if (rows != 3 and rows != 6) PosVelRows = false;
      else ambiguous = true;
    }

    if (rows==3 or rows==6) {
      if (cols != 3 and cols != 6) PosVelRows = true;
      else ambiguous = true;
    }

    if (ambiguous and myid==0) {
      std::cout << "---- BiorthBasis::addFromArray: dimension deduction "
		<< "is ambiguous.  Assuming that ";
      if (PosVelRows) std::cout << "positions are in rows" << std::endl;
      else std::cout << "positions are in columns" << std::endl;
      std::cout << "---- BiorthBasis::addFromArray: reset 'posvelrows' flag "
		<< "if this assumption is wrong." << std::endl;
    }

    // Map the vector rather than copy
    //
    std::vector<double> p1(3), v1(3);
    Eigen::Map<Eigen::Vector3d> pp(p1.data(), 3), vv(v1.data(), 3);
    vv.setZero();

    if (PosVelRows) {
      if (p.rows()<3) {
	std::ostringstream msg;
	msg << "Basis::addFromArray: you must pass a position array with at "
	  "least three rows for x, y, z.  Yours has " << p.rows() << ".";
	throw std::runtime_error(msg.str());
      }

      if (p.rows() == 6) haveVel = true;

      for (int n=0; n<p.cols(); n++) {
	
	if (n % numprocs==myid or not RoundRobin) {

	  for (int k=0; k<3; k++) {
	    pp(k) = p(k, n);
	    if (haveVel) vv(k) = p(k+3, n);
	  }
	  
	  pp = coefrot * (pp - coefctr);

	  bool use = true;

	  if (ftor) {
	    if (haveVel) vv = coefrot * vv;
	    use = ftor(m(n), p1, v1, coefindx);
	  } else {
	    use = true;
	  }
	  coefindx++;
	  
	  if (use) {
	    accumulate(pp(0), pp(1), pp(2), m(n), n);
	  }
	}
      }
      
    } else {

      if (p.cols()<3) {
	std::ostringstream msg;
	msg << "Basis::addFromArray: you must pass a position array with at "
	  "least three columns for x, y, z.  Yours has " << p.cols() << ".";
	throw std::runtime_error(msg.str());
      }

      if (p.cols() == 6) haveVel = true;


      for (int n=0; n<p.rows(); n++) {

	if (n % numprocs==myid or not RoundRobin) {

	  for (int k=0; k<3; k++) {
	    pp(k) = p(n, k);
	    if (haveVel) vv(k) = p(n, k+3);
	  }
	  
	  pp = coefrot * (pp - coefctr);

	  bool use = true;
	  if (ftor) {
	    if (haveVel) vv = coefrot * vv;
	    use = ftor(m(n), p1, v1, coefindx);
	  } else {
	    use = true;
	  }
	  coefindx++;
	  
	  if (use) {
	    accumulate(pp(0), pp(1), pp(2), m(n), n);
	  }
	}
      }
    }
  }

  // Generate coefficients from the accumulated array values
  CoefClasses::CoefStrPtr BiorthBasis::makeFromArray(double time)
  {
    make_coefs();
    load_coefs(coefret, time);
    return coefret;
  }

  // Generate coefficients from a phase-space table
  //
  CoefClasses::CoefStrPtr BiorthBasis::createFromArray
  (Eigen::VectorXd& m, RowMatrixXd& p, double time, Eigen::Vector3d ctr,
   RowMatrix3d rot, bool RoundRobin, bool PosVelRows)
  {
    initFromArray(ctr, rot);
    addFromArray(m, p, RoundRobin, PosVelRows);
    return makeFromArray(time);
  }

  // This evaluation step is performed by all derived classes
  Eigen::MatrixXd& AccelFunc::evalaccel
  (Eigen::MatrixXd& ps, Eigen::MatrixXd& accel, BasisCoef mod)
  {
    // Get Model
    //
    auto basis = std::get<0>(mod);

    // Get expansion center
    //
    auto ctr = basis->getCenter();
    if (basis->usingNonInertial()) ctr = {0, 0, 0};

    // Get rotation matrix
    //
    auto rot = basis->getRotation();

    // Get fields
    //
    int rows = accel.rows();
    for (int n=0; n<rows; n++) {
      Eigen::Vector3d pp;
      for (int k=0; k<3; k++) pp(k) = ps(n, k) - ctr(k);
      pp = rot * pp;

      auto v = basis->getFields(pp(0), pp(1), pp(2));

      // First 6 fields are density and potential, followed by acceleration
      for (int k=0; k<3; k++) accel(n, k) += v[6+k] - basis->pseudo(k);
    }

    // true for deep debugging
    //  |
    //  v
    if (false and basis->usingNonInertial()) {

      auto coefs = basis->getCoefficients();
      auto time  = coefs->time;
      auto ctr   = coefs->ctr;

      std::ofstream tmp;
      if (time <= 0.0) tmp.open("pseudo.dat");
      else             tmp.open("pseudo.dat", ios::app);

      if (tmp)
	tmp << std::setw(16) << std::setprecision(5) << time
	    << std::setw(16) << std::setprecision(5) << ctr[0]
	    << std::setw(16) << std::setprecision(5) << ctr[1]
	    << std::setw(16) << std::setprecision(5) << ctr[2]
	    << std::setw(16) << std::setprecision(5) << basis->pseudo(0)
	    << std::setw(16) << std::setprecision(5) << basis->pseudo(1)
	    << std::setw(16) << std::setprecision(5) << basis->pseudo(2)
	    << std::endl;
    }

    return accel;
  }

  // This is an example of a evalcoefs() derived class.  It is the
  // responsibility of the derived-class implementer to provide a sane
  // set of coefficients using Basis::set_coefs for each
  // component. Although not needed here, the best way of identifying
  // the component might be to use the getName() member of coefs,
  // e.g. 'std::string name = std::get<mod>(1)->getName();'
  void
  AllTimeAccel::evalcoefs(double t, BasisCoef mod)
  {
    auto basis = std::get<0>(mod);
    auto coefs = std::get<1>(mod);

    // Interpolate coefficients
    //
    auto times = coefs->Times();

    if (t<times.front() or t>times.back()) {
      std::ostringstream sout;
      sout << "Basis::OneAccel: time t=" << t << " is out of bounds: ["
	   << times.front() << ", " << times.back() << "]";
      throw std::runtime_error(sout.str());
    }
    
    auto it2 = std::lower_bound(times.begin(), times.end(), t);
    auto it1 = it2;

    if (it2 == times.end()) throw std::runtime_error("Basis::AllTimeAccel::evalcoefs: time t=" + std::to_string(t) + " out of bounds");
    else if (it2 == times.begin()) it2++;
    else it1--;

    double a = (*it2 - t)/(*it2 - *it1);
    double b = (t - *it1)/(*it2 - *it1);

    auto coefsA = coefs->getCoefStruct(*it1);
    auto coefsB = coefs->getCoefStruct(*it2);

    // Duplicate a coefficient instance
    //
    auto newcoef = coefsA->deepcopy();

    // Now interpolate the matrix
    //
    newcoef->time = t;

    auto & cN = newcoef->store;
    auto & cA = coefsA->store;
    auto & cB = coefsB->store;

    for (int i=0; i<newcoef->store.size(); i++)
      cN(i) = a * cA(i) + b * cB(i);

    // Interpolate center
    //
    newcoef->ctr = a * coefsA->ctr + b * coefsB->ctr;

    // Interpolate rotation matrix followed by unitarization
    //
    RowMatrix3d newrot = a * coefsA->rot + b * coefsB->rot;

    // Closest unitary matrix in the Frobenius norm sense
    //
    Eigen::BDCSVD<RowMatrix3d> svd
      (newrot, Eigen::ComputeFullU | Eigen::ComputeFullV);

    newcoef->rot = svd.matrixU() * svd.matrixV().adjoint();

    // Install coefficients
    //
    basis->set_coefs(newcoef);

    // Set non-inertial force
    basis->setNonInertialAccel(t);

  }

  SingleTimeAccel::SingleTimeAccel(double t, std::vector<BasisCoef> mod)
  {
    for (auto model : mod) {

      auto basis = std::get<0>(model);
      auto coefs = std::get<1>(model);

      // Interpolate coefficients
      //
      auto times = coefs->Times();

      if (t<times.front() or t>times.back()) {
	std::ostringstream sout;
	sout << "Basis::OneAccel: time t=" << t << " is out of bounds: ["
	     << times.front() << ", " << times.back() << "]";
	throw std::runtime_error(sout.str());
      }
      
      auto it2 = std::lower_bound(times.begin(), times.end(), t);
      auto it1 = it2;

      if (it2 == times.end())
	throw std::runtime_error("Basis::SingleTimeAccel::evalcoefs: time t=" + std::to_string(t) + " out of bounds");
      else if (it2 == times.begin()) it2++;
      else it1--;
      
      double a = (*it2 - t)/(*it2 - *it1);
      double b = (t - *it1)/(*it2 - *it1);
      
      auto coefsA = coefs->getCoefStruct(*it1);
      auto coefsB = coefs->getCoefStruct(*it2);
      
      // Duplicate a coefficient instance
      //
      auto newcoef = coefsA->deepcopy();
      
      // Now interpolate the matrix
      //
      newcoef->time = t;

      auto & cN = newcoef->store;
      auto & cA = coefsA ->store;
      auto & cB = coefsB ->store;

      for (int i=0; i<cN.size(); i++)
	cN(i) = a * cA(i) + b * cB(i);

      // Interpolate center
      //
      if (coefsA->ctr.size() and coefsB->ctr.size()) {
	newcoef->ctr.resize(3);
	for (int k=0; k<3; k++)
	  newcoef->ctr[k] = a * coefsA->ctr[k] + b * coefsB->ctr[k];
      }

      // Install coefficients
      //
      basis->set_coefs(newcoef);
    }
    // END: component model loop
  }
  
  //! Take one leap frog step; this can/should be generalized to a
  //! one-step class in the long run
  std::tuple<double, Eigen::MatrixXd>
  OneStep(double t, double h,
	  Eigen::MatrixXd& ps, Eigen::MatrixXd& accel,
	  std::vector<BasisCoef> bfe, AccelFunctor F)
  {
    int rows = ps.rows();

    // Leap frog (set to false for RK4 test)
    //
    if (true) {

      // Drift 1/2
      for (int n=0; n<rows; n++) {
	for (int k=0; k<3; k++) ps(n, k) += ps(n, 3+k)*0.5*h;
      }

      // Kick
      accel.setZero();
      for (auto mod : bfe) F(t, ps, accel, mod);

      for (int n=0; n<rows; n++) {
	for (int k=0; k<3; k++) ps(n, 3+k) += accel(n, k)*h;
      }
      
      // Drift 1/2
      for (int n=0; n<rows; n++) {
	for (int k=0; k<3; k++) ps(n, k) += ps(n, 3+k)*0.5*h;
      }
    }
    // RK4
    else {
      // Make and clear variables
      std::vector<Eigen::MatrixXd> kf(4);
      for (int i=0; i<4; i++) kf[i].resize(rows, 6);

      // Step 1
      //
      accel.setZero();
      for (auto mod : bfe) F(t, ps, accel, mod); 
      for (int n=0; n<rows; n++) {
	for (int k=0; k<3; k++) {
	  kf[0](n, 0+k) = ps(n, 3+k);
	  kf[0](n, 3+k) = accel(n, k);
	}
      }

      // Step 2
      //
      Eigen::MatrixXd ps1 = ps + kf[0]*0.5*h; // state vector update

      accel.setZero();
      for (auto mod : bfe) F(t+0.5*h, ps1, accel, mod); 
      for (int n=0; n<rows; n++) {
	for (int k=0; k<3; k++) {
	  kf[1](n, 0+k) = ps1(n, 3+k);
	  kf[1](n, 3+k) = accel(n, k);
	}
      }

      // Step 3
      //
      ps1 = ps + kf[1]*0.5*h;	// state vector update

      accel.setZero();
      for (auto mod : bfe) F(t+0.5*h, ps1, accel, mod); 
      for (int n=0; n<rows; n++) {
	for (int k=0; k<3; k++) {
	  kf[2](n, 0+k) = ps1(n, 3+k);
	  kf[2](n, 3+k) = accel(n, k);
	}
      }

      // Step 4
      ps1 = ps + kf[2]*h;	// state vector update

      accel.setZero();
      for (auto mod : bfe) F(t+h, ps1, accel, mod); 
      for (int n=0; n<rows; n++) {
	for (int k=0; k<3; k++) {
	  kf[3](n, 0+k) = ps1(n, 3+k);
	  kf[3](n, 3+k) = accel(n, k);
	}
      }

      // The final lhs
      //
      Eigen::MatrixXd acc = (kf[0] + 2.0*kf[1] + 2.0*kf[2] + kf[3])/6.0;

      for (int n=0; n<rows; n++) { // Copy back acceleration for this step
	for (int k=0; k<3; k++) accel(n, k) = acc(n, 3+k);
      }

      ps += acc*h;
    }

    return std::tuple<double, Eigen::MatrixXd>(t+h, ps);
  }


  std::tuple<Eigen::VectorXd, Eigen::Tensor<float, 3>>
  IntegrateOrbits
  (double tinit, double tfinal, double h,
   Eigen::MatrixXd ps, std::vector<BasisCoef> bfe, AccelFunctor F,
   int nout)
  {
    int rows = ps.rows();
    int cols = ps.cols();

    // ps should be a (n, 6) table of phase-space initial conditions
    //
    if (cols != 6) {
      std::ostringstream sout;
      sout << "IntegrateOrbits: phase space array should be n x 6 where n is "
	   << "the number of particles.  You specified " << cols << " columns";
      throw std::runtime_error(sout.str());
    }

    // Allocate the acceleration array
    //
    Eigen::MatrixXd accel(rows, 3);

    // Sanity check
    //
    if (tfinal == tinit) {
      throw std::runtime_error
	("BasisClasses::IntegrateOrbits: tinit cannot be equal to tfinal");
    }

    if (h < 0.0 and tfinal > tinit) {
      throw std::runtime_error
	("BasisClasses::IntegrateOrbits: tfinal must be smaller than tinit "
	 "when step size is negative");
    }

    if (h > 0.0 and tfinal < tinit) {
      throw std::runtime_error
	("BasisClasses::IntegrateOrbits: tfinal must be larger than "
	 "tinit when step size is positive");
    }

    if ( (tfinal - tinit)/h >
	 static_cast<double>(std::numeric_limits<int>::max()) )
      {
	std::cout << "BasisClasses::IntegrateOrbits: step size is too small or "
		  << "time interval is too large." << std::endl;
	// Return empty data
	//
	return {Eigen::VectorXd(), Eigen::Tensor<float, 3>()};
      }
    
    // Number of steps
    //
    int numT = std::ceil( (tfinal - tinit)/h + 0.5);

    // Want both end points in the output at minimum
    //
    numT = std::max(2, numT);

    // Number of output steps
    //
    int stride = 1;		// Default stride
    if (nout>0) {		// User has specified output count...
      nout = std::max(2, nout);
      stride = std::ceil(static_cast<double>(numT)/static_cast<double>(nout));
      numT = (nout-1) * stride + 1;
    } else {			// Otherwise, use the default output number
      nout = numT;		// with the default stride
    }

    // Compute the interval-matching step
    //
    h = (tfinal - tinit)/(numT-1);

    // DEBUG
    if (false) 
      std::cout << "BasisClasses::IntegrateOrbits: choosing nout=" << nout
		<< " numT=" << numT << " h=" << h << " stride=" << stride
		<< std::endl;

    // Return data
    //
    Eigen::Tensor<float, 3> ret;

    try {
      ret.resize(rows, 6, nout);
    }
    catch (const std::bad_alloc& e) {
      std::cout << "BasisClasses::IntegrateOrbits: memory allocation failed: "
		<< e.what() << std::endl
		<< "Your requested number of orbits and time steps requires "
		<< std::floor(4.0*rows*6*nout/1e9)+1 << " GB free memory"
		<< std::endl;

      // Return empty data
      //
      return {Eigen::VectorXd(), Eigen::Tensor<float, 3>()};
    }

    // Time array
    //
    Eigen::VectorXd times(nout);
    
    // Assign the initial point
    //
    times(0) = tinit;
    for (int n=0; n<rows; n++)
      for (int k=0; k<6; k++) ret(n, k, 0) = ps(n, k);

    // Sign of h
    int sgn = (0 < h) - (h < 0);

    // Set the counters
    double tnow = tinit;
    int s = 0, cnt = 1;

    // Do the integration using stride for output
    while (s++ < numT) {
      if ( (tfinal - tnow)*sgn < h*sgn) h = tfinal - tnow;
      std::tie(tnow, ps) = OneStep(tnow, h, ps, accel, bfe, F);
      if (cnt < nout and s % stride == 0) {
	times(cnt) = tnow;
	for (int n=0; n<rows; n++)
	  for (int k=0; k<6; k++) ret(n, k, cnt) = ps(n, k);
	cnt += 1;
      }
    }

    // Corrects round off at end point
    //
    times(nout-1) = tnow;
    for (int n=0; n<rows; n++)
      for (int k=0; k<6; k++) ret(n, k, nout-1) = ps(n, k);

    return {times, ret};
  }

  void Spherical::writeCovarH5Params(HighFive::File& file)
  {
    file.createAttribute<int>("lmax", HighFive::DataSpace::From(lmax)).write(lmax);
    file.createAttribute<int>("nmax", HighFive::DataSpace::From(nmax)).write(nmax);
    file.createAttribute<double>("scale", HighFive::DataSpace::From(scale)).write(scale);
    file.createAttribute<double>("rmin", HighFive::DataSpace::From(rmin)).write(rmin);
    file.createAttribute<double>("rmax", HighFive::DataSpace::From(rmax)).write(rmax);
  }
  
  void Cylindrical::writeCovarH5Params(HighFive::File& file)
  {
    file.createAttribute<int>("mmax", HighFive::DataSpace::From(mmax)).write(mmax);
    file.createAttribute<int>("nmax", HighFive::DataSpace::From(nmax)).write(nmax);
    file.createAttribute<double>("rcylmin", HighFive::DataSpace::From(rcylmin)).write(rcylmin);
    file.createAttribute<double>("rcylmax", HighFive::DataSpace::From(rcylmax)).write(rcylmax);
    file.createAttribute<double>("acyl", HighFive::DataSpace::From(acyl)).write(acyl);
    file.createAttribute<double>("bias", HighFive::DataSpace::From(bias)).write(bias);
    file.createAttribute<double>("hcyl", HighFive::DataSpace::From(hcyl)).write(hcyl);
  }
  
  void FlatDisk::writeCovarH5Params(HighFive::File& file)
  {
    file.createAttribute<int>("mmax", HighFive::DataSpace::From(mmax)).write(mmax);
    file.createAttribute<int>("nmax", HighFive::DataSpace::From(nmax)).write(nmax);
    file.createAttribute<double>("rcylmin", HighFive::DataSpace::From(rcylmin)).write(rcylmin);
    file.createAttribute<double>("rcylmax", HighFive::DataSpace::From(rcylmax)).write(rcylmax);
  }

  void Slab::writeCovarH5Params(HighFive::File& file)
  {
    file.createAttribute<int>("nminx", HighFive::DataSpace::From(nminx)).write(nminx);
    file.createAttribute<int>("nminy", HighFive::DataSpace::From(nminy)).write(nminy);
    file.createAttribute<int>("nminz", HighFive::DataSpace::From(nminz)).write(nminz);
    file.createAttribute<int>("nmaxx", HighFive::DataSpace::From(nmaxx)).write(nmaxx);
    file.createAttribute<int>("nmaxy", HighFive::DataSpace::From(nmaxy)).write(nmaxy);
    file.createAttribute<int>("nmaxz", HighFive::DataSpace::From(nmaxz)).write(nmaxz);
  }

  void Cube::writeCovarH5Params(HighFive::File& file)
  {
    file.createAttribute<int>("nminx", HighFive::DataSpace::From(nminx)).write(nminx);
    file.createAttribute<int>("nminy", HighFive::DataSpace::From(nminy)).write(nminy);
    file.createAttribute<int>("nminz", HighFive::DataSpace::From(nminz)).write(nminz);
    file.createAttribute<int>("nmaxx", HighFive::DataSpace::From(nmaxx)).write(nmaxx);
    file.createAttribute<int>("nmaxy", HighFive::DataSpace::From(nmaxy)).write(nmaxy);
    file.createAttribute<int>("nmaxz", HighFive::DataSpace::From(nmaxz)).write(nmaxz);
  }

  CoefClasses::CoefStrPtr Spherical::makeFromFunction
  (std::function<double(double, double, double, double time)> func,
   std::map<std::string, double>& params, double time, bool potential)
  {
    // Get mapping constant
    //
    double rmapping = rmap;
    if (params.find("rmapping") == params.end())
      std::cout << "---- BiorthBasis::makeFromFunction: using default rmapping="
		<< rmapping << std::endl;
    else
      rmapping = params["rmapping"];

    // Quadrature knots
    //
    int knots = 200;
    if (params.find("knots") != params.end())
      knots = static_cast<int>(params["knots"]);
    
    // Define mapping functions
    //
    auto r_to_x = [&](double r) -> double
    {
      if (r<0.0) throw std::runtime_error("BiorthBasis::makeFromFunction: r<0");
      return (r/rmapping-1.0)/(r/rmapping+1.0);
    };
    

    auto x_to_r = [&](double x) -> double
    {
      return (1.0 + x)/(1.0 - x) * rmapping;
    };
    

    auto d_x_to_r = [&](double x) -> double
    {
      return 0.5*(1.0 - x)*(1.0 - x)/rmapping;
    };
    
    double ximin = r_to_x(rmin);
    double ximax = r_to_x(rmax);
    
    if (ximin <=-1.0) throw std::runtime_error("BiorthBasis::makeFromFunction: x<=-1");
    if (ximin >= 1.0) throw std::runtime_error("BiorthBasis::makeFromFunction: x>=+1");
      
    if (ximax <=-1.0) throw std::runtime_error("BiorthBasis::makeFromFunction: x<=-1");
    if (ximax >= 1.0) throw std::runtime_error("BiorthBasis::makeFromFunction: x>=+1");
      
    int Lmax = lmax;
    int Nmax = nmax;

    // Make the structure
    //
    auto scof = std::make_shared<CoefClasses::SphStruct>();
    
    // =====================
    // Begin coordinate loop
    // =====================
    
    LegeQuad lw(knots);
    
    // Number of possible threads
    int nthrds = omp_get_max_threads();
    std::vector<Eigen::MatrixXd> potd(nthrds), legs(nthrds);

    for (auto & v : legs ) v.resize(Lmax+1, Lmax+1);

    std::vector<Eigen::MatrixXcd> mat(nthrds);
    for (auto & v : mat) {
      v.resize((Lmax+1)*(Lmax+2)/2, Nmax);
      v.setZero();
    }

#pragma omp parallel for
    for (int ijk=0; ijk<knots*knots*knots; ijk++) {

      // Get thread id
      int tid = omp_get_thread_num();

      // Get quadrature indicies
      int i = floor(ijk/(knots*knots)+1.0e-16);
      int j = (ijk  - i*knots*knots)/knots;
      int k = ijk - i*knots*knots - j*knots;
      
      double xx    =  ximin + (ximax - ximin)*lw.knot(i);
      double rr    =  x_to_r(xx);
      double costh = -1.0 + 2.0*lw.knot(j);
      double sinth = sqrt(std::abs(1.0 - costh*costh));
      double phi   = 2.0*M_PI/knots*k;
      
      double x = rr*sinth*cos(phi);
      double y = rr*sinth*sin(phi);
      double z = rr*costh;
      
      if (potential)
	get_dens(potd[tid], rr);
      else
	get_pot (potd[tid], rr);

      legendre_R(Lmax, costh, legs[tid]);

      double fval = func(x, y, z, time) * (ximax - ximin) * rr*rr /
	d_x_to_r(xx) * 2.0 * lw.weight(i) * lw.weight(j) * 2.0*M_PI/knots;

      for (int L=0, l=0; L<=Lmax; L++) {
	  
	for (int M=0; M<=L; M++, l++) {
	    
	  double prefac = sqrt( (2.0*L+1.0)/(4.0*M_PI) * exp(lgamma(L-M+1) - lgamma(L+M+1)) );
	  if (M) prefac *= M_SQRT2;

	  for (int n=0; n<Nmax; n++) {

	    if (M==0) {
	      mat[tid](l, n) += prefac * legs[tid](L, M) * potd[tid](L, n) * fval;
	    }
	    else {
	      double fac = prefac * legs[tid](L, M) * potd[tid](L, n) * fval;
	      mat[tid](l, n) += std::complex<double>(cos(phi*M), sin(phi*M)) * fac;
	    }
	  }
	}
      }
    }

    // Sum up results from all threads
    for (int n=1; n<nthrds; n++) mat[0] += mat[n];

    // Assign to CoefStruct
    scof->assign(mat[0], Lmax, Nmax);

    return scof;
  }

  double Spherical::computeQuadrature
  (std::function<double(double, double, double)> func,
   std::map<std::string, double>& params)
  {
    // Get mapping constant
    //
    double rmapping = rmap;
    if (params.find("rmapping") == params.end())
      std::cout << "---- BiorthBasis::computeQuadrature: using default rmapping="
		<< rmapping << std::endl;
    else
      rmapping = params["rmapping"];

    // Quadrature knots
    //
    int knots = 200;
    if (params.find("knots") != params.end())
      knots = static_cast<int>(params["knots"]);
    
    // Define mapping functions
    //
    auto r_to_x = [&](double r) -> double
    {
      if (r<0.0) throw std::runtime_error("BiorthBasis::computeQuadrature: r<0");
      return (r/rmapping-1.0)/(r/rmapping+1.0);
    };
    

    auto x_to_r = [&](double x) -> double
    {
      return (1.0 + x)/(1.0 - x) * rmapping;
    };
    

    auto d_x_to_r = [&](double x) -> double
    {
      return 0.5*(1.0 - x)*(1.0 - x)/rmapping;
    };
    
    double ximin = r_to_x(rmin);
    double ximax = r_to_x(rmax);

    if (ximin<=-1.0) throw std::runtime_error("BiorthBasis::computeQuadrature: x<=-1");
    if (ximax>= 1.0) throw std::runtime_error("BiorthBasis::computeQuadrature: x>=+1");

    if (ximax<=-1.0) throw std::runtime_error("BiorthBasis::computeQuadrature: x<=-1");
    if (ximax>= 1.0) throw std::runtime_error("BiorthBasis::computeQuadrature: x>=+1");

    int Lmax = lmax;
    int Nmax = nmax;

    // =====================
    // Begin coordinate loop
    // =====================
    
    LegeQuad lw(knots);
    
    // Number of possible threads
    int nthrds = omp_get_max_threads();

    // Storage for multithreading
    std::vector<double> ret(nthrds);

#pragma omp parallel for
    for (int ijk=0; ijk<knots*knots*knots; ijk++) {

      // Get thread id
      int tid = omp_get_thread_num();

      // Get quadrature indicies
      int i = floor(ijk/(knots*knots)+1.0e-16);
      int j = (ijk  - i*knots*knots)/knots;
      int k = ijk - i*knots*knots - j*knots;
      
      double xx =  ximin + (ximax - ximin)*lw.knot(i);
      double rr =  x_to_r(xx);
      double costh = -1.0 + 2.0*lw.knot(j);
      double sinth = sqrt(std::abs(1.0 - costh*costh));
      double phi = 2.0*M_PI/knots*k;
      
      double x = rr*sinth*cos(phi);
      double y = rr*sinth*sin(phi);
      double z = rr*costh;
      
      double fval = func(x, y, z) * (ximax - ximin) * rr*rr /
	d_x_to_r(xx) * 2.0 * lw.weight(i) * lw.weight(j) * 2.0*M_PI/knots;

      ret[tid] += fval;
    }

    for (int n=1; n<nthrds; n++) ret[0] += ret[n];

    return ret[0];
  }

  CoefClasses::CoefStrPtr Cylindrical::makeFromFunction
  (std::function<double(double, double, double, double time)> func,
   std::map<std::string, double>& params, double time, bool potential)
  {
    CoefClasses::CoefStrPtr coefs;

    // Quadrature knots
    //
    int knots = 200;
    if (params.find("knots") != params.end())
      knots = static_cast<int>(params["knots"]);
    
    // Get from internal cylindrical class instance
    //
    double ASCL   = sl->get_ascale();
    double HSCL   = sl->get_hscale();
    double Rtable = sl->get_rtable();

    double xmin = sl->r_to_xi(sl->RMIN*ASCL);
    double xmax = sl->r_to_xi(Rtable*ASCL);
      
    double ymin = sl->z_to_y(-Rtable*ASCL);
    double ymax = sl->z_to_y( Rtable*ASCL);

    int Mmax = sl->get_mmax();
    int Nmax = sl->get_order();

    // Make the structure
    //
    auto scof = std::make_shared<CoefClasses::CylStruct>();

    // =====================
    // Begin coordinate loop
    // =====================

    LegeQuad lw(knots);

    // Number of possible threads
    //
    int nthrds = omp_get_max_threads();

    std::vector<Eigen::MatrixXcd> mat(nthrds);
    for (auto & v : mat) {
      v.resize(Mmax+1, Nmax);
      v.setZero();
    }

#pragma omp parallel for
    for (int ijk=0; ijk<knots*knots*knots; ijk++) {

      // Get thread id
      int tid = omp_get_thread_num();

      // Get quadrature indicies
      int i = floor(ijk/(knots*knots)+1.0e-16);
      int j = (ijk  - i*knots*knots)/knots;
      int k = ijk - i*knots*knots - j*knots;
      
      double xx = xmin + (xmax - xmin)*lw.knot(i);
      double yy = ymin + (ymax - ymin)*lw.knot(j);

      double R =   sl->xi_to_r(xx);
      double z =   sl->y_to_z(yy);
      double phi = 2.0*M_PI/knots*k;
      
      double x = R*cos(phi);
      double y = R*sin(phi);

      double fac = (xmax - xmin)*(ymax - ymin) * lw.weight(i)*lw.weight(j) *
	2.0*M_PI/knots * func(x, y, z, time) * R /
	sl->d_xi_to_r(xx) * sl->d_y_to_z(yy);

      for (int mm=0; mm<=Mmax; mm++) {

	double mcos = cos(phi*mm);
	double msin = sin(phi*mm);

	for (int nn=0; nn<Nmax; nn++) {

	  double pC, pS;
	  if (potential)
	    sl->getDensSC(mm, nn, R, z, pC, pS);
	  else
	    sl->getPotSC(mm, nn, R, z, pC, pS);

	  mat[tid](mm, nn) += std::complex<double>(pC*mcos, pS*msin) * fac;
	}
      }
    }

    // Sum up results from all threads
    for (int n=1; n<nthrds; n++) mat[0] += mat[n];

    // Assign to CoefStruct
    scof->assign(mat[0], Mmax, Nmax);    
    
    return scof;
  }

  double Cylindrical::computeQuadrature
  (std::function<double(double, double, double)> func,
   std::map<std::string, double>& params)
  {
    CoefClasses::CoefStrPtr coefs;

    // Quadrature knots
    //
    int knots = 200;
    if (params.find("knots") != params.end())
      knots = static_cast<int>(params["knots"]);
    
    // Get from internal cylindrical class instance
    //
    double ASCL   = sl->get_ascale();
    double HSCL   = sl->get_hscale();
    double Rtable = sl->get_rtable();

    double xmin = sl->r_to_xi(sl->RMIN*ASCL);
    double xmax = sl->r_to_xi(Rtable*ASCL);
      
    double ymin = sl->z_to_y(-Rtable*ASCL);
    double ymax = sl->z_to_y( Rtable*ASCL);

    int Mmax = sl->get_mmax();
    int Nmax = sl->get_order();

    // Make the structure
    //
    auto scof = std::make_shared<CoefClasses::CylStruct>();

    // =====================
    // Begin coordinate loop
    // =====================

    LegeQuad lw(knots);

    double ret = 0.0;
      
    // Number of possible threads
    //
    int nthrds = omp_get_max_threads();

#pragma omp parallel for
    for (int ijk=0; ijk<knots*knots*knots; ijk++) {

      // Get thread id
      int tid = omp_get_thread_num();

      // Get quadrature indicies
      int i = floor(ijk/(knots*knots)+1.0e-16);
      int j = (ijk  - i*knots*knots)/knots;
      int k = ijk - i*knots*knots - j*knots;
      
      double xx = xmin + (xmax - xmin)*lw.knot(i);
      double yy = ymin + (ymax - ymin)*lw.knot(j);

      double R =   sl->xi_to_r(xx);
      double z =   sl->y_to_z(yy);
      double phi = 2.0*M_PI/knots*k;
      
      double x = R*cos(phi);
      double y = R*sin(phi);

      double fac = (xmax - xmin)*(ymax - ymin) * lw.weight(i)*lw.weight(j) *
	2.0*M_PI/knots * func(x, y, z) * R /
	sl->d_xi_to_r(xx) * sl->d_y_to_z(yy);

#pragma omp critical
      ret += fac;
    }
    
    return ret;
  }


}
// END namespace BasisClasses
