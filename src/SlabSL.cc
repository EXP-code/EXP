#include <filesystem>
#include <cmath>
#include <iomanip>
#include <fstream>
#include <algorithm>

#include "expand.H"

#include "SlabSL.H"

using namespace std::literals::complex_literals;

const std::set<std::string>
SlabSL::valid_keys = {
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
  "nint",
  "value0",
  "fixed0",
  "freeze0",
  "freeze0file",
  "no_even",
  "no_odd",
  "samplesz",
  "self_consistent",
  "zero_coefs",
  "orthochk",
  "cachename"
};

//@{
//! These are for testing exclusively (should be set false for production)
static bool cudaAccumOverride = false;
static bool cudaAccelOverride = false;
//@}

SlabSL::SlabSL(Component* c0, const YAML::Node& conf) : Basis(c0, conf)
{
  id = "Slab (Sturm-Liouville)";

  // Default values
  //
  nminx = nminy = 0;
  nmaxx = nmaxy = nmaxz = 6;
  zmax      = 10.0;
  hslab     = 0.2;
  coef_dump = true;
  cachename = "";

#if HAVE_LIBCUDA==1
  cuda_aware = true;
#endif

  // Parse the YAML and initialize CUDA if needed
  //
  initialize();

  if (cachename.size()==0)
    throw std::runtime_error("SlabSL: you must specify a cachename");

  SLGridSlab::mpi  = 1;
  SLGridSlab::ZBEG = 0.0;
  SLGridSlab::ZEND = 0.1;
  SLGridSlab::H    = hslab;
  
  int nnmax = (nmaxx > nmaxy) ? nmaxx : nmaxy;

  // Make the Sturm-Liouville grid and basis functions
  //
  grid = std::make_shared<SLGridSlab>(nnmax, nmaxz, ngrid, zmax, cachename,
				      cmap, type, false, Lx, Ly);

  // Test for basis consistency (will generate an exception if maximum
  // error is out of tolerance)
  //
  double worst = 0.0, diff = 0.0;
  int kxw = 0, kyw = 0;
  auto test = grid->orthoCheck(10000);
  for (int kx=0, indx=0; kx<=nnmax; kx++) {
    for (int ky=0; ky<=(Lx == Ly ? kx : nnmax); ky++, indx++) {
      for (int n1=0; n1<nmaxz; n1++) {
	for (int n2=0; n2<nmaxz; n2++) {
	  if (n1==n2) diff = fabs(test[indx](n1, n2) - 1.0);
	  else diff = fabs(test[indx](n1, n2));
	  if (diff > worst) {
	    worst = diff;
	    kxw = kx;
	    kyw = ky;
	  }
	}
      }
    }
  }
	  
  // Diagnostic output for debugging.
  //  +--- Set to 'true' only for deep debugging; 'false' for production.
  //  |
  //  v
  if (orthochk) {
    std::ofstream tmp("SlabSL.ortho");
    for (int kx=0, indx=0; kx<=nnmax; kx++) {
      for (int ky=0; ky<=kx; ky++, indx++) {
	tmp << "---- kx=" << kx << "  ky=" << ky << std::endl
	    << test[indx] << std::endl;
      }
    }
  }

  // Tolerance checking for basis orthgonality
  if (worst > __EXP__::orthoTol) {
    if (myid==0)
      std::cout << "SlabSL: orthogonality failure, worst=" << worst
		<< " at (" << kxw << ", " << kyw << ")" << std::endl;
    throw std::runtime_error("SlabSL: biorthogonal sanity check");
  } else {
    if (myid==0)
      std::cout << "---- SlabSL: biorthogonal check passed, worst="
		<< worst << std::endl;
  }

  // Allocate temporary storage for coefficients
  //
  expccof.resize(nthrds);
  for (auto & v : expccof) v.resize(imx, imy, imz);
    
  // Lx and Ly are both 1.0, so the wavenumbers are 2*pi*n with n an
  // integer
  dfac  = 2.0*M_PI;
  kfacX = std::complex<double>(0.0, dfac/Lx);
  kfacY = std::complex<double>(0.0, dfac/Ly);
    
  // Arrays for multithreading force evaluation
  zpot.resize(nthrds);
  zfrc.resize(nthrds);
  zden.resize(nthrds);

  for (auto & v : zpot) v.resize(nmaxz);
  for (auto & v : zfrc) v.resize(nmaxz);
  for (auto & v : zden) v.resize(nmaxz);

  // Allocate coefficient tensor (one for each multistep level) and
  // zero-out contents
  //
  differ1 = std::vector< std::vector<coefType> >(nthrds);
  for (int n=0; n<nthrds; n++) {
    differ1[n].resize(multistep+1);
    for (int i=0; i<=multistep; i++)
      differ1[n][i].resize(imx, imy, imz);
  }

  // MPI buffer space (including multistep arrays)
  //
  unsigned sz = (multistep+1)*jmax;
  pack  .resize(sz);
  unpack.resize(sz);

  // Coefficient evaluation times
  // 
  expccofN.resize(multistep+1);
  expccofL.resize(multistep+1);
  for (int i=0; i<=multistep; i++) {
    expccofN[i] = std::make_shared<coefType>(imx, imy, imz);
    expccofL[i] = std::make_shared<coefType>(imx, imy, imz);
    expccofN[i] -> setZero();
    expccofL[i] -> setZero();
  }

  // Freeze the k=0 field at its first evaluation (or restore it on a
  // restart)
  //
  if (freeze0 != Freeze0::none) {
    if (not self_consistent) {
      if (myid==0)
	std::cout << "---- SlabSL: freeze0=" << freeze0Name(freeze0)
		  << " is ignored because self_consistent=false" << std::endl;
      freeze0 = Freeze0::none;
    } else {
      if (freeze0file.size()==0)
	freeze0file = outdir + "SlabSL.freeze0." + component->name + "." + runtag + ".yml";
      if (fixed0 and myid==0)
	std::cout << "---- SlabSL: freeze0=" << freeze0Name(freeze0)
		  << " overrides fixed0/value0 (value0=" << value0 << " ignored)" << std::endl;
      fixed0 = false;		// live k=0 until the first evaluation
      freeze0_pending = true;
      coefs0.assign(nmaxz, 0.0);
      if (restart) {
	if (freeze0Restore()) freeze0_pending = false;
      }
      if (freeze0_pending and myid==0)
	std::cout << "---- SlabSL: freeze0=" << freeze0Name(freeze0)
		  << ": the k=0 field will be frozen at the first coefficient evaluation"
		  << " and saved to <" << freeze0file << ">" << std::endl;
    }
  }
}

std::string SlabSL::freeze0Name(Freeze0 m)
{
  switch (m) {
  case Freeze0::n0:  return "n0";
  case Freeze0::all: return "all";
  default:           return "none";
  }
}

void SlabSL::freeze0Capture()
{
  // expccof[0] holds the complete, MPI-reduced coefficients here, so it
  // is identical on all ranks and no broadcast is needed
  //
  for (int iz=0; iz<nmaxz; iz++) coefs0[iz] = expccof[0](nmaxx, nmaxy, iz);

  if (freeze0 == Freeze0::n0) {
    value0 = coefs0[0].real();
    fixed0 = true;
  }
  freeze0_pending = false;

  if (myid==0) {
    std::cout << "---- SlabSL: freeze0=" << freeze0Name(freeze0)
	      << ": k=0 field frozen at T=" << tnow;
    if (freeze0 == Freeze0::n0)
      std::cout << ", value0=" << std::setprecision(12) << value0
		<< " (fixed0 on; k=0, n>0 terms zero)";
    else
      std::cout << ", all " << nmaxz << " k=0 coefficients";
    std::cout << std::endl << "---- SlabSL: k=0 coefficients [n: real imag]:";
    for (int iz=0; iz<nmaxz; iz++)
      std::cout << " " << iz << ": " << std::setprecision(10)
		<< coefs0[iz].real() << " " << coefs0[iz].imag() << ";";
    std::cout << std::endl;
    if (std::abs(coefs0[0].imag()) > 1.0e-8*std::abs(coefs0[0].real()))
      std::cout << "---- SlabSL: WARNING: Im c(0,0,0) is not negligible" << std::endl;
    freeze0Write();
  }
}

void SlabSL::freeze0Write()
{
  std::ofstream out(freeze0file);
  if (not out) {
    std::cout << "---- SlabSL: WARNING: could not write <" << freeze0file
	      << ">; a restart will re-measure the frozen k=0 field" << std::endl;
    return;
  }
  out << std::setprecision(17)
      << "# SlabSL freeze0 state: written by EXP when the k=0 field was\n"
      << "# frozen and read back on a restart.  Do not edit.\n"
      << "runtag: "    << runtag << "\n"
      << "component: " << component->name << "\n"
      << "mode: "      << freeze0Name(freeze0) << "\n"
      << "time: "      << tnow << "\n"
      << "nmaxz: "     << nmaxz << "\n"
      << "value0: "    << coefs0[0].real() << "\n"
      << "coefs0_real: [";
  for (int iz=0; iz<nmaxz; iz++) out << (iz ? ", " : "") << coefs0[iz].real();
  out << "]\ncoefs0_imag: [";
  for (int iz=0; iz<nmaxz; iz++) out << (iz ? ", " : "") << coefs0[iz].imag();
  out << "]\n";
}

bool SlabSL::freeze0Restore()
{
  // Root reads and checks the file; the result is broadcast
  //
  int ok = 0;
  std::vector<double> buf(2*nmaxz + 1, 0.0);

  if (myid==0) {
    std::string why;
    std::error_code ec;
    if (not std::filesystem::exists(freeze0file, ec)) {
      why = ec ? ec.message() : "file not found";
    } else {
      try {
	YAML::Node node = YAML::LoadFile(freeze0file);
	std::string mode = node["mode"].as<std::string>();
	int nz = node["nmaxz"].as<int>();
	auto re = node["coefs0_real"].as<std::vector<double>>();
	auto im = node["coefs0_imag"].as<std::vector<double>>();
	if (mode != freeze0Name(freeze0))
	  why = "mode " + mode + " in the file differs from freeze0=" + freeze0Name(freeze0);
	else if (nz != nmaxz or int(re.size()) != nmaxz or int(im.size()) != nmaxz)
	  why = "nmaxz in the file differs from this run";
	else {
	  for (int iz=0; iz<nmaxz; iz++) { buf[2*iz] = re[iz]; buf[2*iz+1] = im[iz]; }
	  buf[2*nmaxz] = node["time"].as<double>();
	  ok = 1;
	}
      }
      catch (const std::exception& e) {
	why = std::string("parse error: ") + e.what();
      }
    }
    if (not ok)
      std::cout << "---- SlabSL: WARNING: restart with freeze0=" << freeze0Name(freeze0)
		<< " but <" << freeze0file << "> is not usable (" << why
		<< "); the k=0 field will be re-measured at the first evaluation" << std::endl;
  }

  MPI_Bcast(&ok, 1, MPI_INT, 0, MPI_COMM_WORLD);
  if (not ok) return false;
  MPI_Bcast(buf.data(), buf.size(), MPI_DOUBLE, 0, MPI_COMM_WORLD);

  for (int iz=0; iz<nmaxz; iz++) coefs0[iz] = {buf[2*iz], buf[2*iz+1]};
  if (freeze0 == Freeze0::n0) {
    value0 = coefs0[0].real();
    fixed0 = true;
  }

  if (myid==0) {
    std::cout << "---- SlabSL: restart: freeze0=" << freeze0Name(freeze0)
	      << ": k=0 field restored from <" << freeze0file << "> (frozen at T="
	      << buf[2*nmaxz] << ")";
    if (freeze0 == Freeze0::n0)
      std::cout << ", value0=" << std::setprecision(12) << value0 << " (fixed0 on)";
    std::cout << std::endl;
  }
  return true;
}

SlabSL::~SlabSL()
{
#if HAVE_LIBCUDA==1
  if (component->cudaDevice>=0) destroy_cuda();
#endif
}

void SlabSL::initialize()
{
  // Remove matched keys
  //
  for (auto v : valid_keys) current_keys.erase(v);
  
  // Assign values from YAML
  //
  try {
    if (conf["nmaxx"])          nmaxx       = conf["nmaxx"].as<int>();
    if (conf["nmaxy"])          nmaxy       = conf["nmaxy"].as<int>();
    if (conf["nmaxz"])          nmaxz       = conf["nmaxz"].as<int>();
    if (conf["nminx"])          nminx       = conf["nminx"].as<int>();
    if (conf["nminy"])          nminy       = conf["nminy"].as<int>();
    if (conf["ngrid"])          ngrid       = conf["ngrid"].as<int>();
    if (conf["Lx"   ])          Lx          = conf["Lx"   ].as<double>();
    if (conf["Ly"   ])          Ly          = conf["Ly"   ].as<double>();
    if (conf["hslab"])          hslab       = conf["hslab"].as<double>();
    if (conf["zmax" ])          zmax        = conf["zmax" ].as<double>();
    if (conf["cmap" ])          cmap        = conf["cmap" ].as<std::string>();
    if (conf["type" ])          type        = conf["type" ].as<std::string>();
    if (conf["value0"])         value0      = conf["value0"].as<double>();
    if (conf["fixed0"])         fixed0      = conf["fixed0"].as<bool>();
    if (conf["freeze0file"])    freeze0file = conf["freeze0file"].as<std::string>();
    if (conf["freeze0"]) {
      std::string v = conf["freeze0"].as<std::string>();
      std::transform(v.begin(), v.end(), v.begin(),
		     [](unsigned char c){ return std::tolower(c); });
      if      (v=="none" or v=="false" or v=="no" or v=="off") freeze0 = Freeze0::none;
      else if (v=="n0"   or v=="true"  or v=="yes" or v=="on") freeze0 = Freeze0::n0;
      else if (v=="all")                                       freeze0 = Freeze0::all;
      else
	throw std::runtime_error("SlabSL: freeze0 must be one of none, n0 (true), all; got '" + v + "'");
    }
    if (conf["no_even"])        no_even     = conf["no_even"].as<bool>();
    if (conf["no_odd"])         no_odd      = conf["no_odd"].as<bool>();
    if (conf["orthochk"])       orthochk    = conf["orthochk"].as<bool>();
    if (conf["cachename"])      cachename   = conf["cachename"].as<std::string>();

    if (conf["self_consistent"]) {
      self_consistent = conf["self_consistent"].as<bool>();
    } else
      self_consistent = true;

    if (conf["zero_coefs"]) {
      zero_coefs = conf["zero_coefs"].as<bool>();
    } else
      zero_coefs = true;

    if (conf["nint"]) {
      nint = conf["nint"].as<int>();
      if (nint > 0) computeSubsample = true;
    }

    if (conf["samplesz"]) {
      sampT = conf["samplesz"].as<int>();
    }

    if (computeSubsample && sampT <= 0) {
      throw std::runtime_error("SlabSL: samplesz must be > 0 when nint>0");
    }
  }
  catch (YAML::Exception & error) {
    if (myid==0) std::cout << "Error parsing parameters in SlabSL: "
			   << error.what() << std::endl
			   << std::string(60, '-') << std::endl
			   << "Config node"        << std::endl
			   << std::string(60, '-') << std::endl
			   << conf                 << std::endl
			   << std::string(60, '-') << std::endl;
    throw std::runtime_error("SlabSL::initialze: error parsing YAML");
  }

  // Slab size sanity check
  //
  if (Lx <= 0.0 or Ly <= 0.0) {
    std::ostringstream msg;
    msg << "SlabSL: Lx=" << Lx << " << and Ly=" << Ly
	<< " must be greater than zero!";
    throw std::runtime_error(msg.str());
  }

  // Horizontal basis normalization
  //
  normXY = 1.0/sqrt(Lx*Ly);

  // Set dimensions of coefficient tensor and total storage in tensor
  //
  imx  = 1 + 2*nmaxx;		// Number of x wavenumber
  imy  = 1 + 2*nmaxy;		// Number of y wavenumbers
  imz  = nmaxz;			// Number of vertical functions
  jmax = imx * imy * imz;	// Total storage in tensor

  // Initialize covariance
  //
  init_covariance();

  // Convert cmap to lower case (needed by cuda)
  //
  std::transform(cmap.begin(), cmap.end(), cmap.begin(),
		 [](unsigned char c){ return std::tolower(c); });

#if HAVE_LIBCUDA==1
  // Cuda initialization (if needed)
  //
  cuda_initialize();
#endif
}

void SlabSL::init_covariance()
{
  if (computeSubsample) {

    meanV.resize(sampT);
    for (auto& v : meanV) {
      v.resize(jmax);
    }

    workV1.resize(nthrds);
    for (auto& v : workV1) v.resize(jmax);

    if (fullCovar) {
      covrV.resize(sampT);
      for (auto& v : covrV) {
	v.resize(jmax, jmax);
      }
    } else {
      covrV.clear();
    }

    sampleCounts.resize(sampT);
    sampleMasses.resize(sampT);
      
    meanV1.resize(nthrds);
    covrV1.resize(nthrds);
    countV1.resize(nthrds);
    massV1.resize(nthrds);

    for (int n=0; n<nthrds; n++) {
      meanV1[n].resize(sampT);
      covrV1[n].resize(sampT);
      for (int T=0; T<sampT; T++) {
	meanV1[n][T].resize(jmax);
	if (fullCovar) {
	  covrV1[n][T].resize(jmax, jmax);
	}
      }
      countV1[n].resize(sampT);
      massV1[n].resize(sampT);
    }

    zero_covariance();
  }
}


void SlabSL::zero_covariance()
{
  for (int T=0; T<sampT; T++) {
    meanV[T].setZero();
    if (fullCovar) {
      covrV[T].setZero();
    }
  }
    
  sampleCounts.setZero();
  sampleMasses.setZero();

  for (int n=0; n<nthrds; n++) {
    for (int T=0; T<sampT; T++) {
      meanV1[n][T].setZero();
      if (fullCovar) {
	covrV1[n][T].setZero();
      }
    }
    workV1[n].setZero();
    countV1[n].setZero();
    massV1[n].setZero();
  }
}

void SlabSL::determine_coefficients(void)
{
  //  Coefficients are ordered as follows:
  //  n=-nmax,-nmax+1,...,0,...,nmax-1,nmax in a single array for each
  //  dimension with z dimension changing most rapidly

  // Clean acculumulation arrays
  //
  for (int i=0; i<nthrds; i++) {
    use[i] = 0;
    expccof[i].setZero();
  }

  // Swap interpolation arrays
  //
  if (multistep) {

    auto p = expccofL[mlevel];
  
    expccofL[mlevel] = expccofN[mlevel];
    expccofN[mlevel] = p;
  
    // Clean arrays for current level
    //
    expccofN[mlevel]->setZero();
  }

  // Determine whether or not to compute a subsample
  //
  if (mstep==0 or mstep==std::numeric_limits<int>::max()) {
    if (nint>0 && this_step % nint == 0) {
      if (tnow > last) {
	requestSubsample = true;
	last = tnow;
	zero_covariance();
      }
    }
  } else {
    subsampleComputed = false;
  }

#if HAVE_LIBCUDA==1
  (*barrier)("SlabSL::entering cuda coefficients", __FILE__, __LINE__);
  if (component->cudaDevice>=0 and use_cuda) {
    if (cudaAccumOverride) {
      component->CudaToParticles();
      exp_thread_fork(true);
    } else {
      determine_coefficients_cuda();
      DtoH_coefs(mlevel);
    }
  } else {
    exp_thread_fork(true);
  }
  (*barrier)("SlabSL::exiting cuda coefficients", __FILE__, __LINE__);
#else
  exp_thread_fork(true);
#endif

  int used1 = 0;		// Reduce over threads
  used = 0;
  for (int i=1; i<nthrds; i++) {
    used1 += use[i];
    expccof[0] += expccof[i];
  }
  
  MPI_Allreduce ( &used1, &used,  1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);

  if (multistep) {

    MPI_Allreduce( expccof[0].data(), expccofN[mlevel]->data(),
		   expccof[0].size(),
		   MPI_CXX_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD);
  } else {
    
    MPI_Allreduce( MPI_IN_PLACE, expccof[0].data(), expccof[0].size(),
		   MPI_CXX_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD);
  }

  // Accumulate mean and covariance subsample contributions
  //
  if (requestSubsample) {

    // Only finalize at the last multistep level
    //
    if ( (multistep and mlevel==multistep) or multistep==0 ) {
      
      // Sum over threads
      //
      for (int n=1; n<nthrds; n++) {
	for (int T=0; T<sampT; T++) {
	  meanV1[0][T] += meanV1[n][T];
	  if (fullCovar) {
	    covrV1[0][T] += covrV1[n][T];
	  }
	  countV1[0](T) += countV1[n](T);
	  massV1[0](T)  += massV1[n](T);
	}
      }

      // Sum over MPI ranks
      //
      for (int T=0; T<sampT; T++) {
	MPI_Allreduce( meanV1[0][T].data(), meanV[T].data(), meanV[T].size(),
		       MPI_CXX_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD);
	if (fullCovar)
	  MPI_Allreduce( covrV1[0][T].data(), covrV[T].data(), covrV[T].size(),
			 MPI_CXX_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD);
      }

      MPI_Allreduce( countV1[0].data(), sampleCounts.data(), sampleCounts.size(),
		     MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    
      MPI_Allreduce( massV1[0].data(), sampleMasses.data(), sampleMasses.size(),
		     MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

      requestSubsample  = false;
      subsampleComputed = true;
    }
  }

  // Last level?
  //
  if (multistep and mlevel==multistep) {
     compute_multistep_coefficients();
  }

  // Freeze the k=0 field at the first complete evaluation (freeze0)
  //
  if (freeze0_pending and (multistep==0 or mlevel==multistep)) {
    freeze0Capture();
  }

  // Only used if self_consistent is false to ensure that coefficients
  // are only computed once (at the first time step)
  //
  if (not self_consistent and firstime_coef) {
    if (multistep==0 or mlevel==multistep) {
      // Zero out all coefficients except for the (nmaxx+1, nmaxy+1, z)
      // plane (kx=0, ky=0) if requested.
      if (zero_coefs) {
	expcofF =
	  expccof[0].generate([this](const Eigen::array<Eigen::Index, 3>& coords) {
	  // Keep the data at (nmaxx, nmaxy, z)
	  if (coords[0] == this->nmaxx && coords[1] == this->nmaxy) {
            return this->expccof[0](coords);
	  }
	  // Zero out everything else
	  return std::complex<double>(0.0, 0.0);
	});

	// TEST
	if (myid==0) {
	  std::ofstream tmp("SlabSL.coefs_zeroed."+runtag+".dat");
	  for (int i=0; i<imx; i++) {
	    for (int j=0; j<imy; j++) {
	      for (int k=0; k<imz; k++) {
		tmp << std::setw(8) << i-nmaxx
		    << std::setw(8) << j-nmaxy
		    << std::setw(8) << k
		    << std::setw(20) << expcofF(i, j, k).real()
		    << std::setw(20) << expcofF(i, j, k).imag()
		    << std::endl;
	      }
	    }
	  }
	}
      } else {
	expcofF = expccof[0];
      }

      firstime_coef = false;
    }
  }
}

void * SlabSL::determine_coefficients_thread(void * arg)
{
  int ix, iy;

  std::complex<double> startx, starty, facx, facy;
  std::complex<double> stepx, stepy;

  unsigned nbodies = component->levlist[mlevel].size();
  int id     = *((int*)arg);
  int nbeg   = nbodies*id/nthrds;
  int nend   = nbodies*(id+1)/nthrds;
  double adb = cC->Adiabatic();

  for (int q=nbeg; q<nend; q++) {

    int i = component->levlist[mlevel][q];

				// Increment particle counter
    use[id]++;

    // Wrap positions into the periodic slab.
    cC->AddPos(i, 0, -Lx*std::floor(cC->Pos(i, 0)/Lx));
    cC->AddPos(i, 1, -Ly*std::floor(cC->Pos(i, 1)/Ly));

				// Recursion multipliers
    stepx = exp(-kfacX*cC->Pos(i, 0));
    stepy = exp(-kfacY*cC->Pos(i, 1));
   
				// Initial values
    startx = exp(static_cast<double>(nmaxx)*kfacX*cC->Pos(i, 0));
    starty = exp(static_cast<double>(nmaxy)*kfacY*cC->Pos(i, 1));
    
    double zz = cC->Pos(i, 2), ms = cC->Mass(i);

    // Biorthogonaity gives a -4𝛑 here
    constexpr double nrm = - 4.0*M_PI;
    double mm  = nrm * ms * adb;

    for (facx=startx, ix=0; ix<imx; ix++, facx*=stepx) {
      
      int ii  = ix - nmaxx;
      int iix = abs(ii);
      
      for (facy=starty, iy=0; iy<imy; iy++, facy*=stepy) {
	
	int jj  = iy - nmaxy;
	int iiy = abs(jj);
	
	if (iix > nmaxx) {
	  std::cerr << "Out of bounds: iix=" << ii << std::endl;
	}
	if (iiy > nmaxy) {
	  std::cerr << "Out of bounds: iiy=" << jj << std::endl;
	}
	
	grid->get_pot(zpot[id], zz, iix, iiy);

	for (int iz=0; iz<imz; iz++) {
	  expccof[id](ix, iy, iz) += mm*facx*facy*zpot[id][iz] * normXY;
	  
	  if (requestSubsample) {
	    workV1[id][(ix*imy + iy)*imz + iz] = nrm*facx*facy*zpot[id][iz] * normXY;
	  }
	}
      }
    }

    if (requestSubsample) {
      // Which subsample bin?
      //
      int T = q % sampT;

      // Accumulate counts and masses
      //
      countV1[id](T) += 1;
      massV1[id](T)  += ms;

      // Accumulate subsample contributions
      //
      meanV1[id][T] += workV1[id] * ms;
      if (fullCovar)
	covrV1[id][T] += workV1[id] * workV1[id].adjoint() * ms;
    }
  }
  // END: particle loop

    
  return (NULL);
}

void SlabSL::get_acceleration_and_potential(Component* C)
{
  cC = C;			// "Register" component
  nbodies = cC->Number();	// And compute number of bodies

  // Call the parallel acceleration and potential
  //
  MPL_start_timer();
  determine_acceleration_and_potential();
  MPL_stop_timer();

  // Clear external potential flag
  use_external = false;
}

void SlabSL::determine_acceleration_and_potential(void)
{
  if (play_back) {
    swap_coefs(expccofP, expccof);
  }

  if (use_external == false) {

    if (multistep && (self_consistent || initializing)) {
      compute_multistep_coefficients();
    }

  }

#if HAVE_LIBCUDA==1
  if (use_cuda and cC->cudaDevice>=0 and cC->force->cudaAware()) {
    if (cudaAccelOverride) {
      cC->CudaToParticles();
      exp_thread_fork(false);
      cC->ParticlesToCuda();
    } else {
      // Copy coefficients from this component to device
      //
      HtoD_coefs();
      //
      // Do the force computation
      //
      determine_acceleration_cuda();
    }
  } else {

    exp_thread_fork(false);

  }
#else

  exp_thread_fork(false);

#endif

  if (play_back) {
    swap_coefs(expccof, expccofP);
  }

  MPL_stop_timer();
}

void * SlabSL::determine_acceleration_and_potential_thread(void * arg)
{
  int ix, iy;
  std::complex<double> fac, facx, facy, potl, facf;
  std::complex<double> accx, accy, accz;

  unsigned nbodies = cC->Number();
  int id = *((int*)arg);
  int nbeg = nbodies*id/nthrds;
  int nend = nbodies*(id+1)/nthrds;

  // If we are multistepping, compute accel only at or above <mlevel>
  //
  for (int lev=mlevel; lev<=multistep; lev++) {

    unsigned nbodies = cC->levlist[lev].size();

    if (nbodies==0) continue;

    int nbeg = nbodies*(id  )/nthrds;
    int nend = nbodies*(id+1)/nthrds;

    for (int q=nbeg; q<nend; q++) {

      int i = cC->levlist[lev][q];

      accx = accy = accz = potl = 0.0;
    
      // Recursion multipliers
      //
      std::complex<double> stepx = exp(kfacX*cC->Pos(i, 0));
      std::complex<double> stepy = exp(kfacY*cC->Pos(i, 1));

      // Initial values (note sign change)
      //
      std::complex<double> startx = exp(-static_cast<double>(nmaxx)*kfacX*cC->Pos(i, 0));
      std::complex<double> starty = exp(-static_cast<double>(nmaxy)*kfacY*cC->Pos(i, 1));
    
      // Compute wavenumber; recall that the coefficients are stored
      // as follows: -nmax,-nmax+1,...,0,...,nmax-1,nmax
      //
      for (facx=startx, ix=0; ix<imx; ix++, facx*=stepx) {
	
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
	  
	  double zz = cC->Pos(i, 2);
	  
	  grid->get_pot  (zpot[id], zz, iix, iiy);
	  grid->get_force(zfrc[id], zz, iix, iiy);

	
	  for (int iz=0; iz<imz; iz++) {
	  
	    // Only exclude even or odd for k!=0
	    if (ii!=0 or jj!=0) {
	      if (no_even and iz%2==0) continue;
	      if (no_odd  and iz%2==1) continue;
	    }

	    // Is potential is fixed at (kx=0, ky=0)?
	    if (fixed0 and ii==0 and jj==0) {
	      if (iz==0) {
		fac  = facx*facy*zpot[id][iz]*value0 * normXY;
		facf = facx*facy*zfrc[id][iz]*value0 * normXY;
	      } else {
		fac  = 0.0;
		facf = 0.0;
	      }
	    }
	    // Frozen k=0 coefficients, all n (freeze0=all)
	    else if (ii==0 and jj==0 and frozenAll()) {
	      fac  = facx*facy*zpot[id][iz]*coefs0[iz] * normXY;
	      facf = facx*facy*zfrc[id][iz]*coefs0[iz] * normXY;
	    }
	    // Self consistent
	    else if (self_consistent) {
	      fac  = facx*facy*zpot[id][iz]*expccof[0](ix, iy, iz) * normXY;
	      facf = facx*facy*zfrc[id][iz]*expccof[0](ix, iy, iz) * normXY;
	    }
	    // Fixed coefficients (not self-consistent)
	    else {
	      fac  = facx*facy*zpot[id][iz]*expcofF(ix, iy, iz) * normXY;
	      facf = facx*facy*zfrc[id][iz]*expcofF(ix, iy, iz) * normXY;
	    }
	  
	    // Limit to minimum wave number
	    //
	    if (abs(ii)<nminx || abs(jj)<nminy) continue;
	  
	    potl += fac;
	  
	    accx += -kfacX*static_cast<double>(ii)*fac;
	    accy += -kfacY*static_cast<double>(jj)*fac;
	    accz += -facf;
	  }
	}
      }
      
      cC->AddAcc(i, 0, accx.real());
      cC->AddAcc(i, 1, accy.real());
      cC->AddAcc(i, 2, accz.real());
      cC->AddPot(i, potl.real());
    }
  }

  return (NULL);
}

void SlabSL::dump_coefs_h5(const std::string& file)
{
  // Add the current coefficients
  auto cur = std::make_shared<CoefClasses::SlabStruct>();

  cur->time     = tnow;
  cur->geom     = geoname[geometry];
  cur->id       = id;
  cur->time     = tnow;
  cur->nmaxx    = nmaxx;
  cur->nmaxy    = nmaxy;
  cur->nmaxz    = nmaxz;

  cur->allocate();		// Set the storage and copy the
				// coefficients through the map
  cur->setCoefs(expccof[0]);

  // Check if file exists
  //
  if (std::filesystem::exists(file)) {
    slabCoefs.clear();
    slabCoefs.add(cur);
    slabCoefs.ExtendH5Coefs(file);
  }
  // Otherwise, extend the existing HDF5 file
  //
  else {
    // Copy the YAML config.  We only need this on the first call.
    std::ostringstream sout; sout << conf;
    cur->buf = sout.str();	// Copy to CoefStruct buffer

    // Add the name attribute.  We only need this on the first call.
    slabCoefs.setName(component->name);

    // Add the default units
    slabCoefs.setUnits({{"length", "none", 1.0},
			{"mass",   "none", 1.0},
			{"time",   "none", 1.0}});

    // And the new coefficients and write the new HDF5
    slabCoefs.clear();
    slabCoefs.add(cur);
    slabCoefs.WriteH5Coefs(file);
  }
}

void SlabSL::multistep_update_begin()
{
  if (play_back and not play_cnew) return;

				// Clear the update matricies
  for (int n=0; n<nthrds; n++) {
    for (int M=mfirst[mdrft]; M<=multistep; M++) differ1[n][M].setZero();
  }
}

void SlabSL::multistep_update_finish()
{
  if (play_back and not play_cnew) return;

  // Combine the update matricies from all nodes
  //
  unsigned sz = (multistep - mfirst[mdrft] + 1)*jmax;

  // Zero the buffer space
  //
  std::fill(pack.begin(), pack.begin() + sz, 0.0);

  // Pack the difference matrices
  //
  for (int M=mfirst[mdrft]; M<=multistep; M++) {

    unsigned offset = (M - mfirst[mdrft])*jmax;

    for (int i=0; i<jmax; i++)
      for (int n=0; n<nthrds; n++) {
	pack[offset + i] += differ1[n][M].data()[i];
      }
  }

  MPI_Allreduce (pack.data(), unpack.data(), sz, 
		 MPI_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD);
  
  // Update the local coefficients
  //
  for (int M=mfirst[mdrft]; M<=multistep; M++) {

    unsigned offset = (M - mfirst[mdrft])*jmax;

    for (int i=0; i<jmax; i++)
      expccofN[M]->data()[i] += unpack[offset+i];
  }
}

void SlabSL::multistep_update(int from, int to, Component *c, int i, int id)
{
  if (play_back and not play_cnew) return;
  if (c->freeze(i)) return;

  double mass = -4.0 * M_PI * c->Mass(i) * component->Adiabatic();

  double x = c->Pos(i, 0);
  double y = c->Pos(i, 1);
  double z = c->Pos(i, 2);
  
  x -= Lx*std::floor(x/Lx);

  y -= Ly*std::floor(y/Ly);
    
  // Recursion multipliers
  std::complex<double> stepx = std::exp(-kfacX*x);
  std::complex<double> stepy = std::exp(-kfacY*y);
    
  // Initial values for recursion
  std::complex<double> startx = std::exp(kfacX*(x*nmaxx));
  std::complex<double> starty = std::exp(kfacY*(y*nmaxy));
  
  std::complex<double> facx, facy, facz;
  int ix, iy;

  for (facx=startx, ix=0; ix<imx; ix++, facx*=stepx) {

    int ii  = ix - nmaxx;
    int iix = abs(ii);

    for (facy=starty, iy=0; iy<imy; iy++, facy*=stepy) {
	
      int jj  = iy - nmaxy;
      int iiy = abs(jj);
	
      grid->get_pot(zpot[id], z, iix, iiy);

      for (int iz = 0; iz<imz; iz++) {
	std::complex<double> val = mass*facx*facy*zpot[id][iz] * normXY;
	
	differ1[id][from](ix, iy, iz) -= val;
	differ1[id][  to](ix, iy, iz) += val;
      }
      // END: vertical loop
    }
    // END: y horizontal loop
  }
  // END: x horizontal loop
}

void SlabSL::compute_multistep_coefficients()
{
  if (play_back and not play_cnew) return;

  // Clean coefficient matrix
  // 
  expccof[0].setZero();
    
  // Interpolate to get coefficients above
  // 
  for (int M=0; M<mfirst[mdrft]; M++) {
    
    double numer = static_cast<double>(mdrft            - dstepL[M][mdrft]);
    double denom = static_cast<double>(dstepN[M][mdrft] - dstepL[M][mdrft]);

    double b = numer/denom;	// Interpolation weights
    double a = 1.0 - b;

    for (int i=0; i<jmax; i++) {
      expccof[0].data()[i] +=
	a*expccofL[M]->data()[i] + b*expccofN[M]->data()[i] ;
    }
    
    // Sanity debug check
    // 
    if (a<0.0 && a>1.0) {
      std::cout << "Process " << myid
		<< ": interpolation error in multistep [a]" 
		<< std::endl;
    }
    if (b<0.0 && b>1.0) {
      std::cout << "Process " << myid
		<< ": interpolation error in multistep [b]" 
		<< std::endl;
    }
  }

  // Add coefficients at or below this level
  // 
  for (int M=mfirst[mdrft]; M<=multistep; M++) {

    for (int i=0; i<jmax; i++) {
      expccof[0].data()[i] += expccofN[M]->data()[i];
    }
  }
}

void SlabSL::writeCovarH5Params(HighFive::File& file)
{
  file.createAttribute<int>("nminx", HighFive::DataSpace::From(nminx)).write(nminx);
  file.createAttribute<int>("nminy", HighFive::DataSpace::From(nminy)).write(nminy);
  file.createAttribute<int>("nmaxx", HighFive::DataSpace::From(nmaxx)).write(nmaxx);
  file.createAttribute<int>("nmaxy", HighFive::DataSpace::From(nmaxy)).write(nmaxy);
  file.createAttribute<int>("nmaxz", HighFive::DataSpace::From(nmaxz)).write(nmaxz);
  file.createAttribute<int>("Lx",    HighFive::DataSpace::From(Lx   )).write(Lx);
  file.createAttribute<int>("Ly",    HighFive::DataSpace::From(Ly   )).write(Ly);
}

PotAccel::CovarData SlabSL::getSubsample()
{
  CovarData elem;

  std::get<0>(elem) = sampleCounts;
  std::get<1>(elem) = sampleMasses;
  std::get<2>(elem) = Eigen::Tensor<std::complex<double>, 3>(sampT, 1, jmax);
  std::get<3>(elem) = Eigen::Tensor<std::complex<double>, 4>(sampT, 1, jmax, jmax);

  if (not fullCovar) std::get<3>(elem).setZero();

  // Fill the covariance structure with subsamples
  //
  for (int T=0; T<sampT; T++) {
    std::get<2>(elem).chip(T, 0).chip(0, 0) =
      Eigen::TensorMap<Eigen::Tensor<std::complex<double>, 1>>
      (meanV[T].data(), jmax);
	
    // Use the map to copy the covariance if requested
    //
    if (fullCovar) {
      std::get<3>(elem).chip(T, 0).chip(0, 0) =
	Eigen::TensorMap<Eigen::Tensor<std::complex<double>, 2>>
	(covrV[T].data(), jmax, jmax);
    }
  }
    
  return elem;
}

// Return density, potential, and potential gradient at a point
void SlabSL::determine_fields_at_point
(double x, double y, double z,
 double *tdens0, double *tpotl0, double *tdens, double *tpotl, 
 double *tpotx, double *tpoty, double *tpotz)
{
  // Zero the fields
  //
  *tdens0 = *tpotl0 = 0.0;	// k==0 contribution
  *tdens  = *tpotl  = 0.0;	// k!=0 contribution
  *tpotx  = *tpoty  = *tpotz  = 0.0;

  // Recursion multipliers
  //
  std::complex<double> stepx = exp(kfacX*x);
  std::complex<double> stepy = exp(kfacX*y);

  // Initial values (note sign change)
  //
  std::complex<double> startx = exp(-static_cast<double>(nmaxx)*kfacX*x);
  std::complex<double> starty = exp(-static_cast<double>(nmaxy)*kfacX*y);
    
  std::complex<double> facx, facy, facz, facf, facd, fac;
  int ix, iy;

  // Compute wavenumber; recall that the coefficients are stored
  // as follows: -nmax,-nmax+1,...,0,...,nmax-1,nmax
  //
  for (facx=startx, ix=0; ix<imx; ix++, facx*=stepx) {
    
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
      
      grid->get_pot  (zpot[0], z, iix, iiy);
      grid->get_dens (zden[0], z, iix, iiy);
      grid->get_force(zfrc[0], z, iix, iiy);
	
      for (int iz=0; iz<imz; iz++) {
	  
	// Only exclude even or odd for k!=0
	if (ii!=0 or jj!=0) {
	  if (no_even and iz%2==0) continue;
	  if (no_odd  and iz%2==1) continue;
	}
	
	// Density is always live; potential and gradient follow the
	// same frozen/fixed selection as the particle force evaluation
	std::complex<double> cf;
	if (self_consistent) cf = expccof[0](ix, iy, iz);
	else                 cf = expcofF(ix, iy, iz);

	facd = facx*facy*zden[0][iz]*cf * normXY;

	if (fixed0 and ii==0 and jj==0) {
	  if (iz==0) {
	    fac  = facx*facy*zpot[0][iz]*value0 * normXY;
	    facf = facx*facy*zfrc[0][iz]*value0 * normXY;
	  } else {
	    fac  = 0.0;
	    facf = 0.0;
	  }
	}
	else if (ii==0 and jj==0 and frozenAll()) {
	  fac  = facx*facy*zpot[0][iz]*coefs0[iz] * normXY;
	  facf = facx*facy*zfrc[0][iz]*coefs0[iz] * normXY;
	}
	else {
	  fac  = facx*facy*zpot[0][iz]*cf * normXY;
	  facf = facx*facy*zfrc[0][iz]*cf * normXY;
	}
	
	// Limit to minimum wave number
	//
	if (abs(ii)<nminx || abs(jj)<nminy) continue;
	  
	if (ii==0 and jj==0) {
	  *tdens0 += facd.real();
	  *tpotl0 += fac.real();
	} else {
	  *tdens += facd.real();
	  *tpotl += fac.real();
	}

	*tpotx += (kfacX*static_cast<double>(ii)*fac).real();
	*tpoty += (kfacY*static_cast<double>(jj)*fac).real();
	*tpotz += facf.real();
      }
    }
  }
}
