/*
  Get the whole thing going by:
  -----------------------------
  1) reading in initial phase space
  2) computing potential initially
  3) dumping first phase-space and log file
  4) write parameter file
*/

#include <algorithm>
#include <cstdlib>             // For getenv
#include <map>
#include <sys/types.h>
#include <unistd.h>		// For getpid

#include "expand.H"
#include "ExternalCollection.H"
#include "OutputContainer.H"

void begin_run(void)
{
  //===================================
  // Initialize cuda device(s)
  //===================================

  initialize_cuda();

  //===================================
  // Make the instance containers
  //===================================
  
  comp     = new ComponentContainer;
  external = new ExternalCollection;
  output   = new OutputContainer;

  //===================================
  // Make the Vector class mutex
  //===================================
  
  int errcode = pthread_mutex_init(&mem_lock, NULL), nOK = 0;
  if (errcode) {
    cerr << "Process " << myid 
	 << ": failed to make the Vector class memory lock, errcode=" 
	 << errcode << endl;
    nOK = 1;
  }

  MPI_Allreduce(&nOK, &errcode, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  if (errcode) {
    MPI_Finalize();
    exit(115);
  }

  //===================================
  // Make the kick/drift thread vectors
  //===================================
  
  posvel_data = vector<thrd_pass_posvel>(nthrds);
  posvel_thrd = vector<pthread_t>       (nthrds);

  //==============================
  // Initialize multistepping
  //==============================

  initialize_multistep();

  //===================================
  // Initialize phase-space components 
  //===================================

  comp->initialize();

  //===================================
  // Initialize external forces, if any
  //===================================

  external->initialize();
  
  //===============================
  // Compute initial acceleration
  //===============================

  initializing = true;
  
  //================================
  // Multistep level initialization
  //================================

  if (multistep) {

    comp->multistep_reset();

    //=====================================
    // Compute coefficients at every level
    //=====================================

    for (int M=0; M<=multistep; M++) comp->compute_expansion(M);
    //                          ^
    //                          |
    // Loop on all levels-------+

    //========================
    // Compute full potential
    //========================

    comp->compute_potential(0);
    //                      ^
    //                      |
    //   All time levels----/

    //==============================
    // Initialize multistep levels
    //==============================

    adjust_multistep_level();
    //  ^
    //  |  
    //  \----All on first call
    
  }

  //===========================================
  // Compute coefficients (again if multistep)
  //===========================================

  if (multistep) comp->multistep_reset();

  for (int M=0; M<=multistep; M++) comp->compute_expansion(M);

  comp->compute_potential(0);

  initializing = false;

  //===================================
  // Initialize output routines
  //===================================

  output->initialize();

  // Step-end hook for external forces at the initial (synchronized)
  // phase space
  external->stepEnd();

  output->Run(0);

  //======================
  // Write parameter file 
  //======================

  write_parm();

}


#if HAVE_LIBCUDA==1
namespace {
constexpr int gpuUuidLength = 36;

std::string gpuUuid(int ordinal, const std::string& diagnostic)
{
  cudaDeviceProp properties{};
  const auto status = cudaGetDeviceProperties(&properties, ordinal);
  if (status != cudaSuccess)
    throw GenericError("Could not query CUDA ordinal " + std::to_string(ordinal) +
		       " on " + diagnostic + ": " + cudaGetErrorString(status),
		       __FILE__, __LINE__, 1000, true);

  constexpr char hex[] = "0123456789abcdef";
  std::string uuid;
  uuid.reserve(gpuUuidLength);
  for (int i = 0; i < sizeof(properties.uuid.bytes); ++i) {
    if (i == 4 || i == 6 || i == 8 || i == 10) uuid += '-';
    const auto byte = static_cast<unsigned char>(properties.uuid.bytes[i]);
    uuid += hex[byte >> 4];
    uuid += hex[byte & 0xf];
  }
  return uuid;
}
}
#endif

void initialize_cuda()
{
#if HAVE_LIBCUDA==1
  int deviceCount = 0;

  cudaGlobalDevice = -1;

  if (use_cuda) {

    pid_t pid = getpid();

    const auto countStatus = cudaGetDeviceCount(&deviceCount);

    const auto rank = std::find(siblingList.begin(), siblingList.end(), myid);
    const auto localRank = rank - siblingList.begin();
    const int totalCount = std::max(deviceCount, ngpus);
    const char* visibleDevices = std::getenv("CUDA_VISIBLE_DEVICES");

    std::ostringstream diagnostic;
    diagnostic << "Rank [" << myid << "] on [" << processor_name << "]"
	       << ", node-local rank=" << localRank << "/" << siblingList.size()
	       << ", visible CUDA devices=" << deviceCount
	       << ", gpu_assignment=" << gpu_assignment
	       << ", ngpus=" << ngpus << ", CUDA_VISIBLE_DEVICES=";
    if (visibleDevices) diagnostic << '"' << visibleDevices << '"';
    else diagnostic << "<unset>";

    const std::string context = diagnostic.str();
    if (countStatus != cudaSuccess)
      throw GenericError("cudaGetDeviceCount failed on " + context + ": " +
			 cudaGetErrorString(countStatus), __FILE__, __LINE__, 1000, true);
    if (deviceCount == 0 || rank == siblingList.end())
      throw GenericError("Could not assign a CUDA device on " + context,
			 __FILE__, __LINE__, 1000, true);

    std::string selectedUuid;
    MPI_Comm nodeComm = MPI_COMM_NULL;
    if (gpu_assignment != "auto")
      MPI_Comm_split(MPI_COMM_WORLD, siblingList.front(), myid, &nodeComm);

    if (gpu_assignment == "task") {
      if (gpu_ordinal >= deviceCount)
	throw GenericError("gpu_ordinal " + std::to_string(gpu_ordinal) +
			   " is outside the visible device list on " + context,
			   __FILE__, __LINE__, 1000, true);
      cudaGlobalDevice = gpu_ordinal;
      selectedUuid = gpuUuid(cudaGlobalDevice, context);
      std::string selectedByRank(gpuUuidLength * siblingList.size(), '\0');
      MPI_Allgather(selectedUuid.data(), gpuUuidLength, MPI_CHAR,
		    selectedByRank.data(), gpuUuidLength, MPI_CHAR, nodeComm);
      if (localRank == 0) {
	std::map<std::string, std::vector<int>> ranksByUuid;
	for (std::size_t i = 0; i < siblingList.size(); ++i)
	  ranksByUuid[selectedByRank.substr(i * gpuUuidLength, gpuUuidLength)]
	    .push_back(siblingList[i]);
	for (const auto& [uuid, ranks] : ranksByUuid) {
	  if (ranks.size() < 2) continue;
	  std::ostringstream warning;
	  warning << "---- CUDA task assignment on [" << processor_name
		  << "]: GPU UUID " << uuid << " is shared by ranks";
	  for (int sharedRank : ranks) warning << ' ' << sharedRank;
	  std::cerr << warning.str() << std::endl;
	}
      }
    } else if (gpu_assignment == "node") {
      std::string visibleUuids;
      for (int ordinal = 0; ordinal < deviceCount; ++ordinal)
	visibleUuids += gpuUuid(ordinal, context);
      int rootListLength = visibleUuids.size();
      MPI_Bcast(&rootListLength, 1, MPI_INT, 0, nodeComm);
      std::string rootUuids = visibleUuids;
      rootUuids.resize(rootListLength);
      MPI_Bcast(rootUuids.data(), rootListLength, MPI_CHAR, 0, nodeComm);
      if (visibleUuids != rootUuids)
	throw GenericError("Node assignment requires identical ordered GPU UUID lists. " +
			   context + " differs from rank " + std::to_string(siblingList.front()) +
			   ". Use gpu_assignment: task for per-task GPU binding",
			   __FILE__, __LINE__, 1000, true);
      if (!gpu_allow_sharing && siblingList.size() > static_cast<std::size_t>(deviceCount))
	throw GenericError("More ranks than visible GPUs on " + context +
			   ". Set gpu_allow_sharing: true to allow round-robin GPU sharing",
			   __FILE__, __LINE__, 1000, true);
      cudaGlobalDevice = localRank % deviceCount;
      selectedUuid = visibleUuids.substr(cudaGlobalDevice * gpuUuidLength, gpuUuidLength);
    } else if (deviceCount == 1) {
      // A task with one visible GPU always addresses it as device 0.
      cudaGlobalDevice = 0;
    } else if (localRank < totalCount) {
      cudaGlobalDevice = localRank % deviceCount;
    }

    if (nodeComm != MPI_COMM_NULL) MPI_Comm_free(&nodeComm);
    if (cudaGlobalDevice < 0) {
      // Other ranks may already be entering the collective CUDA error check.
      throw GenericError("Could not assign a CUDA device on " + diagnostic.str(),
			 __FILE__, __LINE__, 1000, true);
    }

    if (selectedUuid.empty()) selectedUuid = gpuUuid(cudaGlobalDevice, context);
    std::cout << "---- Process <" << pid << ">: CUDA assignment on "
	      << context << ", selected ordinal=" << cudaGlobalDevice
	      << ", GPU UUID=" << selectedUuid
	      << std::endl;
    cuda_safe_call_mpi(cudaSetDevice(cudaGlobalDevice), __FILE__, __LINE__,
		       myid, "cudaSetDevice failure");

    std::cout << "---- Process <" << pid << ">: "
	      << "setting CUDA device on Rank [" << myid
	      << "] on [" << processor_name << "] to ["
	      << cudaGlobalDevice << "/" << deviceCount << "]"
	      << std::endl;
  }
#endif
}
