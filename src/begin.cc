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

#include "GpuAssignment.H"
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
    const char* visibleDevices = std::getenv("CUDA_VISIBLE_DEVICES");

    std::ostringstream diagnostic;
    diagnostic << "Rank [" << myid << "] on [" << processor_name << "]"
	       << ", node-local rank=" << localRank << "/" << siblingList.size()
	       << ", visible CUDA devices=" << deviceCount
	       << ", gpu_assignment=" << gpu_assignment
	       << ", CUDA_VISIBLE_DEVICES=";
    if (visibleDevices) diagnostic << '"' << visibleDevices << '"';
    else diagnostic << "<unset>";

    const std::string context = diagnostic.str();
    if (countStatus != cudaSuccess)
      throw GenericError("cudaGetDeviceCount failed on " + context + ": " +
			 cudaGetErrorString(countStatus), __FILE__, __LINE__, 1000, true);
    if (deviceCount == 0 || rank == siblingList.end())
      throw GenericError("Could not assign a CUDA device on " + context,
			 __FILE__, __LINE__, 1000, true);

    const bool task = gpu_assignment == "task";
    if (task && gpu_ordinal >= deviceCount)
      throw GenericError("gpu_ordinal " + std::to_string(gpu_ordinal) +
                         " is outside the visible device list on " + context,
                         __FILE__, __LINE__, 1000, true);

    // In task mode the user has already selected a single candidate.
    std::string local;
    if (task) local = gpuUuid(gpu_ordinal, context);
    else for (int i = 0; i < deviceCount; ++i) local += gpuUuid(i, context);

    MPI_Comm nodeComm;
    MPI_Comm_split(MPI_COMM_WORLD, siblingList.front(), myid, &nodeComm);
    const int bytes = local.size();
    std::vector<int> counts(siblingList.size()), offsets(siblingList.size());
    MPI_Allgather(&bytes, 1, MPI_INT, counts.data(), 1, MPI_INT, nodeComm);
    for (std::size_t i = 1; i < counts.size(); ++i)
      offsets[i] = offsets[i-1] + counts[i-1];
    std::string all(offsets.back() + counts.back(), '\0');
    MPI_Allgatherv(local.data(), bytes, MPI_CHAR, all.data(), counts.data(),
                   offsets.data(), MPI_CHAR, nodeComm);
    MPI_Comm_free(&nodeComm);

    exp_gpu::Visibility visible(counts.size());
    for (std::size_t i = 0; i < counts.size(); ++i)
      for (int j = 0; j < counts[i]; j += gpuUuidLength)
        visible[i].push_back(all.substr(offsets[i] + j, gpuUuidLength));

    std::vector<std::string> selected;
    if (gpu_assignment == "auto") {
      selected = exp_gpu::assign(visible, gpu_allow_sharing);
      if (selected.empty())
        throw GenericError("No distinct GPU assignment is possible on " + context +
                           ". Check task binding or set gpu_allow_sharing: true",
                           __FILE__, __LINE__, 1000, true);
    } else {
      for (std::size_t i = 0; i < visible.size(); ++i) {
        if (!task && visible[i] != visible.front())
          throw GenericError("Node assignment requires identical ordered GPU UUID lists on " +
                             context + ". Use gpu_assignment: auto for differing lists",
                             __FILE__, __LINE__, 1000, true);
        selected.push_back(visible[i][i % visible[i].size()]);
      }
      if (!task && !gpu_allow_sharing && visible.size() > visible.front().size())
        throw GenericError("More ranks than visible GPUs on " + context +
                           ". Set gpu_allow_sharing: true to allow round-robin GPU sharing",
                           __FILE__, __LINE__, 1000, true);
    }

    if (localRank == 0) {
      std::map<std::string, std::vector<int>> ranksByUuid;
      for (std::size_t i = 0; i < selected.size(); ++i)
        ranksByUuid[selected[i]].push_back(siblingList[i]);
      std::ostringstream summary;
      summary << "---- CUDA placement on [" << processor_name << "]";
      for (const auto& [uuid, ranks] : ranksByUuid) {
        summary << "\n  GPU UUID " << uuid;
        if (ranks.size() > 1)
          summary << " WARNING: shared by " << ranks.size() << " MPI ranks:";
        else
          summary << " rank";
        for (int rank : ranks) summary << ' ' << rank;
      }
      const bool sharing = ranksByUuid.size() < selected.size();
      (sharing ? std::cerr : std::cout) << summary.str() << std::endl;
    }

    const auto& selectedUuid = selected[localRank];
    const auto& devices = visible[localRank];
    cudaGlobalDevice = task ? gpu_ordinal :
      std::find(devices.begin(), devices.end(), selectedUuid) - devices.begin();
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
