
set(ODE_SRC rk4.cc bs.cc odesolve.cc)

set(SYMP_SRC sia4.cc)

set(ROOT_SRC rtbis.cc rtsafe.cc brent.cc zbrent.cc mnbrak.cc zbrak.cc zbrac.cc)

set(QUAD_SRC qadapt.cc gauleg.cc qadapt2d.cc gint2.cc rombe2d.cc
  Trapsum.cc Splsum.cc)

set(UTIL_SRC nrutil.cc elemfunc.cc euler.cc euler_slater.cc
	     rotmatrix.cc wordSplit.cc FileUtils.cc BarrierWrapper.cc
	     stack.cc localmpi.cc TableGrid.cc writePVD.cc libvars.cc
	     TransformFFT.cc QDHT.cc YamlCheck.cc ExpDeproj.cc # Hankel.cc
	     parseVersionString.cc EXPmath.cc laguerre_polynomial.cpp
	     YamlConfig.cc orthoTest.cc OrthoFunction.cc VtkGrid.cc
	     Sutils.cc fpetrap.cc getmd5sum.cc)

if(HAVE_VTK)
  list(APPEND UTIL_SRC VtkPCA.cc)
endif()

set(OPTIMIZATION_SRC SimAnn.cc)

set(POLY_SRC zroots.cc laguer.cc poly.cc cpoly.cc horner.cc syndiv.cc)

set(PHASE_SRC phase.cc ensemble.cc io_ensemble.cc move_ensemble.cc
  diag_ensemble.cc map.cc pc.cc models.cc prolate.cc perfect.cc
  rotcurv.cc needle.cc hubble.cc quad.cc)

set(SPECFUNC_SRC gammln.cc bessel.cc OrthoPoly.cc CauchyPV.cc) # modbessel.cc

set(INTERP_SRC Spline.cc SplintE.cc Vodd2.cc Vlocate.cc levsurf.cc
  Interp1d.cc Cheby1d.cc MonotCubicInterpolator.cc)

set(MASSMODEL_SRC massmodel.cc massmodel_dist.cc embedded.cc
  isothermal.cc realize_model.cc GenPoly.cc mestel.cc massmodel1d.cc
  toomre.cc exponential.cc)

set(ORBIT_SRC orbit.cc orbit_trans.cc FindOrb.cc orbit1d.cc)

set(BIORTH_SRC biorth_wake.cc biorth.cc biorth2d.cc biorth_grid.cc
  sbessz.cc ultra.cc bessz.cc sphereSL.cc biorth1d.cc Coefs.cc
  biorth_wake_orientation.cc SLGridMP2.cc scalarprod.cc EmpCylSL.cc
  EmpCyl2d.cc BiorthCyl.cc BiorthCube.cc)

set(GAUSS_SRC gaussQ.cc GaussCore.c Hermite.c Jacobi.c Laguerre.c)

set(QPDISTF_SRC QPDistF.cc qld.c)

set(SLEDGE_SRC sledge.f)

set(PARTICLE_SRC Particle.cc ParticleReader.cc header.cc)

set(CUDA_SRC cudaParticle.cu cudaSLGridMP2.cu)

set(PYWRAP_SRC DiskDensityFunc.cc)

set(QD5_SRC ${PROJECT_SOURCE_DIR}/extern/QuickDigest5/src/quickdigest5.cpp)


set(exputil_SOURCES ${ODE_SRC} ${ROOT_SRC} ${QUAD_SRC} ${RANDOM_SRC}
  ${UTIL_SRC} ${SPECFUNC_SRC} ${PHASE_SRC} ${SYMP_SRC} ${INTERP_SRC}
  ${MASSMODEL_SRC} ${ORBIT_SRC} ${BIORTH_SRC} ${POLY_SRC} ${GAUSS_SRC}
  ${QPDISTF_SRC} ${BESSEL_SRC} ${OPTIMIZATION_SRC} ${SLEDGE_SRC}
  ${PARTICLE_SRC} ${CUDA_SRC} ${PYWRAP_SRC} ${QD5_SRC})

set(common_INCLUDE_DIRS $<INSTALL_INTERFACE:include>
  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include/>
  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/> ${CMAKE_BINARY_DIR}
  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/extern/yaml-cpp/include>
  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/extern/HighFive/include>
  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/extern/QuickDigest5/include>
  ${DEP_INC} ${EIGEN3_INCLUDE_DIR} ${HDF5_INCLUDE_DIRS}
  ${FFTW_INCLUDE_DIRS})

set(common_LINKLIB ${DEP_LIB} OpenMP::OpenMP_CXX MPI::MPI_CXX yaml-cpp
  ${VTK_LIBRARIES} ${HDF5_CXX_LIBRARIES} ${HDF5_LIBRARIES}
  ${HDF5_HL_LIBRARIES} ${FFTW_DOUBLE_LIB})
if(NOT DISABLE_PYTHON)
    list(APPEND common_LINKLIB pybind11::embed)
endif()


if(ENABLE_CUDA)
  list(APPEND common_LINKLIB CUDA::toolkit CUDA::cudart)
  if (CUDAToolkit_VERSION VERSION_GREATER_EQUAL 12)
    list(APPEND common_LINKLIB CUDA::nvtx3)
    set_source_files_properties(${BIORTH_SRC} ${PARTICLE_SRC} PROPERTIES LANGUAGE CUDA)
  else ()
    list(APPEND common_LINKLIB CUDA::nvToolsExt)
  endif ()
endif()

if(ENABLE_XDR AND TIRPC_FOUND)
  list(APPEND common_INCLUDE_DIRS ${TIRPC_INCLUDE_DIRS})
  list(APPEND common_LINKLIB ${TIRPC_LIBRARIES})
endif()

# shared lib

add_library(exputil ${exputil_SOURCES})
set_target_properties(exputil PROPERTIES OUTPUT_NAME exputil)
target_include_directories(exputil PUBLIC ${common_INCLUDE_DIRS})
target_link_libraries(exputil PUBLIC ${common_LINKLIB})

install(TARGETS exputil DESTINATION lib)

# HDF5 info

message(STATUS "HDF5 include dirs: ${HDF5_INCLUDE_DIRS}")
