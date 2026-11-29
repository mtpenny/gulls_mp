cmake_minimum_required(VERSION 3.20)

project(gulls LANGUAGES CXX Fortran)

include(CTest)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(ENABLE_WARNINGS "Enable compiler warnings" OFF)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

find_package(GSL REQUIRED)
find_package(CFITSIO REQUIRED)

set(SRC_DIR      "${CMAKE_CURRENT_SOURCE_DIR}/src")
set(CLASSES_DIR  "${SRC_DIR}/classes")
set(HEADERS_DIR  "${SRC_DIR}/headers")

set(COMMON_SOURCES
  "${SRC_DIR}/gulls.cpp"
  "${SRC_DIR}/strfns.cpp"
  "${SRC_DIR}/readParamfile.cpp"
  "${SRC_DIR}/readObservatoryfile.cpp"
  "${SRC_DIR}/buildWorld.cpp"
  "${CLASSES_DIR}/random.cpp"
  "${CLASSES_DIR}/random_backend.cpp"
  "${SRC_DIR}/info.cpp"
  "${SRC_DIR}/timeSequencer.cpp"
  "${SRC_DIR}/astroFns.cpp"
  "${SRC_DIR}/mathFns.cpp"
  "${CLASSES_DIR}/wittFSPL.cpp"
  "${CLASSES_DIR}/image.cpp"
  "${CLASSES_DIR}/psf.cpp"
  "${SRC_DIR}/readStarfields.cpp"
  "${SRC_DIR}/readSLList.cpp"
  "${SRC_DIR}/readPlanets.cpp"
  "${CLASSES_DIR}/parallax.cpp"
  "${CLASSES_DIR}/ephem.cpp"
  "${CLASSES_DIR}/coords.cpp"
  "${CLASSES_DIR}/zodiacalLight.cpp"
  "${CLASSES_DIR}/rbf.cpp"
  "${SRC_DIR}/photometry.cpp"
  "${SRC_DIR}/buildEvent.cpp"
  "${CLASSES_DIR}/VBMicrolensingLibrary.cpp"
  "${SRC_DIR}/outputLightcurve.cpp"	
)

set(GENERAL_SOURCES
  "${SRC_DIR}/gulls.cpp"
  "${SRC_DIR}/strfns.cpp"
  "${SRC_DIR}/readParamfile.cpp"
  "${SRC_DIR}/readObservatoryfile.cpp"
  "${SRC_DIR}/buildWorld.cpp"
  "${CLASSES_DIR}/random.cpp"
  "${CLASSES_DIR}/random_backend.cpp"
  "${SRC_DIR}/info.cpp"
  "${SRC_DIR}/timeSequencer.cpp"
  "${SRC_DIR}/astroFns.cpp"
  "${SRC_DIR}/mathFns.cpp"
  "${CLASSES_DIR}/wittFSPL.cpp"
  "${CLASSES_DIR}/image.cpp"
  "${CLASSES_DIR}/psf.cpp"
  "${SRC_DIR}/readStarfields.cpp"
  "${SRC_DIR}/readSLList.cpp"
  "${SRC_DIR}/readPlanets2.cpp"
  "${CLASSES_DIR}/parallax.cpp"
  "${CLASSES_DIR}/ephem.cpp"
  "${CLASSES_DIR}/coords.cpp"
  "${CLASSES_DIR}/zodiacalLight.cpp"
  "${CLASSES_DIR}/rbf.cpp"
  "${SRC_DIR}/photometry.cpp"
  "${SRC_DIR}/buildEvent.cpp"
  "${CLASSES_DIR}/VBMicrolensingLibrary.cpp"
  "${SRC_DIR}/outputLightcurve.cpp"	
)

set(CURVEGEN_FORTRAN
  "${SRC_DIR}/track.f"
  "${SRC_DIR}/coeff.f"
  "${SRC_DIR}/zroots.f"
  "${SRC_DIR}/findImages.f"
  "${SRC_DIR}/inside.f"
  "${SRC_DIR}/indexx.f"
  "${SRC_DIR}/limb.f"
  "${SRC_DIR}/uniform.f"
  "${SRC_DIR}/gould.f"
  "${SRC_DIR}/area.f"
  "${SRC_DIR}/mag.f"
)

set(FSBLCOMMON_SOURCES
  "${SRC_DIR}/backupGenerator.cpp"
  "${CLASSES_DIR}/fs.cpp"
  "${CLASSES_DIR}/zroots2.cpp"
  "${CLASSES_DIR}/binaryMag.cpp"
  "${SRC_DIR}/pllxLightcurveFitter.cpp"
  "${SRC_DIR}/pllxLightcurveFitter_FS.cpp"
  ${CURVEGEN_FORTRAN}
)

add_library(gulls_core STATIC
  ${COMMON_SOURCES}
  ${FSBLCOMMON_SOURCES}
)

add_library(gulls_core_new STATIC
  ${GENERAL_SOURCES}
  "${SRC_DIR}/pllxLightcurveFitter.cpp"
  "${SRC_DIR}/pllxLightcurveFitter_FS.cpp"
)

target_include_directories(gulls_core
  PUBLIC
    "${SRC_DIR}"
    "${HEADERS_DIR}"
    "${CLASSES_DIR}"
)

target_include_directories(gulls_core_new
  PUBLIC
    "${SRC_DIR}"
    "${HEADERS_DIR}"
    "${CLASSES_DIR}"
)

target_link_libraries(gulls_core
  PUBLIC
    CFITSIO::CFITSIO
    GSL::gsl
    GSL::gslcblas
)

target_link_libraries(gulls_core_new
  PUBLIC
    CFITSIO::CFITSIO
    GSL::gsl
    GSL::gslcblas
)

if(ENABLE_WARNINGS)
  if(CMAKE_CXX_COMPILER_ID MATCHES "Clang" OR CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    target_compile_options(gulls_core PRIVATE $<$<COMPILE_LANGUAGE:CXX>:-Wall -Wextra -Wno-deprecated-declarations>)
    target_compile_options(gulls_core_new PRIVATE $<$<COMPILE_LANGUAGE:CXX>:-Wall -Wextra -Wno-deprecated-declarations>)
  elseif(MSVC)
    target_compile_options(gulls_core PRIVATE $<$<COMPILE_LANGUAGE:CXX>:/W4>)
    target_compile_options(gulls_core_new PRIVATE $<$<COMPILE_LANGUAGE:CXX>:/W4>)
  endif()
else()
  target_compile_options(gulls_core PRIVATE -w)
  target_compile_options(gulls_core_new PRIVATE -w)
endif()


set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_SOURCE_DIR}/bin")

function(add_gulls_executable target_name)
  add_executable(${target_name} ${ARGN})
  target_link_libraries(${target_name}
    PRIVATE
      gulls_core
  )
  if(UNIX)
    target_link_libraries(${target_name} PRIVATE m)
    if(NOT APPLE)
      find_library(DL_LIBRARY dl)
      if(DL_LIBRARY)
        target_link_libraries(${target_name} PRIVATE ${DL_LIBRARY})
      endif()
    endif()
  endif()
endfunction()

function(add_general_executable target_name)
  add_executable(${target_name} ${ARGN})
  target_link_libraries(${target_name}
    PRIVATE
      gulls_core_new
  )
  if(UNIX)
    target_link_libraries(${target_name} PRIVATE m)
    if(NOT APPLE)
      find_library(DL_LIBRARY dl)
      if(DL_LIBRARY)
        target_link_libraries(${target_name} PRIVATE ${DL_LIBRARY})
      endif()
    endif()
  endif()
endfunction()

add_gulls_executable(gulls_std.x
  "${SRC_DIR}/pllxLightcurveGenerator.cpp"
  "${SRC_DIR}/detectionCuts.cpp"
  "${SRC_DIR}/standardPlanet.cpp"
)

add_general_executable(gulls_general.x
  "${SRC_DIR}/omLightcurveGenerator.cpp"
  "${SRC_DIR}/detectionCuts.cpp"
  "${SRC_DIR}/generalPlanet.cpp"
)

add_gulls_executable(gulls_croin.x
  "${SRC_DIR}/pllxLightcurveGenerator.cpp"
  "${SRC_DIR}/detectionCuts.cpp"
  "${SRC_DIR}/croinPlanet.cpp"
)

#"${SRC_DIR}/pllxLightcurveGenerator_singleSource.cpp"

add_general_executable(gullsFish.x
  "${SRC_DIR}/omLightcurveGenerator.cpp"
  "${SRC_DIR}/fisherDetCuts.cpp"
  "${SRC_DIR}/fisher.cpp"
  "${SRC_DIR}/generalPlanet.cpp"
  "${CLASSES_DIR}/fisherinversion.cpp"
)

if(BUILD_TESTING)
  add_executable(gulls_fisher_audit_test
    "${SRC_DIR}/testing/fisher_audit.cpp"
    "${SRC_DIR}/omLightcurveGenerator.cpp"
  )
  target_link_libraries(gulls_fisher_audit_test PRIVATE gulls_core_new)
  add_test(NAME fisher_audit COMMAND gulls_fisher_audit_test)

  # Keep traversal-order coverage independently runnable from the broader audit.
  add_executable(gulls_fisher_epoch_order_test
    "${SRC_DIR}/testing/fisher_epoch_order.cpp"
  )
  target_link_libraries(gulls_fisher_epoch_order_test PRIVATE gulls_core_new)
  add_test(NAME fisher_epoch_order COMMAND gulls_fisher_epoch_order_test)
endif()



# PSF generation utility (standalone, minimal dependencies)
add_executable(generateMoffat
  "${SRC_DIR}/images/generateMoffat.cpp"
)
target_include_directories(generateMoffat
  PRIVATE
    "${SRC_DIR}"
    "${HEADERS_DIR}"
)

# PSF text to binary converter
add_executable(txt2fits
  "${SRC_DIR}/images/txt2fits.cpp"
)
target_include_directories(txt2fits
  PRIVATE
    "${SRC_DIR}"
    "${HEADERS_DIR}"
    "${CLASSES_DIR}"
)
target_link_libraries(txt2fits
  PRIVATE
    gulls_core
)

# PSF precomputation utility (generates full PSF with subpixel sampling)
add_executable(precompute_psf
  "${SRC_DIR}/images/precompute_psf.cpp"
)
target_include_directories(precompute_psf
  PRIVATE
    "${SRC_DIR}"
    "${HEADERS_DIR}"
    "${CLASSES_DIR}"
)
target_link_libraries(precompute_psf
  PRIVATE
    gulls_core
)

# PSF generation utility using PSF class with Moffat function
add_executable(generateMoffatPSF
  "${SRC_DIR}/images/generateMoffatPSF.cpp"
)
target_include_directories(generateMoffatPSF
  PRIVATE
    "${SRC_DIR}"
    "${HEADERS_DIR}"
    "${CLASSES_DIR}"
)
target_link_libraries(generateMoffatPSF
  PRIVATE
    gulls_core
)

include(CTest)
if(BUILD_TESTING)
  add_executable(test_galactic_coords
    "${SRC_DIR}/testing/test_galactic_coords.cpp"
    "${SRC_DIR}/astroFns.cpp"
    "${CLASSES_DIR}/coords.cpp"
    "${CLASSES_DIR}/parallax.cpp"
    "${CLASSES_DIR}/ephem.cpp"
  )
  target_include_directories(test_galactic_coords PRIVATE "${SRC_DIR}" "${HEADERS_DIR}" "${CLASSES_DIR}")
  target_link_libraries(test_galactic_coords PRIVATE GSL::gsl GSL::gslcblas)
  add_test(NAME galactic_coordinate_conventions COMMAND test_galactic_coords)

  # Each event simulator runs one event twice, with the same seed, in output
  # directories with different names; every output file must match byte for byte.
  set(OUTPUT_REPRO_SCRIPT "${SRC_DIR}/testing/output_reproducibility.cmake")
  add_test(NAME output_reproducibility_psf
    COMMAND ${CMAKE_COMMAND} -DPSF_GENERATOR=$<TARGET_FILE:generateMoffatPSF>
      -DSOURCE_DIR=${CMAKE_SOURCE_DIR} -P ${OUTPUT_REPRO_SCRIPT})
  set_tests_properties(output_reproducibility_psf PROPERTIES FIXTURES_SETUP smoke_psf)

  # <executable> <parameter file> <overrides>. The std event needs a small U0MAX
  # to reach the finite-source fit; croin's u0 ignores U0MAX, so it uses a planet
  # whose event does.
  set(OUTPUT_REPRO_CASES
    "gulls_std.x|smoke_std.prm|U0MAX=0.01"
    "gulls_croin.x|smoke_croin.prm|PLANET_ROOT=reproducibility_croin.planets."
    "gulls_general.x|smoke_general.prm|PLANET_ROOT=reproducibility_general.planets."
    "gullsFish.x|smoke_fish.prm|PLANET_ROOT=reproducibility_general.planets."
  )
  foreach(repro_case IN LISTS OUTPUT_REPRO_CASES)
    string(REPLACE "|" ";" repro_case "${repro_case}")
    list(GET repro_case 0 repro_exe)
    list(GET repro_case 1 repro_prm)
    list(GET repro_case 2 repro_overrides)
    add_test(NAME output_reproducibility_${repro_exe}
      COMMAND ${CMAKE_COMMAND}
        -DEXE=$<TARGET_FILE:${repro_exe}>
        -DSOURCE_DIR=${CMAKE_SOURCE_DIR}
        -DPRM=smoke_test/parameterfiles/${repro_prm}
        "-DOVERRIDES=${repro_overrides}"
        -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/output_reproducibility/${repro_exe}
        -P ${OUTPUT_REPRO_SCRIPT})
    set_tests_properties(output_reproducibility_${repro_exe} PROPERTIES
      FIXTURES_REQUIRED smoke_psf TIMEOUT 600)
  endforeach()
endif()
