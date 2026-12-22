# Output reproducibility check for one Gulls executable (run by ctest).
#
# Runs a single event twice with the same fixed seed, in two output directories
# whose names and name lengths differ, and requires every file the runs write
# (.out, .log, .lc, .fits, ...) to be byte-identical.
#
# Results must depend only on the inputs. Reads of uninitialised or recycled
# heap memory make them depend on the heap layout instead, which shifts with
# the output path length. To catch these reliably rather than by luck of the
# layout, each run also fills fresh heap blocks with a different byte
# (glibc MALLOC_PERTURB_, with the tcache disabled so small blocks get the fill
# too). Other C libraries ignore both variables.
#
# No output file records the output directory, so nothing is normalised. If a
# field ever has to record it, normalise only that field here, explicitly.
#
# Fixture mode, -DPSF_GENERATOR=<generateMoffatPSF> -DSOURCE_DIR=<repo root>:
# make the smoke-test PSF the same way smoke_test/runner.py does, if missing.
#
# Test mode, required -D variables:
#   EXE          executable to test
#   SOURCE_DIR   repository root (GULLS_BASE_DIR, so smoke_test/ inputs resolve)
#   PRM          parameter file, relative to SOURCE_DIR
#   WORK_DIR     scratch directory for this test
# Optional:
#   OVERRIDES    space-separated KEY=VALUE parameter overrides, e.g. to point
#                PLANET_ROOT at a one-row planet file (one row = one event)

if(DEFINED PSF_GENERATOR)
  set(psf "${SOURCE_DIR}/smoke_test/assets/observatories/WFI_PSF.psf")
  set(psf_size 0)
  if(EXISTS "${psf}")
    file(SIZE "${psf}" psf_size)
  endif()
  if(psf_size LESS 10000000)
    # fwhm 0.2 arcsec, pixel scale 0.11 arcsec, as in smoke_test/runner.py
    execute_process(COMMAND "${PSF_GENERATOR}" 0.2 0.11 "${psf}" RESULT_VARIABLE rc)
    if(NOT rc EQUAL 0)
      message(FATAL_ERROR "PSF generation failed (${rc})")
    endif()
  endif()
  return()
endif()

foreach(var EXE SOURCE_DIR PRM WORK_DIR)
  if(NOT DEFINED ${var})
    message(FATAL_ERROR "output_reproducibility.cmake: ${var} is not set")
  endif()
endforeach()

file(STRINGS "${SOURCE_DIR}/${PRM}" prm_lines)
string(REPLACE " " ";" overrides "${OVERRIDES}")
set(run_name "")
foreach(line IN LISTS prm_lines)
  if(line MATCHES "^RUN_NAME=(.*)$")
    set(run_name "${CMAKE_MATCH_1}")
  endif()
endforeach()
if(run_name STREQUAL "")
  message(FATAL_ERROR "No RUN_NAME in ${PRM}")
endif()

file(REMOVE_RECURSE "${WORK_DIR}")

# Two runs, as <directory name>:<MALLOC_PERTURB_ byte>. glibc fills new blocks
# with the complement of the byte: 192 -> 0x3f (a double of ~5e-4), 191 -> 0x40
# (~32). Both are plausible-looking values, so a stray read changes the result
# instead of failing the same way twice.
set(runs "a:192" "reproducibility_check_with_a_much_longer_directory_name:191")

set(run_dirs "")
foreach(run IN LISTS runs)
  string(REPLACE ":" ";" run "${run}")
  list(GET run 0 dir_name)
  list(GET run 1 perturb)
  set(run_dir "${WORK_DIR}/${dir_name}")
  set(out_dir "${run_dir}/output")
  file(MAKE_DIRECTORY "${out_dir}/${run_name}")

  set(prm_text "")
  foreach(line IN LISTS prm_lines)
    if(line MATCHES "^(OUTPUT_DIR|FINAL_DIR)=")
      set(line "${CMAKE_MATCH_1}=${out_dir}/")
    endif()
    foreach(override IN LISTS overrides)
      string(REGEX REPLACE "=.*" "" key "${override}")
      if(line MATCHES "^${key}=")
        set(line "${override}")
      endif()
    endforeach()
    string(APPEND prm_text "${line}\n")
  endforeach()
  # Keys the parameter file does not set yet
  foreach(override IN LISTS overrides)
    string(REGEX REPLACE "=.*" "" key "${override}")
    if(NOT prm_text MATCHES "(^|\n)${key}=")
      string(APPEND prm_text "${override}\n")
    endif()
  endforeach()
  file(WRITE "${run_dir}/run.prm" "${prm_text}")

  # Run from inside run_dir/output so that anything written to the working
  # directory is compared too.
  execute_process(
    COMMAND "${CMAKE_COMMAND}" -E env
      "GULLS_BASE_DIR=${SOURCE_DIR}/" "GULLS_STARS_DIR=${SOURCE_DIR}/"
      "MALLOC_PERTURB_=${perturb}" "GLIBC_TUNABLES=glibc.malloc.tcache_count=0"
      "${EXE}" -i "${run_dir}/run.prm" -s 0 -f 0
    WORKING_DIRECTORY "${out_dir}"
    OUTPUT_FILE "${run_dir}/stdout.txt"
    ERROR_FILE "${run_dir}/stderr.txt"
    RESULT_VARIABLE rc)
  if(NOT rc EQUAL 0)
    message(FATAL_ERROR "${EXE} exited with ${rc} in ${run_dir}; see stdout.txt/stderr.txt there")
  endif()
  list(APPEND run_dirs "${out_dir}")
endforeach()

list(GET run_dirs 0 dir_a)
list(GET run_dirs 1 dir_b)
file(GLOB_RECURSE files_a LIST_DIRECTORIES false RELATIVE "${dir_a}" "${dir_a}/*")
file(GLOB_RECURSE files_b LIST_DIRECTORIES false RELATIVE "${dir_b}" "${dir_b}/*")
list(SORT files_a)
list(SORT files_b)

if(NOT files_a)
  message(FATAL_ERROR "No output files in ${dir_a}")
endif()
if(NOT files_a STREQUAL files_b)
  message(FATAL_ERROR "The two runs wrote different sets of files:\n  ${files_a}\nvs\n  ${files_b}")
endif()

set(differing "")
foreach(f IN LISTS files_a)
  file(SHA256 "${dir_a}/${f}" hash_a)
  file(SHA256 "${dir_b}/${f}" hash_b)
  if(NOT hash_a STREQUAL hash_b)
    list(APPEND differing "${f}")
  endif()
endforeach()

list(LENGTH files_a n_files)
if(differing)
  list(JOIN differing "\n  " differing_text)
  message(FATAL_ERROR "Outputs differ between output directories (${dir_a} vs ${dir_b}):\n  ${differing_text}")
endif()
message(STATUS "All ${n_files} output files identical: ${files_a}")
