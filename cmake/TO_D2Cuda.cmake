# Kokkos's nvcc_wrapper needs CUDA_ROOT during CMake's compiler probes.
# Resolve it before project() and deal_ii_initialize_cached_variables() run.
get_filename_component(_TO_D2_REPO_ROOT
  "${CMAKE_CURRENT_LIST_DIR}/.." ABSOLUTE)

set(_TO_D2_CUDA_ROOT_CANDIDATES
  "${CUDAToolkit_ROOT}"
  "$ENV{CUDAToolkit_ROOT}"
  "$ENV{CUDA_ROOT}"
  "${CMAKE_CUDA_COMPILER}")
foreach(_TO_D2_CUDA_ROOT_CANDIDATE IN LISTS _TO_D2_CUDA_ROOT_CANDIDATES)
  if(_TO_D2_CUDA_ROOT_CANDIDATE AND
     EXISTS "${_TO_D2_CUDA_ROOT_CANDIDATE}/bin/nvcc")
    file(REAL_PATH "${_TO_D2_CUDA_ROOT_CANDIDATE}" _TO_D2_CUDA_ROOT)
    break()
  elseif(_TO_D2_CUDA_ROOT_CANDIDATE AND
         EXISTS "${_TO_D2_CUDA_ROOT_CANDIDATE}")
    get_filename_component(_TO_D2_CUDA_ROOT_CANDIDATE_NAME
      "${_TO_D2_CUDA_ROOT_CANDIDATE}" NAME)
    if(_TO_D2_CUDA_ROOT_CANDIDATE_NAME STREQUAL "nvcc")
      file(REAL_PATH "${_TO_D2_CUDA_ROOT_CANDIDATE}" _TO_D2_NVCC_REALPATH)
      get_filename_component(_TO_D2_CUDA_BIN
        "${_TO_D2_NVCC_REALPATH}" DIRECTORY)
      get_filename_component(_TO_D2_CUDA_ROOT "${_TO_D2_CUDA_BIN}" DIRECTORY)
      break()
    endif()
  endif()
endforeach()

if(NOT _TO_D2_CUDA_ROOT)
  find_program(_TO_D2_NVCC_EXECUTABLE nvcc)
  if(_TO_D2_NVCC_EXECUTABLE)
    file(REAL_PATH "${_TO_D2_NVCC_EXECUTABLE}" _TO_D2_NVCC_REALPATH)
    get_filename_component(_TO_D2_CUDA_BIN
      "${_TO_D2_NVCC_REALPATH}" DIRECTORY)
    get_filename_component(_TO_D2_CUDA_ROOT "${_TO_D2_CUDA_BIN}" DIRECTORY)
  endif()
endif()

if(NOT _TO_D2_CUDA_ROOT)
  set(_TO_D2_CUDA_SEARCH_DIRS
    "$ENV{HOME}/.local"
    "${_TO_D2_REPO_ROOT}/build")
  foreach(_TO_D2_CUDA_SEARCH_DIR IN LISTS _TO_D2_CUDA_SEARCH_DIRS)
    file(GLOB _TO_D2_CUDA_PREFIX_CANDIDATES
      LIST_DIRECTORIES true "${_TO_D2_CUDA_SEARCH_DIR}/cuda*"
      "${_TO_D2_CUDA_SEARCH_DIR}/cuda*/usr/local/cuda*")
    foreach(_TO_D2_CUDA_PREFIX_CANDIDATE IN LISTS _TO_D2_CUDA_PREFIX_CANDIDATES)
      if(EXISTS "${_TO_D2_CUDA_PREFIX_CANDIDATE}/bin/nvcc")
        file(REAL_PATH "${_TO_D2_CUDA_PREFIX_CANDIDATE}" _TO_D2_CUDA_ROOT)
        break()
      endif()
    endforeach()
    if(_TO_D2_CUDA_ROOT)
      break()
    endif()
  endforeach()
endif()

if(_TO_D2_CUDA_ROOT)
  set(ENV{CUDA_ROOT} "${_TO_D2_CUDA_ROOT}")
  # CMake and Kokkos can be invoked from non-login shells that do not inherit
  # the user's CUDA PATH setup. Keep nvcc discoverable during configure too.
  set(_TO_D2_CUDA_BIN "${_TO_D2_CUDA_ROOT}/bin")
  string(REPLACE ":" ";" _TO_D2_PATH_ENTRIES "$ENV{PATH}")
  list(REMOVE_ITEM _TO_D2_PATH_ENTRIES "${_TO_D2_CUDA_BIN}")
  list(PREPEND _TO_D2_PATH_ENTRIES "${_TO_D2_CUDA_BIN}")
  list(JOIN _TO_D2_PATH_ENTRIES ":" _TO_D2_CLEAN_PATH)
  set(ENV{PATH} "${_TO_D2_CLEAN_PATH}")
  set(CUDAToolkit_ROOT "${_TO_D2_CUDA_ROOT}" CACHE PATH
    "CUDA toolkit root used by Kokkos and deal.II" FORCE)
  set(CUDAToolkit_ROOT "${_TO_D2_CUDA_ROOT}")
  message(STATUS "CUDA_ROOT available for CMake compiler probes: ${_TO_D2_CUDA_ROOT}")
endif()

# Install the CUDA environment in generated build rules, not just in the
# configuring shell. nvcc_wrapper invokes `nvcc` by name when CUDA_ROOT is not
# present, and make/ninja may run later from a clean or non-login shell.
function(to_d2_configure_cuda_build_environment)
  if(NOT Kokkos_ENABLE_CUDA)
    return()
  endif()

  find_package(CUDAToolkit REQUIRED)
  # CUDAToolkit_NVCC_EXECUTABLE can be a symlink (for example, /usr/bin/nvcc).
  # nvcc_wrapper expects CUDA_ROOT to name the actual toolkit, not the symlink's
  # parent prefix, or it may look for headers/runtime libraries in the wrong
  # place and report that nvcc is missing on a later build.
  file(REAL_PATH "${CUDAToolkit_NVCC_EXECUTABLE}" _TO_D2_NVCC_REALPATH)
  get_filename_component(_TO_D2_CUDA_BIN
    "${_TO_D2_NVCC_REALPATH}" DIRECTORY)
  get_filename_component(_TO_D2_CUDA_ROOT "${_TO_D2_CUDA_BIN}" DIRECTORY)
  if(NOT EXISTS "${_TO_D2_CUDA_ROOT}/bin/nvcc")
    message(FATAL_ERROR
      "CMake found the CUDA toolkit but nvcc is missing under "
      "${_TO_D2_CUDA_ROOT}/bin. Set CUDAToolkit_ROOT to the toolkit root.")
  endif()

  set(ENV{CUDA_ROOT} "${_TO_D2_CUDA_ROOT}")
  # The top-level discovery above already added the toolkit bin directory.
  # Reconstruct a de-duplicated value in case the caller's PATH already had
  # it, and use the exact same value for compile and link launchers. Repeated
  # CMake discovery/prepending used to emit the CUDA bin path three times in
  # every build rule.
  set(_TO_D2_CUDA_BIN "${_TO_D2_CUDA_ROOT}/bin")
  string(REPLACE ":" ";" _TO_D2_PATH_ENTRIES "$ENV{PATH}")
  list(REMOVE_ITEM _TO_D2_PATH_ENTRIES "${_TO_D2_CUDA_BIN}")
  list(PREPEND _TO_D2_PATH_ENTRIES "${_TO_D2_CUDA_BIN}")
  list(JOIN _TO_D2_PATH_ENTRIES ":" _TO_D2_CUDA_BUILD_PATH)

  # RULE_LAUNCH_COMPILE is not emitted around compiler commands by all CMake
  # generators (notably the generated Unix Makefiles here), while
  # RULE_LAUNCH_LINK is. Put the CUDA environment in the compiler launcher,
  # which CMake writes directly into every generated compile rule. This keeps
  # nvcc_wrapper's nvcc discovery reliable when the build starts from a clean
  # shell long after configuration.
  set(_TO_D2_COMPILE_LAUNCHER
    "${CMAKE_COMMAND};-E;env;CUDA_ROOT=${_TO_D2_CUDA_ROOT};PATH=${_TO_D2_CUDA_BUILD_PATH}")
  if(CMAKE_CXX_COMPILER_LAUNCHER)
    list(APPEND _TO_D2_COMPILE_LAUNCHER ${CMAKE_CXX_COMPILER_LAUNCHER})
  endif()
  set(CMAKE_CXX_COMPILER_LAUNCHER "${_TO_D2_COMPILE_LAUNCHER}" PARENT_SCOPE)

  # Linking uses a separate global rule launcher and still needs CUDA's
  # runtime/toolkit libraries discoverable to nvcc_wrapper.
  get_property(_TO_D2_LINK_LAUNCHER GLOBAL PROPERTY RULE_LAUNCH_LINK)
  if(_TO_D2_LINK_LAUNCHER)
    set_property(GLOBAL PROPERTY RULE_LAUNCH_LINK
      "${CMAKE_COMMAND} -E env CUDA_ROOT=${_TO_D2_CUDA_ROOT} PATH=${_TO_D2_CUDA_BUILD_PATH} ${_TO_D2_LINK_LAUNCHER}")
  else()
    set_property(GLOBAL PROPERTY RULE_LAUNCH_LINK
      "${CMAKE_COMMAND} -E env CUDA_ROOT=${_TO_D2_CUDA_ROOT} PATH=${_TO_D2_CUDA_BUILD_PATH}")
  endif()
  message(STATUS
    "CUDA_ROOT and nvcc PATH embedded in build rules: ${_TO_D2_CUDA_ROOT}")
endfunction()

# deal.II supplies the optimization level used by nvcc_wrapper for its CUDA
# builds. CMake's default Release flags add a second (usually -O3) level, while
# deal.II/Kokkos adds -O2 later. nvcc_wrapper warns whenever both are present
# and uses the latter. Remove only the standalone CMake optimization switches
# so the effective optimization stays the same without warning on every TU.
function(to_d2_remove_duplicate_cuda_optimization_flags)
  if(NOT Kokkos_ENABLE_CUDA)
    return()
  endif()

  # CUDA 13.3 emits this locationless host/device diagnostic while compiling
  # deal.II/Kokkos template code. It is not actionable from project sources;
  # keep the suppression limited to this single CUDA front-end diagnostic.
  add_compile_options(-Xcudafe --diag_suppress=20014)

  foreach(_TO_D2_FLAG_VARIABLE IN ITEMS
      CMAKE_CXX_FLAGS
      CMAKE_CXX_FLAGS_DEBUG
      CMAKE_CXX_FLAGS_RELEASE
      CMAKE_CXX_FLAGS_RELWITHDEBINFO
      CMAKE_CXX_FLAGS_MINSIZEREL)
    if(DEFINED ${_TO_D2_FLAG_VARIABLE})
      separate_arguments(_TO_D2_FLAGS NATIVE_COMMAND
        "${${_TO_D2_FLAG_VARIABLE}}")
      set(_TO_D2_FILTERED_FLAGS)
      foreach(_TO_D2_FLAG IN LISTS _TO_D2_FLAGS)
        if(NOT _TO_D2_FLAG MATCHES "^-O([0-3]|s)$")
          list(APPEND _TO_D2_FILTERED_FLAGS "${_TO_D2_FLAG}")
        endif()
      endforeach()
      list(JOIN _TO_D2_FILTERED_FLAGS " " _TO_D2_FLAGS_STRING)
      set(${_TO_D2_FLAG_VARIABLE} "${_TO_D2_FLAGS_STRING}" PARENT_SCOPE)
    endif()
  endforeach()
endfunction()
