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
  set(CUDAToolkit_ROOT "${_TO_D2_CUDA_ROOT}" CACHE PATH
    "CUDA toolkit root used by Kokkos and deal.II" FORCE)
  set(CUDAToolkit_ROOT "${_TO_D2_CUDA_ROOT}")
  message(STATUS "CUDA_ROOT available for CMake compiler probes: ${_TO_D2_CUDA_ROOT}")
endif()
