# This file is part of crest.
# SPDX-Identifier: LGPL-3.0-or-later

set(dir "${CMAKE_CURRENT_SOURCE_DIR}")

list(APPEND srcs
  "${dir}/gfnff_gpu.F90"
  "${dir}/crest_gpu.F90"
  "${dir}/tblite_gpu.F90"
  "${dir}/pool.c"
)

if(CREST_CUDAKERNELS_DIR)
  list(APPEND srcs "${CREST_CUDAKERNELS_DIR}/engine/gfnff_cuda.c")
else()
  list(APPEND srcs "${dir}/gfnff_cuda_stub.c")
endif()

set(srcs ${srcs} PARENT_SCOPE)
