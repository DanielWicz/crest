# This file is part of crest.
# SPDX-Identifier: LGPL-3.0-or-later

srcs += files(
  'gfnff_gpu.F90',
  'crest_gpu.F90',
  'tblite_gpu.F90',
  'pool.c',
)
if cudakernels_dir != ''
  srcs += files(cudakernels_dir / 'engine' / 'gfnff_cuda.c')
else
  srcs += files('gfnff_cuda_stub.c')
endif
