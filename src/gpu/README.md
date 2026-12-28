# GFN-FF on NVIDIA GPUs

This directory holds the crest side only: the Fortran interface (`gfnff_gpu.F90`), the
decision when to use a GPU (`crest_gpu.F90`) and a stub. The CUDA kernels and the engine
that drives them are not part of this repository. **Do not add kernel sources here.**

Without the kernels crest builds and runs as usual, on the CPU.

## Building with the kernels

Given access to the kernel repository (`crest_cudakernels`), clone it next to crest. It uses
SHA-256 object names: git 2.30 or newer is required, and it cannot be a submodule of this
(SHA-1) repository, hence the search by path.

CMake and meson use the first checkout they find of

1. the option `CREST_CUDAKERNELS` (a path; `OFF` for a CPU-only build),
2. `subprojects/crest_cudakernels`,
3. `../crest_cudakernels`, next to the crest source.

The CUDA toolkit is not needed to build. At run time crest needs the NVIDIA driver and
`libnvrtc`, and falls back to the CPU if one of them is missing.

## Running

The GPU is used automatically where it is faster. `CREST_GPU=off` disables it,
`CREST_GPU=force` skips the check whether it is worth the start-up time,
`CREST_GPU_DEVICE=n` selects a device and `CREST_GPU_VERBOSE=1` reports what happens.

Compiled kernels are kept in `~/.cache/gfnff-gpu` (`CREST_GPU_CACHE=directory` or `off`), so only
the first run with a molecule of a given size and composition has to compile them.
