# GFN-FF, GFN2-xTB and g-xTB on NVIDIA GPUs

This directory holds the crest side only: the interfaces for GFN-FF (`gfnff_gpu.F90`) and
for GFN2-xTB and g-xTB (`tblite_gpu.F90`, `pool.c`), the decision when to use a GPU
(`crest_gpu.F90`) and a stub. The CUDA kernels and the engines that drive them are not part
of this repository. **Do not add kernel sources here.**

Without the kernels crest builds and runs as usual, on the CPU.

## Building with the kernels

Given access to the kernel repository (`crest_cudakernels`), clone it next to crest. It uses
SHA-256 object names: git 2.30 or newer is required, and it cannot be a submodule of this
(SHA-1) repository, hence the search by path.

CMake and meson use the first checkout they find of

1. the option `CREST_CUDAKERNELS` (a path; `OFF` for a CPU-only build),
2. `subprojects/crest_cudakernels`,
3. `../crest_cudakernels`, next to the crest source.

GFN2-xTB and g-xTB run through tblite and need a version of it with the module `tblite_gpu`.
The one fetched by default does not have it, crest is then built without this part. A checkout
in `../tblite` is found by itself (CMake), other places are given with `-DCREST_TBLITE=<path>`,
`OFF` returns to the default version. For meson link the checkout to `subprojects/tblite`. The
kernels are found by the build of tblite, see `src/tblite/gpu/README.md` there.

The CUDA toolkit is not needed to build. At run time crest needs the NVIDIA driver and
`libnvrtc`, for GFN2-xTB and g-xTB also `libcublas` and `libcusolver` of CUDA 12.6 or newer,
and falls back to the CPU if one of them is missing.

## What runs on the GPU

- GFN-FF: single points, and complete optimisations, MD and metadynamics runs. The simulations of a
  search advance together on the GPU, with the integrator, thermostat, SHAKE and RMSD bias of
  `src/dynamics`; the CPU is needed again after each block of steps, for trajectory and restart files.
  If there are fewer simulations than the GPU has processors, several work on each of them.
  Simulations with other settings (another thermostat, frozen atoms, wall potentials, ...)
  run on the CPU and only take energies and gradients from the GPU.
  A search repeats its metadynamics from the same structure with other random velocities. The next ones are
  started in advance and fill the time in which the GPU would wait for the CPU; at the end of the search they are discarded.
- The RMSDs in CREGEN for ensembles of any method, in double precision. The result is the same.
- `--gfn2` and `--gxtb`, in the gas phase, with ALPB and with GBSA (g-xTB: ALPB for water and
  octanol): the same calculations, for all structures of an ensemble together. The `xtb`
  program is not started for them. Results are those of `xtb` within the SCF thresholds.
- Not: other properties than energy and gradient (dipole moments, bond orders), numerical
  Hessians, open shells with g-xTB, f elements. These are left to the CPU as before.

Structures optimised on the GPU are checked in double precision on the CPU: their energy is the one which is
used, and those whose gradient is not converged are finished by the regular optimiser. In the preliminary optimisations
of a search, which are followed by another one, this is done for a sample of 32, and for all if one of these fails.

## Running

The GPU is used automatically where it is faster. `CREST_GPU=off` disables it,
`CREST_GPU=force` skips the check whether it is worth the start-up time (a few seconds for a new
molecule, to compile the kernels),
`CREST_GPU_DEVICE=n` selects a device and `CREST_GPU_VERBOSE=1` reports what happens.

Structures are most efficiently computed in batches of 32 or more. crest runs more optimisations
at a time than there are threads (`-T`) for this reason; the CPU work stays within `-T`.

On machines which limit the memory that can be reserved (`vm.overcommit_memory=2`) runs stop with
"Cannot allocate memory" when all jobs together reach the limit. Most of what crest reserves is
`OMP_STACKSIZE` times the number of threads; 256M is enough for a few hundred atoms.

Compiled kernels are kept in `~/.cache/gfnff-gpu` and `~/.cache/tblite-gpu`
(`CREST_GPU_CACHE` and `TBLITE_GPU_CACHE`: a directory, or `off`). For GFN-FF they are compiled
for every new molecule, for GFN2-xTB and g-xTB once per method and type of GPU.
