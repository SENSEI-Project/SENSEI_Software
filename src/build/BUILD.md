# Building SENSEI from source

SENSEI is a set of seven command-line programs that share two translation
units. Each program is one `.c` file compiled together with
`core/functions_SENSEI.c` and `core/messages_SENSEI.c`. There is no build
system beyond a compiler invocation, and none is needed.

**Before anything else, read [`../DEPENDENCIES.md`](../DEPENDENCIES.md).**
This repository ships no third-party code or binaries. You obtain EPANET and
SuiteSparse yourself, and that page says exactly what to download and from
where.

To know what changed in version 2 of the sources and which `SENSEI_*`
variables control it, read [`../METHODOLOGY.md`](../METHODOLOGY.md).

---

## 0. The reference build, in one paragraph

The executables used for the paper (version 2) were built with:

* **GCC 16.2.0** (MSYS2 MinGW-w64, x86_64);
* **`-g -std=gnu17 -march=nocona -mtune=generic`**, with no optimisation;
* headers of **SuiteSparse 7.8.3**;
* linked **directly against the runtime DLLs distributed with the
  executables**: CHOLMOD 5.3.0, SuiteSparse_config 7.8.3, the EPANET fork's
  `epanet2.dll` and OpenBLAS.

Those flags are the ones embedded in the DWARF information of the version 1
executables, which were built with GCC 14.2.0. Version 1 was rebuilt this way
from its own sources and gave byte-identical results on all 46 reference
outputs, so the compiler version does not change the numbers. What does
change them is the BLAS kernel (§5).

## 1. Toolchain

### Windows (the reference platform)

Install [MSYS2](https://www.msys2.org/). From the **MSYS2 MinGW 64-bit**
shell:

```bash
pacman -Syu
pacman -S --needed mingw-w64-x86_64-gcc make
```

You do **not** need MSYS2's own SuiteSparse package. Its current version
(7.10 or later) is newer than the one the reference binaries use, and MSYS2
no longer offers 7.8.3. Use the headers and DLLs described in
`../DEPENDENCIES.md` §2 instead.

```bash
gcc --version      # 14.2.0 or later; 16.2.0 was used for version 2
```

### Linux and macOS

The code calls `windows.h` and `psapi.h` (memory reporting) and `_putenv`,
so it is Windows-specific as it stands. Porting is straightforward but has
not been done or tested.

---

## 2. Layout the build expects

```
src/
├── core/        functions_SENSEI.c, messages_SENSEI.c
├── include/     functions_SENSEI.h, messages_SENSEI.h        (shipped)
│                epanet2_2.h, epanet2_enums.h                 <-- you add these
│                suitesparse/cholmod.h,
│                suitesparse/SuiteSparse_config.h             <-- you add these
├── libs/        epanet2.dll, libcholmod.dll, libamd.dll,
│                libcamd.dll, libcolamd.dll, libccolamd.dll,
│                libsuitesparseconfig.dll                     <-- you create and fill this
├── calibration/     Calibration_SENSEI.c
│                    GenerarMedidas_Calibration_SENSEI.c
├── multiperiod_se/  Multiperiod_SE_SENSEI.c
│                    Emitter_Optimization_Multiperiod_SE.c
│                    GenerarMedidas_Multiperiod_SENSEI.c
├── snapshot_se/     Snapshot_SE_SENSEI.c
│                    GenerarMedidas_Snapshot_SENSEI.c
├── build/       sensei_build.mk, BUILD.md, tasks.json
├── tools/       make_pauses_optional.py
├── DEPENDENCIES.md
└── METHODOLOGY.md
```

MinGW's linker links directly against a DLL found on the `-L` path, so no
import libraries (`.lib`, `.dll.a`) are needed.

## 3. Build

From `src/`:

```bash
make -f build/sensei_build.mk          # all seven programs into bin/
make -f build/sensei_build.mk dist     # runnable folders with the DLLs
make -f build/sensei_build.mk clean
```

The file is named `sensei_build.mk` rather than `Makefile` so that tools
which treat `Makefile` specially leave it alone. Rename it if you prefer
plain `make`.

Or compile one program by hand. This is the exact recipe:

```bash
gcc -g -std=gnu17 -march=nocona -mtune=generic \
    multiperiod_se/Multiperiod_SE_SENSEI.c \
    core/functions_SENSEI.c \
    core/messages_SENSEI.c \
    -o bin/Multiperiod_SE_SENSEI.exe \
    -I include -L libs \
    -lsuitesparseconfig -lcholmod -lcolamd -lamd -lccolamd -lcamd \
    -lepanet2 -lm -static-libgcc
```

Substitute the program name for the other six. Nothing else changes: the
include path, the library path and the link line are identical for all of
them.

**Do not add optimisation flags** if you want to reproduce the published
tables. `-O2` is safe and faster, but it changes floating-point evaluation
order. The calibration is sensitive to rounding (§5), so an optimised build
will give a different, equally valid calibration, but not the published one.

## 4. Runtime DLLs (Windows)

The executables need these beside them, or on `PATH`:

```
epanet2.dll               libcholmod.dll    libamd.dll
libcamd.dll               libcolamd.dll     libccolamd.dll
libsuitesparseconfig.dll  libopenblas.dll   libgfortran-5.dll
libquadmath-0.dll         libgomp-1.dll     libwinpthread-1.dll
```

The set used for the paper is the one inside the executable archives of this
repository and of the Zenodo deposit. `make -f build/sensei_build.mk dist`
copies them from `DLLDIR`, by default `libs/`, into one runnable folder per
program.

## 5. Floating-point reproducibility — read this

The programs are deterministic: the same executable, DLLs and inputs give the
same output every time. Across computers, however, OpenBLAS chooses a
different computational kernel for each processor family. A different kernel
rounds differently. For the multi-period estimator this is invisible. For the
calibration it is not: a difference in the last bit of the first step leads
to a different, equally good local optimum, and the final SWSE differs by
about 10 %.

To get the published numbers on any x86-64 computer, fix the kernel and the
thread count **before** the program starts:

```cmd
set OPENBLAS_CORETYPE=Nehalem
set OPENBLAS_NUM_THREADS=1
```

The reproduction package (`run_all.py`) does this for you.

## 6. Interactive pauses

The programs were written to pause at each stage so that a user could follow
the computation step by step. That behaviour is preserved but is **opt-in**:

```bash
SENSEI_INTERACTIVE=1 ./Multiperiod_SE_SENSEI.exe     # pause at each stage
./Multiperiod_SE_SENSEI.exe                           # run to completion
```

On Windows `cmd`: `set SENSEI_INTERACTIVE=1` before running.

Unset, or set to anything other than `1`/`y`/`t`, the programs run unattended.
Batch reproduction requires that.

The 200 original calls to `system("pause")` became `SENSEI_PAUSE()`. The
transformation is scripted and reversible: see `tools/make_pauses_optional.py`
and `../../PROVENANCE.md`.

## 7. Verifying the build

The strongest check is the reproduction package of the Zenodo deposit:

1. Replace the executables in its `bin\` folder with the ones you built,
   keeping the DLLs.
2. Run `python run_all.py`.

`ALL RESULTS REPRODUCED` means your build gives byte-identical results to the
published ones. It takes 1–1.5 hours.

For a quick check, run `python run_all.py --steps 56`. It solves the two toy
networks in about a minute. The nine `5_toy_networks` lines of the report
must say `IDENTICAL`; the C-Town files will be listed as missing, which is
expected.
