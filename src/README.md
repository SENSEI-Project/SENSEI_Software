# src — the SENSEI C implementation

The C sources of the SENSEI executables. **Everything here is ours**: this
tree contains no third-party code and no binaries.

```
core/            functions_SENSEI.c  (the numerical core)
                 messages_SENSEI.c   (user-facing messages)
include/         functions_SENSEI.h, messages_SENSEI.h
calibration/     Calibration_SENSEI.c, GenerarMedidas_Calibration_SENSEI.c
multiperiod_se/  Multiperiod_SE_SENSEI.c, Emitter_Optimization_Multiperiod_SE.c,
                 GenerarMedidas_Multiperiod_SENSEI.c
snapshot_se/     Snapshot_SE_SENSEI.c, GenerarMedidas_Snapshot_SENSEI.c
build/           BUILD.md, sensei_build.mk, tasks.json
tools/           make_pauses_optional.py
DEPENDENCIES.md  what to download before you build, and from where
METHODOLOGY.md   what changed in version 2, and the SENSEI_* variables
```

Each `*_SENSEI.c` is a standalone `main()`, compiled together with the two
files in `core/`. The `GenerarMedidas_*` programs generate synthetic
measurement sets from a network. The example scenarios were produced that way.

## Version 2

This is version 2 of the sources: the methodology of the JWRPM paper. In
short:

* a robust finite-difference Jacobian in the multi-period state estimator;
* a calibration that estimates DMA demand volumes and mean-preserving
  patterns, with prior information and variance-component estimation;
* several defects of version 1 corrected.

All of it is **on by default**, so the executables reproduce the paper with
no settings. [`METHODOLOGY.md`](METHODOLOGY.md) explains each change, why it
was made and how it was validated. `SENSEI_V6_DEFAULTS=0` restores the
behaviour of version 1.

## Before you build

1. **[`DEPENDENCIES.md`](DEPENDENCIES.md)** — EPANET and SuiteSparse headers
   and DLLs. You obtain these yourself; they are not here.
2. **[`build/BUILD.md`](build/BUILD.md)** — the exact toolchain, the link line,
   and the note on floating-point reproducibility (§5).
3. **[`../PROVENANCE.md`](../PROVENANCE.md)** — which binary produced which
   result.

## One behavioural note

The programs can pause at each stage so you can follow the computation. This
is opt-in: set `SENSEI_INTERACTIVE=1` to enable it, and leave it unset to run
unattended. Batch reproduction needs it unset. See `build/BUILD.md` §6.
