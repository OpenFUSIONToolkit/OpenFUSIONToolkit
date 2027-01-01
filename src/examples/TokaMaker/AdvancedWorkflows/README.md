# AdvancedWorkflows
_Examples & reference implementations for advanced workflow scenarios utilizing TokaMaker_

## Overview
This directory contains advanced example workflows built on top of the OpenFUSIONToolkit (OFT) framework within the `TokaMaker` example project. These workflows illustrate how to orchestrate multiple components, handle complex data flows, customize extension points, and integrate with external systems.

Use them as reference templates for your own custom pipelines, or as a base for extending the toolkit into production-ready scenarios.

## Prerequisites
Before running any workflow in this folder, ensure the following:
- OpenFUSIONToolkit is installed and the `OFT_ROOTPATH` environment variable (or `sys.path`) points to it, as for the other TokaMaker examples.
- Any additional Python packages listed in a workflow's `requirements_*.txt` file are installed.
- Any external codes required by a workflow (eg. TORAX, GPEC, Julia) are installed and configured, as described in the `README.md` file in that workflow's folder.

## Folder Structure
```text
AdvancedWorkflows/
│
├── Pulse_Design/
│   ├── CUTE_pulse_ex.ipynb
│   ├── CUTE_pulse_multistep_ex.ipynb
│   ├── CUTE_mesh.h5
│   ├── d3d_pulse_ex.py
│   ├── README.md
│   └── TokaMaker_TORAX/
│       ├── requirements_TokaMaker_TORAX.txt
│       └── ITER/
│           ├── ITER_TokaMaker_TORAX_pulse_ex.ipynb
│           └── ITER_mesh.h5
│
├── IsofluxController/
│   ├── NSTXU_mesh_generator.ipynb
│   ├── NSTXU_geom.json
│   ├── NSTXU_mesh.h5
│   ├── NSTXU_shape_generator.ipynb
│   ├── NSTXU_shape_control_simulator.ipynb
│   ├── library_NSTXU_TM.py
│   ├── library_PCS.py
│   ├── library_outputs.py
│   └── README.md
│
├── NT_Ballooning_GPEC/
│   ├── DIIID_NT_ballooning_GPEC_ex.ipynb
│   ├── compute_ballooning_boundary.jl
│   ├── requirements_NT_Ballooning_GPEC.txt
│   └── README.md
│
├── Breakdown_Startup/
│   ├── startup_model.py
│   ├── startup_optimizer.py
│   ├── startup_plasma.py
│   ├── startup_plots.py
│   ├── requirements_Breakdown_Startup.txt
│   ├── README.md
│   ├── optimization/
│   │   └── ARC_breakdown_startup_ex.ipynb
│   └── validation/
│       ├── DIIID_breakdown_validation_ex.ipynb
│       └── g200480.00100
│
├── GPEC_Coupling/
│   ├── kink_tearing_stability.ipynb
│   ├── g147131.02300_DIIID_KEFIT
│   ├── g147131.02300_DIIID_KEFIT_corrected.kin
│   ├── requirements_GPEC_Coupling.txt
│   └── README.md
│
└── Blanket/
    ├── vde_blanket.ipynb
    └── blanket_mesh.h5
```
