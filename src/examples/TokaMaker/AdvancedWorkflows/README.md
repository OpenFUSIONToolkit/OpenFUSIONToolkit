# AdvancedWorkflows  
_Examples & reference implementations for advanced workflow scenarios utilizing TokaMaker_

## Overview  
This directory contains advanced example workflows built on top of the OpenFUSIONToolkit (OFT) framework within the `TokaMaker` example project. These workflows illustrate how to orchestrate multiple components, handle complex data flows, customize extension points, and integrate with external systems.

Use them as reference templates for your own custom pipelines, or as a base for extending the toolkit into production-ready scenarios.

## Prerequisites  
Before running any workflow in this folder, ensure the following:  
- You have cloned this repo and checked out the `main` (or appropriate) branch.  
- The OFT library version is compatible (specify version if applicable).  
- External systems or services referenced by workflows are accessible/configured (e.g., databases, message queues, cloud storage).  
- Environment variables or config files are set up (see next section).

## Folder Structure  
```text
AdvancedWorkflows/
│
├── Pulse Design/
│   ├── CUTE_pulse_ex.ipynb
│   ├── d3d_pulse_ex.py
│   ├── README.md
│   └── TokaMaker_TORAX/
│       ├── requirements_TokaMaker_TORAX.txt
│       └── ITER/
│           ├── ITER_TokaMaker_TORAX_pulse_ex.ipynb
│           └── ITER_mesh.h5
│
├── Poloidal Field Coil Optimization/
│   ├── etc
│   ├── etc
│   └── README.md
│
├── Isoflux Controller/
│   ├── NSTXU_shape_control_simulator.ipynb
│   ├── NSTXU_shape_generator.ipynb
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
│   ├── startup_plots.py
│   ├── requirements_Breakdown_Startup.txt
│   ├── README.md
│   ├── optimization/
│   │   └── ARC_breakdown_startup_ex.ipynb
│   └── validation/
│       ├── DIIID_breakdown_validation_ex.ipynb
│       └── g200480.00100
│
└── GPEC_Coupling/
    ├── kink_tearing_stability.ipynb
    ├── g147131.02300_DIIID_KEFIT
    ├── g147131.02300_DIIID_KEFIT_corrected.kin
    ├── requirements_GPEC_Coupling.txt
    └── README.md

