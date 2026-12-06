# Distributed Optimization and Control for DER Power Dispatch and Frequency Regulation

This repository provides supporting code for the paper **“Distributed optimization and control for autonomous distributed energy resource power dispatch and frequency regulation considering communication failures.”**

**Paper:** P. Basnet, X. Fang, W. Wang, and W. Liu, “Distributed optimization and control for autonomous distributed energy resource power dispatch and frequency regulation considering communication failures,” *Sustainable Energy, Grids and Networks*, vol. 46, article 102170, 2026. DOI: [10.1016/j.segan.2026.102170](https://doi.org/10.1016/j.segan.2026.102170).

## Overview

This study develops a unified distributed optimization and control framework for distributed energy resource (DER) power dispatch and secondary frequency regulation. A transmission-loss-aware distributed DC optimal power flow (DCOPF) determines power dispatch and reserve scheduling. A distributed automatic generation control (AGC) scheme allocates regulation commands among participating resources while addressing communication link failures.

The framework is evaluated using transmission–distribution dynamic co-simulation. The mathematical formulations, control algorithms, and case-study settings are presented in the paper.

## Framework

![Distributed optimization and control framework](framework.png)

The framework coordinates optimization, control, and dynamic simulation across multiple time scales:

| Component | Interval | Purpose |
| --- | --- | --- |
| Distributed DCOPF | 5 minutes | Determines power dispatch and reserve scheduling. |
| Distributed AGC | 4 seconds | Allocates secondary frequency regulation commands. |
| Transmission–distribution data exchange | 1 second | Exchanges active power and bus voltage information. |

Place the framework image at `figures/framework.png` relative to this README.

## Requirements

| Component | Purpose |
| --- | --- |
| Python | Runs the simulation and optimization scripts. |
| ANDES | Performs transmission-system dynamic simulation. |
| HELICS | Coordinates time synchronization and data exchange. |
| HELICS CLI | Launches the co-simulation. |
| PuLP | Supports distribution voltage–power sensitivity calculations and optimization. |

Install the dependencies in the same Python environment.

## Installation

### Install ANDES in Development Mode

Clone the ANDES repository and install it from the repository directory:

```bash
git clone https://github.com/cuihantao/andes.git
cd andes
python -m pip install -e .
andes prepare
```

Alternatively, install ANDES using Conda:

```bash
conda install andes
```

Choose one installation method. Use the development installation when source-code modifications are needed.

### Install HELICS

```bash
python -m pip install helics
```

Check the installed version:

```bash
python -c "import helics as h; print(h.__version__)"
```

**Compatibility note:** HELICS 2.6.0 and later are expected to work according to the original setup notes; newer versions have not been tested.

### Install the HELICS CLI

For Windows and macOS, install the HELICS command-line interface:

```bash
python -m pip install git+https://github.com/GMLC-TDC/helics-cli.git@main
```

### Install PuLP

```bash
python -m pip install pulp
```

## Launch the Co-simulation

Activate the Python environment containing the installed dependencies. Navigate to the case-study directory containing `runner.json`, then run:

```bash
helics --verbose run --path runner.json
```

The HELICS CLI launches the simulation processes specified in `runner.json`. Ensure that the script paths and input-file paths in the configuration match your local setup.

## Citation

If you use this work in your research, please cite:

```bibtex
@article{Basnet2026Distributed,
  author  = {Basnet, Prasant and Fang, Xin and Wang, Wenbo and Liu, Weijia},
  title   = {Distributed optimization and control for autonomous distributed energy resource power dispatch and frequency regulation considering communication failures},
  journal = {Sustainable Energy, Grids and Networks},
  volume  = {46},
  pages   = {102170},
  year    = {2026},
  doi     = {10.1016/j.segan.2026.102170}
}
```