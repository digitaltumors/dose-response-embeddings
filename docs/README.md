# Dose Response Embeddings

**Authors:** [James Bannon](https://github.com/jbannon)

**Contact:** [bhklab.jamesbannon@gmail.com](mailto:bhklab.jamesbannon@gmail.com)

**Description:** Produce Dose Response Embeddings 

--------------------------------------

[![pixi-badge](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/prefix-dev/pixi/main/assets/badge/v0.json&style=flat-square)](https://github.com/prefix-dev/pixi)
[![Ruff](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json&style=flat-square)](https://github.com/astral-sh/ruff)
[![Built with Material for MkDocs](https://img.shields.io/badge/mkdocs--material-gray?logo=materialformkdocs&style=flat-square)](https://github.com/squidfunk/mkdocs-material)

![GitHub last commit](https://img.shields.io/github/last-commit/bhklab/dose-response-embeddings?style=flat-square)
![GitHub issues](https://img.shields.io/github/issues/bhklab/dose-response-embeddings?style=flat-square)
![GitHub pull requests](https://img.shields.io/github/issues-pr/bhklab/dose-response-embeddings?style=flat-square)
![GitHub contributors](https://img.shields.io/github/contributors/bhklab/dose-response-embeddings?style=flat-square)
![GitHub release (latest by date)](https://img.shields.io/github/v/release/bhklab/dose-response-embeddings?style=flat-square)
## Introduction

This repository constructs embeddings from dose response curves (DRCs) based on the NCI-60 cell line screen. We provide two kinds of embedding:

- curve parameter embeddings 
- path signature embeddings


### Curve Parameter Embeddings
The curve parameter embeddings are derived from the dose response curves fit with the `PharmacoGx` [R package](https://bioconductor.org/packages/release/bioc/html/PharmacoGx.html). In particular we provide the following computed values:

- [**GI50**](https://www.sciencedirect.com/topics/nursing-and-health-professions/gi50). 
- [**TGI**](https://dctd.cancer.gov/drug-discovery-development/assays/high-throughput-screening-services/nci60/screening-methodology.pdf)
- [**LC50**](https://dctd.cancer.gov/drug-discovery-development/assays/high-throughput-screening-services/nci60/screening-methodology.pdf)
- Three Hill Curve Parameters fit by the [`logLogisticRegression`](https://rdrr.io/bioc/PharmacoGx/man/logLogisticRegression.html) in `PharmacoGx`:
    - **HS** The Hill Slope
    - **E0** The asymptote a dose 0
    - **E_Inf** The asymptote for an infinitely large dose. 
- Summary viability values also computed by `PharmacoGx`:
    - **AAC** The area above the dose response curve
    - **IC50** The concentration needed to reduce cell activity by 50%


These were all derived from the updated [NCI-60 Pharmacoset](https://www.orcestra.ca/pset/6a3e78c48aaa8472dae547d0). 


### Path Signature Embeddings

To compute signature embeddings we used the [Path Signature and Log Path Signature transformations](https://arxiv.org/pdf/1603.03788), which have been used successfully in classifying time series. We provide the path signatures up to depth 3 and log signatures of depth 5 for dose-response curve. 


## Set Up

### Prerequisites

Pixi is required to run this project.
If you haven't installed it yet, [follow these instructions](https://pixi.sh/latest/)

### Installation

1. Clone this repository to your local machine
2. Navigate to the project directory
3. Set up the environment using Pixi:

```bash
pixi install
```

### Additional Required Setup

Then run `pixi run "Rscript setup.R"`


## Generating Embeddings

After running the set-up steps navidate to the `workflow/scripts` folder and run in the following in any order:
-  `pixi run "python3 download_HDD.py"`
- `pixi run "Rscript download_pset.R"`

and then run these in order:

1. `pixi run "Rscript process_nci60.R"`
2. `pixi run "python3 dose_response_signatures.py"`
3. `pixi run "python3 post_process_signatures.py"`


To generate provisional figures run `pixi run "python3 signature_analysis.py"`.