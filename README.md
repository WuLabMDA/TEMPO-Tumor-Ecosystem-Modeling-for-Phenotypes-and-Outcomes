
<img width="2172" height="724" alt="TEMPO longitudinal tumor modeling framework" src="https://github.com/user-attachments/assets/3155ebb8-184b-45a7-8104-e64f8237fc93" />


## Overview 

TEMPO (Tumor Ecosystem Modeling of Phenotypes and Outcomes) is a mechanistic framework for studying how cellular ecosystems change over time. It combines longitudinal spatial profiling with ordinary differential equation (ODE) models to estimate cell-population dynamics, identify shared patterns across subjects, and test how those dynamics respond to simulated perturbations.

The workflow can be adapted to different tissues, diseases, and spatial profiling platforms when comparable cell populations can be quantified across time points. The populations, model interactions, and reference trajectories should reflect the biology and measurements of each study.

## Worked example — NeoTRIP trial

We demonstrate TEMPO using longitudinal single-cell imaging mass cytometry (IMC) data from the NeoTRIP trial in triple-negative breast cancer (TNBC). Of 279 enrolled patients, 147 had complete molecular profiles at baseline, during treatment, and after treatment and were included in the modeling cohort. Pathological response was assessed at surgery as pathological complete response (pCR) or residual disease (RD).

| Neoadjuvant treatment arm | Patients | pCR | RD |
| --- | ---: | ---: | ---: |
| Chemotherapy alone | 72 | 38 | 34 |
| Chemotherapy plus immunotherapy | 75 | 37 | 38 |
| **Total** | **147** | **75** | **72** |


  
##  Conceptual workflow

### 1. Cell phenotyping and abundance quantification

Identify cell populations from spatial profiling data and quantify their relative abundances at each time point. In NeoTRIP, IMC protein markers defined tumor, immune, and stromal phenotypes. Baseline and post-treatment profiles showed a lower cancer-cell proportion and a higher effector T-cell proportion after treatment in both arms.

### 2. Subject-specific mechanistic modeling

Fit an ODE model to each subject’s longitudinal cell-population profiles. In NeoTRIP, the models tracked six populations: cancer cells, effector T cells, regulatory T cells, macrophages, endothelial cells, and fibroblasts. Model fitting estimated one net growth parameter (λ) per population for each patient.

We assessed agreement between measured and simulated cell-type proportions during and after treatment and used the Fisher information matrix to evaluate practical parameter identifiability and estimation uncertainty.

### 3. Consensus clustering

Group subjects by their fitted net growth parameters. In NeoTRIP, hierarchical consensus clustering using Pearson correlation distance yielded a selected three-cluster solution (`K = 3`). We examined how cluster membership related to treatment arm and pathological response and assessed each parameter’s contribution by repeating the analysis with that parameter omitted.

### 4. Global sensitivity analysis

Use Latin hypercube sampling to explore parameter sets around each subject’s fitted estimates. In NeoTRIP, we evaluated 10,000 parameter sets per patient and used normalized sensitivity coefficients to rank how strongly each parameter influenced simulated cell-population trajectories.

### 5. In silico counterfactual simulations

Use sensitivity-guided parameter selection and constrained optimization to test how small perturbations change simulated trajectories. In NeoTRIP, we tested whether models fitted to patients with RD could produce trajectories closer to pCR reference profiles within and across treatment arms. We evaluated proximity to the pCR reference trajectories, post-treatment cancer-cell reduction, and the magnitude of the required parameter changes.

## Requirements

- MATLAB (R2020a or later recommended)
- AMIGO2 MATLAB toolbox
- R (4.2.0 or later recommended)

## Reproducing the NeoTRIP simulations

Open the `README.txt` in the folder for the relevant treatment arm.

| Treatment arm | Simulation folder |
| --- | --- |
| Chemotherapy alone | [`chemo_treated_simulations/`](./chemo_treated_simulations/) |
| Chemotherapy plus immunotherapy | [`chemo_immunotherapy_treated_simulations/`](./chemo_immunotherapy_treated_simulations/) |

Each folder’s instructions describe how to run the patient-specific scripts
(`Run_[PatientID].m`), evaluate goodness of fit, and generate and interpret
simulation outputs.
