# msBayesImpute – WorkflowR Project  

This repository contains the **workflowR project** with the analysis code, figures, and results associated with the manuscript:  

**“msBayesImpute: A Versatile Framework for Addressing Missing Values in Biomedical Mass Spectrometry Proteomics Data.”** by He J et al. 

## About msBayesImpute  

**msBayesImpute** is a novel imputation framework for mass spectrometry–based proteomics data. It combines **Bayesian matrix factorization** with a **probabilistic dropout model** that captures both *missing at random (MAR)* and *missing not at random (MNAR)* patterns.  

### Key advantages  
- Accurately models **dropout curves** in a data-driven manner.  
- Improves **data normalization** by correcting biases in sample-wise intensities.  
- Enhances the **detection of differentially expressed proteins** with robust FDR control.  
- Flexible: does not require predefined experimental designs (unlike some other tools).  
- Scales to both small and large datasets, more efficient than BPCA/missForest, and does not require very large sample sizes like deep learning approaches (e.g., PIMMS).  
- User-friendly: available in **Python**, **R**, and via a **Shiny web app**.  

## Repository contents  

This repository provides:  
- Analysis scripts and reports used in the msBayesImpute manuscript.  
- WorkflowR-based reproducible project structure.  
- Example datasets and benchmarking workflows.  

## Software availability  

- **R package**: [Lu-Group-UKHD/msBayesImpute](https://github.com/Lu-Group-UKHD/msBayesImpute)  
- **Python package**: [Lu-Group-UKHD/msBayesImpute_Py](https://github.com/Lu-Group-UKHD/msBayesImpute_Py)  

Both versions provide implementations of the msBayesImpute method. The R package also integrates with `reticulate` to call the Python backend and includes vignettes and a Shiny interface.  

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20493062.svg)](https://doi.org/10.5281/zenodo.20493062)
