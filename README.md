# DarkHistory-DS

DarkHistory-DS is a modified version of DarkHistory for computing the thermal and ionization history of the Universe in the presence of energy injection from decaying, long-lived dark-sector particles.

This code was developed for the analysis presented in:

Sonali Verma and Laura Lopez-Honorez,
“Constraining long-lived dark sector particles with CMB and Lyman-alpha,”
arXiv:2602.10078.

## Relationship to DarkHistory

DarkHistory-DS is based on the T_igm_temperature_constraints branch of DarkHistory, originally developed by Hongwan Liu, Gregory W. Ridgway, and Tracy R. Slatyer.

Original repository:
https://github.com/hongwanliu/DarkHistory

This repository is an independent modification and is not an official release of the original DarkHistory project.

## Main Modifications

DarkHistory-DS extends the original code to include:

Energy injection from a metastable dark-sector particle population.

## Installation

Clone the repository and create a Conda environment:

```bash
git clone https://github.com/sonaliver-ma/DarkhistoryDS_photoheating.git
cd DarkhistoryDS_photoheating

conda create --name darkhistory-ds python=3.10 pip
conda activate darkhistory-ds

python -m pip install "numpy>=1.25.2" "scipy>=1.11.2,<1.12" \
    "astropy>=5.3" h5py matplotlib tqdm

python -m pip install .
```

DarkHistory-DS requires the same external data files as the original
DarkHistory package.

Please follow the data download and configuration instructions in the
[original DarkHistory repository](https://github.com/hongwanliu/DarkHistory).

## Reproducing the Paper Results

The Jupyter notebook
[`examples/DSphotoheating_results.ipynb`](examples/DSphotoheating_results.ipynb)
demonstrates how to run DarkHistory-DS and reproduce
selected results from the paper.

## Citation

If you use DarkHistory-DS in scientific work, please cite both:

1. S. Verma and L. Lopez-Honorez,  
   “Constraining long-lived dark sector particles with CMB and Lyman-alpha,”  
   [arXiv:2602.10078](https://arxiv.org/abs/2602.10078).

2. H. Liu, G. W. Ridgway, and T. R. Slatyer,  
   “DarkHistory: A code package for calculating modified cosmic ionization
   and thermal histories with dark matter and other exotic energy injections,”  
   [arXiv:1904.09296](https://arxiv.org/abs/1904.09296).

## License

See LICENSE and NOTICE.

## Contact

For bug reports and feature requests, please open a GitHub issue. For
scientific questions, please contact the authors.