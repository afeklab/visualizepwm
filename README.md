# Visualizing Probability Position Weight Matrices (PWMs)

This repository provides a visualization tool for probability Position Weight Matrices (PWMs) using the original enoLOGOS scheme (Workman et al., 2005).
See Stormo (2000) for more details.
Ensure your Python environment contains the installed Numpy, Pandas, Matplotlib, and [Logomaker](https://logomaker.readthedocs.io/en/latest/) packages.
As visualization depends on the user's aesthetic vision, the implementation is in the `main.ipynb` Jupyter notebook (self-explanatory), allowing for dynamical visualization manipulation while technical functions are in `utils.py`.


## Reference

Stormo, G. D. (2000). DNA binding sites: representation and discovery. Bioinformatics, 16(1), 16-23.

Workman, C. T., Yin, Y., Corcoran, D. L., Ideker, T., Stormo, G. D., & Benos, P. V. (2005). enoLOGOS: a versatile web tool for energy normalized sequence logos. Nucleic acids research, 33(suppl_2), W389-W392.