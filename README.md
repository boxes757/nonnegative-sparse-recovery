# Non-Negative Sparse Recovery

This folder contains MATLAB code for non-negative sparse recovery.

## Files

- `RHT.m`: ReLU-based hard thresholding for non-negative sparse recovery.
- `MBAT.m`: Momentum-boosted adaptive thresholding for non-negative sparse recovery.
- `IHT.m`: Iterative hard thresholding baseline.
- `compare.m`: A comparison script for IHT, RHT, and MBAT.

## Usage

In MATLAB, run:

```matlab
addpath(genpath(pwd));
run('compare.m');
```

If this folder is used inside the full collection repository, run from the repository root:

```matlab
addpath(genpath(pwd));
run('nonnegative/compare.m');
```

## Citation

Please cite the corresponding paper if you use these algorithms:

- Cite the RHT paper when using `RHT.m`: Zihao He, Qianyu Shu, Yinghua Wang, and Jinming Wen, "A ReLU-Based Hard-Thresholding Algorithm for Non-Negative Sparse Signal Recovery," Signal Processing, 2024, doi: `10.1016/j.sigpro.2023.109260`.
- Cite the MBAT paper when using `MBAT.m`: Zihao He, Zhi-Yong Wang, Jinming Wen, and Hing Cheung So, "Non-Negative Sparse Recovery via Momentum-Boosted Adaptive Thresholding Algorithm," Journal of Scientific Computing, 2024, doi: `10.1007/s10915-024-02660-9`.

BibTeX entries are provided in `CITATION.bib`.

## License

This code is released under the MIT License. See `LICENSE` for details. If you use this code in academic work, please cite the corresponding paper.
