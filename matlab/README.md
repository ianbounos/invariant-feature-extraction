# MATLAB code — synthetic experiments from the paper

## `figures_5_to_8/` — reproduces Figures 5-8 of the paper

| script | role |
|---|---|
| `Generate_Data_new.m` | generates the synthetic data (source/target), parametrized by `alpha` and `beta` |
| `ROM.m` | random orthogonal matrix (dependency of `Generate_Data_new.m`) |
| `Main_Code.m` | fits the method, sweeps `lambda`, builds the in-sample/target MSE figure |
| `Bar_lin.m` | Gaussian $T(Z,Y)$ (linear-regression residual) |
| `MatrixC.m`, `MatrixD.m`, `MatrixH.m` | the matrices $C$, $D$, $H=(1-\lambda)CC^\top-\lambda DD^\top$ |

### How to run

In MATLAB, with this folder as the working directory:

```matlab
alpha = 0;   % or 0.5
beta  = 1;   % or 0.5
Generate_Data_new
with_and_without_Weights = true;
Main_Code
```

The four `(alpha, beta)` values used in the paper:

| alpha | beta | figure |
|---|---|---|
| 0   | 1   | Figure 5 |
| 0.5 | 1   | Figure 6 |
| 0   | 0.5 | Figure 7 |
| 0.5 | 0.5 | Figure 8 |

The four already-generated outputs are in `output_pdfs/`, for comparison.

## `other_versions/`

Variants of the same experiment that do not correspond to any figure
published in the paper: an earlier version of the data generation
(`Generate_Data.m`, `Generate_Data_no_S.m`), an alternative formulation of
the matrices (`MatrixK.m`, `MatrixM.m`, `MatrixH_new.m`), and the
associated main runs (`Main_Code_no_S.m`, `Main_Code_new_no_good.m`).
Kept for completeness of the project's history.
