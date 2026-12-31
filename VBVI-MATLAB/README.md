# Vehicle–bridge–voltage interaction in MATLAB

This example computes voltage and harvested energy for a piezoelectric patch on a simply supported beam during one vehicle crossing. Four methods share the same bridge, patch, vehicle speed, load resistance and output times.

![Voltage and cumulative load energy for the 50 MΩ case](docs/comparison.png)

*This preview was rendered from the numerical histories with Matplotlib. The MATLAB script creates separate figures. Markers are staggered so that overlapping solutions remain visible.*

## Run the example

Open the project folder in MATLAB and run the following command.

```matlab
main
```

The target is base MATLAB R2019b or newer. Keep all five `.m` files together. The example uses no external data, plotting package or custom FFT function.

**中文快速使用**　将五个 MATLAB 文件放在同一目录，在 MATLAB 中打开该目录并运行 `main`。四种方法共用主程序第 1 节中的 `p.R = 50e6`（50 MΩ）。第 5 节可修改线宽、标记大小、字体和图幅。运行结果保存在 `results/`，重复运行会更新同名文件。

## What each solver computes

| Function | Mechanical model | Method |
| --- | --- | --- |
| `VBVI_Theory_Solver(p)` | First sine mode, prescribed moving weight | Closed form with forced and homogeneous terms |
| `VBVI_SemiTheory_Solver(p,nModes)` | Sine series, sprung vehicle | Modal equations and incremental Newmark integration |
| `VBVI_FEM_Solver(p,nElements)` | Cubic Hermite beam elements, sprung vehicle | Sparse matrix assembly and incremental Newmark integration |
| `VBVI_DirectIntegration_Solver(p)` | Same first-mode moving weight as the closed form | MATLAB `ode45` on displacement, velocity and voltage |

Each solver returns `[time, voltage]` as row vectors in seconds and volts. Run sections 1 and 2 of `main.m` before calling a solver separately. Rebuild the derived parameters after editing the physical inputs.

The moving-load pair neglects mechanical damping and retains electrical feedback. Its first mode is the unscaled sine shape with generalized mass $M_1=mL/2$. The equations for modal displacement $q$ and voltage $V$ are

$$
\ddot q+\omega_1^2q+\chi V=S\sin(\omega_d t),
\qquad C_e\dot V+V/R=M_1\chi\dot q .
$$

The modal and finite element models retain suspension dynamics, start from rest and use a smooth road. The finite element solver integrates the coupling over the actual patch overlap, including partially covered elements. A single voltage coordinate represents the continuous electrodes. The total capacitance and load conductance are assembled once. Both models preserve the original incremental Newmark update with $\beta=1/4$ and $\gamma=1/2$.

## Default case and numerical checks

The 900 kg vehicle travels at 5 m/s across a 25 m span. The centered patch extends from 5 to 20 m. The default load is 50 MΩ, with zero mechanical damping and zero unsprung mass. The program uses 100 sine modes, 100 beam elements and 5,001 samples from 0 to 5 s at a 1 ms interval.

| Method | Peak absolute voltage (V) | Final load energy (μJ) |
| --- | ---: | ---: |
| Closed form | 7.771170 | 2.781421 |
| Semi-theoretical | 7.814664 | 2.781995 |
| FEM | 7.814645 | 2.781979 |
| Direct integration | 7.771170 | 2.781421 |

The table reports rounded values from numerical checks with GNU Octave (closed form, modes and FEM) and Numkit (direct integration). SciPy RK45 independently reproduced the direct solution. The MATLAB graphics and file export were not tested in a native MATLAB session. The closed form and direct integration solve the same equations, so their histories should nearly coincide. The modal and FEM solutions include the sprung vehicle and higher bridge modes. Compare these two with each other when studying discretization effects.

For a quick check after running the unmodified example, use

```matlab
assert(numel(time) == 5001 && p.R == 50e6)
assert(maxErrorV < 1e-7)
assert(max(abs(peakVoltage - [7.771170; 7.814664; 7.814645; 7.771170])) < 1e-4)
assert(max(abs(finalEnergyMicroJ - [2.781421; 2.781995; 2.781979; 2.781421])) < 1e-4)
```

## Outputs and conventions

- `results/histories.csv` contains time, four displayed voltages in V and four cumulative energies in μJ.
- `results/vbvi.mat` contains the parameters, method names, raw and displayed voltages, power in W, energy in J and comparison statistics. Each row of a history matrix represents one method in the order shown above.
- `results/voltage`, `results/energy` and `results/fem_spectrum` are saved as editable FIG files and 600 dpi PNG images.
- The figures and CSV use `voltagePlot = -voltage` to preserve the original electrode polarity convention. The returned voltage and the MAT variable `voltage` keep the solver sign.
- The load energy starts at zero and uses the right-endpoint sum $E_k=\Delta t\sum_{j=1}^{k}V(t_j)^2/R$, where $t_0=0$. The explicit time step keeps the units consistent when sampling changes.
- The FEM spectrum uses the one-sided FFT with the actual frequency bins and no artificial frequency shift. The DC term is retained.

Set `makePlots = false` for a numerical run, `plotSpectrum = false` to omit the spectrum, or `saveResults = false` to keep outputs in memory. The closed form assumes one real root and an oscillatory conjugate pair. The four-method comparison fixes the unsprung mass at zero.
