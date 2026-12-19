# Recursive Finite-Element Method for a Periodic Serpentine Spring

A periodic structure is built from identical cells repeated in series. In a conventional finite-element model, every added cell adds unknowns. The **recursive method** (Yassine et al., *Computation*, 2017) works differently:
1. Reduce one cell to the degrees of freedom of its two edges (static condensation).
2. Merge two cells into one equivalent cell by eliminating their common, unloaded interface.
3. Repeat step 2: the matrix keeps the size of one cell, whatever the number of cells.

This project applies the method to a 2D steel serpentine flexure spring. The cell is modelled in **Abaqus**, and the method is implemented in **MATLAB** directly from the FE equations. Every step is checked against Abaqus.

Group project (Group 20), Finite Elements for Mechanical Applications, USJ-ESIB, Fall 2026.

![The periodic cell](figures/01_cell_geometry.png)

## Results

| Check (MATLAB vs Abaqus) | Relative difference |
|---|---|
| Cell stiffness matrix K (FE equations vs Abaqus `*Matrix Generate`) | 3.5 × 10⁻¹⁵ |
| Single cell under load, all 147 nodes | 1.9 × 10⁻⁶ |
| Condensed 12 × 12 cell matrix | 8.5 × 10⁻¹⁴ |
| Recursive method, N = 1, 2, 4 cells, vs full Abaqus models | ≤ 9.2 × 10⁻⁷ |
| Recursive method vs full FE model in MATLAB | ≤ 2.5 × 10⁻¹⁰ |

- **Physics:** the axial stiffness is **25.30 / N N/mm**, so the cells behave like springs in series. For N = 4, the loaded corner moves 0.150 mm in x and 0.352 mm in y; the transverse displacement grows fastest because the whole spring bends.
- **Size:** the recursive method always ends with a **6 × 6** system, against about 290 unknowns per cell for the full model (≈ 300,000 at N = 1024). N = 2ᵖ cells need only p merges.
- **Speed:** the recursive method takes about 15 ms for any N (MATLAB R2025a). It is **×60 faster at N = 64** and **×1190 faster at N = 1024**, where the full model takes 15.6 s.

![Computation time](figures/11_timing.png)

For very long springs (N ≥ 64), the full model and the recursive method no longer agree to 10⁻⁵. A slender spring makes the stiffness matrix badly conditioned, so rounding errors grow in both solvers. The recursive method itself stays exact; the check against Abaqus is done for N ≤ 4, because the Abaqus Learning Edition is limited to 1000 nodes.

## How it works

| Step | What is done | Figure |
|---|---|---|
| 1. Cell model | Inverted U with two feet, 6 × 10 mm, beams 1 mm wide; steel E = 200 GPa, ν = 0.3; plane stress, t = 1 mm | [cell](figures/01_cell_geometry.png) |
| 2. Mesh and K | 96 CPS4I elements (0.5 mm), 147 nodes. K exported from Abaqus (678 × 678 including the CPS4I internal modes) and rebuilt independently in MATLAB from kₑ = ∫ BᵀDB t dA | [mesh](figures/02_mesh_and_edge_dofs.png) |
| 3. Single-cell test | Left edge clamped; three nodal forces on the right edge, (0.175, 0.05), (0.25, 0.10) and (0.075, 0.05) N. K U = F solved in MATLAB and compared with Abaqus at every node | [validation](figures/06_validation_every_node.png) |
| 4. Condensation | K_c = K_BB − K_BI K_II⁻¹ K_IB keeps only the 12 edge DOFs (3 nodes × 2 on each edge) | [condensation](figures/03_condensation.png) |
| 5. Recursive merging | Two 12 × 12 blocks are merged by eliminating the shared interface; 1 → 2 → 4 → … cells | [recursion](figures/04_recursive_merging.png) |
| 6. Full springs | 1, 2 and 4 cells modelled in Abaqus with a linear pattern of the meshed cell | [Abaqus](figures/05_abaqus_displacement.png) |
| 7. Comparison | Displacements, reactions, stiffness, problem size and run time | [stiffness](figures/08_stiffness_vs_N.png), [efficiency](figures/10_efficiency.png) |

Merging block A (left) with block B (right), where A's right edge and B's left edge are the same unloaded interface:

```
M   = A_rr + B_ll
D_LL = A_ll − A_lr M⁻¹ A_rl      D_LR = −A_lr M⁻¹ B_lr      D_RR = B_rr − B_rl M⁻¹ B_lr
```

## Run it

**MATLAB** (R2025a, no toolbox): open the `matlab/` folder and run `run_all.m`. It runs every step in task order in about 3 minutes and saves the output in `run_all_log.txt`. Each `stepN_*.m` script also runs on its own. The Abaqus files in `matlab/abaqus_files/` are only read for comparison; every MATLAB result is computed from the FE equations.

| Script | Content |
|---|---|
| `FEM_displacements_N1_N2_N4.m` | Full FE model of 1, 2 and 4 cells from the FE theory |
| `step1_cell_matrix_and_single_cell.m` | Cell matrix vs Abaqus; single cell K U = F vs Abaqus at every node |
| `step2_condensation.m` | Condensation to the 12 edge DOFs |
| `step3_merging_and_recursion.m` | Two-cell merge, recursion 1 → 2 → 4, equilibrium |
| `step4_timing.m` | Run time, full FE vs recursive, N = 1 … 1024 |

**Python check** (numpy only): an independent re-implementation of steps 4–5 that uses only the Abaqus files.

```bash
python python/check_recursion.py
```

```
Abaqus cell matrix: 678 x 678 (294 nodal DOFs, 384 CPS4I internal DOFs)
Condensed cell: 12 x 12, left edge nodes [19, 105, 18], right edge nodes [3, 23, 4], 3 zero eigenvalues (rigid-body modes)
N = 1: loaded corner (bottom right) U = (0.0256, 0.0123) mm, Abaqus (0.0256, 0.0123) mm, max rel. diff on the 6 edge DOFs 1.6e-06; axial stiffness 25.30 N/mm (25.30/N = 25.30)
N = 2: loaded corner (bottom right) U = (0.0592, 0.0622) mm, Abaqus (0.0592, 0.0622) mm, max rel. diff on the 6 edge DOFs 6.2e-07; axial stiffness 12.65 N/mm (25.30/N = 12.65)
N = 4: loaded corner (bottom right) U = (0.1504, 0.3518) mm, Abaqus (0.1504, 0.3518) mm, max rel. diff on the 6 edge DOFs 1.1e-06; axial stiffness 6.33 N/mm (25.30/N = 6.33)
```

## Repository layout

```
matlab/            run_all.m, the step scripts, functions/ (22 functions), abaqus_files/ (exported .inp, .mtx, .rpt, .dat)
python/            check_recursion.py: independent check against Abaqus
results/           timing_matlab.csv (measured run times)
figures/           figures of the project
```

## Limitations

- Static, linear elastic analysis; the reference paper also covers dynamics.
- The load must act only on the outer edges: the method eliminates interfaces that carry no load.
- Abaqus comparison only up to N = 4 (Learning Edition node limit); larger N are compared with the full MATLAB model.

## Reference

M. Yassine, A. Salman, A. Al Shaer, M. Hammoud, D. Duhamel, "Recursive method on periodic structures", *Computation*, 5(1), 2017.

## Authors

Group 20: Ali Nasser Aldine and teammates. Code under the MIT License.
