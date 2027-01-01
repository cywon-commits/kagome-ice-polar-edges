# kagome-ice-polar-edges

Open-boundary dipolar kagome spin ice: the clean zigzag edge is a polar termination of the
charge-ordered (Ice II) state, and it reconstructs.

The work started from the dimer / height-function description of Ice II and asked what open
boundaries do to it. The short answer found here:

1. With clean zigzag edges the charge-ordered manifold of an open hexagonal sample is exactly
   the set of lozenge tilings of the hexagon, so the edges fix the boundary height.
2. That boundary condition does not survive. A zigzag edge carries a bound magnetic charge of
   2/3 per edge-row site (the end of a polarization), an armchair edge carries none. Flipping
   the sign of one edge-row charge costs `-ln(H/3.6) D` on a zigzag strip whose edge rows are
   `H` bond lengths apart and `+1.72 D` on an armchair strip.
3. The compensating density of wrong-sign charges is 1/3 per edge-row site. The same number
   follows from the height picture (Burgers charge 3 per defect, boundary slope 1).
4. The total moment of a sample equals minus the dipole moment of its vertex charges, so the
   magnetization across a zigzag strip is `1 - 3 rho` exactly. An in-plane field across the
   strip drives a complete staircase of defect densities.
5. The height sector enters through the width of the zero-magnetization plateau: for large
   samples it tends to the selection energy per flippable hexagon, which the island length
   tunes and the electrostatics does not know about.

Notes in Korean, with the derivations, the dead ends and the open points: [`docs/summary.md`](docs/summary.md).

## Layout

| Path | Content |
|---|---|
| `polar_edges/core.py` | geometry, energies (point dipole, dumbbell, vertex-charge Coulomb), enumeration, annealing |
| `scripts/01_hexagon_tilings.py` | Ice II manifold = tilings (N = 2, 3 exact); lowest tiling for N = 4 (exact) to 16 |
| `scripts/02_dumbbell_full_space.py` | lowest tiling vs lowest state of the full spin space for island lengths 0 to 0.9; where the defects sit |
| `scripts/03_strip_charge_model.py` | zigzag vs armchair strips, optimal defect density, field staircase (vertex charges only) |
| `scripts/04_strip_plateau_width.py` | plateau width in the dumbbell spin model on a zigzag strip |
| `scripts/make_figures.py` | figures from `results/` and `data/` |
| `results/` | JSON output and logs of the scripts as committed |
| `data/` | lowest states found (spin arrays, `int8`) |
| `figures/` | PNG figures |

## Reproduce

```
pip install -r requirements.txt
python scripts/01_hexagon_tilings.py
python scripts/02_dumbbell_full_space.py     # about 6 minutes
python scripts/03_strip_charge_model.py
python scripts/04_strip_plateau_width.py     # reads results/02_*.json
python scripts/make_figures.py
```

Seeds are fixed. Values found by simulated annealing are upper bounds on the minimum, not
proven minima; `docs/summary.md` says which numbers are exact.

## Units

Lengths in honeycomb bond lengths. Energies in `D`, the dipolar coupling at the kagome
nearest-neighbour distance. Island length `ell` is in bond lengths at fixed moment; `ell = 0`
is the point dipole. Fields are in `D` per island moment.

## Manuscript figures

Each figure is made at final width by one script (shared style in `figures/style.py`):

    python figures/fig1_mapping.py                     # needs data/example_states.npz (scripts/13)
    python figures/fig2_polar_edges.py                 # needs data/example_states.npz (scripts/13, then scripts/14)
    python figures/fig3_edge_energy.py                 # needs results/03, results/07
    python figures/fig4_reconstruction_staircase.py    # needs results/03
    python figures/fig5_pair_model.py                  # needs results/11
    python figures/fig6_strip_states.py                # needs data/example_states.npz (scripts/13)
    python figures/fig7_thresholds.py                  # needs results/11, results/12 (12_threshold_slopes.json)

Build the manuscript with `manuscript/build.sh` (set `REVTEX_TDS` if REVTeX 4.2 is not installed).
`scripts/make_figures.py` draws the earlier exploratory figures, which are not used in the manuscript.
