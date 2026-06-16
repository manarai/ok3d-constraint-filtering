# ok3d-constraint-filtering

**3D Ohta–Kawasaki simulation of constraint-filtering non-commutativity**

This repository accompanies the Science Perspective *"Constraint filtering as topological hysteresis in biological photonic crystal morphogenesis."* It provides a fully reproducible Jupyter notebook that runs the 3D conserved Ohta–Kawasaki model, sweeps the hysteresis parameter space, and generates the two-panel figure used in Box 1 of the manuscript.

---

## Scientific context

The central claim of the Perspective is that the order in which developmental constraints are applied — not just their final values — determines the discrete topology of the resulting photonic crystal. Two protocols that arrive at **identical final bulk parameters** (confinement strength h_f, quench depth λ_f, composition φ̄, interfacial stiffness ε, long-range coupling σ, and total time T) by different time-orderings yield different Euler characteristics χ:

| Protocol | Description | χ outcome |
|---|---|---|
| **P1** (confinement-first) | Ramp h(t) first, then λ(t) | χ ≈ 0 (lamellar) |
| **P2** (network-first) | Ramp λ(t) first, then h(t) | χ ≈ −10 (handle-rich bicontinuous) |
| **EQ** (simultaneous) | Ramp both together | χ ≈ −3 (intermediate) |

The effect is strongest at low confinement (h_f ≈ 1) and closes monotonically as h_f increases, recovering the path-independent equilibrium limit at h_f ≥ 6. This constitutes a **topological hysteresis loop**: the Euler characteristic is a ratcheted order parameter whose final value depends on the protocol history, not just the endpoint parameters.

---

## Model

The simulation integrates the conserved Ohta–Kawasaki equation in 3D:

$$\frac{\partial\phi}{\partial t} = \nabla^2\!\left(-\varepsilon^2\nabla^2\phi + \phi^3 - \lambda(t)\,\phi\right) - \sigma\!\left(\phi - \bar{\phi}\right)$$

using a **pseudo-spectral semi-implicit** scheme on an N³ periodic domain. The two time-dependent control fields are:

- **Confinement h(t):** enters as anisotropic interfacial stiffness ε²(∂ₓφ)² + ε²(1+h(t))(∂_{y,z}φ)², biasing the system toward lamellae normal to x.
- **Quench depth λ(t):** isotropic; drives the symmetric spinodal decomposition that produces a bicontinuous network.

The long-range term σ > 0 provides wavelength selection, making this a true Ohta–Kawasaki model (not the σ = 0 Cahn–Hilliard limit).

**Default parameters:** N = 32, L = 32, T = 120, dt = 0.1, ε = 1.1, σ = 0.04, φ̄ = 0, λ₀ = 0.1, λ_f = 1.0.

---

## Repository layout

```
ok3d-constraint-filtering/
├── environment.yml          # Conda environment (Python 3.11, numpy, scikit-image, …)
├── README.md
├── .gitignore
├── notebooks/
│   └── ok3d_constraint_filtering.ipynb   # Main notebook (sim + figure)
├── scripts/
│   ├── ok3d_sim.py          # Standalone simulation script
│   └── ok3d_figure.py       # Standalone figure script
├── results/
│   └── ok3d_results.json    # Pre-computed results (N=32, σ=0.04)
└── figures/
    └── ok3d_figure.png      # Pre-rendered figure
```

---

## Quick start

### 1. Clone and create the environment

```bash
git clone https://github.com/<your-username>/ok3d-constraint-filtering.git
cd ok3d-constraint-filtering
conda env create -f environment.yml
conda activate ok3d
```

### 2. Launch JupyterLab

```bash
jupyter lab
```

Then open `notebooks/ok3d_constraint_filtering.ipynb`.

### 3. Run the notebook

The notebook is structured as four sequential sections:

1. **Setup** — imports, helper functions, parameter definitions.
2. **Single run** — run one protocol at a chosen (h_f, seed) and visualise the φ field and Euler characteristic.
3. **Panel A sweep** — run all three protocols at h_f = 1 across 4 seeds; plot the χ distributions.
4. **Panel B sweep** — sweep h_f ∈ {1, 2, 3, 4, 6, 9} with 4 seeds per point; plot the hysteresis curve with mean ± sd bands.

Each section can be run independently using the pre-computed `results/ok3d_results.json` (skip the simulation cells), or end-to-end to regenerate from scratch.

**Expected runtime:** ~6 s per run at N = 32. Full Panel B sweep (72 runs) takes approximately 7–8 minutes on a modern laptop CPU.

---

## Reproducing the manuscript figure

To regenerate `figures/ok3d_figure.png` exactly:

```bash
conda activate ok3d
python scripts/ok3d_sim.py        # writes results/ok3d_results.json
python scripts/ok3d_figure.py     # writes figures/ok3d_figure.png
```

Or run all cells in the notebook, which does both steps interactively.

---

## Citation

If you use this code, please cite the accompanying Perspective:

> T. W. [Author], "Constraint filtering as topological hysteresis in biological photonic crystal morphogenesis," *Science* (in revision, 2026).

---

## License

MIT License. See `LICENSE` for details.
