# LGCA

A hexagonal lattice-gas cellular automaton for studying collective alignment, phase separation, and cluster morphology. The C++ simulation runs directly in the browser with nothing to install — browse everything from the [project site](https://nacapule.github.io/LGCA/).

## Interactive Tools

- **[LGCA Lab](https://nacapule.github.io/LGCA/lgca-viz/lgca-lab.html)** — run live browser simulations, adjust $\alpha$, $\beta$, density, alignment rules, and interaction range ($R = 0\text{–}9$), replay steps, inspect sites, and export data.
- **[Lattice Occupancy Viewer](https://nacapule.github.io/LGCA/results/lattice-analysis-2026-12-22/lattice-occupancy-viewer.html)** — inspect 3D hexagonal site occupancies (linear and log height) with synchronized $\parallel$/$\perp$ cuts and radial profiles across 12 representative states.
- **[Island Study Dashboard](https://nacapule.github.io/LGCA/results/islands-2026-11-17/island-study.html)** — compare island density and spatial entropy ($\ln A - S$) across 15 values of $\alpha$, lattice sizes $L = 60\text{–}720$, and times up to $2.56\text{M}$ steps.

## The Model

Particles move on a periodic $L \times L$ hexagonal lattice with six velocity channels and no rest channel. At each step every particle picks a new direction, favouring the local alignment, then moves one site. The main studies use **polar bosons** (any number of particles per direction; opposite directions cancel) at alignment sensitivity $\beta = 6$, mean density $\rho = 2.4$ particles/site, and interaction range $R = 1$ (each site plus its six neighbours). The alignment field is divided by $M^\alpha$, where $M$ is the number of particles in range:

- **$\alpha = 0$**: unnormalized sum of directions over the site and its neighbours (crowding amplifies alignment).
- **$\alpha = 1$**: per-particle average direction (local density scale cancels out).
- **$0 < \alpha < 1$**: power-law exponent interpolating between the two.

Collision equations and observable definitions are in [docs/PHYSICS.md](docs/PHYSICS.md).

## Studies & Results

### Lattice Structure and Collective Order (Dec 2026)

How does local alignment organize across the whole box, and how do clusters grow or dissolve? Across 481 fixed-density runs plus 10 extensions, islands are strongly aligned internally, yet the whole box behaves in four distinct ways: many frozen piles pointing in different directions; dense condensates moving in opposite directions along one axis; broad clouds heading between two lattice directions; and a nearly uniform flock along one direction. At $\alpha = 1, L = 90$, all five runs snap onto a single channel and end in the uniform flock, with normal number fluctuations.

- **[Full findings and figures](results/lattice-analysis-2026-12-22/FINDINGS.md)** · **[Lattice Occupancy Viewer](https://nacapule.github.io/LGCA/results/lattice-analysis-2026-12-22/lattice-occupancy-viewer.html)**
- **Data:** [Global order (CSV)](results/lattice-analysis-2026-12-22/global_order_late_summary.csv) · [Number fluctuations & $S(\mathbf{q})$ (JSON)](results/lattice-analysis-2026-12-22/gnf_results.json) · [Island morphology (CSV)](results/lattice-analysis-2026-12-22/island_morphology_summary.csv) · [Profile comparison (JSON)](results/lattice-analysis-2026-12-22/profile_method_comparison.json)

### Island Size Study (Nov 2026)

Tracks island density (for the connected group of occupied sites around the most crowded site) and spatial entropy ($\ln A - S$) across lattice sizes $L = 60\text{–}720$ at fixed mean density $\rho = 2.4$, with runs of $320\text{k}$ to $2.56\text{M}$ steps.

- **[Island Study Dashboard](https://nacapule.github.io/LGCA/results/islands-2026-11-17/island-study.html)** · [Density vs. time (CSV)](results/islands-2026-11-17/island-density-vs-time.csv) · [Late densities (CSV)](results/islands-2026-11-17/late-island-density.csv) · [Saved-step islands (CSV)](results/islands-2026-11-17/islands-at-saved-steps.csv) · [Spatial entropy (JSON)](results/islands-2026-11-17/entropy-page.json)
- Earlier version: [October island dashboard](https://nacapule.github.io/LGCA/results/islands-2026-10-06/island-study.html) ([data](results/islands-2026-10-06/))

### Earlier Density × α Sweep (Sep 2026)

Shorter $90 \times 90$ runs ($\beta = 6, R = 1$) across 12 starting densities and 25 $\alpha$ values through 20,000 steps: [cluster density over time](results/density-alpha-sweep-2026-09-30/figures/focus-transition-t20000-prelim.png) · [coarse](results/density-alpha-sweep-2026-09-30/figures/grid-time-t20000-prelim.png) and [fine](results/density-alpha-sweep-2026-09-30/figures/grid-time-refine-t20000-prelim.png) α grids · [condensate vs. box size](results/density-alpha-sweep-2026-09-30/figures/condensate-vs-box-size-t20000.png) · [CSV data](results/density-alpha-sweep-2026-09-30/).

## Source & Documentation

- [Model and observables](docs/PHYSICS.md) — collision rules, normalization, interaction range, and order parameters.
- [C++ simulation and CLI tools](native/README.md) — running sweeps and rebuilding the browser Lab.
- [Reference C++](lgca/lgca_clean-1.cpp) · [Earlier C++ variant](lgca/lgca_noib.cpp) · [Original repository (`tailswalker/LGCA`)](https://github.com/tailswalker/LGCA)

## Summary

LGCA Lab runs the hexagonal lattice-gas model live in the browser to test alignment rules and inspect individual sites. The Island Study Dashboard tracks how cluster density and spatial entropy scale with lattice size and $\alpha$, and the Lattice Occupancy Viewer shows 3D site occupancies and density profiles across representative states.
