# LGCA

A hexagonal lattice-gas cellular automaton for studying collective alignment, phase separation, and cluster morphology. The C++ simulation runs directly in the browser with nothing to install.

## Interactive Tools

| Tool | What you can do |
|---|---|
| **[LGCA Lab](https://nacapule.github.io/LGCA/lgca-viz/lgca-lab.html)** | Run live browser simulations, adjust $\alpha$, $\beta$, density, alignment rules, and interaction range ($R = 0\text{–}9$), replay steps, inspect sites, and export CSV/PNG data. |
| **[3D Edificios & Island Profiles](https://nacapule.github.io/LGCA/results/lattice-analysis-2026-12-22/edificios-viewer.html)** | Inspect 3D hexagonal occupancy height maps (linear and $\log_{10}(1+n)$) with synchronized parallel/perpendicular peak cuts and radial spread profiles across 12 curated states, or drop any local `state-t*.bin.gz` lattice. |
| **[Island Study Dashboard](https://nacapule.github.io/LGCA/results/islands-2026-11-17/island-study.html)** | Compare island density and spatial entropy ($\ln A - S$) across 15 $\alpha$ values, lattice sides $L = 60\text{–}720$, and time up to 2.56M steps. |
| **[Project Portal](https://nacapule.github.io/LGCA/)** | Single GitHub Pages entry point for all interactive viewers and figures. |

---

## Model at a Glance

Particles move on a periodic $L \times L$ hexagonal lattice with six velocity channels $\mathbf{c}_k = (\cos k\pi/3,\; \sin k\pi/3)$ ($k = 0\dots 5$) and no rest channel. Each step performs a synchronous local collision followed by one-site streaming along each particle's chosen channel.

The main research sweeps study **polar bosons** at alignment sensitivity $\beta = 6$, mean density $\rho = 2.4$ particles/site (`dens = 0.4` per channel), and centre-inclusive interaction range $R = 1$ (site plus its six neighbours), with local alignment fields normalized by $M^\alpha$ where $M$ is the local particle count:

- **$\alpha = 0$**: unnormalized sum of neighbour directions (crowding strongly amplifies alignment).
- **$\alpha = 1$**: per-particle average direction (local density scale cancels out).
- **$0 < \alpha < 1$**: power-law interpolation across the condensation–flocking transition.

Full collision equations and observable definitions are in [docs/PHYSICS.md](docs/PHYSICS.md).

---

## Lattice Analysis & Macroscopic Regimes (Dec 2026)

Full-lattice analysis of 481 fixed-density runs plus 10 extensions to 2.56M steps ($L \in \{60, 90, 120, 180, 240, 360, 480, 720\}$, 15 values of $\alpha \in [0, 1]$) separates four distinct macroscopic regimes, characterizes site-occupancy detachment, measures number fluctuations in homogeneous flocks, and maps 3D island morphology.

### 1. Four Regimes in Global Polar ($P$) and Nematic ($Q$) Order

Local island alignment (`islandPolar`) stays near $0.9\text{–}1.0$ almost everywhere, masking large-scale organization. Global $P$, global $Q$, and mean heading $\theta_P$ reveal four regimes:

| Regime | Where observed | Signatures |
|---|---|---|
| **Frozen multi-pile phase** | $\alpha \le 0.78$, large $L$ | Compact, locally aligned towers pointing along all six lattice directions; small global $P$ and $Q$ ($\sim 0.1\text{–}0.4$). |
| **Antiparallel axis-locked super-piles** | $\alpha = 0.80\text{–}0.88$ | Counter-propagating super-piles locked onto parallel non-intersecting lanes along one hexagonal axis ($Q \approx 0.80\text{–}0.999$, wide $P \approx 0.05\text{–}0.90$ set by lane mass balance). |
| **Homogeneous single-channel flock** | $\alpha = 0.85\text{–}1.0$ ($L=60$); $\alpha = 0.92\text{–}1.0$ ($L=90$) | Unidirectional polar flock locked onto one channel ($|\theta_P \bmod 60^\circ| \le 0.27^\circ$, $P = 0.94\text{–}0.99$, $Q = 0.83\text{–}0.97$) with near-$\text{Poisson}(2.4)$ occupancy ($\ln A - S = 0.24\text{–}0.29$, Fano $= 1.04\text{–}1.28$). |
| **Two-channel bisector clustered flock** | $\alpha = 0.90\text{–}1.0$, $L \ge 120$ | Stationary sharp-fronted wedge clouds heading near the $30^\circ$ bisector between two adjacent channels ($P \approx 0.80\text{–}0.86$, $Q \approx 0.42\text{–}0.55$, $\ln A - S = 1.05\text{–}5.08$). |

At $\alpha = 1, L = 90$, every seed begins in the two-channel bisector clustered state and later snaps onto a single channel, triggering an immediate, permanent collapse into the homogeneous near-Poisson flock.

- **Figure:** [Global polar $P$, nematic $Q$, $(P, \ln A - S)$ map, and channel-snap transition](results/lattice-analysis-2026-12-22/figures/fig1_global_order_PQ.png)
- **Data:** [Late-time global order summary (CSV)](results/lattice-analysis-2026-12-22/global_order_late_summary.csv)

### 2. Site Occupancy $P(n, t)$ vs. Binomial/Poisson and Condensate Escape

Comparing empirical site-occupancy histograms $P(n, t)$ against independent-site $\text{Binomial}(N, 1/L^2) \approx \text{Poisson}(2.4)$ baselines (alongside connected island-mass distributions $P(m, t)$) separates four temporal behaviors:

- **Frozen detached condensate** ($\alpha \le 0.7$): $>96\%$ empty sites and steady mass-weighted median $n_{\text{med}} \approx 190\text{–}210$ ($L = 90$) from $t = 1\text{k}$ onward.
- **Actively escaping bimodal condensate** ($\alpha = 0.78\text{–}0.88$, $L \ge 90$): a high-$n$ condensate detaches from a residual low-$n$ vapor and continues climbing through $1.28\text{M}\text{–}2.56\text{M}$ steps (strongest at $\alpha = 0.88, L = 480$, where $n_{\text{med}}$ climbs $>70\times$ from $298$ at $10\text{k}$ to $21{,}583$ at $1.28\text{M}$).
- **Stationary broad non-Poisson clouds** ($\alpha = 0.90\text{–}1.0, L \ge 120$): broad stationary occupancy without an escaping condensate peak.
- **Dissolution onto $\text{Poisson}(2.4)$** (the 43 homogeneous single-channel flock runs): relaxes down to $\text{TVD} \approx 0.016$ vs. $\text{Binomial}(N, 1/L^2)$.

- **Figure:** [Site-occupancy detachment $P(n, t)$ and island-mass $P(m, t)$](results/lattice-analysis-2026-12-22/figures/fig2_occupancy_detachment.png)

### 3. Number Fluctuations (GNF) & Structure Factor $S(\mathbf{q})$

Restricted to the 43 stationary homogeneous polar-flock runs (where subbox scaling is diagnostic rather than trivially phase-separated):

- At **$\alpha = 0.92\text{–}1.0$ ($L = 60, 90$)**, the static structure factor plateaus at $S(\mathbf{q}) \approx 1.5\text{–}1.7$ and the corrected fluctuation exponent stays near normal scaling ($a_{\text{corr}} \approx 0.51\text{–}0.52$ for $\ell \ge 5$). Because the hexagonal lattice has discrete $C_6$ symmetry and the flock locks tightly to one channel, angular fluctuations are gapped and lack a massless Goldstone mode.
- Lowering **$\alpha \to 0.85$ at $L = 60$** (approaching the clustering boundary) grows low-$q$ correlations ($S(q_{\min}): 1.57 \to 2.50 \to 4.64$) and lifts the finite-box effective exponent ($a_{\text{corr}}: 0.52 \to 0.58$).

- **Figure:** [Targeted GNF scaling and 2D structure factor $S(\mathbf{q})$](results/lattice-analysis-2026-12-22/figures/fig3_targeted_gnf.png)
- **Data:** [GNF and $S(\mathbf{q})$ results (JSON)](results/lattice-analysis-2026-12-22/gnf_results.json)

### 4. Island Morphology, Peak Cuts & 3D "Edificios" Viewer

Using exact physical hex coordinates $x = i + j/2,\; y = -(\sqrt{3}/2) j$ and Voronoi minimum-image periodic unwrapping around each island peak across 267 late-time runs ($L \le 480$):

- Moving condensates display systematic **peak-ahead / trailing-wake comet asymmetry** ($79\text{–}80\%$ of escaping super-piles and transitional comets have $f_{\text{front}} < 0.5$; median $f_{\text{front}} = 0.286$ in comets and bisector chevron clouds).
- **Orthogonal $\parallel$/$\perp$ peak cuts** (1-site line `±0.5` for compact skyscraper cores where $r_{90} \approx 2.6$; narrow `±1.5` strip average for comets and diffuse clouds) paired with **full radial profiles $n(r)$ + layered ring spread bands (IQR, p10–p90, min–max)** preserve both head–tail asymmetry and elongation without the off-axis front artifacts or $1/r$ wake dilution of mirrored half-ring profiles.

- **Interactive Viewer:** [Open 3D Edificios & Island Profiles](https://nacapule.github.io/LGCA/results/lattice-analysis-2026-12-22/edificios-viewer.html)
- **Figure:** [2D hex shapes and profile-method comparison across regimes](results/lattice-analysis-2026-12-22/figures/fig4_island_morphology_profiles.png)
- **Data:** [Island morphology summary (CSV)](results/lattice-analysis-2026-12-22/island_morphology_summary.csv) · [Profile comparison (JSON)](results/lattice-analysis-2026-12-22/profile_method_comparison.json) · [Analysis & viewer build scripts](results/lattice-analysis-2026-12-22/build/)

---

## Island Size Study (Nov 2026)

The [Island Study Dashboard](https://nacapule.github.io/LGCA/results/islands-2026-11-17/island-study.html) tracks island density and spatial entropy ($\ln A - S$) across lattice sizes $L = 60\text{–}720$ at fixed mean density $\rho = 2.4$ particles/site. The **New** island is the 6-connected component of occupied sites containing the densest site; the September preset shows the earlier $90 \times 90$ density sweep.

- Runs at $\alpha = 0.60, 0.70$ reach $1\text{M}$ steps across seven box sizes; $\alpha = 0.72, 0.75, 0.80$ reach $2.56\text{M}$ steps at $L = 60, 90$.
- Use **Lattice size** to hold $L$ fixed across time plots, or select a common step in **vs L** to compare late-time scaling.

**Data & archive:**
[Island density vs. time (CSV)](results/islands-2026-11-17/island-density-vs-time.csv) ·
[Late densities & seed ranges (CSV)](results/islands-2026-11-17/late-island-density.csv) ·
[Measurements at saved steps (CSV)](results/islands-2026-11-17/islands-at-saved-steps.csv) ·
[Spatial entropy data (JSON)](results/islands-2026-11-17/entropy-page.json) ·
[October island dashboard](https://nacapule.github.io/LGCA/results/islands-2026-10-06/island-study.html) ([data](results/islands-2026-10-06/))

---

## Earlier Exploratory Sweep: Density × α (Sep 2026)

Shorter $90 \times 90$ polar-boson runs ($\beta = 6$, $R = 1$) across 12 starting densities and 25 $\alpha$ values through 20,000 steps:

- **Figures:** [Cluster density over time](results/density-alpha-sweep-2026-09-30/figures/focus-transition-t20000-prelim.png) · [Coarse α grid](results/density-alpha-sweep-2026-09-30/figures/grid-time-t20000-prelim.png) · [Fine α grid (0.75–1)](results/density-alpha-sweep-2026-09-30/figures/grid-time-refine-t20000-prelim.png) · [Condensate occupation by box size](results/density-alpha-sweep-2026-09-30/figures/condensate-vs-box-size-t20000.png)
- **Data:** [Cluster density time series (CSV)](results/density-alpha-sweep-2026-09-30/cluster-density-vs-time-t20000.csv) · [Late cluster densities (CSV)](results/density-alpha-sweep-2026-09-30/summary-t20000-prelim.csv) · [Condensate occupation (CSV)](results/density-alpha-sweep-2026-09-30/condensate-vs-box-size-t20000.csv)

---

## Model, Source & Rebuilding

- [Model and observables](docs/PHYSICS.md) — collision rules, normalization, interaction range, and order parameters.
- [C++ simulation and CLI tools](native/README.md) — running sweeps and rebuilding the browser Lab.
- [Reference C++](lgca/lgca_clean-1.cpp) · [Earlier C++ variant](lgca/lgca_noib.cpp) · [Original repository (`tailswalker/LGCA`)](https://github.com/tailswalker/LGCA)

---

## Resumen

Este repositorio estudia la alineación colectiva, la separación de fases y la morfología de cúmulos en un autómata celular de gas en red hexagonal (LGCA) que corre directamente en el navegador sin instalación:

- **[LGCA Lab](https://nacapule.github.io/LGCA/lgca-viz/lgca-lab.html)** permite modificar las reglas del modelo ($\alpha$, $\beta$, densidad, rango de interacción $R$), reproducir trayectorias, inspeccionar sitios y exportar mediciones.
- **[Estudio de islas](https://nacapule.github.io/LGCA/results/islands-2026-11-17/island-study.html)** compara la densidad de islas y la entropía espacial a lo largo del tiempo y entre tamaños de caja ($L = 60\text{–}720$).
- **[Visor 3D de «edificios» y perfiles](https://nacapule.github.io/LGCA/results/lattice-analysis-2026-12-22/edificios-viewer.html)** muestra mapas de altura hexagonales en 3D (escala lineal y logarítmica), cortes longitudinales/transversales y perfiles radiales con bandas de dispersión sobre 12 estados representativos de los cuatro regímenes macroscópicos (y permite arrastrar cualquier archivo local `state-t*.bin.gz`).
