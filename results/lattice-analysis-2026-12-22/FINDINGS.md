# Lattice Structure, Collective Order, and Cluster Morphology (Dec 2026)

Full-lattice analysis of 481 fixed-density polar-boson runs plus 10 extended runs to $2.56\text{M}$ steps ($\beta = 6$, mean density $\rho = 2.4$ particles/site, centre-inclusive range $R = 1$, lattice sides $L \in \{60, 90, 120, 180, 240, 360, 480, 720\}$, and 15 values of $\alpha \in [0, 1]$).

- **Interactive 3D viewer:** [Lattice Occupancy Viewer](https://nacapule.github.io/LGCA/results/lattice-analysis-2026-12-22/lattice-occupancy-viewer.html) (12 representative states)
- **Summary data:** [Global order (CSV)](global_order_late_summary.csv) · [Number fluctuations & $S(\mathbf{q})$ (JSON)](gnf_results.json) · [Island morphology (CSV)](island_morphology_summary.csv) · [Profile comparison (JSON)](profile_method_comparison.json) · [Analysis & build scripts](build/)

---

## 1. Four Macroscopic Regimes in Global Polar ($P$) and Nematic ($Q$) Order

Local island alignment (`islandPolar`) remains above $0.82$ everywhere across the $(\alpha, L)$ plane, hiding large-scale organization. Computing global polar order $P$, global nematic order $Q$, and mean flock heading $\theta_P$ across all sites reveals four distinct macroscopic regimes:

| Regime | Where observed | Signatures |
|---|---|---|
| **Frozen multi-pile phase** | $\alpha \le 0.78$, plus larger boxes at $\alpha = 0.80\text{–}0.85$ | Compact, locally aligned piles pointing along all six lattice directions; small global $P$ and $Q$ ($\sim 0.1\text{–}0.4$, decreasing with $L$). |
| **Antiparallel axis-locked condensates** | Mainly $\alpha = 0.85$ ($L \le 360$) and $\alpha = 0.88$ ($L \ge 180$), plus $\alpha = 0.80$ ($L = 90$) | Cross-angle collisions merge out oblique trajectories, leaving counter-propagating condensates on parallel non-intersecting lanes along one hexagonal axis (mean $Q \approx 0.57\text{–}0.998$; wide $P \approx 0.05\text{–}0.90$ set by lane mass balance). Larger boxes at $\alpha = 0.80\text{–}0.85$ remain multi-pile at the end of the runs. |
| **Homogeneous single-channel flock** | $\alpha = 0.88\text{–}1.0$ ($L=60$), $2/5$ seeds at $\alpha = 0.85$ ($L=60$); all $5/5$ at $\alpha = 1.0$, $4/5$ at $0.96$, and $1/5$ each at $0.94, 0.92$ ($L=90$) | Unidirectional polar flock locked tightly to one channel ($\lvert \theta_P \bmod 60^\circ \rvert \le 0.27^\circ$, $P = 0.94\text{–}0.99$, $Q = 0.83\text{–}0.97$) with near-$\text{Poisson}(2.4)$ occupancy ($\ln A - S = 0.24\text{–}0.29$, Fano $= 1.04\text{–}1.28$; 43 runs total). |
| **Two-channel bisector clustered flock** | $\alpha = 0.92\text{–}1.0$, $L \ge 120$ ($\alpha = 0.90$ switches between this state and dense condensates) | Stationary sharp-fronted wedge clouds heading near the $30^\circ$ bisector between two adjacent channels (seed means $P = 0.80\text{–}0.89$, $Q = 0.42\text{–}0.66$, $\ln A - S = 1.09\text{–}3.19$). |

At $\alpha = 1, L = 90$, after some short-lived channel locks that reverse, every seed undergoes a final **channel snap** onto a single lattice direction ($\lvert \theta_P \bmod 60^\circ \rvert \approx 0.1^\circ$) between roughly $20\text{k}$ and $700\text{k}$ steps. Global $P$ then rises to $0.942$, $Q$ rises to $0.827$, and spatial clusters dissolve into the homogeneous near-Poisson flock.

![Global polar order P, nematic order Q, run scatter of P versus spatial entropy, and alpha = 1 channel-snap transition](figures/fig1_global_order_PQ.png)

Data: [global_order_late_summary.csv](global_order_late_summary.csv)

---

## 2. Site Occupancy $P(n, t)$ vs. Binomial/Poisson and Condensate Escape

Comparing empirical site-occupancy histograms $P(n, t)$ against independent-site $\text{Binomial}(N, 1/L^2) \approx \text{Poisson}(2.4)$ baselines (alongside connected island-mass distributions $P(m, t)$) separates four temporal behaviors:

- **Frozen detached condensate** ($\alpha \le 0.7$): $95\text{–}99\%$ of sites remain empty ($>96\%$ at $L \ge 90$), and the mass-weighted median site occupancy stays steady ($n_{\text{med}} \approx 190\text{–}210$ at $L = 90$) from $t = 1\text{k}$ onward.
- **Actively escaping bimodal condensate** ($\alpha = 0.78\text{–}0.88$, $L \ge 90$): a high-$n$ condensate detaches from a tenuous low-$n$ vapor and keeps climbing through $1.28\text{M}\text{–}2.56\text{M}$ steps. The strongest separation occurs at $\alpha = 0.88, L = 480$, where $n_{\text{med}}$ rises more than $70\times$ from $298$ ($t = 10\text{k}$) to $21{,}583$ ($t = 1.28\text{M}$), with a clear trough between the residual vapor and the macroscopic peak.
- **Stationary broad non-Poisson clouds** ($\alpha = 0.92\text{–}1.0, L \ge 120$): an early occupancy spike relaxes downward by $t = 10\text{k}\text{–}80\text{k}$ and then remains stationary without condensate escape (seed means $P(0) = 0.55\text{–}0.84$, Fano $= 6.6\text{–}83$). At $\alpha = 0.90$, runs instead switch intermittently between broad clouds and dense condensates.
- **Dissolution onto $\text{Poisson}(2.4)$** (the 43 homogeneous single-channel runs): occupancy relaxes down to $\text{TVD} = 0.015\text{–}0.065$ relative to $\text{Binomial}(N, 1/L^2)$ ($\approx 0.016$ at $\alpha = 1, L = 90$). Because about $90\%$ of sites are occupied (above the triangular-lattice site percolation threshold of $50\%$), connected-component mass $P(m, t)$ merges into a single box-wrapping component even though particles are nearly uniformly distributed.

![Site occupancy P(n, t) versus Binomial/Poisson baselines and companion island mass P(m, t)](figures/fig2_occupancy_detachment.png)

---

## 3. Number Fluctuations (GNF) and Structure Factor $S(\mathbf{q})$

Sub-box number fluctuations $\Delta N(\ell) \propto \langle N_\ell \rangle^a$ and the 2D static structure factor $S(\mathbf{q})$ were measured strictly on stationary windows of the 43 homogeneous single-channel polar-flock runs (clustered states are excluded because sub-box variance there measures the clusters themselves):

- **Near-normal scaling at $\alpha = 0.92\text{–}1.0$ ($L = 60, 90$):** After rising over the short correlation length $\xi \approx 3\text{–}4$ sites, the scaled variance plateaus near $1.50\text{–}1.53$, the structure factor flattens at $S(\mathbf{q}) \approx 1.5\text{–}1.8$, and the finite-box corrected exponent stays near normal scaling ($a_{\text{corr}} = 0.52\text{–}0.53$ over $\ell \in [2, L/4]$, and $0.51\text{–}0.52$ for $\ell \ge 5$). This is consistent with discrete $C_6$ symmetry on the hexagonal lattice: a flock locked onto one channel lacks the massless Goldstone mode that drives giant number fluctuations ($a \approx 0.8$) in continuous-symmetry Vicsek flocks.
- **Pre-instability correlation growth as $\alpha \to 0.85$ ($L = 60$):** Approaching the clustering boundary increases the correlation length and low-$q$ structure factor ($S(q_{\min}) = 1.57$ at $\alpha = 1$, $2.09$ at $0.90$, $2.50$ at $0.88$, and $4.64$ at $0.85$ in $L = 60$), lifting the finite-box effective slope over $\ell \in [2, L/4]$ to $a_{\text{corr}} = 0.54\text{–}0.58$ ($0.53\text{–}0.56$ for $\ell \ge 5$).
- **Controls ($\ell \in [2, L/4]$):** Independent $\text{Multinomial}(N, 1/L^2)$ samples (25 draws) give $a_{\text{corr}} = 0.493$; $t = 0$ initial states give $0.498$; a clustered bisector control ($\alpha = 1, L = 240$) gives $0.914$.

![Targeted number-fluctuation scaling and 2D static structure factor S(q) in homogeneous polar flocks](figures/fig3_targeted_gnf.png)

Data: [gnf_results.json](gnf_results.json)

---

## 4. Island Morphology and Density Profiles

Analysis of 267 late-time runs ($L \le 480$, all 15 values of $\alpha$) compares island shapes across morphological groups—compact frozen piles, smaller escaping piles, counter-propagating **antiparallel lanes**, large single **escaping condensates** ("super-piles" in Fig. 4), elongated **transitional comets** ($\alpha = 0.88\text{–}0.90$), and two-channel **bisector clouds**—and tests orthogonal peak cuts against mirrored half-ring radial profiles:

- **Peak-ahead / trailing-wake asymmetry:** Large single escaping condensates and transitional comets reliably place their occupancy peak near a steep leading bow cliff with an extended trailing wake ($80\%$ of large escaping condensates and $79\%$ of transitional comets have forward mass fraction $f_{\text{front}} < 0.5$, with median $f_{\text{front}} = 0.286$ in comets and bisector chevron clouds, compared against $63\%$ / median $0.498$ in the homogeneous-flock baseline). In one representative escaping run ($\alpha = 0.88, L = 480$, seed 12345), $90\%$ of island mass sits inside a compact core of radius $r_{90} = 3.6$ sites while a diffuse wake extends $\sim 35$ sites behind.
- **Orthogonal $\parallel$/$\perp$ cuts vs. mirrored radial profiles:** Averaging over front ($+r$) and back ($-r$) half-rings introduces three systematic artifacts: (i) off-axis density produces nonzero "ghost front" values in $90.8\%$ of empty forward shells in transitional comets, $98.7\%$ in bisector clouds, and $68.6\%$ in antiparallel lanes; (ii) $180^\circ$ half-ring averaging dilutes narrow wakes by $1.7\text{–}2.65\times$ at $r \in [5, 21]$; and (iii) quadrupole elongation ($m = 2$) exceeds dipole ($m = 1$) variance in 4 of 6 clustered regimes, which half-ring averaging collapses.
- **Recommended profile combination:** Use a 1-site centerline (`±0.5`) on compact piles ($r_{90} \approx 2.6$, where a `±1.5` strip lowers peak height to $52\text{–}60\%$ of $n_{\max}$, or $\sim 75\%$ in large single condensates) and a narrow `±1.5` strip average on broad comets and chevron clouds, paired with full radial $n(r)$ plus ring spread bands (IQR, p10–p90, min–max) to expose off-axis lobes.

![2D hexagonal island shapes compared with orthogonal cuts, mirrored radial profiles, and ring spread bands](figures/fig4_island_morphology_profiles.png)

Interactive exploration: [Lattice Occupancy Viewer](https://nacapule.github.io/LGCA/results/lattice-analysis-2026-12-22/lattice-occupancy-viewer.html) · Data: [island_morphology_summary.csv](island_morphology_summary.csv) · [profile_method_comparison.json](profile_method_comparison.json)

---

## Methods

Each hexagonal site $(i, j)$ maps to physical coordinates $x = i + j/2,\; y = -(\sqrt{3}/2)\,j$, matching the channel velocity vectors $\mathbf{c}_k = (\cos k\pi/3, \sin k\pi/3)$ in [docs/PHYSICS.md](../../docs/PHYSICS.md). Because the periodic $L \times L$ axial torus is skewed at $60^\circ$, distances around an island peak are computed via the exact Voronoi (Wigner–Seitz) minimum-image unwrap by testing all nine periodic shifts $(m_1, m_2) \in \{-1, 0, +1\}^2$ and minimizing $r^2 = \Delta i^2 + \Delta i\Delta j + \Delta j^2$. Co-moving axes place $+\parallel$ along the island's momentum direction $\hat{\mathbf{v}}$ (or a local disk around the peak for wrapping states: $r \le \min(10, L/4)$ in the morphology summary, $r \le \min(12, L/4)$ in the profile comparison and viewer) and $\perp$ at $90^\circ$ counterclockwise. All summary tables and figures were produced by the scripts in [build/](build/) from saved lattices not included here.
