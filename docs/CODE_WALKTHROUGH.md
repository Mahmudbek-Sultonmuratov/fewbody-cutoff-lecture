# Code walkthrough

Every function in `src/fewbody/`, in plain language. "Lecture §" says where it is used.
Units everywhere: energies in MeV, lengths in fm, λ in fm⁻².

---

## `constants.py` — numbers and settings

| Name | What it is |
|---|---|
| `HBARC`, `M_N`, `HBAR2_OVER_M` | ħc = 197.327 MeV fm, average nucleon mass, and ħ²/m_N ≈ 41.47 MeV fm². The last one is the only constant the Schrödinger equation needs. |
| `PaperParams` | A *frozen dataclass*: a labelled box of all numbers taken from the paper (B₂, the cutoffs, a₂ ≈ 10 fm, the dimer size, …). "Frozen" means you cannot change a value by accident. The `notes` field says which values are stated in the paper and which we inferred. Lecture §3. |
| `Grid` | Another dataclass: N grid points on (0, R]. `grid.h` is the spacing R/N, `grid.r` the array of points (r = 0 is left out because u(0) = 0 there anyway). Default N = 32 000, R = 80 fm. |
| `B2_fm_inv(B2_MeV)` | Divides an energy by ħc, giving the paper's fm⁻¹ units. Used to check eq. (A3). Lecture §3. |

## `twobody.py` — the core physics

**`gaussian_potential(r, c, lam)`** — In: positions r (one number or an array), strength c, cutoff λ.
Out: c·exp(−λr²). Because NumPy works on whole arrays, one line evaluates all 32 000 grid points (vectorisation). Lecture §1, §4.

**`fwhm(lam)`** — The full width at half maximum of the Gaussian, 2√(ln2/λ): the paper's measure of the
potential's range. Lecture §6.

**`bound_states(V, grid, n_states)`** — In: the potential on the grid, the grid, how many states.
Out: the lowest energies and wave functions u(r). How: replaces u'' by (u₍ᵢ₊₁₎ − 2uᵢ + u₍ᵢ₋₁₎)/h², which turns the
Schrödinger equation into a matrix equation with only three nonzero diagonals. `scipy.linalg.eigh_tridiagonal`
diagonalises it and, with `select="i"`, returns only the lowest few states. The wave functions are normalised
(∫u² dr = 1) and flipped so their peak is positive. Lecture §4.1 does the same steps by hand.

**`gaussian_bound_states(c, lam, grid, n_states)`** — Same, for the Gaussian potential (a thin wrapper).

**`ground_state_energy(c, lam, grid)`** — Just the lowest energy E₀. Used inside the fit.

**`fit_c(lam, B2, grid)`** — *Renormalization.* In: cutoff, wanted binding energy. Out: the strength c.
How: defines f(c) = E₀(c) + B₂, which is zero exactly when the ground state has energy −B₂, and finds the zero
with `scipy.optimize.brentq` in the bracket [−140λ, −90λ]. Then it checks that the second state is unbound
(exactly one bound state) and raises an error otherwise. Lecture §4.2.

**`solve_radial_ode(V, E, r_max, r_eval)`** — Integrates u'' = (V(r) − E)u/(ħ²/m) from r = 0 (u = 0, u' = 1)
out to r_max with `scipy.integrate.solve_ivp` (method DOP853, very tight tolerances). Returns r, u, u'. The
starting slope 1 is arbitrary: it only sets the overall scale. Lecture §4.3.

**`scattering_length_general(V, r_max)`** — At zero energy, outside the potential, u is a straight line
u ∝ (r − a). So from u and u' at r_max: a = r_max − u/u'. Works for any potential function (used for the square well too).

**`scattering_length(c, lam, r_max=15)`** — Same, for the Gaussian. 15 fm is far outside the potential
(exp(−λ·15²) is astronomically small). Lecture §4.3, §6.

**`phase_shift(k, c, lam, r_max=15)`** — At energy E = (ħ²/m)k², outside the potential u ∝ sin(kr + δ). Then
k·u/u' = tan(kr + δ), so δ = atan2(k u, u') − k r_max. δ is only defined up to multiples of π; we fold it into
(−π/2, π/2], which is enough since k cot δ doesn't care. Lecture §4.4.

**`effective_range_fit(c, lam, k_values)`** — Computes δ at 10 small momenta, then fits the straight line
k cot δ = −1/a + (r_e/2)k² with `np.polyfit`. Out: (a, r_e). Lecture §4.4; the medium exercise rebuilds it.

**`kappa(B2)`** — κ = √(B₂/(ħ²/m)): how fast the bound-state tail e^{−κr} decays. 1/κ is the zero-range a₂. Lecture §2.

**`dimer_half_radius(B2)`** / **`dimer_half_radius_paper_formula(B2)`** — The r where the tail drops to ½:
ln2/κ (reduced mass) and ln2/√(2B₂/(ħ²/m)) (the formula written in footnote 6). Lecture §6.

**`cutoff_scan(lams, B2, grid)`** — Loops over cutoffs; for each: fit c, then a₂ (ODE) and r_e (ERE fit), and
the FWHM. Out: a pandas table. Lecture §4.2 (plot) and §5–6.

**`count_bound_states(c, lam, grid)`** — Counts negative energies among the lowest three states. Lecture §4.2, §5.

**`a2_numerical_uncertainty(lam, B2, grid)`** — Computes a₂, then recomputes it (refitting c) on a grid with
twice the points and on a box 1.5× larger. The largest change is the numerical error bar. Lecture §6.

## `benchmarks.py` — a problem with exact answers

**`square_well_potential(r, V0, R0)`** — −V₀ inside r < R₀, 0 outside.

**`square_well_K0R0`, `square_well_n_bound`** — K₀R₀ = R₀√(V₀/(ħ²/m)) measures the well's strength; a new
S-wave bound state appears each time it passes π/2, 3π/2, … We use V₀ = 30 MeV, R₀ = 2 fm → exactly one.

**`square_well_binding_energy(V0, R0)`** — Exact B from matching sin(Kr) inside to e^{−κr} outside:
K cos(KR₀) + κ sin(KR₀) = 0, solved with `brentq`.

**`square_well_scattering_length(V0, R0)`** — Exact a = R₀ − tan(K₀R₀)/K₀.

**`square_well_on_grid(r, h, V0, R0)`** — The well averaged over each grid cell. Point sampling a jump gives
slow (∝ h) convergence; averaging gives the usual h². Lecture §5.

## `paper_data.py` — Table II

**`parse_paren_uncertainty("21.0(20)")`** → (21.0, 2.0). A regular expression splits value and bracket; the
number of decimals in the value says which digits the bracket refers to (1 decimal → ×0.1).

**`build_table2()`** — Reads `data/table2_raw.csv` (the paper's notation), parses every entry, writes
`data/table2_scattering_lengths.csv` with numeric columns.

**`load_table2()`** — Reads the numeric CSV into a pandas DataFrame. The path is found relative to the code file,
so it works on any computer. Lecture §3.

**`zeta_group(zeta1)`** — Rounds ζ₁ so the same physical point can be compared across cutoffs; 6.0/6.1/6.2 count as one.

**`cutoff_consistency(df, "a22")`** — For every ζ₁ group and every pair of cutoffs, z = |x₁ − x₂|/√(σ₁² + σ₂²):
the difference in units of the combined error. Returns all pairs and the fraction with z < 1 and z < 2. Lecture §6.

## `variational.py` — Gaussian basis (stretch exercise)

Basis functions uᵢ(r) = r e^{−αᵢr²}. Every integral reduces to ∫₀^∞ r^{2n} e^{−sr²} dr, which is known
exactly; the module docstring shows the derivation.

**`overlap_matrix`, `kinetic_matrix`, `potential_matrix`** — Sᵢⱼ, Tᵢⱼ, Vᵢⱼ from those formulas (vectorised with
αᵢ + αⱼ as a matrix). Tested against numerical integration to 10⁻¹⁰.

**`variational_ground_state(widths, c, lam)`** — Solves Hx = ESx with `scipy.linalg.eigh(H, S)`. "Generalized"
because the basis functions are not orthogonal (S ≠ identity). The result is always ≥ the exact energy.

**`overlap_condition_number(widths)`** — Ratio of largest to smallest eigenvalue of S. Large → the basis is almost
linearly dependent and round-off errors get amplified.

**`geometric_widths(n)`** — n widths evenly spaced on a log scale between 10⁻³ and 30 fm⁻².

## `plotting.py`

**`setup_style()`** — Big fonts (≥ 14 pt) for the projector, one figure size, light grid.
**`plot_potentials_and_wavefunctions`** — The §1 figure: potentials on the left axis, wave functions on the right.
**`plot_threshold_sketch`** — The §2 schematic of the 4-body thresholds against ζ₁.
**`plot_table2`** — The §6 two-panel figure of Table II with error bars, small sideways offsets per λ, and shaded
threshold regions.

## `tools/check_notebook.py`

Opens `lecture.ipynb` and checks the assignment's formal rules: sections 0–8 with minutes summing to 60, no code
cell over 20 lines, ≥ 5 technique markers, ≥ 3 Predict cells, ≥ 3 asserts, no absolute paths, outputs cleared,
Colab badge. Prints PASS/FAIL for each.

## `tests/`

`pytest -q` runs 22 tests: Table II parsing, square-well benchmark (check 1), renormalization (2), convergence (3),
cutoff independence of a₂ (4), ERE/ODE and shape-independent consistency (5), and the variational basis.
