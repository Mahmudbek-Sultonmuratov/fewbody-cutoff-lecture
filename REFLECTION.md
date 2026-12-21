# Reflection

> **DRAFT — to be rewritten in my own words before submission.**

**What reproduced.** The 2-body part of the paper reproduces cleanly. Renormalizing the Gaussian strength to
B₂ = 0.5 MeV gives a running coupling c(λ) that grows almost linearly with the cutoff (c/λ changes by about 3 % while
λ changes by a factor of 5), with exactly one bound state for every cutoff, as the paper requires. The scattering
length is cutoff-independent at the per-cent level: a₂ drifts by 1.4 % across the paper's window 4–10 fm⁻² and
approaches the zero-range value 1/κ as λ grows. Our a₂ (9.3–9.5 fm) agrees with the paper's "≈ 10 fm" within the
10 % criterion I set in advance. Two independent methods (zero-energy ODE and effective-range fit) agree to eight
digits, the square-well benchmark is reproduced to 3×10⁻⁶, and the shape-independent relation holds to 5×10⁻⁴.
Re-analysing Table II, most pairs of cutoffs agree within 2σ (83 % for a₂₂, 94 % for a₃₁), and the large changes
of a₂₂ and a₃₁ sit at fixed ζ₁ for all cutoffs, consistent with the paper's interpretation as threshold effects.

**What did not reproduce, or was ambiguous.** (1) The paper's a₂ ≈ 10 fm is only a rounded value; we get 5–7 %
less. (2) The dimer size of 4.4 fm in footnote 6 matches the footnote's formula e^{−√(2mB₂)r} = 1/2, but the
reduced-mass tail e^{−√(mB₂)r/ħ} gives 6.3 fm; the footnote's formula appears to use √(2mB₂). (3) The ratio
r_dim/r_int ≈ 50 (p. 3) could not be reproduced: with the FWHM as the range we get 5–12. The paper does not define
r_int precisely. (4) In Table II a few cutoff pairs differ by more than 2σ, notably a₂₂ at ζ₁ = 9, where the error
bars are very small and a weak λ trend is visible. (5) The universal ratio a₂₂/a₂ ≈ 0.6 quoted on p. 9 is
approached only at the upper end of the window 2 ≲ ζ₁ ≲ 6.

**Numerical lesson.** The first grid (8 000 points) looked converged for B₂, but a₂ still moved by 0.15 % when the
grid was doubled: a shallow bound state is a small difference of large numbers, so discretisation errors are
amplified. A convergence study on the *observable*, not just on the energy, caught this, and the grid was refined to
32 000 points. Similarly, the discontinuous square well needed a cell-averaged potential to converge properly.

**What I would change next time.** Compute the 3-body problem myself with correlated Gaussians, to show the Thomas
collapse and the role of the 3-body force numerically rather than in words. Try other regulator shapes (exponential,
Yukawa) to separate cutoff dependence from scheme dependence. Replace the even-tempered Gaussian basis with
optimised widths (stochastic variational method or a genetic algorithm as in the paper) and compare their cost and
conditioning.
