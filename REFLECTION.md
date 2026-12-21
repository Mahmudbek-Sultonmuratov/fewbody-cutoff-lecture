# Reflection

**What reproduced.** The 2-body part of the paper reproduced well. When I renormalize the Gaussian strength so that
the dimer binding energy stays at B₂ = 0.5 MeV, the coupling c(λ) grows almost linearly with the cutoff: c/λ changes
by only about 3 % while λ changes by a factor of five. There is exactly one bound state for every cutoff, as the paper
requires. The scattering length is cutoff-independent at the per-cent level. It drifts by 1.4 % across the paper's
window of 4–10 fm⁻² and slowly approaches the zero-range value 1/κ as λ grows. My a₂ of 9.3–9.5 fm agrees with the
paper's "a₂ ≈ 10 fm" within the 10 % criterion I set before computing. I trust these numbers because independent
checks agree. The zero-energy ODE and the effective-range fit give the same a₂ to eight digits. The finite square well
is reproduced to 3×10⁻⁶ of the exact answer. The shape-independent relation holds to 5×10⁻⁴. For the 4-body results,
which I could not recompute, re-analysing Table II showed that most pairs of cutoffs agree within 2σ (83 % for a₂₂ and
94 % for a₃₁). The large jumps in a₂₂ and a₃₁ sit at the same ζ₁ for every cutoff, which supports the paper's reading
of them as threshold effects rather than cutoff effects.

**What did not reproduce, or was ambiguous.** First, the paper's a₂ ≈ 10 fm is a rounded value, and my result is
5–7 % lower. Second, the dimer size of 4.4 fm in footnote 6 matches the footnote's own formula, e^{−√(2mB₂)r} = 1/2.
With the reduced mass of the relative motion I get 6.3 fm instead, so the footnote's formula appears to use √(2mB₂)
where √(mB₂) would be expected. Third, I could not reproduce the ratio r_dim/r_int ≈ 50 from p. 3. Using the FWHM of
the Gaussian as the range I get 5–12, but the paper does not say exactly how it defines r_int. Fourth, a few entries
of Table II differ between cutoffs by more than 2σ, most clearly a₂₂ at ζ₁ = 9, where the error bars are very small
and a weak trend with λ is visible. Finally, the ratio a₂₂/a₂ ≈ 0.6 quoted on p. 9 is reached only at the upper end
of the stated window.

**What I learned about numerics.** My first grid of 8 000 points looked converged for the binding energy, but a₂
still changed by 0.15 % when I doubled the grid. A shallow bound state is a small difference between two large
numbers (a potential about 1000 MeV deep and a binding energy of 0.5 MeV), so small discretisation errors are
amplified. Checking convergence of the observable itself, not only of the energy, caught this, and I refined the grid
to 32 000 points. The square-well benchmark taught a similar lesson: a potential with a jump converges slowly unless
it is averaged over each grid cell.

**What I would change next time.** I would compute the 3-body problem myself with correlated Gaussians, to show the
Thomas collapse and the need for a 3-body force numerically instead of only in words. I would also try other
regulator shapes (exponential, Yukawa) to separate cutoff dependence from scheme dependence. Finally, I would optimise
the widths of the Gaussian basis, with a stochastic or genetic algorithm as in the paper, and compare cost, accuracy
and conditioning with the even-tempered basis.
