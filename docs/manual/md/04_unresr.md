# 4. UNRESR

## 4.1 Summary of changes

| Item | Change |
|:--|:--------|
| Self-shielding method | New option `iurm`=1: Laplace method (exponential moments, GOE level statistics, no ladder sampling), Section 4.3. The default `iurm`=0 is the ETOX method of NJOY2016 |
| l=3 and l=4 sequences | Penetrability and phase shift of the ENDF-6 manual [2] (Appendix D; the l=2 formulas were used for l ≥ 2); error for l above 4. Only Fe-58 has l=3 sequences in the libraries scanned; no evaluation with l=4 is known |
| Parameters | Energy-dependent parameters interpolated with the INT law of the evaluation (forced to 2 before; PURR uses it) and with the end interval outside their grid (the previous values were kept); a last energy below EH by the 7-digit precision of the file is accepted (it stopped with "energy dependent data undefined", FENDL-3.2d La-138) |
| Energy grid | Densified as in PURR (fixed grid of 78 energies where the spacing of the evaluation exceeds a factor 1.26) up to 5 MeV; it stopped at 1 MeV (unresolved ranges above 1 MeV kept only the energies of the evaluation: FENDL-3.2d Fe-58 2 energies, PURR 13) |
| File 3 backgrounds | The fission background was set to zero when MF3/MT19 is absent (MT19 shares the fission slot with MT18): FENDL-3.2d 3 and ENDF/B-VIII.1 18 evaluations (Th, Pa, U, Np, Pu, Am) |
| Checks | Error for degrees of freedom above 4 and for more than 150 energies |
| Messages | Values unchanged: σ~0~ plus the effective background ≤ 0; 1−y~j~ or 1−y~k~ ≤ 0.001; overlapping resonances, (⟨Γ⟩+Δ)/D > 0.3 for a sequence with at least 5 % of the largest strength g~J~⟨Γ~n~⟩/D (the ETOX method assumes isolated resonances and is not reliable there at small σ~0~); parameters outside their grid; negative or NaN values |
| Input | Card 2 is read as one line closed with a slash, so that the values after `matd` are optional also on cards without a slash (also in PURR) |

## 4.2 Input

```
card 2   matd ntemp nsigz iprint ►iurm
```

- `iurm` — method for the self-shielded (Bondarenko) cross sections of MF2/MT152. 0: ETOX (NJOY2016, default). 1: Laplace method (Section 4.3). 2, 3, 4: reserved for the Laplace method with 2, 3, 4 probability bands (not yet implemented; error).

The output keeps the NJOY2016 layout of MT152: total, elastic, fission, capture and current-weighted total for each σ~0~ and energy of the unresolved grid.

## 4.3 Laplace method (`iurm`=1)

**Quantities.** For each energy, temperature and background σ~0~, MT152 holds

$$\sigma_x(\sigma_0)=\frac{\langle \sigma_x/(\sigma_t+\sigma_0)\rangle}{\langle 1/(\sigma_t+\sigma_0)\rangle},\qquad \sigma_{t,c}(\sigma_0)=\frac{\langle \sigma_t/(\sigma_t+\sigma_0)^2\rangle}{\langle 1/(\sigma_t+\sigma_0)^2\rangle}, \qquad (4.1)$$

where ⟨ ⟩ is the average over the statistical ensemble of resonance ladders defined by the evaluated average parameters: single-level Breit–Wigner (SLBW) profiles, Doppler broadened with ψ and χ, Porter–Thomas widths and the level positions of each (l,J) sequence. ETOX approximates these averages for isolated resonances, and PURR samples ladders. The Laplace method computes them without sampling.

**Laplace representation.** With $1/(\sigma+\sigma_0)=\int_0^\infty e^{-(\sigma+\sigma_0)t}\,dt$,

$$\Big\langle \frac{1}{\sigma_t+\sigma_0}\Big\rangle=\int_0^\infty e^{-\sigma_0 t}\,T(t)\,dt,\qquad \Big\langle \frac{\sigma_x}{\sigma_t+\sigma_0}\Big\rangle=\int_0^\infty e^{-\sigma_0 t}\,P_x(t)\,dt, \qquad (4.2)$$

with the exponential moments $T(t)=\langle e^{-t\sigma_t}\rangle$ and $P_x(t)=\langle \sigma_x e^{-t\sigma_t}\rangle$; the current-weighted averages are the same integrals with an extra factor t. The (l,J) sequences are statistically independent, so ln T and P~x~/T are sums of background terms and of one term per sequence.

**One sequence.** For one resonance at distance x from the energy, with its widths averaged over the Porter–Thomas distributions, let $a(x,t)=\langle 1-e^{-t\sigma_r(x)}\rangle$. For uncorrelated (Poisson) level positions, $\ln T_s=-\rho\int a\,dx$ ($\rho=1/D$). The levels of a sequence, however, repel each other (GOE statistics), and the Poisson form fails at large t, where clusters of levels with overlapping SLBW interference minima dominate. The GOE level positions form a Pfaffian point process, for which the generating functional is exact [4, 5]:

$$T_s(t)=\sqrt{\det\big(I-K\,a\big)},\qquad K=\rho\begin{pmatrix}S(r)&S'(r)\\ J(r)&S(r)\end{pmatrix}, \qquad (4.3)$$

$$S(r)=\frac{\sin\pi r}{\pi r},\qquad J(r)=\mathrm{sgn}(r)\Big(\frac{\mathrm{Si}(\pi r)}{\pi}-\frac12\Big), \qquad (4.4)$$

with r = (x − y)/D. The partial moments use the Palm factor of the level at x, $\tfrac12[(I-Ka)^{-1}K]_{xx}/\rho$ (both components). The Fredholm determinant is evaluated with a Nyström discretization [6]: the levels within ±6 D are lumped into bins of D/10 (a 242×242 matrix); outside this window, the Poisson form is used. The second- and third-order terms of the cluster expansion of ln det are the two- and three-level GOE correlations; they were tried first and diverge at large t, which the determinant resums.

**Numerical parameters.** Porter–Thomas averages: Gauss–Legendre in ln Γ on two panels, 24 nodes for the neutron width and 24 for the fission or the competitive width, 16 for each when both are present. The competitive width is part of the total width Γ (profiles ψ and χ, ratios Γ~n~/Γ, Γ~γ~/Γ, Γ~f~/Γ) and fluctuates with its AMUX degrees of freedom; it is not used when AMUX = 0, as in PURR (ETOX keeps it fixed in that case). The competitive cross section is not computed from the parameters and is not added: by the ENDF-6 convention [2] the competitive reaction is given in File 3, so the total of a resonance is its elastic + fission + capture cross section. Each reaction takes its own File 3 background (LSSF = 0). With LSSF = 1, File 3 is the entire dilute cross section and MT152 gives the self-shielding factors with respect to it; the File 3 cross section of the other reactions (total − elastic − fission − capture, e.g. inelastic) is a background of the total, as in PURR (ETOX takes no background with LSSF = 1). Profiles: 800 energies on a sinh grid that resolves the narrowest line (0.2 min(Γ, Δ)) and reaches 400 times the largest width or 8 D. The t grid is geometric, 6 points per octave, from 10^−6^/⟨σ~t~⟩ to 200/(σ~0,min~ + 0.2 σ~pot~), so that $e^{-2t\sigma}=(e^{-t\sigma})^2$ gives the exponentials of each octave from the previous one without loss of digits. The determinant is computed every 8 points of the t grid and, in addition, at all the points of the intervals where the cubic through the four nearest of those points departs from the straight line by more than 0.01 (ln det or a Palm factor); it is cubic in ln t in between (factors within 0.05 % of the determinant at every point, U-238, Nd-143, Fe-58). Against a tight reference (48 Porter–Thomas nodes, 30 bins per D, ±8 D, 3200 energies), the factors agree within 0.2 % where no cut (below) is needed.

**SLBW totals below zero.** The SLBW sum of interference terms is not bounded from below: rare configurations give σ~t~ < 0 (ENDF/B-VIII.1 Nd-143 at 9.5 keV: 1 % of the energies; U-238 at 23 keV: 0.03 %). The exact transform (4.2) then grows at large t and diverges. Where this happens within the range needed for a σ~0~, the integral is cut at the first minimum of the integrand $e^{-\sigma_0 t}T(t)$ (after it has fallen below half its maximum): the bulk of the distribution is kept and the negative tail is left out, the Laplace equivalent of a floor. Where the negative totals are present but do not dominate the integral of a σ~0~, they remain in the averages without a floor, unlike PURR with `smin` (Chapter 13). Without the distribution of σ~t~ (the inverse transform, which would cost as much as sampling) they cannot be floored; they are only reported. Two messages are given per temperature: the energies where totals below zero are present ("not floored") and the points (energy, σ~0~) where the integral is cut ("t cut"). The multilevel (MLBW) form is not used: the evaluated unresolved parameters are SLBW parameters, and the MLBW cross sections computed from them do not conserve the evaluated averages (ENDF/B-VIII.1 Nd-143: −2 % in the infinitely-dilute total).

## 4.4 Verification

The infinitely-dilute values equal the exact SLBW averages (Porter–Thomas integrals computed separately) within 3×10^−4^. Table 4.1 compares the self-shielding factors with a Monte Carlo ladder calculation of the same SLBW model (200 ladders of all the sequences, Wigner spacings, Porter–Thomas widths, no floor), at 17 energies of seven ENDF/B-VIII.1 materials and 293.6 and 1200 K. PURR is run with 64 ladders, 20 bins and `smin` = 0.02.

| σ~0~ (b) | ETOX | Laplace | PURR (`smin`=0.02) |
|:--|--:|--:|--:|
| 10 | 3.4 | 0.25 | 0.33 |
| 1 | 6.9 | 0.82 | 1.06 |
| 0.1 | 8.2 | 1.9 | 1.7 |

Table 4.1. Mean absolute deviation (%) of the self-shielding factors (total, elastic, fission, capture; largest of the four) from the Monte Carlo reference: U-235, U-238, Pu-239, Ta-181, La-139, Nd-143 and Tc-98.

- U-235, Ta-181, Tc-98: Laplace within 0.7 % of the Monte Carlo at all σ~0~ (U-235 within 0.25 %); ETOX up to 9 % (U-235) and −16 % (Ta-181).
- Pu-239: the fission of a single Monte Carlo run scatters by ±3 % (one-degree-of-freedom fission widths); against the mean of 20 runs the fission factors of the Laplace method agree within 0.2 % and those of PURR within 0.03 %, ETOX differs by up to −3.4 %.
- U-238 at σ~0~ ≥ 1 b, La-139 at σ~0~ ≥ 1 b: within 0.6 %.
- Where SLBW totals below zero matter (Nd-143 at σ~0~ ≤ 1 b, La-139 and U-238 at 0.1 b), the Monte Carlo without a floor is not a reference, and the Laplace method and PURR differ through the floor. The current-weighted total, weighted with t, is the most sensitive quantity there.

The Laplace method takes 1–3 s per energy and temperature in a single process (FENDL-3.2d U-238 1.8 s, ENDF/B-VIII.1 Nd-143 2.2 s), two to four times more than PURR with 100 ladders. Test 90 (Fe-58, ENDF/B-VIII.0) runs ETOX and the Laplace method.
