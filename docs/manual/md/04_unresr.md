# 4. UNRESR

## 4.1 Summary of changes

| Item | Change |
|:--|:--------|
| Self-shielding method | New option `iurm`=1: Laplace method (exponential moments, GOE level statistics, no ladder sampling), Section 4.3. The default `iurm`=0 is the ETOX method of NJOY2016 |
| Probability tables | New entries `nbnd` (2–6 bands, `iurm`=1 only) and `itab`: Laplace method plus probability tables in MF2/MT153 (format of PURR, heating of each band from the partial KERMA factors), by rational Gauss quadrature of the moments; one band more for the floor where it carries more than 1 % of the distribution (as the first bin of PURR); fit to internal σ~0~ points relative to σ~t,∞~ (`itab`=1, default) or to the σ~0~ of card 4 (`itab`=0), Section 4.6 |
| Floor of the total (`smin`) | New entry `smin` for `iurm`=1 (default 0.02), as in PURR: the part of the distribution of σ~t~ below the floor is put at the floor and the elastic of each total is kept at 10^−6^ b or more (the LANL rule of PURR); it replaces the cut of the t integral (kept for `smin`=0), Section 4.3 |
| Sequences with l=3 to l=5 | Penetrability and phase shift of the ENDF-6 manual [2] (Appendix D; the l=2 formulas were used for l ≥ 2); error for l above 5; the routines are those of RECONR (Chapter 2). Only Fe-58 has l=3 sequences in the libraries scanned; no evaluation with l=4 is known |
| Parameters | Energy-dependent parameters interpolated with the INT law of the evaluation (forced to 2 before; PURR uses it) and with the end interval outside their grid (the previous values were kept); a last energy below EH by the 7-digit precision of the file is accepted (it stopped with "energy dependent data undefined", FENDL-3.2d La-138) |
| Energy grid | Densified as in PURR (fixed grid of 78 energies where the spacing of the evaluation exceeds a factor 1.26) up to 5 MeV; it stopped at 1 MeV (unresolved ranges above 1 MeV kept only the energies of the evaluation: FENDL-3.2d Fe-58 2 energies, PURR 13) |
| File 3 backgrounds | The fission background was set to zero when MF3/MT19 is absent (MT19 shares the fission slot with MT18): FENDL-3.2d 3 and ENDF/B-VIII.1 18 evaluations (Th, Pa, U, Np, Pu, Am) |
| File 3 backgrounds, LSSF = 1 | Both methods, as in PURR: elastic, fission and capture take no background (File 3 is the entire dilute cross section); the other reactions of File 3 (e.g. inelastic) are a background of the total. In NJOY2016 ETOX skipped File 3 with LSSF = 1 and left these reactions out of the total, which it keeps with LSSF = 0 (ENDF/B-VIII.1 U-238 at 150 keV: infinitely-dilute total in MT152 10.60 b instead of 11.42 b) |
| Total | Sum of the reactions, LSSF = 0 and 1: every other reaction of File 3 is added with its own interpolation law, as in RECONR and PURR. It was MF3/MT1 of the evaluation, which is not always the sum of its reactions (ENDF/B-VIII.1 Pu-240 at 30–40 keV: 0.4 b above). Messages as in PURR (Chapter 13) |
| Competitive width that opens from zero | Zero up to the threshold of the first inelastic level and linear from there to the first value of the table (Chapter 2) |
| Temperatures of card 3 | Searched on the PENDF tape, in its order, within 1 K + T/10^4^; the run stops when one is not there (the materials were taken one after the other and labelled with the requested temperatures) |
| Checks | Error for degrees of freedom above 4 and for more than 300 energies |
| Messages | Values unchanged: σ~0~ plus the effective background ≤ 0; 1−y~j~ or 1−y~k~ ≤ 0.001; overlapping resonances, (⟨Γ⟩+Δ)/D > 0.3 for a sequence with at least 5 % of the largest strength g~J~⟨Γ~n~⟩/D (the ETOX method assumes isolated resonances and is not reliable there at small σ~0~); parameters outside their grid; negative or NaN values |
| Input | Card 2 is read as one line closed with a slash, so that the values after `matd` are optional also on cards without a slash (also in PURR) |

## 4.2 Input

```
card 2   matd ntemp nsigz iprint ►iurm ►smin ►nbnd ►itab
```

- `iurm` — method for the self-shielded (Bondarenko) cross sections of MF2/MT152. 0: ETOX (NJOY2016, default). 1: Laplace method (Section 4.3).
- `smin` — floor of the total cross section, `iurm`=1 only (default 0.02), with the definition of PURR (Chapter 13): `smin` > 0 is a fraction of min(σ~t,∞~, σ~pot~), at most 0.1 (larger values are reset to 0.1); `smin` < 0 is |`smin`| barns, reduced at each energy to min(σ~t,∞~, σ~pot~)/10 if larger; `smin` = 0: no floor (the t integral is cut, Section 4.3). σ~t,∞~ is the mean of the total of the model (t = 0). The elastic of each total is kept at 10^−6^ b or more, as in PURR: the floor is raised to the total where the mean elastic falls to 10^−6^ b (Section 4.3).
- `nbnd` — probability tables in MF2/MT153, `iurm`=1 only (default 0). 0: no tables. 2–6: number of bands; one band more (at most 7) for a material where the part of the distribution at the floor exceeds 1 % at some energy (Section 4.6). 1, negative values, values above 6, and `nbnd` ≥ 2 with `iurm`=0 stop with an error.
- `itab` — σ~0~ points of the fit of the tables (default 1). 0: the σ~0~ of card 4 (the table reproduces MT152 there). 1: internal points relative to σ~t,∞~ (1/50, 1/15, 1/5, 1/2, 1, 2, 5 and 10 times σ~t,∞~, and max(10^4^, 20 σ~t,∞~)), and 0.1 b as an extra point where σ~t,∞~/50 is above 0.13 b and the table has 5 bands or more, not written in MT152, with priority for the σ~0~ of card 4 inside the range: tables good for Monte Carlo codes whatever the σ~0~ of card 4.

A dense grid of σ~0~ is recommended, with at least 3–4 values in [σ~t,∞~/50, 10 σ~t,∞~] (typically near σ~t,∞~ and a few between) and 10^10^ for the infinite dilution; a message gives the energies with no σ~0~ of card 4 in that range ("add sigma0"). No more than 10 σ~0~ values are recommended (the limit of many application codes); at most 30 with probability tables.

The output keeps the NJOY2016 layout of MT152 (and, with `nbnd` ≥ 2, writes MT153 as PURR): total, elastic, fission, capture and current-weighted total for each σ~0~ and energy of the unresolved grid.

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

**Numerical parameters.** Porter–Thomas averages: Gauss–Legendre in ln Γ on two panels, 24 nodes for the neutron width and 24 for the fission or the competitive width, 16 for each when both are present. The competitive width is part of the total width Γ (profiles ψ and χ, ratios Γ~n~/Γ, Γ~γ~/Γ, Γ~f~/Γ) and fluctuates with its AMUX degrees of freedom; it is not used when AMUX = 0, as in PURR (ETOX keeps it fixed in that case). The competitive cross section is not computed from the parameters and is not added: by the ENDF-6 convention [2] the competitive reaction is given in File 3, so the total of a resonance is its elastic + fission + capture cross section. Each reaction takes its own File 3 background (LSSF = 0). With LSSF = 1, File 3 is the entire dilute cross section and MT152 gives the self-shielding factors with respect to it; the File 3 cross section of the other reactions (total − elastic − fission − capture, e.g. inelastic) is a background of the total, as in PURR (for both methods; ETOX took no background with LSSF = 1 in NJOY2016). As in PURR, it is a background only where a competitive reaction is open (a File 3 reaction other than 1, 2, 3, 18, 19, 102 with threshold below the top of the unresolved range, from the first energy where the other reactions are positive); elsewhere a total above its components is an evaluation issue, set to their sum as in the PENDF tape (RECONR reconstructs the total) and reported. Profiles: 800 energies on a sinh grid that resolves the narrowest line (0.2 min(Γ, Δ)) and reaches 400 times the largest width or 8 D. The t grid is geometric, 6 points per octave, from 10^−6^/⟨σ~t~⟩ to 200/(σ~0,min~ + 0.2 σ~pot~), so that $e^{-2t\sigma}=(e^{-t\sigma})^2$ gives the exponentials of each octave from the previous one without loss of digits. The determinant is computed every 8 points of the t grid and, in addition, at all the points of the intervals where the cubic through the four nearest of those points departs from the straight line by more than 0.01 (ln det or a Palm factor); it is cubic in ln t in between (factors within 0.05 % of the determinant at every point, U-238, Nd-143, Fe-58). Against a tight reference (48 Porter–Thomas nodes, 30 bins per D, ±8 D, 3200 energies), the factors agree within 0.2 % where no cut (below) is needed.

**SLBW totals below zero.** The SLBW sum of interference terms is not bounded from below: rare configurations give σ~t~ < 0 (ENDF/B-VIII.1 Nd-143 at 9.5 keV: 1 % of the energies; Nd-144 at 12 keV: 17 %; U-238 at 23 keV: 0.03 %). The exact transform (4.2) then grows at large t, the integrals diverge for small σ~0~, and the transform computed there is dominated by the extreme interference minima and is no longer accurate. PURR avoids the problem with a floor of the sampled total (`smin`). The Laplace method applies the same floor (`smin`, default 0.02) from the saddle point of the transform. The tilted mean $m(t)=-d\ln T/dt$ is the mean of σ~t~ under the weight $e^{-t\sigma_t}$; it decreases with t, and the energies with σ~t~ below the floor s are those whose saddle point lies beyond t~s~, $m(t_s)=s$. The transform is used only up to t~s~; beyond it, the distribution tilted at t~s~ is taken as a Gaussian of mean s and variance $V=-dm/dt$ at t~s~. With $a=t_s-t$,

$$L(t)=\langle e^{-t\sigma_t};\sigma_t<s\rangle=T(t_s)\,e^{as+a^2V/2}\,\Phi(-a\sqrt V), \qquad (4.5)$$

$$T_s(t)=\langle e^{-t\sigma_t};\sigma_t\ge s\rangle=T(t)-L(t),\qquad t<t_s, \qquad (4.6)$$

$$T_s(t)=T(t_s)\,e^{as+a^2V/2}\,\Phi(a\sqrt V),\qquad t\ge t_s, \qquad (4.7)$$

where Φ is the normal distribution function. The averages (4.1) of the floored total are then the integrals (4.2) with T~s~ in place of T, which decays at least as $e^{-st}$ (no cut is needed), plus the part below the floor, $L(0)/(s+\sigma_0)$, at σ~t~ = s. The partial cross sections are taken as linear in σ~t~ around s (slopes $dP_x/dm$ at t~s~), so that their conditional means above and below the floor follow from the mean shifts of the truncated Gaussian; the elastic takes s − σ~t~, as in PURR. As in PURR, the floor also changes the infinitely-dilute values where totals below zero are present (Fe-58 at 350 keV: total +1.3 %). The floor costs no computing time. Messages per temperature give the energies where totals below zero are present ("floor smin") and the energies where the floor acts.

The floor is not below the non-elastic part of the total (fission, capture and other reactions of File 3): PURR keeps the elastic of each sample at 10^−6^ b or more (the LANL rule) before applying the floor, so that its totals do not fall below that part. In the Laplace method, the conditional mean of the elastic at a given total, $\langle\sigma_{el}\,|\,\sigma_t=m(t)\rangle$, is followed along the saddle points; where it falls to 10^−6^ b before the total reaches s, the floor is raised to that total b* (message "floor at zero elastic, as purr"), and the part of the distribution below it is put at max(b*, ⟨σ~non-el~⟩ + 10^−6^ b), where ⟨σ~non-el~⟩ is its mean non-elastic cross section. The partial cross sections of the part at the floor are not negative. Open competitive reactions (e.g. ENDF/B-VIII.1 U-238 above 65 keV, Pu-239 above 8.9 keV, Fe-58 above 0.85 MeV) give such a floor above the `smin` value; otherwise the elastic of the lowest totals would be negative. A Monte Carlo ladder calculation with the exact SLBW profiles (Faddeeva function) confirms the Laplace floor for a constant floor; the remaining differences with PURR at small σ~0~ come from the LANL rule applied to each sample, and with MLBW profiles both conventions agree within 2–5 % at σ~0~ ≤ 10 b.

**Integration in t.** The integrals (4.2) are evaluated with the trapezoidal rule of the integrands times t on the uniform ln t grid: the rule in t on the geometric grid left relative errors ~10⁻³ in the moments, which cancel in the Bondarenko ratios (4.1) but not in the probability tables.

With `smin` = 0 there is no floor: where the totals below zero dominate the integral of a σ~0~, it is cut at the first minimum of the integrand $e^{-\sigma_0 t}T(t)$ (after it has fallen below half its maximum), and where they are present but do not dominate, they remain in the averages. Messages give the energies where totals below zero are present ("not floored") and the points (energy, σ~0~) where the integral is cut ("t cut").

The multilevel (MLBW) form is not used: the evaluated unresolved parameters are SLBW parameters, and the MLBW cross sections computed from them do not conserve the evaluated averages (ENDF/B-VIII.1 Nd-143: −2 % in the infinitely-dilute total).

## 4.4 Verification

The infinitely-dilute values equal the exact SLBW averages (Porter–Thomas integrals computed separately) within 3×10^−4^. Table 4.1 compares the self-shielding factors with a Monte Carlo ladder calculation of the same SLBW model (200 ladders of all the sequences, Wigner spacings, Porter–Thomas widths, no floor), at 17 energies of seven ENDF/B-VIII.1 materials and 293.6 and 1200 K. PURR is run with 64 ladders, 20 bins and `smin` = 0.02.

| σ~0~ (b) | ETOX | Laplace | PURR (`smin`=0.02) |
|:--|--:|--:|--:|
| 10 | 3.4 | 0.25 | 0.33 |
| 1 | 6.9 | 0.82 | 1.06 |
| 0.1 | 8.2 | 1.9 | 1.7 |

Table 4.1. Mean absolute deviation (%) of the self-shielding factors (total, elastic, fission, capture; largest of the four) from the Monte Carlo reference: U-235, U-238, Pu-239, Ta-181, La-139, Nd-143 and Tc-98; Laplace method without floor (`smin`=0, cut).

- U-235, Ta-181, Tc-98: Laplace within 0.7 % of the Monte Carlo at all σ~0~ (U-235 within 0.25 %); ETOX up to 9 % (U-235) and −16 % (Ta-181).
- Pu-239: the fission of a single Monte Carlo run scatters by ±3 % (one-degree-of-freedom fission widths); against the mean of 20 runs the fission factors of the Laplace method agree within 0.2 % and those of PURR within 0.03 %, ETOX differs by up to −3.4 %.
- U-238 at σ~0~ ≥ 1 b, La-139 at σ~0~ ≥ 1 b: within 0.6 %.
- Where SLBW totals below zero matter (Nd-143 at σ~0~ ≤ 1 b, La-139 and U-238 at 0.1 b), the Monte Carlo without a floor is not a reference, and the Laplace method and PURR differ through the floor. The current-weighted total, weighted with t, is the most sensitive quantity there.

Table 4.2 compares the floor with a Monte Carlo ladder calculation in which the same floor is applied to the sampled totals (0.02 min(σ~t,∞~, σ~pot~), the elastic takes the difference), at energies where totals below zero matter.

| Material, energy | σ~t~ < 0 (%) | σ~0~ (b) | MC with floor | Laplace, floor | Laplace, cut (`smin`=0) |
|:--|--:|--:|:--|:--|:--|
| Nd-143, 9.5 keV | 1.1 | 1 | 0.312 / 0.461 | 0.311 / 0.463 | 0.305 / 0.464 |
| | | 0.1 | 0.206 / 0.377 | 0.202 / 0.379 | 0.283 / 0.444 |
| Nd-144, 12 keV | 17 | 1 | 0.109 / 0.389 | 0.117 / 0.414 | 0.175 / 0.518 |
| | | 0.1 | 0.036 / 0.313 | 0.040 / 0.327 | −0.232 / 0.325 |
| Sm-150, 3 keV | 4.9 | 1 | 0.144 / 0.250 | 0.144 / 0.255 | 0.169 / 0.282 |
| | | 0.1 | 0.069 / 0.207 | 0.068 / 0.213 | 0.171 / 0.281 |
| La-139, 50 keV | 0.04 | 0.1 | 0.734 / 0.714 | 0.737 / 0.718 | 0.743 / 0.721 |
| Fe-58, 350 keV | 4.7 | 1 | 0.622 / 0.627 | 0.606 / 0.626 | 0.566 / 0.637 |
| | | 0.1 | 0.332 / 0.509 | 0.317 / 0.519 | 0.575 / 0.629 |

Table 4.2. Self-shielding factors of the total / capture, ENDF/B-VIII.1 (Fe-58 ENDF/B-VIII.0), 293.6 K, floor 0.02 min(σ~t,∞~, σ~pot~): Monte Carlo (200 ladders, Wigner spacings) and the Laplace method with the floor and with the cut.

The floor reproduces the Monte Carlo with floor within 1–3 % at σ~0~ ≥ 0.1 b where the cut was off by 10–60 %, except for Nd-144 (17 % of totals below zero), within 10 %. Against PURR (64 ladders, 20 bins, `smin`=0.02) over the unresolved grid, the median differences of the factors of the total / capture at σ~0~ = 1 b are Nd-143 −1.0 / +0.1 %, Nd-144 +3.0 / +7.5 %, Sm-150 −4.0 / +3.1 % and Fe-58 −0.8 / −0.1 %; at 0.1 b, where few sampled points carry the average, PURR itself departs from the Monte Carlo with floor by up to 20 % (Sm-150 at 3 keV).

The Laplace method takes 1–3 s per energy and temperature in a single process (FENDL-3.2d U-238 1.8 s, ENDF/B-VIII.1 Nd-143 2.2 s), two to four times more than PURR with 100 ladders. Test 90 (Fe-58, ENDF/B-VIII.0) runs ETOX and the Laplace method.

## 4.5 Differences between ETOX and the Laplace method

ETOX (`iurm`=0) is the method of NJOY2016, with the fixes common to both methods (Table 4.3, "both"). Both methods follow PURR in the use of the File 3 data, so that the factors of UNRESR and PURR can be compared and used for the same PENDF tape.

| Item | ETOX (`iurm`=0) | Laplace method (`iurm`=1) |
|:--|:--|:--|
| Averages | Approximate, for isolated resonances; message where (⟨Γ⟩+Δ)/D > 0.3 | Ensemble averages of the SLBW model, exact up to quadrature; overlapping resonances included |
| Level positions | No correlation between levels | GOE level statistics in each (l,J) sequence (Fredholm determinant) |
| Competitive width, AMUX = 0 | Fixed width, part of the total width | Not used, as in PURR |
| Competitive width, AMUX > 0 | Porter–Thomas with AMUX degrees of freedom | The same |
| Competitive cross section | As NJOY2016 | Not computed from the parameters, not added (given in File 3) |
| File 3 backgrounds, LSSF = 0 | Each reaction its own File 3 background (both) | The same |
| File 3 backgrounds, LSSF = 1 | As in PURR (fixed: no background at all in NJOY2016) | The same |
| File 3 total against its components, LSSF = 1 | Checked as in PURR | The same |
| SLBW totals below zero | Not concerned (no distribution of σ~t~) | Floor `smin` (default 0.02), as in PURR; `smin`=0: cut of the t integral |
| Energy grid, parameters, MT19, l ≤ 4 | Fixes of Table 4.3 (both) | The same |
| Cost | Fraction of a second per energy | 1–5 s per energy and temperature |

Table 4.3. Differences between ETOX and the Laplace method in NJOY2016-IAEA/NDS. "Both": fixes common to the two methods (energy grid densified up to 5 MeV, parameters interpolated with the INT law of the evaluation, last energy below EH accepted, fission background kept without MT19, l = 3 and 4).

With LSSF = 1, both methods take the File 3 backgrounds as PURR: in NJOY2016 ETOX took none, so that with an open competitive reaction (for example inelastic scattering above its threshold within the unresolved range) its total left out the other reactions of the nuclide, which it includes with LSSF = 0; this inconsistency is fixed. ETOX and the Laplace method now use the File 3 data in the same way; the remaining differences are those of the averaging itself (Table 4.3).

## 4.6 Probability tables (`nbnd`=2–6)

With `nbnd`=n (2 to 6, `iurm`=1), UNRESR also writes MF2/MT153 with tables of n bands, in the format of PURR (Chapter 13): for each energy, the probability, total, elastic, fission, capture and heating of each band; with LSSF = 1, the cross sections are factors (ratios to the dilute values of the table) and the heating is a factor of MT301/σ~t,∞~. The competition flags IINEL and IABSO are set as in PURR. The tables are built after all the energies of a temperature, from the moments stored for each energy.

**Rational Gauss quadrature.** A table (p~i~, σ~t,i~) represents the distribution of the total by $D_n(\sigma_0)=\sum_i p_i/(\sigma_{t,i}+\sigma_0)$, a rational function of σ~0~; the exact $D(\sigma_0)=\langle 1/(\sigma_t+\sigma_0)\rangle$ is a Stieltjes function, given by the Laplace method together with $-dD/d\sigma_0=\langle 1/(\sigma_t+\sigma_0)^2\rangle$. The 2n parameters of the table are fixed by 2n conditions, satisfied exactly (multipoint Padé approximation):

- σ~0~ = ∞ counts twice: Σ p~i~ = 1 and the dilute total ⟨σ~t~⟩;
- 2n − 2 conditions at the points of the fit (below), in this order: the point closest to σ~t,∞~/50, the one closest to σ~t,∞~, the others by the largest gap in ln σ~0~, and then the derivatives at the same points.

With the variable x = c/(σ~0~ + c), c = σ~t,∞~, the conditions are linear in the coefficients of D~n~ = x P(x)/Q(x); the bands follow from the roots of Q and the residues. For exact moments, the theory of Stieltjes functions ensures real roots, positive probabilities and totals within the support of the distribution (not below the floor). With n = 2 the conditions are those of the two-band method of Cullen and Trkov [7] (σ~0~ = ∞, σ~0~ = 0 and σ~0~ near σ~t,∞~), with the small σ~0~ at σ~t,∞~/50 instead of zero: at σ~0~ → 0 the moments are dominated by the floor and the lowest totals. With 5 bands or more, the extra point at 0.1 b (`itab`=1, below) plays the part of σ~0~ = 0 for the small σ~0~ of practical cases.

**Points of the fit (`itab`).** The range [σ~t,∞~/50, 10 σ~t,∞~] is where D(σ~0~) carries the shape of the distribution; above it D differs from its dilute form only by the variance of σ~t~, at the level of the numerical precision. With `itab`=1 (default), the points are σ~t,∞~ × {1/50, 1/15, 1/5, 1/2, 1, 2, 5, 10} and max(10^4^, 20 σ~t,∞~), computed at each energy and not written in MT152; a σ~0~ of card 4 inside the range has priority and replaces the internal points within a factor 1.3 of it, so that the table reproduces MT152 there. Where σ~t,∞~/50 is above 0.13 b and the table has 5 bands or more from the quadrature (without the floor band), σ~0~ = 0.1 b is an extra point (a σ~0~ of card 4 within a factor 1.3 of it is used instead), fourth in the order of the conditions, after σ~t,∞~/50, σ~t,∞~ and the first point of the range: it extends the table to the small σ~0~ of the applications (ENDF/B-VIII.1 Nd-144, Dy-154 and Sm-150 with 5–6 bands: errors at 0.1 b from 3–13 % to below 0.1 %, and below 1.3 % down to 0.01 b). With 4 bands it is not used: the total has 6 conditions and the partials 3, and the extra point would take the place of a point of the range, where the capture got worse (ENDF/B-VIII.1 Xe-135, Zr-95, Ru-98: up to 15–17 %). The order of the points was chosen among several (closeness to σ~t,∞~, the range below 2 σ~t,∞~ first, a factor-2 grid around σ~t,∞~ as in GROUPIE [8]), tested against a dense reference grid: the point near 10 σ~t,∞~ must come early for the total, which defines the self-shielding, and the order kept gives the best total. Lower values than 0.1 b are not used: below 0.1 b the moments depend almost only on the floor and the lowest totals, and the factors are near their limit. The other σ~0~ of card 4 outside the range are only checked. With `itab`=0, the points are the σ~0~ of card 4 (those below σ~t,∞~/50 come last, downwards): the table reproduces MT152, but it is only as good as the grid of card 4 (Table 4.4). Points above 10 σ~t,∞~ are used only where the distribution is wide (1 − f~t~ ≥ 1 % at the largest of them); two tables are then built at each energy, with and without them, and the one that reproduces better the total and the capture in the range is kept.

**Floor band.** Where the part of the distribution at the floor (Section 4.3) exceeds 0.1 % at an energy, a table with a band of its own for the floor (probability and partial cross sections of the floor, the other bands by the quadrature of the moments without it), as the first bin of PURR, is also built, and the better of the two is kept (message "floor band (as purr)"). For a material where that part exceeds 1 % at some energy, all its tables have n + 1 bands (at most 7; message "bands (nbnd+1): floor band, as purr"): without it, the band of the floor takes one of the n bands from the rest of the distribution.

**Partial cross sections.** The partials of each band follow from their dilute values and n − 1 of the same conditions for ⟨σ~x~/(σ~t~+σ~0~)⟩ (linear system); where the exact solution has a negative partial, they are fitted by non-negative least squares to all the conditions (message "partials by nonneg. lsq"). The other reactions of File 3 are the same in all bands, and the elastic closes the total.

**Validity.** No negative probabilities, totals or partials are written: where a set of bands is not valid (complex roots, a probability or a partial not positive, a total below the floor: numerical noise, or a band of negligible probability), the table has one band less, and the band of largest probability is split in two equal halves to keep n bands (messages). Where finite σ~0~ are given, a table has at least two distinct bands (other conditions are tried; message "2 bands, other conditions"). The Bondarenko values of each table are compared with MT152 at the σ~0~ of card 4 (message above 0.1 %). The moments need the transform consistent with its derivatives to ~10⁻⁵: with the tables, the cubic interpolation of the GOE determinant is refined where it departs by more than 10⁻⁴ from the straight line (10⁻² without tables), which takes about 60 % more time.

**Negative values in MT152.** Negative File 3 backgrounds (LSSF = 0) can give shielded partials below zero at small σ~0~ (FENDL-3.2d and ENDF/B-VIII.1 Na-22: negative MF3 elastic and capture backgrounds); they are raised to 10^−6^ b, and the total by the same amount (message "points with negative or nan values"). These are evaluation issues.

**Heating.** The heating of band j is that of PURR,

$$h_j=\Big[k_{\mathrm{other}}+\sum_{x=\mathrm{el,fis,cap}} k_x\,\frac{\sigma_{x,j}}{\sigma_{x,\infty}}\Big]\Big/\sigma_{t,j},\qquad k_{\mathrm{other}}=k_{301}-k_{302}-k_{318}-k_{402}, \qquad (4.8)$$

with the KERMA factors of the PENDF tape (HEATR): Σ p~j~ σ~t,j~ h~j~ = k~301~ exactly. A reaction absent from the table (e.g. the File 3 fission of U-238 with LSSF = 1) keeps its KERMA unshielded; with MT301 only, all bands have k~301~/σ~t,∞~; never negative (10⁻⁶ where MT301 ≤ 0, unshielded heating where a band would be negative), as in PURR.

| Material, grid of card 4 | `itab`=0 | `itab`=1 | `itab`=1, `nbnd`=6 |
|:--|:--|:--|:--|
| U-238, A (10^4^, 3000, 1000 b) | 31.7 / 21.6 | 0.01 / 0.21 | |
| U-238, B (10 values, 10^−3^–10^4^ b) | 0.03 / 0.21 | 0.02 / 0.17 | 0.01 / 0.01 |
| U-238, C (1, 0.1, 0.01 b) | 0.80 / 0.29 | 0.01 / 0.29 | |
| Pu-239, A | 40.0 / 38.6 | 0.00 / 0.00 | |
| Hf-176, A | 148 / 246 | 0.75 / 4.2 | 0.16 / 0.26 |
| Hf-176, B | 0.83 / 4.0 | 0.46 / 3.3 | 0.16 / 1.1 |
| Hf-176, C | 40.9 / 30.3 | 1.4 / 4.3 | 0.06 / 0.14 |
| Gd-152, A | 143 / 188 | 0.06 / 1.8 | 0.04 / 0.03 |
| Gd-152, C | 15.4 / 5.5 | 0.06 / 0.16 | 0.04 / 0.03 |

Table 4.4. Largest difference (%) between the Bondarenko values of the tables (`nbnd`=4, and 6 in the last column; +1 for the floor band where it applies) and a reference MT152 on a dense grid (25 σ~0~, 10^−3^–10^5^ b), total / capture, in [σ~t,∞~/50, 10 σ~t,∞~], all energies, 293.6 K; ENDF/B-VIII.1 U-238 and Pu-239, FENDL-3.2d Hf-176 and Gd-152 (all with 10^10^ b for the infinite dilution). With `itab`=1 and `nbnd`=6 the errors at σ~0~ = 0.1 b are below 0.1 % in all these cases; with `nbnd`=4 (no extra point at 0.1 b) they are up to 3.9 % (Hf-176). The computing time of `itab`=1 is that of a grid that reaches small σ~0~ (U-238 about 95 s, Hf-176 80–90 s).

With `itab`=0, a grid of card 4 without points in the range gives tables that are exact at those σ~0~ and wrong elsewhere; with `itab`=1 the tables do not depend on the grid of card 4. Four bands are enough for the main actinides and the structural materials; the materials with wide distributions and a large part at the floor (Hf-176, Gd-152, Nd-144, Sm-150) need six (+1).

| Material | Ref. [7]: 2 bands vs 20 bins | `nbnd`=2 | `nbnd`=4 | `nbnd`=6 |
|:--|:--|:--|:--|:--|
| U-235 | 0.017 | 0.021 | 0.001 | 0.001 |
| U-238 | 0.328 | 0.388 | 0.005 | 0.005 |
| Pu-239 | 0.282 | 0.344 | 0.003 | 0.003 |
| Pu-240 | 2.056 | 2.259 | 0.032 | 0.010 |
| Pu-241 | 1.583 | 1.651 | 0.011 | 0.002 |

Table 4.5. Tables of a few bands for the materials of Cullen and Trkov [7], ENDF/B-VII.1 (the library current at the time of Ref. [7], which does not name it; the same lower limits of the unresolved range), total self-shielded values at the lowest energy of the unresolved range (U-235 2.25 keV, U-238 20 keV, Pu-239 2.5 keV, Pu-240 5.7 keV, Pu-241 300 eV), largest difference (%): in Ref. [7], the two-band method against the 20-bin tables of PURR, from which the two bands are derived (σ~0~ from 0 to infinity); here, the tables of `nbnd`=2, 4 and 6 bands (`itab`=1) against the MT152 of `unresr`, computed from the same moments (σ~0~ = 1–10^4^ b, 293.6 K). With two bands the differences are those of Ref. [7]; with four and six bands they are below 0.04 % (Pu-242, not in Ref. [7]: 8.2 % with two bands, 0.51 % with four and 0.37 % with six). Against the MT152 of PURR the tables of four and six bands differ by 0.03–1.08 % at these energies, the same as the MT152 of `unresr` (0.03–1.09 %): it is the difference of the analytic MT152 of `unresr` and the ladders of PURR (see below), not of the tables.

**Comparison with PURR.** PURR writes in MT152 the Bondarenko values of its own tables (renormalized), so that MT152 and MT153 agree by construction; the values of the direct sampling are printed in its output listing, and they differ from MT152 by up to 3–10 % in difficult cases (ENDF/B-VIII.1 Kr-82 capture 9.5 %). Against the direct sampling of PURR, at σ~0~ = 1–10^4^ b, the largest differences of MT152 (total / capture) are below 1 % for the actinides and the structural materials (Pu-241 capture 1.75 %), Hf-176 2.3 / 6.2 %, Ba-132 2.1 / 11 %, Sm-150 3.3 / 14 %, Nd-144 6.7 / 19 % and Kr-82 3.4 / 24 %. The largest ones are at the lowest energies of the unresolved range, where the evaluated range is below the mean spacing of a sequence (Kr-82, Ru-106, Ce-144, Sn-126) and both the Laplace method and the ladders of PURR depend on how the range is filled: evaluation issues.

**Library runs.** FENDL-3.2d and ENDF/B-VIII.1 were processed with `nbnd`=4 and 6, and JENDL-5 with `nbnd`=6 (`iurm`=1, `itab`=1, smin = 0.02, PURR in the same run; card 4 grids of the libraries: FENDL-3.2d 10^10^, 10^4^, 1000, 100, 30, 10, 3, 1, 0.1 and 0.001 b; ENDF/B-VIII.1 and JENDL-5 10^10^, 10^4^, 3000, 1000, 300, 100, 30, 10, 3 and 1 b; 293.6 K). In all the tables the probabilities add up to 1 within 2.2·10^−7^, no value is negative and the heating is conserved within 7.4·10^−7^. The floor band is written for about one third of the materials (FENDL-3.2d 34 of 95, ENDF/B-VIII.1 101 of 351, JENDL-5 105 of 299). JENDL-5 Pr-141 is stopped by `unresr`: its unresolved parameters end at 100 keV, below the upper limit of the range (160 keV), an evaluation issue (PURR extends the last interval and does not stop).

| Library (materials with tables) | `nbnd` | Total: max / median | Capture: max / median | Materials with capture > 2 % |
|:--|:--|:--|:--|:--|
| FENDL-3.2d (95) | 4 | 3.11 / 0.131 | 9.23 / 0.707 | 26 |
| | 6 | 0.68 / 0.028 | 4.74 / 0.074 | 1 |
| ENDF/B-VIII.1 (351) | 4 | 8.12 / 0.251 | 15.2 / 1.25 | 141 |
| | 6 | 2.44 / 0.050 | 13.1 / 0.170 | 45 |
| JENDL-5 (299) | 6 | 2.17 / 0.078 | 12.4 / 0.250 | 42 |

Table 4.6. Library runs: largest difference (%) between the Bondarenko values of each table and its MT152, in [σ~t,∞~/50, max(10^4^, 10 σ~t,∞~)], all energies; maximum over the materials and median of the material maxima (ENDF/B-VIII.1 without Na-22, whose capture MT152 is raised from negative values: see above). The largest differences are those of fission products with wide distributions (FENDL-3.2d Ba-132, Cd-114, La-138; ENDF/B-VIII.1 Sn-112, Sn-118, Y-91, Ru-106; JENDL-5 I-131, Cs-136, Y-90): four bands keep 3 conditions for the partials, and six bands reduce the differences by a factor of 2 to 10. The computing time of `unresr` does not depend on the number of bands (the moments at all σ~0~ take nearly all of it: 6 bands against 4, 0.8–1.05 per library), and the tables of 6 (+1) bands remain about three times smaller than those of PURR with 20 bins: `nbnd`=6 is recommended.
