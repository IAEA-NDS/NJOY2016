# 13. PURR

- **Floor of the sampled total cross section.** In the single-level Breit–Wigner (SLBW) representation the sampled total cross section can be very small or negative between resonances (FENDL-3.1 La-139). A new entry of card 2 sets a floor:

```
card 2   matd ntemp nsigz nbin nladr iprint nunx ►smin
```

`smin` = 0 (default): no floor (NJOY2016); `smin` > 0: fraction of min(σ~t,∞~, σ~pot~), at most 0.1, recommended 0.02; `smin` < 0: |`smin`| in barns, reduced to a tenth of that minimum where needed. The difference is added to the elastic, so that σ~t~ + σ~0~ > `smin` for any σ~0~. Bin 1 is kept for the floored samples above 0.1 % of the samples, and the Bondarenko averages from the tables are compared with the direct ones (message above 1 %).
- **No negative values.** Capture and fission samples made negative by a negative MF3 background are raised to 10^−6^ b (as NJOY2016 does for the elastic); the total background is not below the sum of the partials; the heating column is 10^−6^ where MT301 ≤ 0 and unshielded where a bin would be negative. Messages where MT301 < 0 or MT301 − MT302 − MT318 − MT402 < 0 in the unresolved range.
- **LSSF=1 (self-shielding factor option).** MF3 is the entire infinitely-dilute cross section and MF2 is used solely to compute the self-shielding factors (ENDF-6 manual, Sections 2.3.1 and 2.4.17), as in NJOY2016: the samples, probability tables and Bondarenko values come from MF2 only, and the tables are written as factors. Earlier NJOY2016-IAEA/NDS versions rescaled each sample to the MF3 value of its reaction; this also scaled the fluctuations and changed the factors where the MF2 average and MF3 differ (Tc-98 ENDF/B-VIII.1 at 8.5 keV: capture factor at σ~0~ = 1 b 0.42 instead of 0.73). The rescaling was removed; a message gives the number of energies where the infinitely-dilute MF2 average and MF3 differ by more than 5 % (total, capture, fission) and the largest difference, an evaluation issue to report.
- **Zero temperature and zero σ~0~.** A temperature of 0 K and σ~0~ = 0 gave NaN (division by zero). They are computed with 10^−6^ K and 10^−3^ b (note after the input listing). 10^−6^ K keeps the Doppler width far below the resonance widths, so the result is the 0 K one (ENDF/B-VIII.1 U-238 at 27 keV, capture at σ~0~ = 10 b: 0.2375 b, independent Monte Carlo at 0 K 0.2376 b; 1 K would give 0.299 b, its Doppler width of 0.2 eV being larger than the resonance widths).
- **l=3 and l=4 sequences.** The penetrability and phase shift of l=3 (f-wave) sequences were not computed (the values of the previous sequence were kept); the formulas of the ENDF-6 manual (Appendix D) are now used for l=3 and l=4, and l above 4 stops with an error. Only Fe-58 has l=3 sequences in the libraries scanned; no evaluation with l=4 is known.
- **Card 2** is read as one line closed with a slash, so that `smin` is optional also on cards without a slash.
- **Tied minima.** When the smallest sampled totals are equal, the first bin bound is raised just above them (bin 1 was empty, with zero probability; JEFF-4.0 Cs-134, Sm-150).

FENDL-3.2d is processed with `smin` = 0.02.
