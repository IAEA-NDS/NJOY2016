# 12. PURR

- **Floor of the sampled total cross section.** In the single-level Breit–Wigner (SLBW) representation the sampled total cross section can be very small or negative between resonances (FENDL-3.1 La-139). A new entry of card 2 sets a floor:

```
card 2   matd ntemp nsigz nbin nladr iprint nunx ►smin
```

`smin` = 0 (default): no floor (NJOY2016); `smin` > 0: fraction of min(σ~t,∞~, σ~pot~), at most 0.1, recommended 0.02; `smin` < 0: |`smin`| in barns, reduced to a tenth of that minimum where needed. The difference is added to the elastic, so that σ~t~ + σ~0~ > `smin` for any σ~0~. Bin 1 is kept for the floored samples above 0.1 % of the samples, and the Bondarenko averages from the tables are compared with the direct ones (message above 1 %).
- **No negative values.** Capture and fission samples made negative by a negative MF3 background are raised to 10^−6^ b (as NJOY2016 does for the elastic); the total background is not below the sum of the partials; the heating column is 10^−6^ where MT301 ≤ 0 and unshielded where a bin would be negative. Messages where MT301 < 0 or MT301 − MT302 − MT318 − MT402 < 0 in the unresolved range.
- **Tied minima.** When the smallest sampled totals are equal, the first bin bound is raised just above them (bin 1 was empty, with zero probability; JEFF-4.0 Cs-134, Sm-150).

FENDL-3.2d is processed with `smin` = 0.02.
