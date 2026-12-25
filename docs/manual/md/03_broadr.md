# 3. BROADR

BROADR has no new input.

- **Panel search (`bsigma`).** The search for the panel of a node energy also goes downward: an energy rounded to 7 digits could lie below its data point and the panel below was taken. The broadened cross sections now agree with the exact Doppler integral within about 10^−6^; before, U-238 MT102 was up to 1 % off at single points between 12 and 17 keV, and FENDL-3.2d Zr-90, Ni-60, Cr-50 and Fe-56 capture up to 6×10^−3^.
- **Paging.** `tt1old` is reset only before the first output point of a material and temperature (it was reset on every page: the first point of a later page above a threshold was written as zero). `thinb` keeps the last point written from one page to the next.
- **MT4 of isomeric targets.** When MT51 starts at the first grid point (exothermic inelastic levels), the rebuilt MT4 starts at the smallest start of MT51–91 (M. Becker, LANL NJOY2016 pull request #426).

As before, BROADR broadens only up to the top of the resolved resonance range; ERRORR applies the same limit to the Doppler-broadened sensitivities (Chapter 9).
