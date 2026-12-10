# 10. COVR

COVR reads the new ERRORR sections and checks every matrix it plots. Its input is that of NJOY2016.

- **New sections.** MF34 MT254 (first inelastic level), MT291–294 (Legendre moments a~l~) and MT295–298 (σ·a~l~): all the blocks (l,l′) of a section are plotted, with the group values of each order; the (0,l) blocks of an `il0`=1 tape are not plotted (message); MF40 products, one plot per product (Appendix B).
- **Checks.** Negative variances (no square root of a negative number, standard deviation plotted as 0), correlations |r| > 1 and eigenvalues of the correlation matrix (invalid if λ~min~ < −10^−3^λ~max~). A warning is printed in two lines on the plot and in the listing.
- **Scales.** μ̄ and the moments a~l~ are plotted on a linear scale.

Example (the plots of Figures 8.1 and 8.2 and Appendix B):

```
covr
 27 0 31 /           ERRORR tape 27, plot file 31
 1 /                 colour
 1.e-5 /             lowest energy
 1 3 0 1 1 /         relative covariances, 3 cases
 9228 251 /
 9228 295 /
 9228 291 /
viewr
 31 32 /
```
