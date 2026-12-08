# 5. THERMR

- **Incident-energy grid for the inelastic scattering.** A user grid can replace the default grid of 118 energies:

```
card 4   tol emax ►mgrid
card 5   egrid (mgrid values, eV, egrid(1) >= 1.e-5; only if mgrid > 0)
```

`mgrid` ≤ 0 (default) uses the default grid.

- **Coherent elastic temperature.** The MF7/MT2 table nearest to the requested temperature is used, and an error is given when it is outside the tolerance (W. Zywiec, LANL NJOY2016 pull request #429). Every table within temp/1000 + 5 K was accepted and the last one read was kept.
- **MT check.** The MT numbers written for the inelastic and elastic reactions must not exceed 250.
