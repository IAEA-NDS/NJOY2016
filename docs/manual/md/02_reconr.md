# 2. RECONR

RECONR has no new input. Its changes are issue fixes, active for all evaluations.

- **Sublibraries.** The 1/v extension at low energy, the zero cross section at a threshold and the reconstruction of redundant sums (MT3, MT4, MT103–107) are done only for neutrons and photo-atomic data (NSUB = 10 or 3). For incident charged particles and photonuclear data the evaluated sections are kept as given; a negative MT2 of incident charged particles (σ~NI~, nuclear–interference elastic) is allowed. An evaluated MT3 is not added twice.
- **Union grid.** A section that ends below the top of the grid keeps its last energy (it was taken as 0: the point was left out of the grid; JEFF-4.0 Mo-100, Ru-101, Pd-106, Nd-142 to 145, Sm-152). A section that is zero at every grid point is accepted.
- **Buffers.** A record read twice at the start of a buffer shifted a section or ended the file (`emerge` and the SAMMY MF4 output); the end flag of the union grid is written when its last point is dropped; the g/h update energy of `csmlbw2` is kept per section. UTIL `loada`/`finda` stop with a message if a record does not fit in the buffer.
- **Thresholds.** Rounding order of the threshold energies; `ndim` 30 → 50.

The 0 K PENDF tapes of FENDL-3.2d are identical before and after the buffer fixes; they were checked with other buffer and page sizes on 39 files.
