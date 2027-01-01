# Appendix C. Input instructions in the source code

This appendix reproduces the input instructions written as comments at the beginning of each module of NJOY2016-IAEA/NDS vers(23Dec26). They are the reference for the input: where they differ from the NJOY2016 manual [1], the source code is right. Entries added or changed by IAEA/NDS carry the tag (DLA, IAEA, date). The modules are in the order of the NJOY2016 manual.

## C.1 MODER

```
---input specifications (free format)---------------------------

 card 1       unit numbers
      nin     input unit
      nout    output unit

  a positive unit is coded (mode 3).
  a negative unit is blocked binary (njoy mode).

  note: abs(nin) ge 1 and le 19 is a flag to select various
        materials from one or more input tapes, with or
        without mode conversion.  the kind of data to be
        processed is keyed to nin as follows:
             nin=1, for endf or pendf input and output,
                 2, for gendf input and output,
                 3, for errorr-format input and output.

      cards 2 and 3 for abs (nin) ge 1 and le 19 only.

 card 2
      tpid    tapeid for nout.  66 characters allowed
              (delimited with *, ended with /)
 card 3
      nin     input unit
              terminate moder by setting nin=0
      matd    material on this tape to add to nout
-------------------------------------------------------------------
```

## C.2 RECONR

```
---input specifications (free format)---------------------------

 card 1
    nendf    unit for endf tape
    npend    unit for pendf tape
 card 2
    tlabel   66 character label for new pendf tape
             delimited with quotes, ended with /.
 card 3
    mat      material to be reconstructed
    ncards   number of cards of descriptive data for new mf1
             (default=0)
    ngrid    number of user energy grid points to be added.
             (default=0)
    iyld     energies of the yield tables of file 6 and of the
             tabulated fission-neutron multiplicities of file 1
             (mt452, 455, 456) as nodes of the grid
             (DLA, IAEA, 27 Dec 2026)
               0  no (default)
               1  yes: every energy of those tables inside the
                  range of the cross section of its reaction,
                  with the two sides of a repeated energy and of
                  a histogram point.  The yields are not
                  linearized; the values of the evaluator are
                  then kept in the quantities that the later
                  modules form on the grid.  For incident
                  neutrons and incident charged particles only.
 card 4
    err      fractional reconstruction tolerance used when
             resonance-integral error criterion (see errint)
             is not satisfied.
    tempr    reconstruction temperature (deg kelvin)
             (default=0)
    errmax   fractional reconstruction tolerance used when
             resonance-integral error criterion is satisfied
             (errmax.ge.err, default=10*err)
    errint   maximum resonance-integral error (in barns)
             per grid point (default=err/20000)
             (note: the max cross section difference for
             linearization, errlim, and for reconstruction,
             errmin, are also tied to errint.  to get maximum
             accuracy, set errint to a very small number.
             for economical production, use the defaults.)
 card 5
    cards    ncards of descriptive comments for mt451
             each card delimited with quotes, ended with /.
 card 6
    enode    users energy grid points

     cards 3, 4, 5, 6 must be input for each material desired
     mat=0/ terminates execution of reconr.

-------------------------------------------------------------------
```

## C.3 BROADR

```
---input specifications (free format)---------------------------

 card 1
    nendf    input endf tape (for thermal nubar only)
    nin      input pendf tape
    nout     output pendf tape
 card 2
    mat1     material to broadened and thinned
    ntemp2   number of final temperatures (default=1)
    istart   restart (0 no, 1 yes, default 0)
    istrap   bootstrap (0 no, 1 yes, default 0
    temp1    starting temperature from nin (default=0K)
 card 3
    errthn   fractional tolerance for thinning
    thnmax   max.energy for broadening and thinning
             (default = 0, but see comments below)
    errmax   fractional tolerance used when integral criterion
             is satisfied (same usage as in reconr)
             (errmax.ge.errthn, default=10*errthn)
    errint   parameter to control integral thinning
             (usage as in reconr) (default=errthn/20000)
             set very small to turn off integral thinning.
      (A good choice for the convergence parameters
       errthn, errmax, and errint is the same set of
       values used in reconr)
 card 4
    temp2    final temperatures (deg Kelvin)
 card 5
    mat1     next MAT number to be processed with these
             parameters.  Terminate with mat1=0.

---input options------------------------------------------------

 The output tape will contain the ntemp2 final temperatures
 specified.  It is necessary to have temp1.le.temp2(1).
 if temp2.eq.temp1, the data will be thinned only.
 A final temperature below temp1, or final temperatures that
 decrease with bootstrap, stop the run with an error message.

 The input pendf tape must be the output of reconr (or of
 broadr itself, for a restart or temp1>0).  A tape already
 processed by unresr (self-shielded data in mf2/mt152) or by
 purr (mf2/mt153) is refused with an error message, and so is
 a material that is not on the tape at temp1
 (DLA, IAEA, 27 Dec 2026).

 restart    Continue broadening an existing pendf tape.  All
            temperatures are copied through temp1.  Additional
            final temperatures are added by starting with the
            data at temp1.

 bootstrap  If bootstrap is not requested, each final tempera-
            ture is generated by broadening directly from
            temp1 to temp2.  If bootstrap is requested, each
            final temperature is broadened from the preceding
            temperature.  This option is faster due to the
            thinning in the previous step.  However, errors
            accumulate.
            Besides, a tape broadened by this module is at its
            temperature only below the upper limit (thnmax):
            above it the data are those of the starting tape.
            Broadening from such a tape (bootstrap, restart,
            temp1>0) is not equivalent to broadening from the
            unbroadened tape in the last Doppler widths below
            the limit; a message is written.  Recommended:
            istrap=0 from the unbroadened tape.  At any
            temperature those last Doppler widths depend on
            the data above the limit, which are used as they
            are (DLA, IAEA, 27 Dec 2026).

 thnmax     A possible upper limit for broadening and thinning.
            Beginning with NJOY2012.75, if the default thnmax
            value is used (default thnmax = 0):
            - (i) and there is a resolved resonance region we
              Doppler broaden to the top of that region.  any
              threshold reactions below this upper limit are also
              broadened, but any non-zero cross section for energies
              below the reaction threshold are zeroed.
            - (ii) and there is no resolved resonance region but
              there is an unresolved resonance region we Doppler
              broaden to the beginning of the urr.
            - (iii) and there are no resolved or unresolved
              resonance parameters, we broaden to the lessor of
              6.5 MeV or the first threshold energy.

            As before, a negative value for thnmax forces the
            Doppler broadening upper limit to be abs(thnmax)
            irrespective of the other conditions.  Every reaction
            that starts below abs(thnmax) is then broadened, also
            above the top of the resolved range, where the tape
            has the average (unresolved) or smooth cross sections:
            not recommended there (DLA, IAEA, 27 Dec 2026).

            Caution:  The magnitude of thnmax must be chosen to
            keep the number of broadenable reactions less than or
            equal to the maximum of ntt (160).

-------------------------------------------------------------------
```

## C.4 UNRESR

```
---input specifications (free format)---------------------------

 card 1
   nendf   unit for endf tape
   nin     unit for input pendf tape
   nout    unit for output pendf tape
 card 2
   matd    material to be processed
   ntemp   no. of temperatures (default=1)
   nsigz   no. of sigma zeroes (default=1)
   iprint  print option (0=min, 1=max) (default=0)
   iurm    method for the self-shielded cross sections
           (default=0) (DLA, IAEA, 10 Dec 2026)
           0 = etox (LANL)
           1 = Laplace: exponential moments of the cross
               sections, GOE level statistics in each (l,J)
               sequence (Fredholm determinant), no sampling
           iurm=1 messages: energies where single-level totals
           below zero are present in the model and, with smin=0,
           points (energy, sigma0) where the t integral is cut at
           the minimum of its integrand (equivalent floor)
   smin    minimum total cross section, iurm=1 only (default=0.02)
           (DLA, IAEA, 11-13 Dec 2026), as purr smin, with the
           purr (LANL) rule that the elastic of each sample is not
           below 1e-6 b: the floor is raised to the total where
           the conditional mean of the elastic falls to 1e-6 b, and
           the part of the distribution of the total below it is
           put at the floor or at its mean non-elastic cross
           section (elastic >= 1e-6 b).
           smin > 0: fraction of min(sigma_t,inf, sigma_pot),
                     smin <= 0.1 (larger values reset to 0.1)
           smin < 0: value |smin| in barns, reduced at each
                     energy to min(sigma_t,inf, sigma_pot)/10
                     if larger
           smin = 0: no floor (t integral cut, see above)
   nbnd    probability tables in mt153 (format of purr), iurm=1
           only (default=0) (DLA, IAEA, 12-14 Dec 2026)
           0 = no tables
           2-6 = number of bands; one band more (nbnd+1, at most
               7) for the materials where the part of the total at
               the floor exceeds 1% at some energy: the floor has a
               band of its own, as the first bin of purr.  Rational
               gauss quadrature of <1/(sigt+s0)>: exact at
               infinite dilution (sum p = 1, <sigx>) and at 2n-2
               conditions (values and derivatives) at sigma0 points
               in [sigma_t,inf/50, max(1e4,10 sigma_t,inf)]: first
               sigma_t,inf/50 and sigma_t,inf, then the others by
               the largest gap.  Bands not valid: fewer bands, the
               band of largest probability split to keep n
               (message), never less than two; no negative
               probabilities or partials (non-negative least
               squares).  Heating of each band from the partial
               kermas (mt301, 302, 318, 402) of the pendf, as purr.
   itab    sigma0 points of the fit of the tables (default=1)
           (DLA, IAEA, 14 Dec 2026)
           0 = the sigma0 of card 4 (the table reproduces them)
           1 = internal points relative to sigma_t,inf (1/50,
               1/15, 1/5, 1/2, 1, 2, 5, 10 times sigma_t,inf and
               max(1e4, 20 sigma_t,inf)), and 0.1 b as an extra
               point where sigma_t,inf/50 is above 0.13 b and the
               table has 5 bands or more (DLA, IAEA, 15 Dec 2026),
               not written in mt152, with priority for the sigma0 of
               card 4 inside the range (and near 0.1 b): tables
               good for Monte Carlo codes whatever the sigma0 of
               card 4.
           A dense grid of sigma0 is recommended, with at least 3-4
           values in [sigma_t,inf/50, 10 sigma_t,inf] (typically
           near sigma_t,inf and a few between) and 1e10 for the
           infinite dilution; a message gives the energies with no
           sigma0 of card 4 in that range.  No more than 10 sigma0
           values are recommended (the limit of many application
           codes); at most 30 with probability tables.
       card 2 is read as one line: the values after matd are
       optional also without a closing slash
 card 3
   temp    temperatures in Kelvin (including zero): those of the
           pendf tape, in its order, all or some of them (within
           1 K + t/10000); the others are not copied to nout
 card 4
   sigz    sigma zero values (including infinity)
       cards 2, 3, 4 must be input for each material desired
       matd=0/ terminates execution of unresr.
 checks (no input; DLA, IAEA, 10 Dec 2026): the energy-dependent
 parameters are interpolated with the INT law of the evaluation
 (it was forced to 2; purr uses it) and with the end interval
 outside their grid (the previous values were kept); l up to 4
 (ENDF-6 manual, Appendix D); degrees of freedom above 4 and more
 than 300 energies stop with an error.
 Messages (values unchanged): sigma0 plus the effective background
 <= 0; 1-yj or 1-yk <= 0.001; (<Gamma>+Delta)/D > 0.3 for a
 sequence with at least 5% of the largest strength gj*<Gn>/D
 (overlapping resonances: the etox method, which assumes isolated
 resonances, is not reliable at small sigma0; use purr);
 parameters outside their grid; negative or nan values.
 lssf=1, both methods (DLA, IAEA, 12 Dec 2026): file-3 total against its
 components, as purr: where no competitive reaction is open, a
 total above its components is set to their sum (as in the pendf
 tape) with the message "total xs greater than its components
 ... check evaluation file"; a total below them is reported.

--------------------------------------------------------------------
```

## C.5 HEATR

```
---input specifications (free format)---------------------------

 card 1
    nendf    unit for endf tape
    nin      unit for input pendf tape
    nout     unit for output pendf tape
    nplot    unit for graphical check output
 card 2
    matd     material to be processed
    npk      number of partial kermas desired (default=0)
             (at most 10)
    nqa      number of user q values (default=0)
    ntemp    number of temperatures to process
             (default=0, meaning all on pendf)
    local    0/1=gamma rays transported/deposited locally
             (default=0)
    iprint   print (0 min, 1 max, 2 check) (default=0)
    ed       displacement energy for damage
             (default from built-in table)
    kkerma   total kerma mt301 (default=0); summary for users
             (DLA, IAEA, 20 Oct 2026):
             0 = energy balance of the evaluation (as LANL);
                 it can be negative or below the kinematic
                 limits where the evaluation is inconsistent
                 (a warning is printed)
             1 = kinematic upper limit mt443 (as the LANL
                 kinematic kerma), not below the damage mt444
                 nor the sum of the partial kermas
             2 = energy balance changed as little as possible:
                 kept where it is consistent and raised only up
                 to the lower limit it violates (lower kinematic
                 limits, damage mt444, sum of the partials); the
                 upper limit mt443 is not imposed: where photons
                 are missing in the evaluation their energy is
                 deposited locally (total energy conserved, local
                 heating overestimated); for ACE and PURR
             3 = kkerma=2 and, for the groups of reactions
                 (inelastic mt4/51-91, capture mt102, (n,xn)
                 mt16/17/37/152/153/875-891, with or without photon
                 data; the nonelastic reactions when the photons
                 are lumped in mt3 and the charged-particle
                 reactions are below 30 % of the nonelastic cross
                 section), mt301 not above the kinematic upper
                 limit of the group at every energy: the photon
                 energy missing in the evaluation is not deposited
                 locally (local heating not overestimated, total
                 energy not conserved there; it appears as missing
                 photons); the upper limit includes the energy of
                 the known internal conversion (mf12 lo=2 lg=2);
                 fission, charged-particle reactions, mt5 and
                 elastic as kkerma=2; mt443, mt444 not changed;
                 with local=1, kkerma=2 is used
                 (DLA, IAEA, 2 Nov 2026; groups without photon
                 data and conversion 3-4 Nov 2026)
             kkerma=1 and 2 correct the heating (mt301) where the
             energy balance of the evaluation fails, so that purr,
             acer and groupr get the best possible heating
             details:
             1: mt301=mt443 and mt302, 304, 318, 402 their
               kinematic limits (upper bounds, as LANL 2016.80);
               for fission (h0=EFR+EGP) and for mt103-107,
               continua and multi-particle reactions without
               File 6 the limit includes the photon energy, which
               is counted twice with photon transport; these
               reactions are listed (k1pho) (18 Oct 2026)
               mt301 = max(mt443, mt444, sum of the disjoint
               partials written) at each energy (20 Oct 2026):
               the largest of the kinematic upper limit, the
               damage energy and the sum of the partials, so that
               mt301 >= mt444 and mt301-mt302-mt318-mt402 >= 0
               (purr) where a reaction of the evaluation makes
               mt443 too low or negative; mt443 and the partials
               are not changed (diagnostics)
             2=energy balance made positive and consistent
               (DLA, IAEA, 14 Oct 2026): at each energy the
               partial kermas are not below their lower kinematic
               limits, mt301 is not below its limit, and mt301
               minus the partials is not below the limit of the
               reactions not requested
               (excesses of the partials reduced by one factor
               where needed; all at the lower limit where the
               balance fails).  Where the balance is consistent it
               is kept.  Lower limit of fission: y*EFR (MT458),
               continued with -0.50 MeV/MeV where MT458 does not
               give EFR decreasing with e (16 Oct 2026); none
               without MT458.
               Photons given only in mt3 (with mt102 photons) go
               to mt304 below the first other nonelastic
               threshold (see kcons2)
               Lower limit of capture: max(LANL limit e/(a+1),
               e/(a+1) + photon recoil kicks of the cascade of
               independent photons), from the mt102 photons (mf12)
               or the mt3 photons attributed to capture,
               the recoil model of mt443/444 (18 Oct 2026)
               Lower limit of every other reaction not below its
               damage energy (18 Oct 2026): mt301 = max(balance,
               sum of the limits) >= max(balance, kinematic
               limit, mt444) and each partial >= its damage
               (kkerma=1 starts from mt443 and kkerma=2 from the
               energy balance; both keep mt301 >= mt444 and
               mt301 >= the sum of the disjoint partials)
               2 Nov 2026: the lower limit of a reaction without
               File 6 is not below the kinetic energy of its residual
               nucleus (recoil >= damage), same kinematics as the
               damage; File 6 reactions keep h (charged particles
               and recoils), as the heating of the acer production
               blocks (DLA, IAEA, 2 Nov 2026)
             with kkerma=0 a warning is printed where the energy
             balance is below the lower kinematic limit (checked
             for up to 10 partial kermas)
    mtrec    removal of the recoil (residual) subsections given
             in MF6, for studies (replaces krecoil).
             = 0 : recoils given in MF6 are used; missing ones
                   are computed (one-particle recoil with the
                   multi-particle correction, mt5 residual model,
                   mt102 photon momentum) (default)
             0<|mtrec|<1000 : mt=|mtrec|
             |mtrec|>1000   : range of mt's [mt1,mt2] with
                   |mtrec|=1000*mt1+mt2, 1<=mt1<=mt2<=999
             > 0 : the recoils of these mt's are removed and
                   computed with the approximations above
             < 0 : the recoils of these mt's are removed and not
                   computed: no recoil heating and damage for
                   these reactions (diagnostic, not physical)
             Notes:
               - Only MF6 sections are affected.
               - Only recoils with zap > 2004 and law /= 4 are
                 removed (law=4 recoils are always kept).
               - Fission (mt18-21, 38) is never modified; mt18
                 is removed from MF6 when jp>0, as before.
               - Old krecoil values: 2 -> mtrec=5,
                 1 -> mtrec=6999, 3 -> mtrec=1999 (but mt102
                 is now included in these ranges).
    tolgr    common grid of the output tape (default=0)
             (DLA, IAEA, 23 Dec 2026)
             = 0 : the output tape keeps the grid of the input
                   pendf tape (as before)
             > 0 : fractional tolerance, at most 0.1 (0.005 in
                   the inputs of the IAEA libraries).  heatr
                   adds to the grid of each temperature the
                   nodes needed for the heating mt301, the
                   kinematic limit mt443 and the damage mt444
                   to be linearly interpolable within tolgr,
                   also as heating per collision (section /
                   total, the form of the ace files), and for
                   the quantities that acer tabulates on the
                   same grid: the photon production and the
                   production and heating of p, d, t, he3 and
                   alpha.  The other sections of heatr (the
                   partial kermas, mt442, mt445-447) are not
                   tested; all are computed at every node.
                   Candidates: the energies of the evaluation
                   that are not in the grid, the two sides of
                   the discontinuities of its tables, the
                   onsets of the damage, and points dividing
                   the intervals wider than 1 %; only the
                   candidates needed are kept.  Every section
                   of mf3, mf10, mf13 and mf23 of the temperature
                   (the files reconr puts on its grid) is written
                   on the common grid (the points of the input
                   tape are kept; its sections get the new nodes
                   by linear interpolation) and the dictionary is
                   corrected; if no node is added the tape is
                   written directly.  Every value of the sections
                   of heatr is computed at its node.  Run heatr
                   after reconr and broadr and before gaspr,
                   purr, acer and groupr.
 card 3      for npk gt 0 only
    mtk      mt numbers for partial kermas desired
             total (mt301) will be provided automatically.
             partial kerma for reaction mt is mt+300
             and may not be properly defined unless
             a gamma file for mt is on endf tape.
             (mt+300 above 447 is a heating too, e.g. 455
             for mt155; values above 999 are not allowed:
             mt700-849 are in 403-407, mt875-891 in 316)
             (DLA, IAEA, 19 Dec 2026)
             special values allowed--
               303   non-elastic (all but mt2)
               304   inelastic (mt51 thru 91)
               316   (n,2n), also given by levels mt875-891
               318   fission (mt18 or mt19, 20, 21, 38)
               401   disappearance (mt102 thru 120, 155,
                     182, 191-193, 197)
               442   total photon ev-barns
               443   total kinematic kerma (high limit)
             damage energy production values--
               444   total
               445   elastic (mt2)
               446   inelastic (mt51 thru 91)
               447   disappearance (as 401)
          cards 4 and 5 for nqa gt 0 only
 card 4
    mta      mt numbers for users q values
 card 5
    qa       user specified q values (ev)
               (if qa.ge.99.e6, read in variable qbar
                  for this reaction)
 card 5a     variable qbar (for reactions with qa flag only)
    qbar      tab1 record giving qbar versus e (1000 words max)

 (DLA, IAEA, Oct 2026)
-------------------------------------------------------------------
```

## C.6 THERMR

```
---input specifications (free format)--------------------------

  card 1
     nendf      endf tape for mf7 data
     nin        old pendf tape
     nout       new pendf tape
  card 2
     matde      material desired on endf tape
     matdp      material desired on pendf tape
     nbin       number of equi-probable angles
     ntemp      number of temperatures (default = 1)
     iinc       inelastic options
                   0     none
                   1     compute as free gas
                   2     read s(a,b) and compute matrix
     icoh       elastic options
                   0     none
                   1     compute using ENDF6 format data
                   --------or for earlier formats
                   1     graphite
                   2     beryllium
                   3     beryllium oxide
                  11     polyethylene
                  12     h(zrh)
                  13     zr(zrh)
     iform      output format for inelastic distributions
                  0      E-E'-mu ordering (MF6 special)
                  1      E-mu-E' ordering (MF6/Law7)
     natom      number of principal atoms
     mtref      mt for inelastic reaction (221-250 only)
                (elastic: mtref+1; mixed elastic: coherent
                mtref+1 and incoherent mtref+2; the last mt used
                must not exceed 250)
     iprint     print option (0=minimum, 1=maximum,
                2=max. normal + intermediate results)
                (default=0)
  card 3
     tempr      temperatures (kelvin)
  card 4
     tol        tolerance
     emax       maximum energy for thermal treatment
                (for temperatures greater than 3000,
                emax and the energy grid are scaled by
                temp/3000.  free gas only.)
     mgrid      number of energies in the incident
                energy grid for inelastic reaction
                mgrid <= 0, use the default energy grid
                mgrid  > 0, use the incident energy grid
                provided by the user in the next cards (card 5)
  card 5
     egrid      incident energy grid in eV provided by user
                Note: egrid(1).ge.1.0e-5


       nendf can be ENDF6 format (e.g., from leapr) while
       nin and nout are ENDF4 or 5 format, if desired.

 (DLA, IAEA)
-------------------------------------------------------------------
```

## C.7 GROUPR

```
---input specifications (free format)---------------------------

 card1
    nendf   unit for endf tape
    npend   unit for pendf tape
    ngout1  unit for input gout tape (default=0)
    ngout2  unit for output gout tape (default=0)
 card2
    matb    material to be processed
             matb<0 is a flag to add mts to and/or
              replace individual mts on gout1 (with ngout1=0 it
              was to process all the mats: not available).
    ign     neutron group structure option
    igg     gamma group structure option
    iwt     weight function option
    lord    legendre order (0 to 18)
    ntemp   number of temperatures (default=1)
    nsigz   number of sigma zeroes (default=1)
    iprint  long print option (0/1=minimum/maximum)
            (default=1)
    ismooth switch on/off smoothing operation (1/0, default=1=on)
            set ismooth to 1 to enable sqrt(e) smoothing for
            mf6 cm emission spectra at low energies and for
            histogram delayed neutron spectra at low energies.
 card3
    title   run label (up to 66 characters delimited by quotes,
            ended with /)  (default=blank)
 card4
    temp    temperatures in kelvin
 card5
    sigz    sigma zero values (including infinity)

          if ign=1, read neutron group structure (6a and 6b)
 card6a
    ngn     number of groups
 card6b
    egn     ngn+1 group breaks (ev)

          if igg=1, read gamma group structure (7a and 7b)
 card7a
    ngg     number of groups
 card7b
    egg     ngg+1 group breaks (ev)

          weight function options (8a,8b,8c,8d)
 card8a     flux calculator parameters (iwt.lt.0 only)
    fehi    break between computed flux and bondarenko flux
            (must be in the resolved resonance range)
    sigpot  estimate of potential scattering cross section
    nflmax  maximum number of computed flux points
    ninwt   tape unit for new flux parameters (default=0)
            note: weighting flux file is always written binary
    jsigz   index of reference sigma zero in sigz array
            (default=1)
    alpha2   alpha for admixed moderator (def=0=none)
    sam      admixed moderator xsec in barns per absorber
             atom (def=0=none)
    beta     heterogeneity parameter (def=0=none)
    alpha3   alpha for external moderator (def=0=none)
    gamma    fraction of admixed moderator cross section in
              external moderator cross section (def=0)
 card8b     tabulated (iwt=1 or -1 only)
    wght    read weight function as tab1 record,
            this may span multiple lines and ends with a /.
 card8c     analytic flux parameters (iwt=4 or -4 only)
    eb      thermal break (ev)
    tb      thermal temperature (ev)
    ec      fission break (ev)
    tc      fission temperature (ev)
 card8d     input resonance flux (iwt=0 only)
    ninwt   tape unit for flux parameters (binary)

 card9
    mfd     file to be processed
    mtd     section to be processed
    mtname  description of section to be processed
          repeat for all reactions desired
          mfd=0/ terminates this temperature/material.
 card9a     Extended residual format (mfd = -1 only)
    file    The file (MF) to extract data from
    section The section (MT) to extract data from
    zaid    The ZZZAAA value of the residual
    m       The metastable (file = 3, 6) or excited level (file = 9, 10)
             number

 card10
    matd    next mat number to be processed
            matd=0/ terminates groupr run.

---options for input variables----------------------------------

     ign          meaning
     ---          -------
      1           arbitrary structure (read in)
      2           csewg 239-group structure
      3           lanl 30-group structure
      4           anl 27-group structure
      5           rrd 50-group structure
      6           gam-i 68-group structure
      7           gam-ii 100-group structure
      8           laser-thermos 35-group structure
      9           epri-cpm 69-group structure
     10           lanl 187-group structure
     11           lanl 70-group structure
     12           sand-ii 620-group structure
     13           lanl 80-group structure
     14           eurlib 100-group structure
     15           sand-iia 640-group structure
     16           vitamin-e 174-group structure
     17           vitamin-j 175-group structure
     18           xmas nea-lanl
     19           ecco  33-group structure
     20           ecco 1968-group structure
     21           tripoli 315-group structure
     22           xmas lwpc 172-group structure
     23           vit-j lwpc 175-group structure
     24           shem cea 281-group structure
     25           shem epm 295-group structure
     26           shem cea/epm 361-group structure
     27           shem epm 315-group structure
     28           rahab aecl 89-group structure
     29           ccfe   660-group structure  (30 MeV)
     30           ukaea 1025-group structure  (30 MeV)
     31           ukaea 1067-group structure (200 MeV)
     32           ukaea 1102-group structure   (1 GeV)
     33           ukaea  142-group structure (200 MeV)
     34           lanl 618-group structure
     35           apollo 99-group structure
     36           ecco 1962-group structure

     igg          meaning
     ---          -------
      0           none
      1           arbitrary structure (read in)
      2           csewg 94-group structure
      3           lanl 12-group structure
      4           steiner 21-group gamma-ray structure
      5           straker 22-group structure
      6           lanl 48-group structure
      7           lanl 24-group structure
      8           vitamin-c 36-group structure
      9           vitamin-e 38-group structure
     10           vitamin-j 42-group structure

     iwt          meaning
     ---          -------
      1           read in smooth weight function
      2           constant
      3           1/e
      4           1/e + fission spectrum + thermal maxwellian
      5           epri-cell lwr
      6           (thermal) -- (1/e) -- (fission + fusion)
      7           same with t-dep thermal part
      8           thermal--1/e--fast reactor--fission + fusion
      9           claw weight function
     10           claw with t-dependent thermal part
     11           vitamin-e weight function (ornl-5505)
     12           vit-e with t-dep thermal part
     -n           compute flux with weight n
      0           read in resonance flux from ninwt

     mfd          meaning
     ---          -------
      3           cross section or yield vector
      5           fission chi by short-cut method
      6           neutron-neutron matrix (mf4/5)
      8           neutron-neutron matrix (mf6)
     12           photon prod. xsec (photon yields given, mf12)
     13           photon prod. xsec (photon xsecs given, mf13)
     16           neutron-gamma matrix (photon yields given)
     17           neutron-gamma matrix (photon xsecs given)
     18           neutron-gamma matrix (mf6)
         note: if necessary, mfd=13 will automatically change
         to 12 and mfd=16 will automatically change to 17 or 18.
     21           proton production matrix (mf6)
     22           deuteron production (mf6)
     23           triton production (mf6)
     24           he-3 production (mf6)
     25           alpha production (mf6)
     26           residual nucleus (a>4) production (mf6)
     31           proton production matrix (mf4)
     32           deuteron production (mf4)
     33           triton production (mf4)
     34           he-3 production (mf4)
     35           alpha production (mf4)
     36           residual nucleus (a>4) production (mf4)
          note: if necessary, mfd=21-26 will
          automatically change to 31-36.
    1zzzaaam       nuclide production for zzzaaam
                     subsection from file 3
    2zzzaaam       nuclide production for zzzaaam
                     subsection from file 6
    3zzzaaam       nuclide production for zzzaaam
                     subsection from file 9
    4zzzaaam       nuclide production for zzzaaam
                     subsection from file 10
    40000000       fission product production (mtd=18 only)
                     subsection from file 10
     -1            Use extended format (card9a) from the following
                     line, ignoring the rest of card9. Useful when
                     m > 9.

     mtd          meaning
     ---          -------
     -n           process all mt numbers from the previous
                          entry to n inclusive
     221-250      reserved for thermal scattering
     257          average energy
     258          average lethargy
     259          average inverse velocity (m/sec)

     automatic reaction processing options
     -------------------------------------
        3/        do all reactions in file3 on input pendf
        6/        do all matrix reactions in endf dictionary
       10/        do all isotope productions using mf8
       13/        do all photon production cross sections
       16/        do all photon production matrices
       21/        do all proton production matrices
       22/        do all deuteron production matrices
       23/        do all triton production matrices
       24/        do all he-3 production matrices
       25/        do all alpha production matrices
       26/        do all a>4 production matrices

-------------------------------------------------------------------
```

## C.8 GAMINR

```
---input specifications (free format)---------------------------

 card1
    nendf   unit for endf tape
    npend   unit for pendf tape
    ngam1   unit for input ngam tape (default=0)
    ngam2   unit for output ngam tape (default=0)
 card2
    matb    material to be processed
            input materials in ascending order
    igg     gamma group structure option
    iwt     weight function option
    lord    legendre order
    iprint  print option (0/1=minimum/maximum) (default=1)
 card3
    title   run label up to 80 characters (delimited by ',
            ended with /)
 card4      (igg=1 only)
    ngg     number of groups
    egg     ngg+1 group bounds (ev)
 card5      (iwt=1 only)
    wght    weight function as tab1 record
 card6
    mfd     file to be processed
    mtd     section to be processed
    mtname  description of section to be processed
            repeat for all reactions desired
            mfd=0/ terminates this material
            mfd=-1/ is a flag to process all sections present
            for this material  (termination is automatic)
 card7
    matd    next mat number to be processed
            terminate gaminr run with matd=0.

---options for input variables----------------------------------

        igg     meaning
        ---     -------
         0      none
         1      arbitrary structure (read in)
         2      csewg 94-group structure
         3      lanl 12-group structure
         4      steiner 21-group gamma-ray structure
         5      straker 22-group structure
         6      lanl 48-group structure
         7      lanl 24-group structure
         8      vitamin-c 36-group structure
         9      vitamin-e 38-group structure
         10      vitamin-j 42-group structure

        iwt     meaning
        ---     -------
         1      read in
         2      constant
         3      1/e + rolloffs

------------------------------------------------------------------
```

## C.9 ERRORR

```
---input specifications (free format)---------------------------

  card 1
    nendf   unit for endf tape
            (nendf=999: auxiliary option, see "option 999" after
             the weight function options)
    npend   unit for pendf tape
    ngout   unit for input group xsec (gendf) tape
            (if zero, group xsecs will be calculated)
            (if iread eq 2 or if mfcov eq 35 or 40 (see
             card 7), then ngout cannot be zero)
            (modified (DLA, IAEA, 1 Dec 2026): mfcov=31 also with
             ngout=0: nu-bar from mf1 and sigma_f from npend,
             weight sigma_f*phi; the gendf tape is used when it has
             all the mf31 mts (452, 455, 456).  Spontaneous fission
             (no energy dependence): nu-bar and sd printed only.)
            (if mfcov eq 35 (see card 7),
              ngout cannot be zero)
            (added DLA, IAEA, 7 Dec 2026: with mfcov=33 or 34
             (not iread=2), if npend and ngout are both given the
             union-group values have the pendf shape within each
             gendf group, normalized to the gendf group averages
             (the gendf averages are kept); with ngout only they are
             constant within each gendf group and the flux is
             proportional to the width, an approximation when the
             union grid (user groups plus the covariance energies
             of the evaluation) is finer than the gendf groups:
             a message is then given)
            (default=0)
    nout    unit for output covariance tape (default=0)
    nin     unit for input covariance tape (default=0)
            (nin and nout must be both coded or both binary)
    nstan   unit for ratio-to-standard tape (default=0)

  card 2
    matd    material to be processed
    ign     neutron group option
            (ign definition same as groupr, except ign=-1,
            which means read in an energy grid, as in ign=1,
            and supplement this with the endf covariance grid
            within the range of the user-specified energies)
            (default=1)
    iwt     weight function option (default=6)
    iprint  print option (0/1=minimum/maximum) (default=1)
    irelco  covariance form (0/1=absolute/relative) (default=1)

  card 3    (*** REQUIRED for njoy2012 and later ***)
    mprint  print option for group averaging (0/1=min/max)
            (default=0)
    tempin  temperature (default=300)
    ndop    (DLA, IAEA, 2 Dec 2026) doppler broadening of the mf32
            sensitivities of the resolved range (default=0)
            0 = sensitivities at 0 K, relative covariance of 0 K
            >0 = broadened to tempin with the free-gas kernel to
                 +-ndop doppler widths
            <0 = ndop=6 and npg=20
    npg     minimum number of integration points per group for
            ndop>0 (default=20, at most 100)
            (cards 3 and 7 are read from their own line)

---for endf/b version 4 (iverf=4) only--------------------------

  card 4
    nek     number of derived xsec energy ranges
            (if zero, all xsecs are independent)
  card 5    (omit if nek=0)
    ek      nek+1 derived xsec energy bounds
  card 6    (omit if nek=0)
    akxy    derived cross section coefficients, one row/line

---for endf/b version 5 or 6 (iverf=5 or 6) only------------------------

  card 7
    iread   0/1/2=program calculated mts/input mts and eks/
            calculated mts plus extra mat1-mt1 pairs from input
            (default=0)
    mfcov   endf covariance file (31, 33, 34, 35 or 40) to be
            processed (default=33).
            note--contribution to group cross section
            covariances from resonance-parameter uncertainties
            (mf=32) is included when mfcov=33 is specified: always
            in the resolved range; in the unresolved range only
            where mf33 gives no variance (infinite dilution,
            ENDF-102 32.3, item 4a) (DLA, IAEA, 30 Dec 2026).
            (mf=-33) high speed calc for test case
            (mf=333) hight speed calc for test case (faster)
    irespr  processing for resonance parameter covariances
            (mf=32) (default=1)
            0 = area sensitivity method: not available for the
                present formats, irespr=1 is used with a message
            1 = sensitivities by differences (errorj, or sammy
                routines), whatever the name "1% method"
    l       Legendre order for reaction MT (default=1)
            (if mfcov is not 34, legord is ignored)
            (modified (DLA, IAEA, 1 Dec 2026): for mfcov=34, l is
            the highest lab Legendre order of the output, all the
            blocks (l,l1) up to l are given (the lanl code wrote
            only the block (l,l1=ifissp)); default 1 = mu-bar, as
            lanl.  l1 is not used.  For l>1 the tape has, besides
            mf3/mt251 and mf34/mt251 (unchanged, the (1,1) block),
            mf3/mt291 (lab moments a_l, l=1..legord, one list per
            order; l=1 = mt251, l>=2 from mf4 weighted with
            sigma*phi) and mf34/mt291 (blocks (l,l1), l<=l1, of the
            lab moments, from all the mf34 orders, cm->lab with the
            exact U_lk); mt292 and mt254 for mt34=51.  mts 291 and
            292 are not used by ENDF-6 nor by NJOY.  legord is
            limited to the legendre order of mf6/mt34 when it is on
            the gendf tape.  Do not add mt251 to mt291 (the same
            (1,1) block).  irelco=0 advised (a_l can be ~0).)
            (modified (DLA, IAEA, 30 Nov 2026): for l=1 the output
            is the covariance of
            mt251, the elastic mu-bar in the laboratory system,
            obtained from all the mf34/mt2 sub-subsections l,l1>=1
            (cm: cov_lab = U cov_cm U^T; lab: (1,1) directly).
            ngout is optional for mfcov=34 (any mf4 ltt).)
 l1/ifissp  if mfcov is 34: Legendre order for reaction MT1 (default=1)
            if mfcov is 35: matrix to process (default=-1 which means process
            the subsection that includes efmean).  The value
            for ifissp that appears in njoy's standard output
            will equal the subsection containing efmean.
            (if mfcov is not 34 or 35, l1/ifissp is ignored)
    efmean  incident neutron energy (eV).  Process the covar-
            iance matrix subsection whose energy interval in-
            cludes efmean.  if ifissp=-1 and efmean is not
            specified, set efmean=2.e6_kr.  But if there is only
            one subsection, process it and if the input efmean
            was not within this subsection's energy range then
            redefine efmean to equal the average energy for
            this subsection.
            (if mfcov is not 35, efmean is ignored)
    dap     user specified scattering radius uncertainty, given
            as a fraction (i.e., dap=0.1 means 10% uncertainty
            in the scattering radius).  The default value is
            zero.  This variable is only defined for mfcov=33
            and if non-zero will be used in lieu of any data
            that might have been read from the nendf tape.
    ireg    (added DLA, IAEA, 1 Dec 2026) regularization of
            invalid correlation matrices (8th entry of card 7):
            0 = none, warning only (default, lanl values)
            1 = eigenvalue shift of the joint correlation matrix
                R (rows with variance>0, at most 15000):
                R'=(R+delta*I)/(1+delta), delta=x+min(x,epsreg*
                largest), x=-lowest eigenvalue (epsreg=1e-3):
                variances unchanged, every correlation divided by
                1+delta.
            2 = nearest correlation matrix (Higham): the
                correlation matrix nearest to R (Frobenius norm)
                with eigenvalues not below 1e-3 (the mean
                eigenvalue of a correlation matrix is 1) and the
                zero correlations of R kept (none is created);
                variances unchanged, the correlations change
                mostly where R is invalid (rows with variance>0,
                at most 5000; larger: ireg=1, message).  At most
                100 iterations (relative change below 1e-4);
                then, if eigenvalues below 1e-3 remain, the last
                iterate is shifted as in ireg=1 (zeros kept); not
                converged: warning, matrix to use with caution.
                Progress on the terminal every 25 iterations.
            Both: done when the lowest eigenvalue is below -1e-5
            (round-off; before it was -epsreg*largest, so that
            matrices with small negative eigenvalues were left as
            they were: DLA, IAEA, 31 Dec 2026).
            Both: negative variances first taken in absolute
            value (listed) and correlations |r|>1 clipped to +-1;
            the output tape is rewritten.  Joint matrix: for
            mfcov=31, 33, 40 the independent reactions of the run
            (cross-reaction blocks included); the derived ones
            (sums of other reactions, e.g. mt1 and mt4) are
            rebuilt from the regularized independent ones and
            stay the sums of their parts.  For mfcov=34 the
            legendre orders l>=1 of the reaction (the (0,l)
            blocks of il0 are not changed).  Not done for
            mfcov=35 (zero-sum rule) nor for the intermediate
            tape of mfcov=33 with il0=2.  The result is a valid
            matrix, not a corrected evaluation.
            modified (DLA, IAEA, 8 Dec 2026): ireg=1 was the
            shift of each reaction alone (diagonal blocks), which
            left the joint matrix invalid and the derived
            reactions no longer the sums of their parts; ireg=2
            (7 Dec 2026) was the joint shift, now ireg=1.
            Whatever ireg, the correlations |r|>1 of every pair
            of reactions (user groups) are listed (before, only
            the diagonal blocks were checked) (DLA, IAEA, 7 Dec
            2026).
    mt34    (mfcov=34 only; added DLA, IAEA, 1 Dec 2026) mf34
            reaction: 2 = elastic, output mt251 (default, lanl);
            51 = first inelastic level, output mt254 (lab mu-bar
            of mt51, sigma_51*phi weighted; mt254 is not used by
            ENDF-6 nor by NJOY).  It is the 9th entry of card 7
            (e.g. 0 34 1 1 1 0 0 0 51/)
    il0     (mfcov=34 only; added DLA, IAEA, 1 Dec 2026) cross
            section - angle correlation from the mf34 l=0 blocks
            (ENDF-102 34.1-34.3: the magnitude-shape covariances
            are given with a_0; the (0,0) blocks are null, the
            cross section covariances being in mf33).  10th entry
            of card 7.
            0 = not processed (default, lanl)
            1 = the (0,l) blocks, l=1..legord, cov(a_0,a_l(lab)),
                written in mf34/mt291 (mt292) before the (l,l1)
                blocks; cm->lab: sum_k U_lk cov(a_0,a_k), k>=1
                (the magnitude does not depend on the frame)
            2 = covariance of sigma*a_l (l=0..legord, the
                legendre components of the differential cross
                section) under mt295 (mt2) or mt296 (mt51), in mf3
                and mf34 after mt291/292 (DLA, IAEA, 3 Dec 2026):
                  d(sigma a_l) = sigma (a_l x + d a_l), x = dsigma/sigma,
                with cov(x,x) from mf33 (and mf32), cov(x,a_l) from
                the (0,l) blocks and cov(a_l,a_l1) from the (l,l1)
                blocks, combined on the union grid and collapsed
                with phi weights.  Two errorr runs: first mfcov=33
                with il0=2 and the same mt34 (output groups = the
                user groups supplemented with the mf33 and mf34/mt34
                energies, as ign=-1; mf32 included), then mfcov=34
                with il0=2 and that tape on nin (not copied to
                nout).  A (0,l) block with mt1 /= mt34 (correlation
                with another reaction) is not processed (warning).
                mt291/292 then also have l=0: a_0=1 in mf3 and the
                block (0,0) = relative covariance of sigma (mf33 of
                nin, sigma*phi weights), as mt295/296 (absolute,
                combined).

  following cards only if iread eq 1
  card 8
    nmt     no. mts to be processed
    nek     no. derived cross section energy ranges
            (if zero, all xsecs are independent)
            (DLA, IAEA, 31 Dec 2026) the formulas of the file
            (lty=0) are not used with iread=1: a reaction derived
            in the file has zero covariances in their range unless
            they are given here with all their reactions; a message
            and the list of formulas say it.  iread=0 uses them.
  card 8a
    mts     nmt mts, in increasing order
  card 8b   (omit if nek=0)
    ek      nek+1 derived cross section energy bounds
  card 9    (omit if nek=0)
    akxy    derived cross section coefficients, one row/line

  following card only if iread eq 2
  card 10
    mat1    cross-material reaction to be added to
    mt1         covariance reaction list.
            repeat for all mat1-mt1 pairs desired
            terminate with mat1=0.

  following card only if nstan ne 0
  card 11
    matb    standards reaction referenced
    mtb         in matd.
    matc    standards reaction to be
    mtc         used instead.
            repeat for all standard reactions to be redefined.
            terminate with matb=0.
  note.  if matb(1) and mtb(1) are negative, then matc(1) and
    mtc(1) identify a third reaction, correlated with matd thru
    the use of the same standard.  covariances of all reactions
    in matd (which reference the standard) with the reaction
    matc(1)-mtc(1) will be produced.  the standard reaction
    must be identified on card 10 and repeated as the negative
    entries on card 11.  the group xsec tape ngout must include
    all covariance reactions in matd, plus matc(1)-mtc(1).

  card 12a (for ign eq 1 or ign eq -1)
    ngn     number of groups
  card 12b
    egn     ngn+1 group bounds (ev)
  card 13 (for iwt eq 1 only)
    wght    weight function as a tab1 record
  card 13b  analytic flux parameters (iwt=4 only)
    eb      thermal break (ev)
    tb      thermal temperature (ev)
    ec      fission break (ev)
    tc      fission temperature (ev)

 ---options for input variables------------------------------------

      ign          meaning
      ---          -------
       1           arbitrary structure (read in)
      -1           arbitrary structure (read in), supplemented with endf
                   covariance grid
       2           csewg 239-group structure
       3           lanl 30-group structure
       4           anl 27-group structure
       5           rrd 50-group structure
       6           gam-i 68-group structure
       7           gam-ii 100-group structure
       8           laser-thermos 35-group structure
       9           epri-cpm 69-group structure
      10           lanl 187-group structure
      11           lanl 70-group structure
      12           sand-ii 620-group structure
      13           lanl 80-group structure
      14           eurlib 100-group structure
      15           sand-iia 640-group structure
      16           vitamin-e 174-group structure
      17           vitamin-j 175-group structure
      18           xmas nea-lanl
      19           ecco  33-group structure
      20           ecco 1968-group structure
      21           tripoli 315-group structure
      22           xmas lwpc 172-group structure
      23           vit-j lwpc 175-group structure
      24           shem cea 281-group structure
      25           shem epm 295-group structure
      26           shem cea/epm 361-group structure
      27           shem epm 315-group structure
      28           rahab aecl 89-group structure
      29           ccfe   660-group structure  (30 MeV)
      30           ukaea 1025-group structure  (30 MeV)
      31           ukaea 1067-group structure (200 MeV)
      32           ukaea 1102-group structure   (1 GeV)
      33           ukaea  142-group structure (200 MeV)
      34           lanl 618-group structure

      iwt          meaning
      ---          -------
       1           read in smooth weight function
       2           constant
       3           1/e
       4           1/e + fission spectrum + thermal maxwellian
       5           epri-cell lwr
       6           (thermal) -- (1/e) -- (fission + fusion)
       7           same with t-dep thermal part
       8           thermal--1/e--fast reactor--fission + fusion
       9           claw weight function
      10           claw with t-dependent thermal part
      11           vitamin-e weight function (ornl-5505)
      12           vit-e with t-dep thermal part

 ---option 999------------------------------------------------------

  nendf=999 on card 1 does not calculate covariances: it copies an
  ascii endf tape and adds mf33 sections with zero covariances, for
  files that give the resonance parameter covariances (mf32) but no
  mf33 (LANL manual, repository test 20).  The new tape is then the
  nendf of a normal errorr run.  Cards after card 1:
    nitape notape    units of the input and output endf tapes
    mt               one per card, at most 5, ending with 0

--------------------------------------------------------------------
```

## C.10 COVR

```
---input specifications (free format)---------------------------

  card 1
     nin            input tape unit
     nout           output tape unit
                    (default=0=none)
     nplot          viewr output unit
                    (default=0=none)

   ---cards 2, 2', 2a, and 3a for nout.le.0 only (plot option)

  card 2
     icolor         select color or monochrome style
                      0=monochrome (uses cross hatching)
                      1=color background and contours
                      2=color background and contours plus
                        card 2' follows.
                      (default=0)
  card 2' (only when icolor=2)
     nlev,(tlev(i),i=1,nlev)
                    defines the number of correlation matrix
                    intervals and their boundaries.  Zero is
                    assumed as the lower limit of the first
                    boundary, but the User must specify unity
                    as the upper limit of the last boundary.
                    nlev is a positive integer .le. 9.
                    default values (when icolor=1) are:
                      6,0.001,0.1,0.2,0.3,0.6,1.0
  card 2a
     epmin          lowest energy of interest (default=0.)
  card 3a
     irelco         type of covariances present on nin
                    0/1=absolute/relative covariances
                    (default=1)
     ncase          no. cases to be run (maximum=60)
                    (default=1)
     noleg          plot legend option
                    -1/0/1=legend for first subcase only/
                    legend for all plots/no legends
                    (default=0)
     nstart         sequential figure number
                    0/n=not needed/first figure is figure n.
                    (default=1)
     ndiv           no. of subdivisions of each of the
                    gray shades (default=1)

   ---cards 2b, 3b, and 3c for nout gt 0 (library option) only--

  card 2b
     matype         output library matrix option
                    3/4=covariances/correlations
                    (default=3)
     ncase          no. cases to be run (maximum=ncasemx=100)
                    (default=1)
  card 3b
     hlibid         up to 6 characters for identification
  card 3c
     hdescr         up to 21 characters of descriptive
                    information

   ---cards 4 for both options---

  card 4
     mat            desired mat number
     mt             desired mt number
     mat1           desired mat1 number
     mt1            desired mt1 number
                    (default for mt, mat1 and mt1 are 0,0,0
                    meaning process all mts for this mat
                    with mat1=mat)
                    (neg. values for mt, mat1, and mt1 mean
                    process all mts for this mat, except for
                    the mt-numbers -mt, -mat1, and -mt1.  in
                    general, -n will strip both mt=1 and mt=n.
                    -4 will strip mt=1, mt=3, and mt=4, and
                    -62, for example, will strip mt=1, mt=62,
                    mt=63, ... up to and incl. mt=90.)
          repeat card 4 ncase times

 note---if more than one material appears on the input tape,
 the mat numbers must be in ascending order.

--------------------------------------------------------------------
```

## C.11 DTFR

```
---input specifications (free format)---------------------------

 card 1       units
    nin       input unit with data from groupr (binary).
    nout      output unit containing dtf tables (coded).
              (default=0=none)
    npend     input unit with pendf tape for point plots.
              (default=0=none)
    nplot     output plot info for plotr module
              (default=0=none)
 card 2       options
    iprint    print control (0 minimum, 1 maximum)
    ifilm     film control (0/1/2=no/yes with 1 plot per frame/
              yes with 4 plots per frame (default=0)
    iedit     edit control (0/1=in table/separate) (default=0)

       cards 3 through 5 only for iedit=0

 card 3       neutron tables
    nlmax     number of neutron tables desired.
    ng        number of neutron groups
    iptotl    position of total cross section
    ipingp    position of in-group scattering cross section.
    itabl     neutron table length desired.
    ned       number of entries in edit table (default=0).
    ntherm    number of thermal groups (default=0).
  card 3a only for ntherm ne 0
 card 3a      thermal incoherent and coherent mts
    mti       mt for thermal incoherent data
    mtc       mt for thermal coherent data (default=0)
    nlc       no. coherent legendre orders (default=0)
 card 4       edit names
       six character hollerith names for edits for as many
       cards as needed.  there will be iptotl-3 names read.
       each name is delimited with *.
 card 5       edit specifications
       ned triplets of numbers on as many cards as needed.
       positions can appear more than once.
       reaction types can appear more than once.
    jpos      position of edit quantity.
    mt        endf reaction number.
    mult      multiplicity to be used when adding this mt.

       card 6 for iedit=1

 card 6       claw-format tables
    nlmax     number of neutron tables (def=5)
    ng        number of neutron groups (def=30)
              (number of thermal groups is zero)

 card 7       gamma ray tables
    nptabl    number of gamma tables desired (default=0)
    ngp       number of gamma groups (default=0)
 card 8       material description
       one card for each table set desired.
       empty card (/) terminates execution of dtfr.
    hisnam    6-character isotope name
    mat       material number as in endf (default=0)
    jsigz     index number of sigma-zero desired (default=1)
    dtemp     temperature desired (default=300)

-------------------------------------------------------------------
```

## C.12 CCCCR

```
---input specifications (free format)---------------------------

-ccccr-
 card 1 units
    nin      input unit for data from groupr
    nisot    output unit for isotxs (0 if isotxs not wanted)
    nbrks    output unit for brkoxs (0 if brkoxs not wanted)
    ndlay    output unit for dlayxs (0 if dlayxs not wanted)
 card 2 identification
    lprint    print flag (0/1=not print/printed)
    ivers     file version number (default=0)
    huse      user identification (12 characters)
              delimited by *, ended by /.
              (default=blank)
 card 3
    hsetid    hollerith identification of set (12 characters)
              delimited by *, ended by /.
              (default=blank)
 card 4 file control
    ngroup    number of neutron energy groups
    nggrup    number of gamma energy groups
    niso      number of isotopes desire
    maxord    maximum legendre order
    ifopt     matrix blocking option (1/2=blocking by
                               reaction/legendre order)
 card 5 isotope parameters (one card per isotope)
       (first four words are hollerith, up to six characters
       each, delimited by *)
    hisnm     hollerith isotope label
    habsid    hollerith absolute isotope label
    hident    identifier of data source library (endf)
    hmat      isotope identification
    imat      numerical isotope identifier (endf mat number)
    xspo      average potential scattering cross sect. (brkoxs)

-cisotx- (only if nisot.gt.0)
 card 1 file control
    nsblok    subblocking option for scattering matrix
              (1 or ngrup sub-blocks allowed)
    maxup     maximum number of upscatter groups (always zero)
    maxdn     maximum number of downscatter groups
    ichix     fission chi representation
                   -1   vector (using groupr flux)
                    0   none
                   +1   vector (using input flux)
                .gt.1   matrix
 card 2 chi vector control (ichix=1 only)
    spec      ngroup flux values used to collapse the groupr
              fission matrix into a chi vector
 card 3 chi matrix control (ichix.gt.1 only)
    spec      ngroup values of spec(i)=k define the range of
              groups i to be averaged to obtain spectrum k.
              index k ranges from 1 to ichi.
              the model flux is used to weight each group i.
 card 4 isotope control (one card per isotope)
    kbr       isotope classification
    amass     gram atomic weight
    efiss     total thermal energy/fission
    ecapt     total thermal energy/capture
    temp      isotope temperature
    sigpot     average effective potential scattering
    adens     density of isotope in mixture

-cbrkxs- (only if nbrks.gt.0)
 card 1 (2i6) file data
    nti       number of temperatures desired
              (-n means accept first n temperatures)
    nzi       number of sigpo values desire
              (-n means accept first n dilution factors)
 card 2 (not needed if nti.lt.0)
    atem(nti) values of desired temperatures
 card 3 (not needed if nzi.lt.0)
    asig(nzi) values of desired sigpo

-cdlayx-- no input required

--------------------------------------------------------------------
```

## C.13 MATXSR

```
---input specifications (free format)---------------------------

 card 1 units
   ngen1     input unit for data from groupr
   ngen2     input unit for data from gaminr
   nmatx     output unit for matxs
   ngen3     incident proton data from groupr (default=0)
   ngen4     incident deuteron data from groupr (default=0)
   ngen5     incident triton data from groupr (default=0)
   ngen6     incident he3 data from groupr (default=0)
   ngen7     incident alpha data from groupr (default=0)
   ngen8     photonuclear data from groupr (default=0)
 card 2 user identification
   ivers     file version number (default=0)
   huse      user id (up to 16 characters, delimited by *,
             ended by /) (default=blank)
 card 3 file control
   npart     number of particles for which group
                structures are given
   ntype     number of data types in set
   nholl     number of cards to be read for hollerith
             identification record.
   nmat      number of materials desired
 card 4 set hollerith identification
   hsetid    hollerith identification of set
             (each line can be up to 72 characters,
             delimited with *, ended by /)
 card 5 particle identifiers
   hpart     hollerith identifiers for particles
             (up to 8 characters each)
 card 6 energy groups
   ngrp      number of groups for each particle
 card 7 data type identifiers
   htype     hollerith identifiers for data types
             (up to 8 characters each)
 card 8 input particle ids
   jinp     input particle id for each data type
 card 9 output particle ids
   joutp    output particle id for each data type
 card 10 material data (one card per material)
   hmat      hollerith material identifier
             (up to 8 characters each)
   matno     integer material identifier
             (endf mat number)
   matgg     mat number for photoatomic data
             (default=100*(matno/100) as in endf-6)

-------------------------------------------------------------------
```

## C.14 RESXSR

```
  User input:

   card 1   units
      nout     output unit

   card 2   control
      nmat     number of materials
      maxt     max. number of temperatures
      nholl    number of lines of descriptive comments
      efirst   lower energy limit (ev)
      elast    upper energy limit
      eps      thinning tolerance

   card 3   user id
      huse     hollerith user identification (up to 16 chars)
      ivers    file version number

   card 4   descriptive data (repeat nholl times)
      holl     line of hollerith data (72 chars max)

   card 5   material specifications (repeat nmat times)
      hmat     hollerith name for material (up to 8 chars)
      mat      endf mat number for material
      unit     njoy unit number for pendf data

  The RESXS format specification follows:

***********************************************************************
               proposed 09/24/90                                      -
                                                                      -
f           resxs                                                     -
e           resonance cross section file                              -
                                                                      -
n                       this file contains pointwise cross            -
n                       sections for the epithermal resonance         -
n                       range to be used for hyper-fine flux          -
n                       calculations.  elastic, fission, and          -
n                       capture cross sections are given vs           -
n                       temperature.  linear interpolation is         -
n                       assumed.                                      -
                                                                      -
n           formats given are for file exchange only                  -
                                                                      -
***********************************************************************


-----------------------------------------------------------------------
s          file structure                                             -
s                                                                     -
s              record type                       present if           -
s              ==============================    ===============      -
s              file identification                 always             -
s              file control                        always             -
s              set hollerith identification        always             -
s              file data                           always             -
s                                                                     -
s   *************(repeat for all materials)                           -
s   *          material control                    always             -
s   *                                                                 -
s   * ***********(repeat for all cross section blocks)                -
s   * *        cross section block                 always             -
s   * ***********                                                     -
s   *************                                                     -
                                                                      -
-----------------------------------------------------------------------


-----------------------------------------------------------------------
r           file identification                                       -
                                                                      -
l    hname,(huse(i),i=1,2),ivers                                      -
                                                                      -
w    1+3*mult                                                         -
                                                                      -
b    format(4h ov ,a8,1h*,2a8,1h*,i6)                                 -
                                                                      -
d    hname         hollerith file name  - resxs -  (a8)               -
d    huse          hollerith user identifiation    (a8)               -
d    ivers         file version number                                -
d    mult          double precision parameter                         -
d                       1- a8 word is single word                     -
d                       2- a8 word is double precision word           -
                                                                      -
-----------------------------------------------------------------------


-----------------------------------------------------------------------
r           file control                                              -
                                                                      -
l    efirst,elast,nholl,nmat,nblok
                                                                      -
w    5                                                                -
                                                                      -
b    format(4h 1d ,2i6)                                               -
                                                                      -
d    efirst      lowest energy on file (ev)                           -
d    elast       highest enery on file (ev)                           -
d    nholl       number of words in set hollerith                     -
d                    identification record                            -
d    nmat        number of materials on file                          -
d    nblok       energy blocking factor                               -
                                                                      -
-----------------------------------------------------------------------


-----------------------------------------------------------------------
r           set hollerith identification                              -
                                                                      -
l    (hsetid(i),i=1,nholl)                                            -
                                                                      -
w    nholl*mult                                                       -
                                                                      -
b    format(4h 2d ,8a8/(9a8))                                         -
                                                                      -
d    hsetid      hollerith identification of set (a8)                 -
d                 (to be edited out 72 characters per line)           -
                                                                      -
-----------------------------------------------------------------------


-----------------------------------------------------------------------
r          file data                                                  -
                                                                      -
l    (hmatn(i),i=1,nmat),(ntemp(i),i=1,nmat),(locm(i),i=1,nmat)       -
                                                                      -
w    (mult+2)*nmat                                                    -
                                                                      -
b    format(4h 3d ,8a8/(9a8))      hmatn                              -
b    format(12i6)                  ntemp,locm                         -
                                                                      -
d    hmatn(i)    hollerith identification for material i              -
d    ntemp(i)    number of temperatures for material i                -
d    locm(i)     location of material i                               -
                                                                      -
-----------------------------------------------------------------------


-----------------------------------------------------------------------
r          material control                                           -
                                                                      -
l    hmat,amass,(temp(i),i=1,ntemp),nreac,nener                       -
                                                                      -
w    mult+3+ntemp                                                     -
                                                                      -
b    format(4h 6d ,a8,1h*,1p1e12.5/(6e12.5))     hmat,temp            -
b    format(2i6)                                 nener,blok           -
                                                                      -
d    hmat        hollerith material identifier                        -
d    amass       atomic weight ratio                                  -
d    temp        temperature values for this material                 -
d    nreac       number of reactions for this material                -
d                  (3 for fissionable, 2 for nonfissionable)          -
d    nener       number of energies for this material                 -
                                                                      -
-----------------------------------------------------------------------


-----------------------------------------------------------------------
r          cross section block                                        -
                                                                      -
l    (xsb(i),i=1,imax)                                                -
                                                                      -
c    imax=3*ntemp*(number of energies in the block)                   -
                                                                      -
w    imax                                                             -
                                                                      -
b    format(4h 8d ,1p5e12.5/(6e12.5))                                 -
                                                                      -
d    xsb(i)      data for a block of nblok or fewer point energy      -
d                values.  the data values given for each energy       -
d                are nelas, nfis, and ng at temp(1), followed by      -
d                nelas, nfis, and ng at temp(2), and so on.           -
                                                                      -
-----------------------------------------------------------------------
```

## C.15 ACER

```
---input specifications (free format)---------------------------

 card 1
    nendf    unit for input endf tape
    npend    unit for input pendf tape
    ngend    unit for input multigroup photon data
    nace     unit for output ace tape
    ndir     unit for output mcnp directory
 card 2
    iopt     type of acer run option
               1   fast data
               2   thermal data
               3   dosimetry data
               4   photo-atomic data
               5   photo-nuclear data
               7   read type 1 ace files to print or edit
               8   not available (type 2 ace files: use type 1)
                set iopt negative for mcnpx format
    iprint   print control (0 min, 1 max, default=1)
    itype    ace output type (1 or 2, default=1)
    suff     id suffix for zaid (default=.00)
    nxtra    number of iz,aw pairs to read in (default=0)
    izaopt   the zaid option
               0   use za in the zaid regardless of the metastable state
                   of the nuclide (default)
               1   use the metastable zaid rules (MCNP 6.3 or lower):
                     - use za for ground state nuclides
                     - use za + 300 + s * 100 for metastable
                       nuclides
                   Am242 and Am242m are exceptions to this rule, for
                   these we use 95642 and 95242 respectively
             this option only affects fast and photonuclear files when
             they are created by acer (iopt = 1 and iopt = 5)
 card 3
    hk       descriptive character string (70 char max)
             delimited by quotes
 card 4 (nxtra.gt.0 only)
    iz,aw    nxtra pairs of iz and aw

    --- fast data (iopt=1 only) ---

 card 5
    matd     material to be processed
    tempd    temperature desired (kelvin) (default=300)
 card 6
    newfor   use new cumulative angle distributions,
               law 61, and outgoing particle distributions.
               (0=no, 1=yes, default=1)
    iopp     detailed photons (0=no, 1=yes, default=1)
    ismooth  switch on/off smoothing operation (1/0, default=1=on)
               set ismooth to 1 to cause extension of mf6 cm
               distributions to lower energies using a sqrt(E)
               shape, to extend delayed neutron distributions as
               sqrt(E) to lower energies, and to add additional
               points above 10 Mev to some fission spectra assuming
               an exponential shape.  otherwise, use ismooth=0.
               NOTE:  ismooth=0 is the default value in njoy99.
    no7      mf6/law=7 conversion option
               no7=1 convert law=7 to law61 (default)
               no7=0 convert law=7 to law67
    icpel    incident charged particles, elastic tables ltp>=12:
             interpolation between the tabulated cosines
               icpel=0 monotone cubic (pchip) of sigma_e/sigma_c
                       (default)
               icpel=1 ENDF-102 interpolation law of p_ni (pchip
                       only where the law gives sigma_e<0)
             (DLA, IAEA, 23 Oct 2026)
    no61     mf6/law=1 (cm, lang=1 or >=11) conversion option
               no61=0 law 61 (default, as NJOY2016)
               no61=1 law 67 in the laboratory for incident
                      charged particles
               no61=2 also for the charged-particle products
                      of incident neutrons
             (DLA, IAEA, 28 Nov 2026; mf6/law=6 that law 66 cannot
             represent, two-step reactions or npsx outside 3-5, is
             always written as law 67 in the laboratory)
 card 7
  type of thinning is determined by sign of thin(1)
  (pos. or zero/neg.=energy skip/integral fraction)
  (all entries defaulted=no thinning)
    thin(1)  e1 energy below which to use all energies (ev)
             or iwtt weighting option (1=flat,2=1/e)
             (1/e actually has weight=10 when e lt .1)
    thin(2)  e2 energy above which to use all energies
             or target number of points
    thin(3)  iskf skip factor--use every iskf-th energy
             between e1 and e2, or rsigz reference sigma zero

   --- thermal data (iopt=2 only) ---

 card 8
    matd     material to be processed
    tempd    temperature desired (kelvin) (default=300)
    tname    thermal zaid name ( 6 char max, no default: give it)
    nza      number of moderator component za values (default=3, max=16)
 card 8a
    iza      moderator component za values (up to a maximum of 16 values,
             must be terminated by /)
 card 9
    mti      mt for thermal incoherent data
    nbint    number of bins for incoherent scattering (default=16)
    mte      mt for thermal elastic data
    ielas    0/1/2=coherent elastic/incoherent elastic/mixed elastic
    nmix     number of atom types in mixed moderator
             (default=1, not mixed)
             (example, 2 for beo or c6h6)
    emax     maximum energy for thermal treatment (ev)
             (default=1000.=determined from mf3, mti)
    iwt      weighting option
             0/1/2=variable/constant/tabulated (default=variable)

   --- dosimetry data (iopt=3 only) ---

 card 10
    matd     material to be processed
    tempd    temperature desired (kelvin) (default=300)

   --- photo-atomic data (iopt=4 only) ---

 card 11
    matd     material to be processed
             photoatomic data on nendf
             atomic relaxation data on npend

   --- photo-nuclear data (iopt=5 only) ---

 card 11
    matd     material to be processed

   --- print or edit existing files (iopt=7-8) ---

    No additional input cards are required.  Mount the old
    ace tape on "npend".  The code can modify zaid, hk and
    the (iz,aw) list; the file is written as type 1.  Use suff<0
    to leave the old zaid unchanged.  Use just "/" on
    card 3 to leave the comment field hk unchanged.  Use
    nxtra=0 to leave the old iz,aw list unchanged.

    Exhaustive consistency checks are automatically made on
    the input file.  If ngend.ne.0, a set of standard ACE plots
    are prepared on unit ngend as plotr input instructions.

--------------------------------------------------------------------
```

## C.16 POWR

```
---input specifications (free format)---------------------------

 card 1
    ngendf  unit for input gout tape
    nout    unit for output tape
 card 2
    lib     library option (1=fast, 2=thermal, 3=cpm)
    iprint  print option (0=minimum, 1=maximum)
            (default=0)
    iclaps  group collapsing option (0=collapse from 185 group
            to desired group structure, 1=no collapse)
            (default=0)

---for lib=1----------------------------------------------------

 card 3
    matd    material to be processed
            if matd lt 0, read-in absorption data only for
            this material with mat=abs(matd) directly from
            input deck (see card 6)
   following three parameters irrelevant for matd lt 0
    rtemp   reference temperature (degrees kelvin)
            (default=300  k)
    iff     f-factor option
            (0/1=do not calculate f-factors/calculate if found)
            (default=1)
    nsgz    no. of sigma zeroes to process for this material
            (default=0=all found on input tape)
    izref   ref. sigzero for elastic matrix (default=1)
 cards 4 and 5 for normal run only (matd gt 0)
 card 4
    word    description of nuclide (up to 16 characters,
            delimited with *, ended with /)  (default=blank)
 card 5
    fsn     title of fission spectrum (up to 40 characters,
            delimited with *, ended with /0  (default=blank)
             delimited with *, ended with /)  (default=blank)
 card 6 for reading in absorption data only
    abs     ngnd absorption values (default values=0)
 repeat cards 3 through 6 for each material desired.
 terminate with matd=0/ (i.e., a 0/ card).

---for lib=2----------------------------------------------------

 card 3
    matd    material to be processed
    idtemp  temperature id (default=300  k)
    name    hollerith name of isotope (up to 10 characters,
            delimited with *, ended with /)  (default=blank)
 card 4     default for all values=0.
    itrc    transport correction option (0 no, 1 yes)
    mti     thermal inelastic mt
    mtc     thermal elastic mt
 card 5     default for all values=0.
    xi
    alpha
    mubar
    nu
    kappa fission
    kappa capture
    lambda
    sigma s   if 0, set to scattering cross section at group 35
 repeat cards 3 thru 5 for each material and temperature desired
 (maximum number of temperatures allowed is 7.)
 terminate with matd=0/ (i.e., a 0/ card).

---for lib=3----------------------------------------------------

 card 3
    nlib    number of library.
    idat    date library is written (i format).
    newmat  number of materials to be added.
    iopt    add option (0=mats will be read in,
                        1=use all mats found on ngendf).
    mode    0/1/2=replace isotope(2) in cpmlib/
                   add/create a new library (default=0)
    if5     file5 (burnup data) option
            0/1/2=do not process file5 burnup data/
                   process burnup data along with rest of data/
                   process burnup data only (default=0)
            (default=0)
    if4     file4 (cross section data) option
            0/1=do not process/process
            (default=1)
 card 4 for iopt=0 only
    mat     endf mat number of all desired materials.
            for materials not on gendf tape, use ident for mat.
            if mat lt 0, add 100 to output ident
            (for second isomer of an isotope)
 card 5
    nina    nina indicator.
            0/1/2/3=normal/
                  no file2 data, calculate absorption in file4/
                  no file2 data, read in absorption in file4/
                  read in all file2 and file4 data.
    ntemp   no. of temperatures to process for this material
            (default=0=all found on input tape)
    nsigz   no. of sigma zeroes to process for this material
            (default=0=all found on input tape)
    sgref   reference sigma zero
    following 2 parameters are for nina=0 or nina=3.
    ires    resonance absorber indicator (0/1=no/yes)
    sigp    potential cross section from endf.
    following 5 parameters are for ntapea=0 only
    mti     thermal inelastic mt
    mtc     thermal elastic mt
    ip1opt  0/1=calculate p1 matrices/
                correct p0 scattering matrix ingroups.
  ******if a p1 matrix is calculated for one of the isotopes
        having a p1 matrix on the old library, file 6 on the
        new library will be completely replaced.******
    inorf   0/1=include resonance fission if found/
                do not include
    following two parameters for mode=0 only
    pos     position of this isotope in cpmlib
    posr    (for ires=1) position of this isotope in resonance
            tabulation in cpmlib
  repeat card 5 for each nuclide.
 following three cards are for if5 gt 0 only
 card 6
    ntis    no. time-dependent isotopes
    nfis    no. fissionable burnup isotopes
 card 7
    identb  ident of each of the nfis isotopes
 card 8
    identa  ident of time-dependent isotope
    decay   decay constant (default=0.)
    yield   nfis yields (default=0.)
  repeat card 8 for each of the ntis isotopes.
 card 9 for if5=2 only
    aw      atomic weight
    indfis  fission indicator
    ntemp   no. temperatures on old library
  repeat card 9 for each of the ntis isotopes.
 card 10
    lambda  resonance group goldstein lambdas
  ******remember that the 69-group structure has 13 resonance
        groups while the collapsed 185-group structure has 15.
        use a slash at end of each line of card 10 input.******
  repeat card 10 for each nuclide having nina=0, nina=3, or
                     ires=1.
 cards 11 and 11a for nuclides having nina=3 only.
 card 11
    resnu    nrg nus values to go with the lambda values
 card 11a
    tot      nrg total xsec values to go with the lambda values
  read cards 11 and 11a for each nuclide having nina=3.
 cards 12 for nina gt 2 only
    aw      atomic weight
    temp    temperature
    fpa     ngnd absorption values (default=0.)
 cards 12a, 12b, 12c for nuclides having nina=3 only.
 card 12a
    nus      ngnd nus values
    fis      ngnd fission values
    xtr      ngnd transport values
 card 12b
    ia       group.  0 means no scattering from this group
    l1       lowest group to which scattering occurs
    l2       highest group to which scattering occurs
 card 12c  for ia gt 0 only
    scat     l2-l1+1 scattering values
  repeat card 12b and 12c for each group
 repeat cards 12 for each of the nina gt 2 nuclides

--------------------------------------------------------------------
```

## C.17 WIMSR

```
---input specifications (free format)----

 card 1
    ngendf  unit for input gendf tape
    nout    unit for output wims tape

 card 2
    iprint  print option
               0=minimum (default)
               1=regular
               2=1+intermediate results
    iverw   wims version
               4=wims-d (default)
               5=wims-e
    igroup  group option
               0=69 groups (default)
               9=user's choice

 card 2a  (igroup.eq.9 only)
    ngnd    number of groups
    nfg     number of fast groups
    nrg     number of resonance groups
    igref   reference group (default is last fast group)

 card 3
    mat     endf mat number of the material to be processed
    nfid    not used
    rdfid   identification of material for the wims library
    iburn   burnup data option
              -1=suppress printout of burnup data
               0=no burnup data is provided (default)
               1=burnup data is provided in cards 5 and 6

 card  4
    ntemp   no. of temperatures to process for this material
            in the thermal energy range
               (0=all found on input tape)
    nsigz   no. of sigma zeroes to process for this material
               (0=all found on input tape)
    sgref   reference sigma zero
               (.ge. 1.e10 to select all cross sect. at inf.dil.*
                           but fully shielded elastic x-sect,
                .lt. 1.e10 to select all x-sect at inf.dil.
                =sig0      from the list on groupr input to
                           select all x-sect. at that sig0)
    ires    resonance absorber indicator
               0=no resonance tables
              >0=ires temperatures processed
    sigp    potential cross section from endf.
               (if zero, replace by the elastic cross section)
    mti     thermal inelastic mt (default=0=none)
    mtc     thermal elastic mt (default=0=none)
    ip1opt  include p1 matrices
               0=yes
               1=no, correct p0 ingroups (default)
    inorf   resonance fission (if found)
               0=include resonance fission (default)
               1=do not include
    isof    fission spectrum
               0=do not include fission spectrum (default)
               1=include fission spectrum
    ifprod  fission product flag
               0=not a fission product (default)
               1=fission product, no resonance tables
               2=fission product, resonance tables
    jp1     transport correction neutron current spectrum flag
               0=use p1-flux for transport correction (default)
              >0=read in jp1 values of the neutron current
                   spectrum from input

   the following cards 5 and 6 are for iburn gt 0 only
 card  5
    ntis    no. of time-dependent isotopes
            for burnable materials ntis=2
            for fissile materials ntis>2 when fission product
            yields are given.
    efiss   energy released per fission

 card  6a
    identa  ident of capture product isotope
    yield   yield of product identa from capture

 card  6b
    identa  ident of decay product isotope (zero if stable)
    lambda  decay constant (s-1)

 card  6c  (repeated ntis-2 times, if necessary)
    identa  ident of fission product isotope
    yield   fission yield of identa from burnup of mat

 card  7
    lambda  resonance-group goldstein lambdas (13 for
            default 69-group structure, nrg otherwise).

 card  8    (only when jp1>0)
    p1flx   current spectrum (jp1 entries read, the rest are
            set with the default p1-flux calculated by njoy).
--------------------------------------------------------------------
```

## C.18 PLOTR

```
---input--------------------------------------------------------

  card 0
     nplt          unit for output plot commands
     nplt0         unit for input plot commands
                     default=0=none
                     output plot commands are appended
                     to the input plot commands, if any.
  card 1
     lori          page orientation (def=1)
                    0  portrait (7.5x10in)
                    1  landscape (10x7.5in)
     istyle        character style (def=2)
                     1 = roman
                     2 = swiss
     size          character size option
                     pos = height in page units
                     neg = height as fraction of subplot size
                     (default=0.30)
     ipcol         page color (def=white)
                    0=white
                    1=navajo white
                    2=blanched almond
                    3=antique white
                    4=very pale yellow
                    5=very pale rose
                    6=very pale green
                    7=very pale blue

 -----repeat cards 2 through 13 for each curve-----

  card 2
     iplot         plot index
                     99 = terminate plotting job
                      1 = new axes, new page
                     -1 = new axes, existing page
                      n = nth additional plot on existing axes
                     -n = start a new set of curves using
                          the alternate y axis
                     default = 1
     iwcol         window color (def=white)
                    color list same as for ipcol above
     factx         factor for energies (default=1.)
     facty         factor for cross-sections (default=1.)
     xll,yll       lower-left corner of plot area
     ww,wh,wr      window width, height, and rotation angle
                   (plot area defaults to one plot per page)

 -----cards 3 thru 7 for iplot = 1 or -1 only-----

  card 3
     t1            first line of title
                   60 characters allowed.
                   default=none

  card 3a
     t2            second line of title
                   60 characters allowed.
                   default=none

  card 4
     itype         type for primary axes
                     1 = linear x - linear y
                     2 = linear x - log y
                     3 = log x - linear y
                     4 = log x - log y
                     set negative for 3d axes
                     default=4
     jtype         type for alternate y axis or z axis
                     0 = none
                     1 = linear
                     2 = log
                     default=0
     igrid         grid and tic mark control
                     0 = no grid lines or tic marks
                     1 = grid lines
                     2 = tic marks on outside
                     3 = tic marks on inside
                     default=2
     ileg          option to write a legend.
                     0 = none
                     1 = write a legend block with upper left
                         corner at xtag,ytag (see below)
                     2 = use tag labels on each curve with
                         a vector from the tag to the curve
                     default=0
     xtag          x coordinate of upper left corner
                   of legend block
     ytag          y coord of upper left corner
                   default=upper left corner of plot

  card 5
     el            lowest energy to be plotted
     eh            highest energy to be plotted
     xstep         x axis step
                   default = automatic scales
                   (default all 3, or none)
                   (the actual value of xstep is
                       ignored for log scales)

  card 5a
     xlabl         label for x axis
                   60 characters allowed.
                    default="energy (ev)"

  card 6
     yl            lowest value of y axis.
     yh            highest value of y axis.
     ystep         step for y ayis (linear scales only)
                   default = automatic scales
                   (default all 3, or none)
                   (the actual value of ystep is
                       ignored for log scales)

  card 6a
     ylabl         label for y axis
                   60 characters allowed.
                    default="cross section (barns)"

  card 7   (jtype.gt.0 only)
     rbot          lowest value of secondary y axis or z axis
     rtop          highest value of secondary y axis or z axis
     rstep         step for secondary y axis or z axis
                   default for last three = automatic

  card 7a  (jtype.gt.0 only)
     rl            label for alternate y axis or z axis
                   60 characters allowed.
                   default=blank

  -----cards 8 thru 9 are always given-----

  card 8
     iverf         version of endf tape
                     set to zero for data on input file
                       and ignore rest of parameters on card
                     set to 1 for gendf data
     nin           input tape
                   can change for every curve if desired.
     matd          desired material
     mfd           desired file
     mtd           desired section
                    mtd=0 means loop over all reactions in mfd
                    (usually one page per mt, but for mf=3,
                    resonance reactions may have several pages)
     temper        temperature for endf data (degK, default=0.)
     nth,ntp,nkh   see below (defaults=1)

       special meanings for nth,ntp,nkh for file 3 or 5 data
            nth   number of subsection to plot
              (works for isomer prod, delayed n, etc.)
            ntp   special features
                  1 for regular plots (default)
                  2 for percent difference plots
                     read a second "card 8" for percent diff
                     of second curve with respect to first
                  3 for ratio plots
                     read a second "card 8" for ratio
                     of second curve to first
            nkh   not used

       special meanings for nth for file 4 Legendre data
            nth   index for Legendre coefficient (p1, p2, ...)

       special meanings for nth,ntp,nkh for file 6 data
            nth   index for  incident energy
            ntp   number of dep. variable in cyle to plot
                  (or angle number for law 7)
            nkh   number of outgoing particle to plot

       special meanings for nth,ntp,nkh for gendf mf=3 data
            nth=0 for flux per unit lethargy
            nth=1 for cross section (default)
            ntp=1 for infinite dilution (default)
            ntp=2 for next lowest sigma-zero values, etc.
                  set ntp negative for self-shielding factor
            ntp=21,22,...
                  like 1,2,... except read another source
                  and compute percent difference
            ntp=41,42,...
                  like 1,2,... except read another source
                  and compute ratio
            ntp=-21,-22,...
                  like -1,-2,... except read another source
                  and compute percent difference
            ntp=-41,-42,...
                  like -1,-2,... except read another source
                  and compute ratio
            nkh=1 for p0 weighting (default)
            nkh=2 for p1 weighting (total only)

       special meaning for nth for gendf mf=6 data
            nth=1 plot 2-d spectrum for group 1
            nth=2 plot 2-d spectrum for group 2
              etc.
        no special flags are needed for mf=6 3d plots

      special meanings for nth and ntp for mf7 plots
           nth is index for indep. variable (alpha or beta)
           ntp=1 selects alpha as indep. variable (default)
           ntp=2 selects beta as indep. variable
           nkh=1 selects normal s(alpha,beta)
           nkh=2 selects script s(alpha,-beta)
           nkh=3 selects script s(alpha,beta)

      additional guidance for ratio (ntp=3 on card 8) plotting of
      mf=3 endf or pendf data:
       - if both cross sections are zero, the ratio is defined to be
         unity.
       - if ntp=3 and mtd=0, then mtd2 is set to zero regardless of
         its value on card 8a.
       - if mtd=0 and y-axis limits (card 6) were specified, then
         those limits will apply to all plots.  For selected mt's
         both linear-linear and log-linear plots will be produced.
       - if mtd=0 and y-axis limits (card 6) are not given, then
         y-axis limits are determined internally.  For selected mt's
         both linear-linear and log-log plots will be produced.

 -----cards 9 and 10 for 2d plots only-----

  card 9
     icon          symbol and connection option
                     0 = points connected, no symbols
                    -i = points not connected, symbol at every
                         ith point
                     i = points connected, symbol at every ith
                         points
                     default=0
     isym          no. of symbol to be used
                     0 = square
                     1 = octagon
                     2 = triangle
                     3 = cross
                     4 = ex
                     5 = diamond
                     6 = inverted triangle
                     7 = exed square
                     8 = crossed ex
                     9 = crossed diamond
                     10 = crossed octagon
                     11 = double triangle
                     12 = crossed square
                     13 = exed octagon
                     14 = triangle and square
                     15 = filled circle
                     16 = open circle
                     17 = open square
                     18 = filled square
                     default=0
     idash         type of line to plot
                     0 = solid
                     1 = dashed
                     2 = chain dash
                     3 = chain dot
                     4 = dot
                     default=0
     iccol         curve color (def=black)
                     0=black
                     1=red
                     2=green
                     3=blue
                     4=magenta
                     5=cyan
                     6=brown
                     7=purple
     ithick        thickness of curve (def=1)
                     0 = invisible (for shaded areas)
     ishade        shade pattern
                     0 = none
                     1 to 10 = 10% to 100% gray
                     11 to 20 = 45 deg right hatching
                     21 to 30 = 45 deg left hatching
                     31 to 40 = 45 deg cross hatching
                     41 to 50 = shades of green
                     51 to 60 = shades of red
                     61 to 70 = shades of brown
                     71 to 80 = shades of blue
                     default=0

  card 10  ---ileg.ne.0 only---
     aleg          title for curve tag or legend block
                   60 characters allowed.
                   default=blank

  card 10a  ---ileg.eq.2 only---
     xtag          x position of tag title
     ytag          y position of tag title
     xpoint        x coordinate of vector point
                    (.le.0 to omit vector)

 -----card 11 for 3d plots only-----

  card 11
     xv,yv,zv      abs. coords of view point
                   defaults=15.,-15.,15.
     x3,y3,z3      abs. sides of work box volume
                   defaults=2.5,6.5,2.5

         set x3 or y3 negative to flip the order of the
         axis on that side of the work box.

  -----cards 12 thru 13 for iverf = 0 only-----

  card 12
     nform          format code for input data
                    0 = free format input with
                    optional x and y error bars

  card 13   ---nform = 0 only---
     xdata          dependent value
                    terminate with empty card (/)
     ydata          independent value
     yerr1          lower y error limit
                    no y error bar if zero
     yerr2          upper y error limit
                    if zero, equals yerr1
     xerr1          x left error limit
                    no x error bar if zero
     xerr2          x right error limit
                    if zero, equals xerr1


 all curves contain at least 10 points per decade (see delta).
 code can plot curves containing fewer than 10000 points (see
 max) without thinning.  curves with more points are thinned
 based on a minimum spacing determined from max and the
 length of the x axis.

--------------------------------------------------------------------
```

## C.19 VIEWR

```
---input--------------------------------------------------------

  card 1
     infile        input file
     nps           postscript output file

---data file format---------------------------------------------

  card 1
     lori          page orientation (def=1)
                    0  portrait (7.5x10in)
                    1  landscape (10x7.5in)
     istyle        character style (def=2)
                     1  roman
                     2  swiss
     size          character size option
                     pos = height in page units
                     neg = height as fraction of subplot size
                       (default=.30)
     ipcol         page color (def=white)
                    0=white
                    1=navajo white
                    2=blanched almond
                    3=antique white
                    4=very pale yellow
                    5=very pale rose
                    6=very pale green
                    7=very pale blue

 -----repeat cards 2 through 13 for each curve-----

  card 2
     iplot         plot index
                     99 = terminate plotting job
                      1 = new axes, new page
                     -1 = new axes, existing page
                      n = nth additional plot on existing axes
                     -n = start a new set of curves using
                          the alternate y axis
                     default = 1
     iwcol         window color (def=white)
                    color list same as for ipcol above
     factx         factor for energies (default=1.)
     facty         factor for cross-sections (default=1.)
     xll,yll       lower-left corner of plot area
     ww,wh,wr      window width, height, and rotation angle
                   (plot area defaults to one plot per page)

 -----cards 3 thru 7 for iplot = 1 or -1 only-----

  card 3
     t1            first line of title
                   80 characters allowed.
                   default=none

  card 3a
     t2            second line of title
                   80 characters allowed.
                   default=none

  card 4
     itype         type for primary axes
                     1 = linear x - linear y
                     2 = linear x - log y
                     3 = log x - linear y
                     4 = log x - log y
                     set negative for 3d axes
                     0 = no plot, titles only
                     default=4
     jtype         type for alternate y axis or z axis
                     0 = none
                     1 = linear
                     2 = log
                     default=0
     igrid         grid and tic mark control
                     0 = no grid lines or tic marks
                     1 = grid lines
                     2 = tic marks on outside
                     3 = tic marks on inside
                     default=2
     ileg          option to write a legend.
                     0 = none
                     1 = write a legend block with upper left
                         corner at xtag,ytag (see below)
                     2 = use tag labels on each curve with
                         a vector from the tag to the curve
                     default=0
     xtag          x coordinate of upper left corner
                   of legend block
     ytag          y coord of upper left corner
                   default=upper left corner of plot

  card 5
     xmin          lowest energy to be plotted
     xmax          highest energy to be plotted
     xstep         x axis step
                   default = automatic scales
                   (for linear, give all 3, or none)
                   (for log, give first 2, or none)

  card 5a
     xlabl         label for x axis
                   80 characters allowed.
                   (default = no label, no numbering)

  card 6
     ymin          lowest value of y axis.
     ymax          highest value of y axis.
     ystep         step for y ayis (linear scales only)
                   default = automatic scales
                   (for linear, give all 3, or none)
                   (for log, give first 2, or none)

  card 6a
     ylabl         label for y axis
                   80 characters allowed.
                   (default = no label, no numbering)

  card 7   (jtype.gt.0 only)
     rmin          lowest value of secondary y axis or z axis
     rmax          highest value of secondary y axis or z axis
     rstep         step for secondary y axis or z axis
                   (default = automatic scale)
                   (for linear, give all 3, or none)
                   (for log, give first 2, or none)

  card 7a  (jtype.gt.0 only)
     rl            label for alternate y axis or z axis
                   80 characters allowed.
                   (default = no label, no numbering)

   card 8  -- dummy input card for consistency with plotr
               it always should be 0/

 -----cards 9 and 10 for 2d plots only-----

   card 9
     icon          symbol and connection option
                     0 = points connected, no symbols
                    -i = points not connected, symbol at every
                         ith point
                     i = points connected, symbol at every ith
                         points
                     default=0
     isym          no. of symbol to be used
                     0 = square
                     1 = octagon
                     2 = triangle
                     3 = cross
                     4 = ex
                     5 = diamond
                     6 = inverted triangle
                     7 = exed square
                     8 = crossed ex
                     9 = crossed diamond
                     10 = crossed octagon
                     11 = double triangle
                     12 = crossed square
                     13 = exed octagon
                     14 = triangle and square
                     15 = filled circle
                     16 = open circle
                     17 = open square
                     18 = filled square
                     19 = filled diamond
                     20 = filled triangle
                     21 = filled inverted triangle
                     22 = crossed circle
                     23 = exed circle
                     24 = exed diamond
                     default=0
     idash         type of line to plot
                     0 = solid
                     1 = dashed
                     2 = chain dash
                     3 = chain dot
                     4 = dot
                     5 = invisible
                     default=0
     iccol         curve color (def=black)
                     0=black
                     1=red
                     2=green
                     3=blue
                     4=magenta
                     5=cyan
                     6=brown
                     7=purple
                     8=orange
     ithick        controls thickness of curve
                     0 = invisible (for shaded areas)
                     (default=1)
     ishade        shade pattern
                     0 = none
                     1 to 10 = 10% to 100% gray
                     11 to 20 = 45 deg right hatching
                     21 to 30 = 45 deg left hatching
                     31 to 40 = 45 deg cross hatching
                     41 to 50 = shades of green
                     51 to 60 = shades of red
                     61 to 70 = shades of brown
                     71 to 80 = shades of blue
                     default=0

   card 10   ---ileg.ne.0 only---
     aleg          title for curve tag or legend block
                   80 characters allowed.
                   default=blank

   card 10a  ---ileg.eq.2 only---
     xtag          x position of tag title
     ytag          y position of tag title
     xpoint        x coordinate of vector point
                    (.le.0 to omit vector)

 -----card 11 for 3d plots only-----

   card 11
     xv,yv,zv      abs. coords of view point
                   defaults= 15.,-15.,15.
     x3,y3,z3      abs. sides of work box volume
                   defaults=2.5,6.5,2.5

          set x3 negative to flip the order of the axis on
          that side of the box (secondary energy, cosine).

   card 12
     nform          format code for input data
                    0 = free format input with
                        optional x and y error bars
                    1 = free format input for a
                        3d family of curves z(x) vs y

   card 13   ---nform = 0 only---   2-d data
     xdata          independent value
                    terminate with empty card (/)
     ydata          dependent value
     yerr1          lower y error limit
                    no y error bar if zero
     yerr2          upper y error limit
                    if zero, equals yerr1
     xerr1          x left error limit
                    no x error bar if zero
     xerr2          x right error limit
                    if zero, equals xerr1

   card 14   ---nform = 1 only---   3-d data
     y              y value for curve
                    repeat cards 13 and 13a for each curve
                    terminate with empty card (/)

   card14a   ---nform = 1 only---
     x              x value
     z              z value
                    repeat card 13a for each point in curve
                    terminate with empty card (/)
                    disspla version requires same x grid
                    for each value of y.

--------------------------------------------------------------------
```

## C.20 MIXR

```
  user input --

  card 1  --  units
     nout      output unit for mixed cross sections
     nin1      first input unit (endf or pendf)
     nin2      second input unit
      ...      continue for nnin<=nninmx (=10) input units

  card 2  --  reaction list
      mtn      list of nmt<=nmtmx (=20) mt numbers for
               the output reactions

  card 3  --  material list
     matn,     list of nmat<=nmatmx (=nninmx=10) pairs (matn,wtn)
      wtn      of material numbers and associated weighting factors

  card 4  --  temperature
     temp      temperature (use zero except for pendf tapes)

  card 5  --  output material
     matd      material number
     za        za value
     awr       awr value

  card 6  --  file 1 comment card
     des       description (66 char max)

-------------------------------------------------------------------
```

## C.21 PURR

```
---input data cards---------------------------------------------

 card 1
   nendf   unit for endf tape
   nin     unit for input pendf tape
   nout    unit for output pendf tape
 card 2
   matd    material to be processed
           matd=0 terminates purr
   ntemp   no. of temperatures (default=1)
   nsigz   no of sigma zeros (default=1)
   nbin    no. of probability bins (15 or more, no default)
   nladr   no. of resonance ladders (no default)
   iprint  print option (0=min, 1=max, def=1)
   nunx    no. of energy points desired (def=0=all, recommended).
           nunx > 1: nunx energies spread evenly in the grid of
           the evaluation, with the first and the last one
   smin    minimum total cross section of the sampled points
           (default 0 = none): the sampled total is not allowed
           below smin, the difference is added to the elastic;
           then sigma_t+sigma_0 > smin for any sigma_0.
           smin > 0: fraction of min(sigma_t,inf, sigma_pot),
                     smin <= 0.1 (larger values reset to 0.1);
                     recommended 0.02 (= min/50)
           smin < 0: value |smin| in barns, reduced at each
                     energy to min(sigma_t,inf, sigma_pot)/10
                     if larger
           when more than 0.1% of the samples are floored, the
           first probability bin is reserved for them.
   iband   limits of the probability bins (default 0)
           0: as LANL, equal probability in the middle, narrower
              bins at both ends;
           1: equal steps of the half sum of the probability and
              of ln(total): more bins where the total changes
              fast; same number of bins and size of the tables,
              smaller error of the shielded cross sections
              (DLA, IAEA, 28 Dec 2026)
       card 2 is read as one line: ntemp, nsigz and the values
       after nladr are optional also without a closing slash
       (DLA, IAEA, 10 Dec 2026)
 protection against inconsistent evaluations (no input; DLA, IAEA,
 14 Oct 2026): capture/fission samples made negative by a negative
 file-3 background (lssf=0) are raised to 1e-6 b (as the LANL
 elastic); a total background below the sum of the partials is
 raised to it; negative file-3 values (lssf=1) are reported;
 the heating column is never negative (1e-6 where mt301<=0,
 unshielded where a bin would be negative).
 lssf=1 (DLA, IAEA, 10 Dec 2026): file 3 is the entire dilute
 cross section and file 2 is used solely for the self-shielding
 factors (ENDF-6 manual), as LANL: samples, tables and
 bondarenko values from file 2 only (sigma_t,inf of smin is the
 file-2 value); the samples are no longer rescaled to file 3.
 Message where the file-2 average and file 3 differ by more
 than 5% (total, capture, fission).
 card 3
   temp    temperatures in kelvin (including zero; 0 K is
           computed with 1e-6 K, DLA, IAEA, 10 Dec 2026).
           Temperatures of the pendf tape, in its order, all or
           some of them (within 1 K + t/10000); the others are
           not copied to the output tape
 card 4
   sigz    sigma zero values (including infinity; 0 b is
           computed with 1e-3 b, DLA, IAEA, 10 Dec 2026)

 (DLA, IAEA)
-------------------------------------------------------------------
```

## C.22 LEAPR

```
----- user input (free format) ---------------------------------

 card 1 - units
    nout     endf output unit for thermal file

 card 2 - title

 card 3 - run control
    ntempr  number of temperatures (def=1)
    iprint  print control (0=min, 1=more, 2=most, def=1)
    nphon   phonon-expansion order (def=100)

 card 4 - endf output control
    mat     endf mat number
    za      1000*z+a for principal scatterer
    isabt   sab type (0=symmetric, 1=asymmetric, def=0)
    ilog    log flag (0=s, 1=log10(s), def=0)
    smin    minimum S(alpha, beta) stored in file (def=1e-75)

 card 5 - principal scatterer control
    awr     weight ratio to neutron for principal scatterer
    spr     free atom cross section for principal scatterer
    npr     number of principal scattering atoms in compound
    iel     coherent elastic option
                   0  none (default)
                   1  graphite
                   2  beryllium
                   3  beryllium oxide
                   4  aluminum
                   5  lead
                   6  iron
    ncold   cold hydrogen option
                   0   none (default)
                   1   ortho hydrogen
                   2   para hydrogen
                   3   otho deuterium
                   4   para deuterium
    nsk            0   none (default)
                   1   vineyard
                   2   skold

 card 6 - secondary scatterer control
    nss     number of secondary scatterers (0 or 1)
    b7      secondary scatterer type
             (0=sct only, 1=free, 2=diffusion)
    aws     weight ratio to neutron for secondary scatterer
    sps     free atoms cross section for secondary scatterer
    mss     number of atoms of this type in the compound

 card 7 - alpha, beta control
    nalpha   number of alpha values
    nbeta    number of beta values
    lat      if lat.eq.1, alpha and beta values are scaled
               by .0253/tev, where tev is temp in ev.  (def=0)

 card 8 - alpha values (increasing order)
 card 9 - beta values (increasing order)

 scatterer loop, do temperature loop for principal scatterer.
         repeat for secondary scatterer (if any) if b7=0.

 temperature loop, repeat cards 10 to 18 for each temperature

    card 10 - temperature (k)
       a negative value means skip cards 11 to 18,
          thereby using previous parameters for this temp.

    card 11 -- continuous distribution control
       delta    interval in ev
       ni       number of points

    card 12 -- rho(energy) (order of increasing ev)

    card 13 - continuous distribution parameters
       twt       translational weight
       c         diffusion constant (zero for free gas)
       tbeta     normalization for continuous part

    card 14 - discrete oscillator control
       nd     number of discrete oscillators

    card 15 - oscillator energies (ev)
    card 16 - oscillator weights (sum to 1.-tbeta-twt)

    card 17 - pair correlation control (nsk.ne.0 .or. ncold.ne.0)
       nka     number of kappa values
       dka     kappa increment (inv. angstroms)

    card 18  skappa values in increasing order (inv. ang.)

    card 19 - coherent scattering fraction (nsk.ne.0)
       cfrac   coherent fraction

 card 20 - file 1 comments, repeat until blank line is read.

--------------------------------------------------------------------
```

## C.23 GASPR

```
---input specifications (free format)--------------------------

 card 1
    nendf    unit for endf tape
    nin      unit for input pendf tape
    nout     unit for output pendf tape
    idec     decay of unstable light residuals, all reactions
             (optional, default=0)
             (numbering of 0/1 swapped on 23 Oct 2026 so that the
             default is the prompt break-up of NJOY2016 (LANL),
             DLA, IAEA)
             0 = prompt break-up only
             1 = prompt break-up and beta-delayed decays
                 (total gas production)
             2 = no residual decays; the particles defined by the
                 mt number, the lr flags and the mf6 yields of
                 lr=1 levels and mt5 are kept
             3 = acer-equivalent production (as acer builds it):
                 all light-particle subsections of file 6 with
                 their yields; file-4 two-body levels mt600-648,
                 650-698, 700-748, 750-798, 800-848 and neutron
                 capture on targets up to He-3: one particle per
                 reaction (the first of p,d,t,He-3,He-4 among the
                 emitted particle and the light residual, Be-8 as
                 He-4); no lr flags, no residual decays; mt103-107
                 replaced by their levels when present.  For the
                 comparison with the acer particle production.
    mt5opt   treatment of the unstable residuals given in mf6/mt5
             (optional, default=0; used only if idec.le.1)
             (renumbered on 23 Oct 2026: 0 = LANL, DLA, IAEA)
             0 = never decay the residuals in mt5 (NJOY2016, LANL)
             1 = automatic: decided once per material from the
                 charge balance of the mf6/mt5 yields,
                 RZ(E) = sum_i Y_i(E)*Z_i / (Z_target+Z_proj).
                 If RZ.le.1+tol at every energy (tol=0.05) the
                 residuals are decayed (warning if RZ.lt.1-tol
                 somewhere: incomplete product list).  If RZ.gt.
                 1+tol anywhere the light-particle yields are
                 assumed to include the decay products already and
                 the residuals are not decayed (warning).
             2 = always decay the residuals (as selected by idec)
    tolgr    common grid of the output tape (optional, default=0)
             (DLA, IAEA, 25 Dec 2026)
             0 = the gas sections are written at the energies of
                 mt1 of the input tape; no node is added
             >0 = tolerance: nodes are added to the grid of the
                 tape so that mt203-207 are linearly interpolable
                 within tolgr (relative to the value, with a floor
                 of 1e-6 of the largest value of the section at
                 and above the energy): the energies of the yield
                 tables of File 6 that are not nodes of the tape
                 (both sides of their steps) and the nodes needed
                 between them.  All the sections of Files 3, 10,
                 13 and 23 of the tape (the files that reconr
                 writes on its union grid) are written on the
                 common grid, with the lin-lin value at the nodes
                 added.  If no node is needed the tape is written
                 as with tolgr=0.  The option is meant for runs
                 without heatr: after heatr with its tolgr few or
                 no nodes are needed.
    The defaults (idec=0, mt5opt=0) are the NJOY2016.80 (LANL)
    behavior: prompt break-up (Be-8) in the explicit reactions,
    mt5 residuals not decayed; the IAEA version also breaks up the
    other prompt-unstable light residuals (B-9, He-5, Li-5, H-4,
    Li-4, Be-6, B-7).  The total gas production (prompt and
    beta-delayed, mt5 residuals decayed where the mf6/mt5 yields
    are balanced) is idec=1, mt5opt=1.

 Unstable light residuals:
    prompt break-up: Be-8 -> 2a;  B-9 -> p+2a;  He-5 -> n+a;
       Li-5 -> p+a;  H-4 -> t+n;  Li-4 -> p+He-3;  Be-6 -> 2p+a;
       B-7 -> 3p+a;  H-5 -> t+2n;  H-6 -> t+3n;  H-7 -> t+4n
       (H-5 to H-7 added, DLA, IAEA, 10 Nov 2026c)
    beta-delayed:    Li-8 (beta-, 0.84 s) -> 2a;
       B-8 (beta+, 0.77 s) -> 2a;
       Li-9 (beta-, 0.18 s) -> 50.8% n+2a  (1.016 a/decay)
       Li-10 (unbound) -> n + Li-9 at once (no gas particle), then
       as Li-9: counted with the beta-delayed decays (DLA, IAEA,
       25 Dec 2026)

 Revision of 22 Dec 2026 (DLA, IAEA):
    - levels mt600-849 of a family with a break-up flag (lr=1 or
      22-36) are used instead of mt103-107 (idec 0-2); before,
      levels were always skipped (NJOY2016.80 the same)
    - directory: NC of mt203-207 counts the 3 header records
    - a File 6 yield table that ends (starts) with a non-zero yield
      inside the range of the other tables summed with it: step to
      zero in the sum (was a ramp to the next point), message
    - no repeated energy at the gas threshold when the threshold is
      a rounding unit below the first mt1 point
    - mf6/mt5 yields read directly into the yield storage (the
      10000-word work array overflowed with long tables); message
      for yield tables with interpolation laws other than lin-lin
    - every yield is used with its own interpolation law at the
      mt1 points, also in the sums of several yield tables (mf6/mt5
      totals, a particle in several subsections), which were
      interpolated lin-lin between the points of their union grid

 Revision of 25 Dec 2026 (DLA, IAEA):
    - common grid option tolgr (card 1)
    - a repeated energy of mt1 (a step given on a text tape) is
      written with its two sides; before, once with the values of
      the upper side (NJOY2016.80 the same)
    - File 6 yield tables of an exclusive reaction (lr=1 levels,
      idec=3) that do not cover the range of the reaction: first or
      last yield used outside the table, with a message (the rule
      of heatr, groupr and acer)
    - message when the input tape has mt203-207 (replaced)
    - Li-10 (JEFF-4.0 Be-10, FENDL-3.2d C-13) in the table of the
      unstable residuals, with the beta-delayed decays (idec=1)
    - mf6/mt5 balance in the listing and in the messages: numbers
      with exponent when they do not fit the fixed format

 (IAEA, D. Lopez Aldama, dlopezaldama@gmail.com)
-------------------------------------------------------------------
```

